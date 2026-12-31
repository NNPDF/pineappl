//! Module containing all traits and supporting structures for grids.

use super::boc::{BinsWithFillLimits, Channel, Kinematics, Order, ScaleFuncForm, Scales};
use super::convolutions::{Conv, ConvolutionCache};
use super::error::{Error, Result};
use super::evolution::{self, AlphasTable, EvolveInfo, OperatorSliceInfo};
use super::fk_table::FkTable;
use super::interpolation::Interp;
use super::packed_array::PackedArray;
use super::pids::PidBasis;
use super::reference::Reference;
use super::subgrid::{
    self, EmptySubgridV1, ImportSubgridV1, InterpSubgridV1, Subgrid, SubgridEnum,
};
use super::v0;
use bitflags::bitflags;
use float_cmp::approx_eq;
use git_version::git_version;
use itertools::Itertools as _;
use lz4_flex::frame::{FrameDecoder, FrameEncoder};
use ndarray::{
    Array2, Array3, ArrayView3, ArrayViewMut3, Axis, CowArray, Dimension as _, Ix4, Zip, s,
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::ops::{Bound, RangeBounds};
use std::result::Result as StdResult;
use std::{iter, mem};

const BIN_AXIS: Axis = Axis(1);

// const ORDER_AXIS: Axis = Axis(0);

const CHANNEL_AXIS: Axis = Axis(2);

#[derive(Clone, Deserialize, Serialize)]
struct Mmv4;

#[derive(Clone, Deserialize, Serialize)]
enum MoreMembers {
    V4(Mmv4),
}

bitflags! {
    /// Bitflags for optimizing a [`Grid`]. See [`Grid::optimize_using`].
    #[derive(Clone, Copy)]
    #[repr(transparent)]
    pub struct GridOptFlags: u32 {
        /// Change the [`Subgrid`] type to optimize storage efficiency.
        const OPTIMIZE_SUBGRID_TYPE = 0b1;
        /// Recognize whether a subgrid was filled with events with a static scale and if this is
        /// the case, optimize it by undoing the interpolation in the scale.
        const OPTIMIZE_NODES = 0b10;
        /// Deprecated name for [`GridOptFlags::OPTIMIZE_NODES`].
        const STATIC_SCALE_DETECTION = 0b10;
        /// If two channels differ by transposition of the two initial states and the functions
        /// this grid is convolved with are the same for both initial states, this will merge one
        /// channel into the other, with the correct transpositions.
        const SYMMETRIZE_CHANNELS = 0b100;
        /// Remove all orders ([`Grid::orders`]), which do not contain any non-zero subgrids.
        const STRIP_EMPTY_ORDERS = 0b1000;
        /// Merge the subgrids of channels which have the same definition.
        const MERGE_SAME_CHANNELS = 0b10000;
        /// Remove all channels ([`Grid::channels`]), which do not contain any non-zero subgrids.
        const STRIP_EMPTY_CHANNELS = 0b10_0000;
    }
}

/// Main data structure of `PineAPPL`. This structure contains a `Subgrid` for each `LumiEntry`,
/// bin, and coupling order it was created with.
#[derive(Clone, Deserialize, Serialize)]
pub struct Grid {
    subgrids: Array3<SubgridEnum>,
    bwfl: BinsWithFillLimits,
    orders: Vec<Order>,
    channels: Vec<Channel>,
    pid_basis: PidBasis,
    convolutions: Vec<Conv>,
    interps: Vec<Interp>,
    kinematics: Vec<Kinematics>,
    scales: Scales,
    metadata: BTreeMap<String, String>,
    more_members: MoreMembers,
    reference: Reference,
}

impl Grid {
    /// Bin limits, fill limits, and per-bin normalizations.
    #[must_use]
    pub const fn bwfl(&self) -> &BinsWithFillLimits {
        &self.bwfl
    }

    /// Return the channels for this `Grid`.
    #[must_use]
    pub fn channels(&self) -> &[Channel] {
        &self.channels
    }

    /// Return a mutable reference to the grid's channels.
    pub fn channels_mut(&mut self) -> &mut [Channel] {
        &mut self.channels
    }

    fn channels_pdg(&self) -> Vec<Channel> {
        self.channels()
            .iter()
            .cloned()
            .map(|channel| self.pid_basis().translate(PidBasis::Pdg, channel))
            .collect()
    }

    /// Charge conjugate both the convolution function with index `convolution` and the PIDs in the
    /// channel definition corresponding to it. This leaves the the results returned by
    /// [`Grid::convolve`] invariant.
    pub fn charge_conjugate(&mut self, convolution: usize) {
        let pid_basis = *self.pid_basis();

        for channel in self.channels_mut() {
            *channel = Channel::new(
                channel
                    .entry()
                    .iter()
                    .cloned()
                    .map(|(mut pids, f)| {
                        let (cc_pid, f1) = pid_basis.charge_conjugate(pids[convolution]);
                        pids[convolution] = cc_pid;
                        (pids, f * f1)
                    })
                    .collect(),
            );
        }

        self.convolutions_mut()[convolution] = self.convolutions()[convolution].cc();
    }

    /// Return a vector containing the type of convolutions performed with this grid.
    ///
    /// # Panics
    ///
    /// Panics if the metadata key--value pairs `convolution_particle_1` and `convolution_type_1`,
    /// or `convolution_particle_2` and `convolution_type_2` are not correctly set.
    #[must_use]
    pub fn convolutions(&self) -> &[Conv] {
        &self.convolutions
    }

    /// Return the convolution types.
    pub fn convolutions_mut(&mut self) -> &mut [Conv] {
        &mut self.convolutions
    }

    /// Perform a convolution using the PDFs and strong coupling in `lumi_cache`, and
    /// selecting only the orders, bins and channels corresponding to `order_mask`, `bin_indices`
    /// and `channel_mask`. A variation of the scales is performed using the factors in `xi`; the
    /// first factor varies the renormalization scale, the second the factorization scale. Note
    /// that for the variation to be trusted all non-zero log-grids must be contained.
    ///
    /// Convolution callbacks in `lumi_cache` must return **`x * f`** (LHAPDF). Internally, factors
    /// **`f`** are used so that they match subgrid data from [`InterpSubgridV1`](crate::subgrid::InterpSubgridV1)
    /// and from [`ImportSubgridV1`](crate::subgrid::ImportSubgridV1). The latter is mainly for
    /// **coefficient functions** dumped from outside PineAPPL that are defined to be convolved with
    /// **`f`**; those imported values must already use the **`f`** convention. See [`crate::convolutions`].
    ///
    /// # Panics
    ///
    /// Panics if [`ConvolutionCache::new_grid_conv_cache`] cannot match the grid convolutions to
    /// the cache, if non-empty `order_mask` or `channel_mask` slices are shorter than the number of
    /// orders or channels respectively, or if PDF lookup inside the cache panics.
    pub fn convolve(
        &self,
        cache: &mut ConvolutionCache<'_>,
        order_mask: &[bool],
        bin_indices: &[usize],
        channel_mask: &[bool],
        xi: &[(f64, f64, f64)],
    ) -> Vec<f64> {
        let mut cache = cache.new_grid_conv_cache(self, xi);

        let bin_indices = if bin_indices.is_empty() {
            (0..self.bwfl().len()).collect()
        } else {
            bin_indices.to_vec()
        };
        let mut bins = vec![0.0; bin_indices.len() * xi.len()];
        let normalizations = self.bwfl().normalizations();
        let pdg_channels = self.channels_pdg();

        for (xi_index, &xis @ (xir, xif, xia)) in xi.iter().enumerate() {
            for ((ord, bin, chan), subgrid) in self.subgrids.indexed_iter() {
                let order = &self.orders[ord];

                if ((order.logxir != 0) && approx_eq!(f64, xir, 1.0, ulps = 4))
                    || ((order.logxif != 0) && approx_eq!(f64, xif, 1.0, ulps = 4))
                    || ((order.logxia != 0) && approx_eq!(f64, xia, 1.0, ulps = 4))
                {
                    continue;
                }

                if (!order_mask.is_empty() && !order_mask[ord])
                    || (!channel_mask.is_empty() && !channel_mask[chan])
                {
                    continue;
                }

                let Some(bin_index) = bin_indices.iter().position(|&index| index == bin) else {
                    continue;
                };

                if subgrid.is_empty() {
                    continue;
                }

                let channel = &pdg_channels[chan];
                let mut value = 0.0;

                cache.set_grids(self, subgrid, xis);

                for (idx, v) in subgrid.indexed_iter() {
                    let mut lumi = 0.0;

                    for entry in channel.entry() {
                        // TODO: we assume `idx` to be ordered as scale, x1, x2
                        let fx_prod = cache.as_fx_prod(&entry.0, order.alphas, &idx);
                        lumi += fx_prod * entry.1;
                    }

                    value += lumi * v;
                }

                if order.logxir != 0 {
                    value *= (xir * xir).ln().powi(order.logxir.into());
                }

                if order.logxif != 0 {
                    value *= (xif * xif).ln().powi(order.logxif.into());
                }

                if order.logxia != 0 {
                    value *= (xia * xia).ln().powi(order.logxia.into());
                }

                bins[xi_index + xi.len() * bin_index] += value / normalizations[bin];
            }
        }

        bins
    }

    /// Try to deduplicate channels by detecting pairs of them that contain the same subgrids. The
    /// numerical equality is tested using a tolerance of `ulps`, given in [units of least
    /// precision](https://docs.rs/float-cmp/latest/float_cmp/index.html#some-explanation).
    pub fn dedup_channels(&mut self, ulps: i64) {
        let mut indices: Vec<usize> = (0..self.channels.len()).collect();

        while let Some(index) = indices.pop() {
            if let Some(other_index) = indices.iter().copied().find(|&other_index| {
                let (mut a, mut b) = self
                    .subgrids
                    .multi_slice_mut((s![.., .., other_index], s![.., .., index]));

                // TODO: use `Iterator::eq_by` once stablizied
                for (lhs, rhs) in a.iter_mut().zip(b.iter_mut()) {
                    let mut it_a = lhs.indexed_iter();
                    let mut it_b = rhs.indexed_iter();

                    loop {
                        let a = it_a.next();
                        let b = it_b.next();

                        match (a, b) {
                            (Some((tuple_a, value_a)), Some((tuple_b, value_b))) => {
                                if tuple_a != tuple_b {
                                    return false;
                                }

                                let u = ulps;
                                if !approx_eq!(f64, value_a, value_b, ulps = u) {
                                    return false;
                                }
                            }
                            (None, None) => break,
                            _ => return false,
                        }
                    }
                }

                true
            }) {
                let old_channel = self.channels.remove(index).entry().to_vec();
                let mut new_channel = self.channels[other_index].entry().to_vec();
                new_channel.extend(old_channel);
                self.channels[other_index] = Channel::new(new_channel);
                self.subgrids.remove_index(Axis(2), index);
            }
        }
    }

    /// Deletes bins with the corresponding `bin_indices`. Repeated indices and indices larger or
    /// equal the bin length are ignored.
    pub fn delete_bins(&mut self, bin_indices: &[usize]) {
        let mut bin_indices: Vec<_> = bin_indices
            .iter()
            .copied()
            // ignore indices corresponding to bin that don't exist
            .filter(|&index| index < self.bwfl().len())
            .collect();

        // sort and remove repeated indices
        bin_indices.sort_unstable();
        bin_indices.dedup();
        let bin_indices = bin_indices;

        for &bin_index in bin_indices.iter().rev() {
            self.subgrids.remove_index(Axis(1), bin_index);
            self.bwfl.remove(bin_index);
        }
    }

    /// Deletes channels with the corresponding `channel_indices`. Repeated indices and indices
    /// larger or equal than the number of channels are ignored.
    pub fn delete_channels(&mut self, channel_indices: &[usize]) {
        let mut channel_indices: Vec<_> = channel_indices
            .iter()
            .copied()
            // ignore indices corresponding to bin that don't exist
            .filter(|&index| index < self.channels().len())
            .collect();

        // sort and remove repeated indices
        channel_indices.sort_unstable();
        channel_indices.dedup();
        channel_indices.reverse();
        let channel_indices = channel_indices;

        for index in channel_indices {
            self.channels.remove(index);
            self.subgrids.remove_index(Axis(2), index);
        }
    }

    /// Delete orders with the corresponding `order_indices`. Repeated indices and indices larger
    /// or equal than the number of orders are ignored.
    pub fn delete_orders(&mut self, order_indices: &[usize]) {
        let mut order_indices: Vec<_> = order_indices
            .iter()
            .copied()
            // ignore indices corresponding to orders that don't exist
            .filter(|&index| index < self.orders().len())
            .collect();

        // sort and remove repeated indices
        order_indices.sort_unstable();
        order_indices.dedup();
        order_indices.reverse();
        let order_indices = order_indices;

        for index in order_indices {
            self.orders.remove(index);
            self.subgrids.remove_index(Axis(0), index);
        }
    }

    // TODO:
    // - try to find a better solution than to require that E must be convertible into
    //   anyhow::Error

    /// Convert this `Grid` into an [`FkTable`] using `slices.len()` evolution operators, which for
    /// each entry must iterate over a [`Result`] of tuples of an [`OperatorSliceInfo`] and the
    /// corresponding sliced operator. The parameter `order_mask` can be used to include or exclude
    /// orders from this operation, and must correspond to the ordering given by [`Grid::orders`].
    /// Orders that are not given are enabled, and in particular if `order_mask` is empty all
    /// orders are activated.
    ///
    /// # Errors
    ///
    /// Returns an error if either the `operator` or its `info` is incompatible with this `Grid`,
    /// or if the iterator from `slices` return an error.
    pub fn evolve<
        'a,
        E: Into<anyhow::Error>,
        S: IntoIterator<Item = StdResult<(OperatorSliceInfo, CowArray<'a, f64, Ix4>), E>>,
    >(
        &self,
        slices: Vec<S>,
        order_mask: &[bool],
        xi: (f64, f64, f64),
        alphas_table: &AlphasTable,
    ) -> Result<FkTable> {
        struct Iter<T> {
            iters: Vec<T>,
        }

        impl<T: Iterator> Iterator for Iter<T> {
            type Item = Vec<T::Item>;

            fn next(&mut self) -> Option<Self::Item> {
                // this will return `None` as soon as one of the Iterators retuns `None`
                self.iters.iter_mut().map(Iterator::next).collect()
            }
        }

        // convert a `Vec<IntoIterator<Item = T>>` to a `IntoIterator<Item = Vec<T>>`
        fn zip_n<O, T>(iters: O) -> impl Iterator<Item = Vec<T::Item>>
        where
            O: IntoIterator<Item = T>,
            T: IntoIterator,
        {
            Iter {
                iters: iters.into_iter().map(IntoIterator::into_iter).collect(),
            }
        }

        // result of this method
        let mut result: Option<Self> = None;
        // the EKOs' indices matching this Grid's convolutions
        let mut eko_map = Vec::new();

        // initial factorization and fragmentation scales
        let mut scales0 = [None, None];
        // factorization and fragmentation slices we use
        let mut op_scales1 = [Vec::new(), Vec::new()];
        // names for the scales in the same ordering
        let names = ["fac", "frg"];

        let EvolveInfo {
            fac1: grid_fac1,
            frg1: grid_frg1,
            ..
        } = self.evolve_info(order_mask);
        let grid_scales1: [Vec<_>; 2] = [
            // factorization scales needed by the grid
            grid_fac1.into_iter().map(|fac| xi.1 * xi.1 * fac).collect(),
            // fragmentation scales needed by the grid
            grid_frg1.into_iter().map(|frg| xi.2 * xi.2 * frg).collect(),
        ];

        for slice in zip_n(slices) {
            let (infos, operators): (Vec<_>, Vec<_>) = slice
                .into_iter()
                .map(|res| res.map_err(|err| Error::Other(err.into())))
                .collect::<Result<_>>()?;

            let pid_basis = infos[0].pid_basis;

            if !infos.iter().all(|info| info.pid_basis == pid_basis) {
                return Err(Error::General(
                    "the EKOs' PID bases are not all equal".to_owned(),
                ));
            }

            let mut scales1 = [None, None];

            // check that all operators are compatible with each other
            for (info, operator) in infos.iter().zip(&operators) {
                let dim_op_info = (
                    info.pids1.len(),
                    info.x1.len(),
                    info.pids0.len(),
                    info.x0.len(),
                );

                if operator.dim() != dim_op_info {
                    return Err(Error::General(format!(
                        "operator information {dim_op_info:?} does not match the operator's dimensions: {:?}",
                        operator.dim()
                    )));
                }

                let idx = usize::from(!info.conv_type.is_pdf());

                // check that both initial- and process-level scales agree among all operators of
                // the same convolution type
                for (scale, op_scale) in [
                    (&mut scales0[idx], info.fac0),
                    (&mut scales1[idx], info.fac1),
                ] {
                    if let &mut Some(scale) = scale {
                        // check that the initial scale of all EKOs in this slice agree with each other
                        if !approx_eq!(f64, scale, op_scale, ulps = 8) {
                            return Err(Error::General(format!(
                                "EKO slice's {0}{idx} = '{op_scale}' is incompatible with previous slices' {0}{idx} = '{scale}'",
                                names[idx],
                            )));
                        }
                    } else {
                        *scale = Some(op_scale);
                    }
                }
            }

            if eko_map.is_empty() {
                let eko_conv_types: Vec<_> = infos.iter().map(|info| info.conv_type).collect();

                // match this Grid's convolution types to the EKOs' convolution types
                eko_map = self
                    .convolutions()
                    .iter()
                    .map(|conv| {
                        eko_conv_types
                            .iter()
                            .position(|&eko_conv_type| eko_conv_type == conv.conv_type())
                            .ok_or_else(|| {
                                Error::General(format!(
                                    "no EKO for convolution type `{conv:?}` found"
                                ))
                            })
                    })
                    .collect::<Result<_>>()?;
            }

            for ((&scale1, op_scales1), grid_scales1) in
                scales1.iter().zip(&mut op_scales1).zip(&grid_scales1)
            {
                if let Some(scale1) = scale1 {
                    // it's possible that due to small numerical differences we get two slices which
                    // are almost the same. We have to skip those in order not to evolve the 'same'
                    // slice twice
                    if op_scales1
                        .iter()
                        .any(|&s| subgrid::node_value_eq(s, scale1))
                    {
                        continue;
                    }

                    // skip slices that the grid doesn't use
                    if !grid_scales1
                        .iter()
                        .any(|&s| subgrid::node_value_eq(s, scale1))
                    {
                        continue;
                    }

                    op_scales1.push(scale1);
                }
            }

            let operators: Vec<_> = eko_map.iter().map(|&idx| operators[idx].view()).collect();
            let infos: Vec<_> = eko_map.iter().map(|&idx| infos[idx].clone()).collect();

            let (fac, frg, scale_values) = match scales0 {
                [None, None] => unreachable!(),
                [Some(fac0), None] => (ScaleFuncForm::Scale(0), ScaleFuncForm::NoScale, vec![fac0]),
                [None, Some(frg0)] => (ScaleFuncForm::NoScale, ScaleFuncForm::Scale(0), vec![frg0]),
                [Some(fac0), Some(frg0)] => {
                    if approx_eq!(f64, fac0, frg0, ulps = 8) {
                        (ScaleFuncForm::Scale(0), ScaleFuncForm::Scale(0), vec![fac0])
                    } else {
                        (
                            ScaleFuncForm::Scale(0),
                            ScaleFuncForm::Scale(1),
                            vec![fac0, frg0],
                        )
                    }
                }
            };

            let (subgrids, channels) = evolution::evolve_slice(
                self,
                &operators,
                &infos,
                &scale_values,
                order_mask,
                xi,
                alphas_table,
            )?;

            let evolved_slice = Self {
                subgrids,
                bwfl: self.bwfl().clone(),
                orders: vec![Order::new(0, 0, 0, 0, 0)],
                channels,
                pid_basis,
                convolutions: self.convolutions.clone(),
                // TODO: the next line is probably wrong for flexible-scale grids
                interps: self.interps.clone(),
                kinematics: (0..scale_values.len())
                    .map(Kinematics::Scale)
                    .chain(
                        self.kinematics
                            .iter()
                            .filter(|kin| matches!(kin, Kinematics::X(_)))
                            .copied(),
                    )
                    .collect(),
                scales: Scales {
                    // FK-tables have their renormalization scales burnt in
                    ren: ScaleFuncForm::NoScale,
                    fac,
                    frg,
                },
                metadata: self.metadata.clone(),
                more_members: self.more_members.clone(),
                // TODO: transform the reference result to match the FKTable structure
                reference: self.reference.clone(),
            };

            if let Some(result) = &mut result {
                result.merge(evolved_slice)?;
            } else {
                result = Some(evolved_slice);
            }
        }

        // make sure we've evolved all slices in the grid
        for ((grid_scales1, op_scales1), name) in grid_scales1.iter().zip(&op_scales1).zip(&names) {
            if let Some(scale1) = grid_scales1
                .iter()
                .find(|&&a| !op_scales1.iter().any(|&b| subgrid::node_value_eq(a, b)))
            {
                return Err(Error::General(format!(
                    "no operator for {name}1 = '{scale1}' found"
                )));
            }
        }

        // if we didn't actually perform an evolution an empty grid isn't guaranteed to be an
        // FK-table
        let result =
            result.ok_or_else(|| Error::General("no evolution was performed".to_owned()))?;

        // UNWRAP: merging evolved slices should be a proper FkTable again
        Ok(FkTable::try_from(result).unwrap_or_else(|_| unreachable!()))
    }

    /// Returns information for the generation of evolution operators that are being used in
    /// [`Grid::convolve`] with the parameter `order_mask`.
    #[must_use]
    pub fn evolve_info(&self, order_mask: &[bool]) -> EvolveInfo {
        let mut ren1 = Vec::new();
        let mut fac1 = Vec::new();
        let mut frg1 = Vec::new();
        let mut x1 = Vec::new();
        let mut pids1 = Vec::new();

        for (channel, subgrid) in self
            .subgrids()
            .indexed_iter()
            .filter_map(|(tuple, subgrid)| {
                (!subgrid.is_empty() && (order_mask.is_empty() || order_mask[tuple.0]))
                    .then_some((&self.channels()[tuple.2], subgrid))
            })
        {
            ren1.extend(
                self.scales()
                    .ren
                    .calc(&subgrid.node_values(), self.kinematics())
                    .iter(),
            );
            ren1.sort_by(f64::total_cmp);
            ren1.dedup_by(subgrid::node_value_eq_ref_mut);

            fac1.extend(
                self.scales()
                    .fac
                    .calc(&subgrid.node_values(), self.kinematics())
                    .iter(),
            );
            fac1.sort_by(f64::total_cmp);
            fac1.dedup_by(subgrid::node_value_eq_ref_mut);

            frg1.extend(
                self.scales()
                    .frg
                    .calc(&subgrid.node_values(), self.kinematics())
                    .iter(),
            );
            frg1.sort_by(f64::total_cmp);
            frg1.dedup_by(subgrid::node_value_eq_ref_mut);

            x1.extend(
                subgrid
                    .node_values()
                    .iter()
                    .zip(self.kinematics())
                    .filter(|(_, kin)| matches!(kin, Kinematics::X(_)))
                    .flat_map(|(nv, _)| nv),
            );

            x1.sort_by(f64::total_cmp);
            x1.dedup_by(subgrid::node_value_eq_ref_mut);

            for (index, _) in self.convolutions().iter().enumerate() {
                pids1.extend(channel.entry().iter().map(|(pids, _)| pids[index]));
            }

            pids1.sort_unstable();
            pids1.dedup();
        }

        EvolveInfo {
            fac1,
            frg1,
            pids1,
            x1,
            ren1,
        }
    }

    /// Fills the grid with an ntuple for the given `order`, `observable`, and `channel`. The
    /// parameter `ntuple` must contain the variables specified by the `kinematics` parameter in
    /// the constructor [`Grid::new`] in the same order.
    ///
    /// # Panics
    ///
    /// In debug builds, panics if `ntuple.len()` differs from the number of interpolations. Filling
    /// an [`ImportSubgridV1`](crate::subgrid::ImportSubgridV1) always panics because it is read-only.
    pub fn fill(
        &mut self,
        order: usize,
        observable: f64,
        channel: usize,
        ntuple: &[f64],
        weight: f64,
    ) {
        if let Some(bin) = self.bwfl().fill_index(observable) {
            let subgrid = &mut self.subgrids[[order, bin, channel]];
            if let SubgridEnum::EmptySubgridV1(_) = subgrid {
                *subgrid = InterpSubgridV1::new(&self.interps).into();
            }

            subgrid.fill(&self.interps, ntuple, weight);
        }
    }

    /// Fix one of the convolutions in the Grid and return a new Grid with lower convolution dimension.
    ///
    /// This function integrates out one of the convolution dimensions of the grid by convolving it
    /// with the provided function `xfx`.
    ///
    /// The `conv_idx` parameter specifies which convolution to fix. The `xfx` function must follow
    /// the LHAPDF convention and return **`x * f(x, mu2)`** for the given parton ID, `x`, and squared
    /// scale `mu2`. The implementation uses **`f`** when folding into subgrid coefficients (see
    /// [`crate::convolutions`]). The `xi` parameter is a scale factor for the factorization or
    /// fragmentation scale.
    ///
    /// # Special handling of fragmentation functions
    ///
    /// If the convolution being fixed is a fragmentation function, the dependency on the
    /// fragmentation scale is removed from the grid. This has a direct impact on the perturbative
    /// orders (`Order`). Specifically, the `logxia` of each `Order` is set to zero.
    ///
    /// As a result, multiple original orders might collapse into a single new order. When this
    /// happens, the corresponding subgrids are merged together, ensuring that the total
    /// contribution is preserved. The final grid is then optimized to remove any empty or
    /// duplicate structures.
    ///
    /// # Panics
    ///
    /// This function panics if internal invariants are violated, which typically indicates a bug in
    /// the library.
    ///
    /// # Errors
    ///
    /// Returns an error if `conv_idx` is out of bounds or if the grid has only one convolution,
    /// as the last convolution cannot be fixed.
    pub fn fix_convolution(
        &self,
        conv_idx: usize,
        xfx: &mut dyn FnMut(i32, f64, f64) -> f64,
        xi: f64,
    ) -> Result<Self> {
        if self.convolutions.len() <= 1 {
            return Err(Error::General("cannot fix the last convolution".to_owned()));
        }

        if conv_idx >= self.convolutions.len() {
            return Err(Error::General(format!(
                "convolution index {} out of bounds (max: {})",
                conv_idx,
                self.convolutions.len() - 1
            )));
        }

        let mut new_convolutions = self.convolutions.clone();
        new_convolutions.remove(conv_idx);

        let mut new_kinematics = self.kinematics.clone();
        let mut new_interps = self.interps.clone();
        let kin_pos = new_kinematics
            .iter()
            .position(|k| *k == Kinematics::X(conv_idx))
            .unwrap();
        new_kinematics.remove(kin_pos);
        new_interps.remove(kin_pos);

        for kin in &mut new_kinematics {
            if let Kinematics::X(i) = kin
                && *i > conv_idx
            {
                *i -= 1;
            }
        }

        let mut new_channel_map: BTreeMap<Vec<i32>, Vec<(usize, i32, f64)>> = BTreeMap::new();
        for (ichan, chan) in self.channels().iter().enumerate() {
            for (pids, factor) in chan.entry() {
                let mut new_pids = pids.clone();
                let fixed_pid = new_pids.remove(conv_idx);

                new_channel_map
                    .entry(new_pids)
                    .or_default()
                    .push((ichan, fixed_pid, *factor));
            }
        }

        let new_channels: Vec<Channel> = new_channel_map
            .keys()
            .map(|pids| Channel::new(vec![(pids.clone(), 1.0)]))
            .collect();
        let new_channel_pids: Vec<_> = new_channel_map.keys().cloned().collect();

        let conv_to_fix = &self.convolutions[conv_idx];
        let (new_orders, order_map) = {
            let mut unique_orders = Vec::new();

            let other_conv_idx_opt = (self.convolutions.len() == 2).then(|| 1 - conv_idx);

            let map: Vec<usize> = self
                .orders
                .iter()
                .map(|o| {
                    let mut new_o = o.clone();

                    if conv_to_fix.conv_type().is_ff() {
                        new_o.logxia = 0;
                    } else if let Some(other_conv_idx) = other_conv_idx_opt
                        && conv_to_fix.conv_type().is_pdf()
                        && self.convolutions[other_conv_idx].conv_type().is_ff()
                    {
                        new_o.logxif = 0;
                    }

                    unique_orders
                        .iter()
                        .position(|uo| uo == &new_o)
                        .unwrap_or_else(|| {
                            unique_orders.push(new_o);
                            unique_orders.len() - 1
                        })
                })
                .collect();
            (unique_orders, map)
        };

        let mut new_subgrids: Array3<SubgridEnum> = Array3::from_shape_simple_fn(
            (new_orders.len(), self.bwfl.len(), new_channels.len()),
            || EmptySubgridV1.into(),
        );

        for (inew_chan, new_pids) in new_channel_pids.iter().enumerate() {
            let origins = &new_channel_map[new_pids];

            (0..self.orders().len()).for_each(|iord| {
                for ibin in 0..self.bwfl().bins().len() {
                    let mut intermediate_sg: Option<SubgridEnum> = None;

                    for &(ichan_orig, pid_fixed, factor) in origins {
                        let sg_orig = &self.subgrids[[iord, ibin, ichan_orig]];
                        if sg_orig.is_empty() {
                            continue;
                        }

                        let mut new_node_values = sg_orig.node_values();
                        new_node_values.remove(kin_pos);

                        let mut sg_new_array =
                            PackedArray::new(new_node_values.iter().map(Vec::len).collect());

                        let scale_form = if conv_to_fix.conv_type().is_pdf() {
                            &self.scales.fac
                        } else {
                            &self.scales.frg
                        };

                        for (mut idxs_orig, val_orig) in sg_orig.indexed_iter() {
                            let x_val = idxs_orig.remove(kin_pos);

                            let sg_orig_node_values = sg_orig.node_values();
                            let self_kinematics = self.kinematics();

                            let scale_dims: Vec<_> = sg_orig_node_values
                                .iter()
                                .enumerate()
                                .filter(|(i, _)| {
                                    matches!(self_kinematics.get(*i), Some(Kinematics::Scale(_)))
                                })
                                .map(|(_, v)| v.len())
                                .collect();
                            let mu2_nodes_calc =
                                scale_form.calc(&sg_orig_node_values, self_kinematics);
                            let mu2_idx = scale_form.idx(&idxs_orig, &scale_dims);
                            let mu2_val = mu2_nodes_calc[mu2_idx] * xi * xi;

                            let x = sg_orig_node_values[kin_pos][x_val];
                            let pdf_val = xfx(pid_fixed, x, mu2_val) / x;
                            let final_val = val_orig * factor * pdf_val;

                            sg_new_array[idxs_orig.as_slice()] += final_val;
                        }

                        let sg_contrib: SubgridEnum =
                            ImportSubgridV1::new(sg_new_array, new_node_values).into();

                        if let Some(ref mut isg) = intermediate_sg {
                            isg.merge(&sg_contrib, None);
                        } else {
                            intermediate_sg = Some(sg_contrib);
                        }
                    }

                    if let Some(sg) = intermediate_sg {
                        let new_iord = order_map[iord];
                        new_subgrids[[new_iord, ibin, inew_chan]].merge(&sg, None);
                    }
                }
            });
        }

        let mut new_grid = Self::new(
            self.bwfl.clone(),
            new_orders,
            new_channels,
            *self.pid_basis(),
            new_convolutions,
            new_interps,
            new_kinematics,
            self.scales.clone(),
        );
        new_grid.subgrids = new_subgrids;
        new_grid.metadata = self.metadata.clone();

        new_grid.optimize_using(
            GridOptFlags::STRIP_EMPTY_ORDERS
                | GridOptFlags::STRIP_EMPTY_CHANNELS
                | GridOptFlags::MERGE_SAME_CHANNELS,
        );

        Ok(new_grid)
    }

    /// Return a vector containing the interpolation specifications for this grid.
    #[must_use]
    pub fn interpolations(&self) -> &[Interp] {
        &self.interps
    }

    /// Return a vector containing the kinematic specifications for this grid.
    #[must_use]
    pub fn kinematics(&self) -> &[Kinematics] {
        &self.kinematics
    }

    /// Merge non-empty `Subgrid`s contained in `other` into `self`. Subgrids with the same bin
    /// limits are summed and subgrids with non-overlapping bin limits create new bins in `self`.
    ///
    /// # Errors
    ///
    /// If `self` and `other` in have different convolutions, PID bases, kinematics,
    /// interpolations, or scales an error is returned. If the bin limits of `self` and `other`
    /// are different and if the bin limits of `other` cannot be merged with `self` an error is
    /// returned.
    pub fn merge(&mut self, mut other: Self) -> Result<()> {
        if self.convolutions() != other.convolutions() {
            return Err(Error::General("convolutions do not match".to_owned()));
        }
        if self.pid_basis() != other.pid_basis() {
            return Err(Error::General("PID bases do not match".to_owned()));
        }
        // TODO: relax check if kinematic variables are permutations of each other
        if self.kinematics() != other.kinematics() {
            return Err(Error::General("kinematics do not match".to_owned()));
        }
        // TODO: relax check if subgrid types don't use interpolation
        if self.interpolations() != other.interpolations() {
            return Err(Error::General("interpolations do not match".to_owned()));
        }
        if self.scales() != other.scales() {
            return Err(Error::General("scales do not match".to_owned()));
        }

        let mut new_orders = Vec::new();
        let mut new_bins = Vec::new();
        let mut new_entries = Vec::new();

        for ((i, j, k), subgrid) in other.subgrids.indexed_iter_mut() {
            let other_order = &other.orders[i];
            let other_bin = &other.bwfl.bins()[j];
            let other_entry = &other.channels[k];

            if !subgrid.is_empty()
                && !self
                    .orders
                    .iter()
                    .chain(new_orders.iter())
                    .any(|x| x == other_order)
            {
                new_orders.push(other_order.clone());
            }

            // add bins even if there are only empty subgrids
            if !self
                .bwfl
                .bins()
                .iter()
                .chain(new_bins.iter())
                .any(|b| b.partial_eq_with_ulps(other_bin, 8))
            {
                new_bins.push(other_bin.clone());
            }

            if !subgrid.is_empty()
                && !self
                    .channels()
                    .iter()
                    .chain(new_entries.iter())
                    .any(|y| y == other_entry)
            {
                new_entries.push(other_entry.clone());
            }
        }

        if !new_orders.is_empty() || !new_entries.is_empty() || !new_bins.is_empty() {
            let old_dim = self.subgrids.raw_dim().into_pattern();
            let mut new_subgrids = Array3::from_shape_simple_fn(
                (
                    old_dim.0 + new_orders.len(),
                    old_dim.1 + new_bins.len(),
                    old_dim.2 + new_entries.len(),
                ),
                || EmptySubgridV1.into(),
            );

            for (index, subgrid) in self.subgrids.indexed_iter_mut() {
                mem::swap(&mut new_subgrids[<[usize; 3]>::from(index)], subgrid);
            }

            self.subgrids = new_subgrids;
        }

        let total_bins = u32::try_from(self.bwfl.bins().len() + new_bins.len())
            // UNWRAP: if we have more than 2^32 bins something else is surely wrong
            .unwrap_or_else(|_| unreachable!());

        // if there are no new bins preserve the fill limits
        if !new_bins.is_empty() {
            self.bwfl = BinsWithFillLimits::new(
                self.bwfl.bins().iter().chain(&new_bins).cloned().collect(),
                (0..=total_bins).map(f64::from).collect(),
            )?;
        }

        self.orders.append(&mut new_orders);
        self.channels.append(&mut new_entries);

        for ((i, j, k), subgrid) in other
            .subgrids
            .indexed_iter_mut()
            .filter(|((_, _, _), subgrid)| !subgrid.is_empty())
        {
            let other_order = &other.orders[i];
            let other_bin = &other.bwfl.bins()[j];
            let other_entry = &other.channels[k];

            let self_i = self
                .orders
                .iter()
                .position(|x| x == other_order)
                // UNWRAP: we added the orders previously so we must find it
                .unwrap_or_else(|| unreachable!());
            let self_j = self
                .bwfl()
                .bins()
                .iter()
                .position(|b| b.partial_eq_with_ulps(other_bin, 8))
                // UNWRAP: we added the channels previously so we must find it
                .unwrap_or_else(|| unreachable!());
            let self_k = self
                .channels
                .iter()
                .position(|y| y == other_entry)
                // UNWRAP: we added the channels previously so we must find it
                .unwrap_or_else(|| unreachable!());

            if self.subgrids[[self_i, self_j, self_k]].is_empty() {
                mem::swap(&mut self.subgrids[[self_i, self_j, self_k]], subgrid);
            } else {
                self.subgrids[[self_i, self_j, self_k]].merge(subgrid, None);
            }
        }

        Ok(())
    }

    /// Merge the bins in indices in `range` together in a single one.
    ///
    /// # Errors
    ///
    /// When the given bins are non-consecutive, an error is returned.
    pub fn merge_bins(&mut self, range: impl RangeBounds<usize>) -> Result<()> {
        let range_start = match range.start_bound().cloned() {
            Bound::Included(start) => start,
            Bound::Excluded(start) => start + 1,
            Bound::Unbounded => 0,
        };
        let range_end = match range.end_bound().cloned() {
            Bound::Included(end) => end + 1,
            Bound::Excluded(end) => end,
            Bound::Unbounded => self.bwfl().len(),
        };

        // check if the bins in `range` can be merged - if not return without changing `self`
        self.bwfl = self
            .bwfl()
            .merge(range_start..range_end)
            // TODO: use proper error handling
            .unwrap_or_else(|_| unreachable!());

        let (intermediate, right) = self.subgrids.view().split_at(BIN_AXIS, range_end);
        let (left, merge) = intermediate.split_at(BIN_AXIS, range_start);

        let mut merged: Array2<SubgridEnum> = Array2::from_elem(
            (self.orders().len(), self.channels().len()),
            EmptySubgridV1.into(),
        );

        // merge the corresponding subgrids
        for subview in merge.axis_iter(BIN_AXIS) {
            Zip::from(&mut merged)
                .and(subview)
                .for_each(|lhs, rhs| lhs.merge(rhs, None));
        }
        let merged = merged.insert_axis(BIN_AXIS);

        self.subgrids = ndarray::concatenate(BIN_AXIS, &[left, merged.view(), right])
            // UNWRAP: if this fails there's a bug
            .unwrap_or_else(|_| unreachable!());

        Ok(())
    }

    /// Merges the factors of the channels into the subgrids to normalize channel coefficients.
    ///
    /// This method factors out the smallest absolute coefficient from each channel using
    /// [`boc::Channel::factor`] and then scales the corresponding subgrids by these factors.
    pub fn merge_channel_factors(&mut self) {
        let (factors, new_channels): (Vec<_>, Vec<_>) =
            self.channels().iter().map(Channel::factor).unzip();

        for (mut subgrids_bo, &factor) in self.subgrids.axis_iter_mut(CHANNEL_AXIS).zip(&factors) {
            subgrids_bo.map_inplace(|subgrid| subgrid.scale(factor));
        }

        self.channels = new_channels;
    }

    fn merge_same_channels(&mut self) {
        let mut indices: Vec<_> = (0..self.channels.len()).rev().collect();

        // merge channels that are the same
        while let Some(index) = indices.pop() {
            if let Some((other_index, factor)) = indices.iter().find_map(|&i| {
                self.channels[i]
                    .common_factor(&self.channels[index])
                    .map(|factor| (i, factor))
            }) {
                let (mut a, mut b) = self
                    .subgrids
                    .multi_slice_mut((s![.., .., other_index], s![.., .., index]));

                // check if in all cases the limits are compatible with merging
                for (lhs, rhs) in a.iter_mut().zip(b.iter_mut()) {
                    if !rhs.is_empty() {
                        rhs.scale(1.0 / factor);
                        if lhs.is_empty() {
                            // we can't merge into an EmptySubgridV1
                            *lhs = mem::replace(rhs, EmptySubgridV1.into());
                        } else {
                            lhs.merge(rhs, None);
                            *rhs = EmptySubgridV1.into();
                        }
                    }
                }
            }
        }
    }

    /// Return the metadata of this grid.
    #[must_use]
    pub const fn metadata(&self) -> &BTreeMap<String, String> {
        &self.metadata
    }

    /// Mutable access to string metadata key-value pairs stored in the grid file header.
    #[must_use]
    pub const fn metadata_mut(&mut self) -> &mut BTreeMap<String, String> {
        &mut self.metadata
    }

    /// Constructor.
    ///
    /// # Panics
    ///
    /// Panics when the number of PIDs in `channels` is not equal to `convolutions.len()`, or
    /// `interps` and `kinematics` have different lengths or if `kinematics` are not compatible
    /// with `scales`.
    #[must_use]
    pub fn new(
        bwfl: BinsWithFillLimits,
        orders: Vec<Order>,
        channels: Vec<Channel>,
        pid_basis: PidBasis,
        convolutions: Vec<Conv>,
        interps: Vec<Interp>,
        kinematics: Vec<Kinematics>,
        scales: Scales,
    ) -> Self {
        for (channel_idx, channel) in channels.iter().enumerate() {
            let offending_entry = channel
                .entry()
                .iter()
                .find_map(|(pids, _)| (pids.len() != convolutions.len()).then_some(pids.len()));

            if let Some(pids_len) = offending_entry {
                panic!(
                    "channel #{channel_idx} has wrong number of PIDs: expected {}, found {pids_len}",
                    convolutions.len()
                );
            }
        }

        assert_eq!(
            interps.len(),
            kinematics.len(),
            "interps and kinematics have different lengths: {} vs. {}",
            interps.len(),
            kinematics.len(),
        );

        assert!(
            scales.compatible_with(&kinematics),
            "scales and kinematics are not compatible"
        );

        Self {
            subgrids: Array3::from_shape_simple_fn(
                (orders.len(), bwfl.len(), channels.len()),
                || EmptySubgridV1.into(),
            ),
            bwfl,
            orders,
            channels,
            pid_basis,
            convolutions,
            interps,
            kinematics,
            scales,
            metadata: iter::once((
                "pineappl_gitversion".to_owned(),
                git_version!(
                    args = ["--always", "--dirty", "--long", "--tags"],
                    cargo_prefix = "cargo:",
                    fallback = "unknown"
                )
                .to_owned(),
            ))
            .collect(),
            more_members: MoreMembers::V4(Mmv4),
            reference: Reference::default(),
        }
    }

    /// Calls [`Self::optimize_using`] with all possible optimization options
    /// ([`GridOptFlags::all`]).
    pub fn optimize(&mut self) {
        self.optimize_using(GridOptFlags::all());
    }

    fn optimize_nodes(&mut self) {
        for subgrid in &mut self.subgrids {
            subgrid.optimize_nodes();
        }
    }

    fn optimize_subgrid_type(&mut self) {
        for subgrid in &mut self.subgrids {
            if subgrid.is_empty() {
                // replace empty subgrids of any type with `EmptySubgridV1`
                *subgrid = EmptySubgridV1.into();
            } else {
                // TODO: check if we should remove this
                *subgrid = ImportSubgridV1::from(&*subgrid).into();
            }
        }
    }

    /// Optimizes the internal datastructures for space efficiency. The parameter `flags`
    /// determines which optimizations are applied, see [`GridOptFlags`].
    pub fn optimize_using(&mut self, flags: GridOptFlags) {
        if flags.contains(GridOptFlags::OPTIMIZE_NODES) {
            self.optimize_nodes();
        }
        if flags.contains(GridOptFlags::OPTIMIZE_SUBGRID_TYPE) {
            self.optimize_subgrid_type();
        }
        if flags.contains(GridOptFlags::SYMMETRIZE_CHANNELS) {
            self.symmetrize_channels();
        }
        if flags.contains(GridOptFlags::STRIP_EMPTY_ORDERS) {
            self.strip_empty_orders();
        }
        if flags.contains(GridOptFlags::MERGE_SAME_CHANNELS) {
            self.merge_same_channels();
        }
        if flags.contains(GridOptFlags::STRIP_EMPTY_CHANNELS) {
            self.strip_empty_channels();
        }
    }

    /// Returns the subgrid parameters.
    #[must_use]
    pub fn orders(&self) -> &[Order] {
        &self.orders
    }

    /// Return a mutable reference to the subgrid parameters.
    #[must_use]
    pub fn orders_mut(&mut self) -> &mut [Order] {
        &mut self.orders
    }

    /// Return the convention by which the channels' PIDs are encoded.
    #[must_use]
    pub const fn pid_basis(&self) -> &PidBasis {
        &self.pid_basis
    }

    /// Construct a `Grid` by deserializing it from `reader`. Reading is buffered.
    ///
    /// # Errors
    ///
    /// If reading from the compressed or uncompressed stream fails an error is returned.
    pub fn read(reader: impl Read) -> Result<Self> {
        let mut reader = BufReader::new(reader);
        let buffer = reader.fill_buf().map_err(|err| Error::Other(err.into()))?;
        let magic_bytes: [u8; 4] = buffer[0..4].try_into().unwrap_or_else(|_| unreachable!());

        if u32::from_le_bytes(magic_bytes) == 0x18_4D_22_04 {
            Self::read_uncompressed(FrameDecoder::new(reader))
        } else {
            Self::read_uncompressed(reader)
        }
    }

    fn read_uncompressed(mut reader: impl BufRead) -> Result<Self> {
        let magic_bytes: [u8; 16] = reader.fill_buf().map_err(|err| Error::Other(err.into()))?
            [0..16]
            .try_into()
            .unwrap_or_else(|_| unreachable!());

        let file_version = if &magic_bytes[0..8] == b"PineAPPL" {
            reader.consume(16);
            u64::from_le_bytes(
                magic_bytes[8..16]
                    .try_into()
                    .unwrap_or_else(|_| unreachable!()),
            )
        } else {
            0
        };

        match file_version {
            0 => v0::read_uncompressed_v0(reader),
            1 => bincode::deserialize_from(reader).map_err(|err| Error::Other(err.into())),
            _ => Err(Error::General(format!(
                "file version {file_version} is not supported"
            ))),
        }
    }

    /// Reduces the number of channels by computing a CR factorization of the channel matrix.
    ///
    /// Writing the integrand for a given order and bin as `g^T A b`, where `g` is the vector of
    /// subgrids, `b` is the vector of unique PID tuples, and `A` is the `n x m` channel
    /// coefficient matrix, the CR factorization decomposes `A = C R` with rank `r <= min(n, m)`.
    /// This rewrites the integrand as `(C^T g)^T R b` with only `r` channels and subgrids.
    ///
    /// Rows corresponding to channels whose subgrids are all empty do not contribute to the rank.
    /// The grid is left unchanged if the rank is `0` or equal to the current number of channels,
    /// or if the factorization residual exceeds the numerical tolerance.
    ///
    /// Returns `true` if the grid was modified.
    pub fn reduce_channels(&mut self) -> bool {
        let num_channels = self.channels.len();
        if num_channels <= 1 {
            return false;
        }

        // Collect all unique PID tuples appearing in active (non-empty) channels.
        let active: Vec<bool> = (0..num_channels)
            .map(|ch| {
                self.subgrids
                    .slice(s![.., .., ch])
                    .iter()
                    .any(|subgrid| !subgrid.is_empty())
            })
            .collect();

        let mut pid_index: BTreeMap<Vec<i32>, usize> = BTreeMap::new();
        for (ch, is_active) in active.iter().copied().enumerate() {
            if !is_active {
                continue;
            }
            for (pids, _) in self.channels[ch].entry() {
                let next_idx = pid_index.len();
                pid_index.entry(pids.clone()).or_insert(next_idx);
            }
        }

        let num_pids = pid_index.len();
        if num_pids == 0 {
            return false;
        }

        let mut matrix = Array2::<f64>::zeros((num_channels, num_pids));
        for (ch, is_active) in active.iter().copied().enumerate() {
            if !is_active {
                continue;
            }
            for (pids, factor) in self.channels[ch].entry() {
                let col = pid_index[pids];
                matrix[[ch, col]] += *factor;
            }
        }

        let Some((c_mat, r_mat)) = cr_factorization(&matrix) else {
            return false;
        };

        let rank = c_mat.ncols();
        if rank == 0 || rank >= num_channels {
            return false;
        }

        let pid_tuples: Vec<Vec<i32>> = {
            let mut tuples = vec![Vec::new(); num_pids];
            for (pids, idx) in pid_index {
                tuples[idx] = pids;
            }
            tuples
        };

        let mut new_channels = Vec::with_capacity(rank);
        for row in 0..rank {
            let entries: Vec<(Vec<i32>, f64)> = (0..num_pids)
                .filter_map(|col| {
                    let val = r_mat[[row, col]];
                    (val.abs() > 1e-14).then(|| (pid_tuples[col].clone(), val))
                })
                .collect();
            if entries.is_empty() {
                return false;
            }
            new_channels.push(Channel::new(entries));
        }

        let num_orders = self.orders.len();
        let num_bins = self.bwfl.len();
        let mut new_subgrids =
            Array3::from_shape_simple_fn((num_orders, num_bins, rank), || EmptySubgridV1.into());

        for order_idx in 0..num_orders {
            for bin_idx in 0..num_bins {
                for new_ch in 0..rank {
                    let mut acc: SubgridEnum = EmptySubgridV1.into();
                    for old_ch in 0..num_channels {
                        let coeff = c_mat[[old_ch, new_ch]];
                        if coeff == 0.0 {
                            continue;
                        }
                        let src = &self.subgrids[[order_idx, bin_idx, old_ch]];
                        if src.is_empty() {
                            continue;
                        }
                        let mut scaled = src.clone();
                        if !approx_eq!(f64, coeff, 1.0, ulps = 0) {
                            scaled.scale(coeff);
                        }
                        merge_subgrid(&mut acc, scaled);
                    }
                    if !acc.is_empty() && acc.indexed_iter().next().is_none() {
                        acc = EmptySubgridV1.into();
                    }
                    new_subgrids[[order_idx, bin_idx, new_ch]] = acc;
                }
            }
        }

        self.channels = new_channels;
        self.subgrids = new_subgrids;

        true
    }

    /// Optional reference cross sections and uncertainties carried with this grid.
    #[must_use]
    pub const fn reference(&self) -> &Reference {
        &self.reference
    }

    /// Repair the grid if it was written by bugged versions to disk.
    ///
    /// Returns `true` if this operations did anything. Currently, this scans for these problems:
    /// - <https://github.com/NNPDF/pineappl/issues/338>
    pub fn repair(&mut self) -> bool {
        let mut repaired = false;

        for subgrid in &mut self.subgrids {
            // if the subgrid states it isn't empty and also doesn't return any elements it's
            // broken; we need to fix that to avoid <https://github.com/NNPDF/pineappl/issues/338>
            if !subgrid.is_empty() && subgrid.indexed_iter().count() == 0 {
                *subgrid = EmptySubgridV1.into();

                repaired = true;
            }
        }

        repaired
    }

    /// Change the particle ID convention.
    pub fn rotate_pid_basis(&mut self, pid_basis: PidBasis) {
        let self_pid_basis = *self.pid_basis();
        for channel in &mut self.channels {
            *channel = self_pid_basis.translate(pid_basis, channel.clone());
        }
        self.pid_basis = pid_basis;
    }

    /// Scale all subgrids by `factor`.
    pub fn scale(&mut self, factor: f64) {
        self.subgrids
            .iter_mut()
            .for_each(|subgrid| subgrid.scale(factor));
    }

    /// Scales each subgrid by a bin-dependent factor given in `factors`. If a bin does not have a
    /// corresponding entry in `factors` it is not rescaled. If `factors` has more entries than
    /// there are bins the superfluous entries do not have an effect.
    pub fn scale_by_bin(&mut self, factors: &[f64]) {
        for ((_, bin, _), subgrid) in self.subgrids.indexed_iter_mut() {
            if let Some(&factor) = factors.get(bin) {
                subgrid.scale(factor);
            }
        }
    }

    /// Scales each subgrid by a factor which is the product of the given values `alphas`, `alpha`,
    /// `logxir`, and `logxif`, each raised to the corresponding powers for each subgrid. In
    /// addition, every subgrid is scaled by a factor `global` independently of its order.
    pub fn scale_by_order(
        &mut self,
        alphas: f64,
        alpha: f64,
        logxir: f64,
        logxif: f64,
        logxia: f64,
        global: f64,
    ) {
        for ((i, _, _), subgrid) in self.subgrids.indexed_iter_mut() {
            let order = &self.orders[i];
            let factor = global
                * alphas.powi(order.alphas.into())
                * alpha.powi(order.alpha.into())
                * logxir.powi(order.logxir.into())
                * logxif.powi(order.logxif.into())
                * logxia.powi(order.logxia.into());

            subgrid.scale(factor);
        }
    }

    /// Return a vector containg the scale specifications for this grid.
    #[must_use]
    pub const fn scales(&self) -> &Scales {
        &self.scales
    }

    /// Replace bin definitions while keeping the same number of bins as the existing grid.
    ///
    /// # Errors
    ///
    /// Returns [`Error::General`] if `bwfl` has a different number of bins than this grid.
    pub fn set_bwfl(&mut self, bwfl: BinsWithFillLimits) -> Result<()> {
        let bins = bwfl.len();
        let grid_bins = self.bwfl().len();

        if bins != grid_bins {
            return Err(Error::General(format!(
                "{bins} are given, but the grid has {grid_bins}"
            )));
        }

        self.bwfl = bwfl;

        Ok(())
    }

    /// Replace the attached [`Reference`] data (caller should keep layout consistent with bins).
    pub fn set_reference(&mut self, reference: Reference) {
        // TODO: check that the number of bins and channels is consistent between the grid and
        // `reference`
        self.reference = reference;
    }

    /// Splits the grid such that each channel contains only a single tuple of PIDs.
    pub fn split_channels(&mut self) {
        let indices: Vec<_> = self
            .channels()
            .iter()
            .enumerate()
            .flat_map(|(index, entry)| iter::repeat_n(index, entry.entry().len()))
            .collect();

        self.subgrids = self.subgrids.select(Axis(2), &indices);
        self.channels = self
            .channels()
            .iter()
            .flat_map(|entry| {
                entry
                    .entry()
                    .iter()
                    .cloned()
                    .map(move |entry| Channel::new(vec![entry]))
            })
            .collect();
    }

    fn strip_empty_channels(&mut self) {
        let mut indices: Vec<_> = (0..self.channels().len()).collect();

        while let Some(index) = indices.pop() {
            if self
                .subgrids
                .slice(s![.., .., index])
                .iter()
                .all(Subgrid::is_empty)
            {
                self.channels.remove(index);
                self.subgrids.remove_index(Axis(2), index);
            }
        }
    }

    fn strip_empty_orders(&mut self) {
        let mut indices: Vec<_> = (0..self.orders().len()).collect();

        while let Some(index) = indices.pop() {
            if self
                .subgrids
                .slice(s![index, .., ..])
                .iter()
                .all(Subgrid::is_empty)
            {
                self.orders.remove(index);
                self.subgrids.remove_index(Axis(0), index);
            }
        }
    }

    /// Return all subgrids as an `ArrayView3`.
    #[must_use]
    pub fn subgrids(&self) -> ArrayView3<'_, SubgridEnum> {
        self.subgrids.view()
    }

    /// Return all subgrids as an `ArrayViewMut3`.
    #[must_use]
    pub fn subgrids_mut(&mut self) -> ArrayViewMut3<'_, SubgridEnum> {
        self.subgrids.view_mut()
    }

    fn symmetrize_channels(&mut self) {
        let pairs: Vec<_> = self
            .convolutions()
            .iter()
            .enumerate()
            .tuple_combinations()
            .filter(|((_, conv_a), (_, conv_b))| conv_a == conv_b)
            .map(|((idx_a, _), (idx_b, _))| (idx_a, idx_b))
            .collect();

        let (idx_a, idx_b) = match *pairs.as_slice() {
            [] => return,
            [pair] => pair,
            _ => panic!("more than two equal convolutions found"),
        };
        let a_subgrid = self
            .kinematics()
            .iter()
            .position(|&kin| kin == Kinematics::X(idx_a))
            // UNWRAP: should be guaranteed by the constructor
            .unwrap();
        let b_subgrid = self
            .kinematics()
            .iter()
            .position(|&kin| kin == Kinematics::X(idx_b))
            // UNWRAP: should be guaranteed by the constructor
            .unwrap();

        let mut indices: Vec<usize> = (0..self.channels.len()).rev().collect();

        while let Some(index) = indices.pop() {
            let channel_entry = &self.channels[index];

            if *channel_entry == channel_entry.transpose(idx_a, idx_b) {
                // check if in all cases the limits are compatible with merging
                self.subgrids
                    .slice_mut(s![.., .., index])
                    .iter_mut()
                    .for_each(|subgrid| {
                        if !subgrid.is_empty()
                            && (subgrid.node_values()[a_subgrid]
                                == subgrid.node_values()[b_subgrid])
                        {
                            subgrid.symmetrize(a_subgrid, b_subgrid);
                        }
                    });
            } else if let Some((j, &other_index)) = indices
                .iter()
                .enumerate()
                .find(|(_, i)| self.channels[**i] == channel_entry.transpose(idx_a, idx_b))
            {
                indices.remove(j);

                // check if in all cases the limits are compatible with merging
                let (mut a, mut b) = self
                    .subgrids
                    .multi_slice_mut((s![.., .., index], s![.., .., other_index]));

                for (lhs, rhs) in a.iter_mut().zip(b.iter_mut()) {
                    lhs.merge(rhs, Some((a_subgrid, b_subgrid)));
                    *rhs = EmptySubgridV1.into();
                }
            }
        }
    }

    /// Upgrades the internal data structures to their latest versions.
    #[expect(
        clippy::missing_const_for_fn,
        reason = "this method may have an actual implementation in the future which will not allow const"
    )]
    pub fn upgrade(&mut self) {}

    /// Serializes `self` into `writer`. Writing is buffered.
    ///
    /// # Errors
    ///
    /// If writing fails an error is returned.
    pub fn write(&self, writer: impl Write) -> Result<()> {
        let mut writer = BufWriter::new(writer);
        let file_header = b"PineAPPL\x01\0\0\0\0\0\0\0";

        // first write PineAPPL file header
        writer
            .write(file_header)
            .map_err(|err| Error::Other(err.into()))?;

        // then serialize
        bincode::serialize_into(writer, self).map_err(|err| Error::Other(err.into()))
    }

    /// Serializes `self` into `writer`, using LZ4 compression. Writing is buffered.
    ///
    /// # Errors
    ///
    /// If writing or compression fails an error is returned.
    pub fn write_lz4(&self, writer: impl Write) -> Result<()> {
        let mut encoder = FrameEncoder::new(writer);
        self.write(&mut encoder)?;
        encoder
            .try_finish()
            .map_err(|err| Error::Other(err.into()))?;

        Ok(())
    }
}

/// Computes the CR factorization `A = C R` of `matrix` using Gauss-Jordan elimination with
/// complete pivoting.
///
/// Returns `(C, R)` where `C` contains `r` linearly independent columns of `matrix` and `R` is
/// the reduced row echelon form (permuted back to the original column ordering) with entries
/// satisfying `|v| <= 1e-14` zeroed to match [`Channel::new`]. Returns `None` if `matrix` is
/// empty, zero, contains non-finite entries, or if the reconstructed residual exceeds `1e-12`
/// relative to the matrix max norm.
fn cr_factorization(matrix: &Array2<f64>) -> Option<(Array2<f64>, Array2<f64>)> {
    let (rows, cols) = matrix.dim();
    if rows == 0 || cols == 0 {
        return None;
    }

    let mut norm_a = 0.0_f64;
    for &val in matrix {
        if !val.is_finite() {
            return None;
        }
        norm_a = norm_a.max(val.abs());
    }
    if norm_a == 0.0 {
        return None;
    }

    #[expect(
        clippy::cast_precision_loss,
        reason = "matrix dimensions fit easily within exact f64 range"
    )]
    let piv_tol = (rows.max(cols) as f64) * f64::EPSILON * norm_a;

    let mut work = matrix.clone();
    let mut col_perm: Vec<usize> = (0..cols).collect();
    let mut rank = 0;

    while rank < rows.min(cols) {
        let mut piv_row = rank;
        let mut piv_col = rank;
        let mut max_val = 0.0_f64;

        for r in rank..rows {
            for c in rank..cols {
                let abs_val = work[[r, c]].abs();
                if abs_val > max_val {
                    max_val = abs_val;
                    piv_row = r;
                    piv_col = c;
                }
            }
        }

        if max_val <= piv_tol {
            break;
        }

        if piv_row != rank {
            for c in rank..cols {
                let tmp = work[[rank, c]];
                work[[rank, c]] = work[[piv_row, c]];
                work[[piv_row, c]] = tmp;
            }
        }

        if piv_col != rank {
            for r in 0..rows {
                let tmp = work[[r, rank]];
                work[[r, rank]] = work[[r, piv_col]];
                work[[r, piv_col]] = tmp;
            }
            col_perm.swap(rank, piv_col);
        }

        let pivot = work[[rank, rank]];
        work[[rank, rank]] = 1.0;
        for c in (rank + 1)..cols {
            work[[rank, c]] /= pivot;
        }

        for r in 0..rows {
            if r == rank {
                continue;
            }
            let factor = work[[r, rank]];
            if factor == 0.0 {
                continue;
            }
            work[[r, rank]] = 0.0;
            for c in (rank + 1)..cols {
                work[[r, c]] = factor.mul_add(-work[[rank, c]], work[[r, c]]);
            }
        }

        rank += 1;
    }

    if rank == 0 {
        return None;
    }

    let mut c_mat = Array2::<f64>::zeros((rows, rank));
    for (new_col, &orig_col) in col_perm.iter().take(rank).enumerate() {
        for r in 0..rows {
            c_mat[[r, new_col]] = matrix[[r, orig_col]];
        }
    }

    let mut r_mat = Array2::<f64>::zeros((rank, cols));
    for r in 0..rank {
        for (perm_col, &orig_col) in col_perm.iter().enumerate() {
            let val = work[[r, perm_col]];
            if val.abs() > 1e-14 {
                r_mat[[r, orig_col]] = val;
            }
        }
    }

    // Verify reconstruction accuracy against `1e-12 * norm_a`.
    let verify_tol = 1e-12 * norm_a;
    for r in 0..rows {
        for c in 0..cols {
            let mut recon = 0.0_f64;
            for k in 0..rank {
                recon = c_mat[[r, k]].mul_add(r_mat[[k, c]], recon);
            }
            if !recon.is_finite() || (recon - matrix[[r, c]]).abs() > verify_tol {
                return None;
            }
        }
    }

    Some((c_mat, r_mat))
}

/// Merges `other` into `acc`, converting `acc` to [`ImportSubgridV1`] if the variants or node
/// coordinates do not match.
fn merge_subgrid(acc: &mut SubgridEnum, other: SubgridEnum) {
    if other.is_empty() {
        return;
    }
    if acc.is_empty() {
        *acc = other;
        return;
    }
    let compatible_interp = matches!(
        (&*acc, &other),
        (
            SubgridEnum::InterpSubgridV1(_),
            SubgridEnum::InterpSubgridV1(_)
        )
    ) && acc.node_values() == other.node_values();
    if !compatible_interp && !matches!(acc, SubgridEnum::ImportSubgridV1(_)) {
        *acc = ImportSubgridV1::from(&*acc).into();
    }
    acc.merge(&other, None);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::channel;
    use crate::convolutions::ConvType;
    use crate::interpolation::Map;
    use float_cmp::assert_approx_eq;
    use std::fs::File;

    #[test]
    fn interpolations() {
        let grid = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 1.0].to_vec()).unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![Channel::new(vec![(vec![1, -1], 1.0), (vec![2, -2], 1.0)])],
            PidBasis::Pdg,
            vec![
                Conv::new(ConvType::UnpolPDF, 2212),
                Conv::new(ConvType::UnpolPDF, 2212),
            ],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );

        let interps = grid.interpolations();
        assert!(matches!(interps[0].map(), Map::ApplGridH0));
        assert!(matches!(interps[1].map(), Map::ApplGridF2));
        assert!(matches!(interps[2].map(), Map::ApplGridF2));
    }

    #[test]
    #[should_panic(expected = "channel #0 has wrong number of PIDs: expected 2, found 3")]
    fn grid_new_panic0() {
        let channel = vec![(vec![1, -1, 1], 1.0), (vec![2, -2, 2], 1.0)];

        let _ = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 1.0].to_vec()).unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![Channel::new(channel)],
            PidBasis::Pdg,
            vec![
                Conv::new(ConvType::UnpolPDF, 2212),
                Conv::new(ConvType::UnpolPDF, 2212),
            ],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );
    }

    #[test]
    #[should_panic(expected = "interps and kinematics have different lengths: 2 vs. 3")]
    fn grid_new_panic1() {
        let channel = vec![(vec![1, -1], 1.0), (vec![2, -2], 1.0)];

        let _ = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 1.0].to_vec()).unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![Channel::new(channel)],
            PidBasis::Pdg,
            vec![
                Conv::new(ConvType::UnpolPDF, 2212),
                Conv::new(ConvType::UnpolPDF, 2212),
            ],
            v0::default_interps(false, 1),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );
    }

    #[test]
    #[should_panic(expected = "scales and kinematics are not compatible")]
    fn grid_new_panic2() {
        let channel = vec![(vec![1, -1], 1.0), (vec![2, -2], 1.0)];

        let _ = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 1.0].to_vec()).unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![Channel::new(channel)],
            PidBasis::Pdg,
            vec![
                Conv::new(ConvType::UnpolPDF, 2212),
                Conv::new(ConvType::UnpolPDF, 2212),
            ],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(1),
                frg: ScaleFuncForm::NoScale,
            },
        );
    }

    #[test]
    fn grid_read_file_version_unsupported() {
        let result = Grid::read(
            &[
                b'P', b'i', b'n', b'e', b'A', b'P', b'P', b'L', 99, 0, 0, 0, 0, 0, 0, 0,
            ][..],
        );

        assert!(
            matches!(result, Err(Error::General(msg)) if msg == "file version 99 is not supported")
        );
    }

    #[test]
    fn grid_merge_empty_subgrids() {
        let mut grid = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 0.25, 0.5, 0.75, 1.0].to_vec()).unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![
                channel![1.0 * (2, 2) + 1.0 * (4, 4)],
                channel![1.0 * (1, 1) + 1.0 * (3, 3)],
            ],
            PidBasis::Pdg,
            vec![Conv::new(ConvType::UnpolPDF, 2212); 2],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );

        assert_eq!(grid.bwfl().len(), 4);
        assert_eq!(grid.channels().len(), 2);
        assert_eq!(grid.orders().len(), 1);

        let other = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 0.25, 0.5, 0.75, 1.0].to_vec()).unwrap(),
            vec![Order::new(1, 2, 0, 0, 0), Order::new(1, 2, 0, 1, 0)],
            vec![
                // differently ordered than `grid`
                channel![1.0 * (1, 1) + 1.0 * (3, 3)],
                channel![1.0 * (2, 2) + 1.0 * (4, 4)],
            ],
            PidBasis::Pdg,
            vec![Conv::new(ConvType::UnpolPDF, 2212); 2],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );

        // merging with empty subgrids should not change the grid
        grid.merge(other).unwrap();

        assert_eq!(grid.bwfl().len(), 4);
        assert_eq!(grid.channels().len(), 2);
        assert_eq!(grid.orders().len(), 1);
    }

    #[test]
    fn grid_repair() {
        use super::super::packed_array::PackedArray;
        // create emtpy grid
        let mut grid = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 0.25, 0.5, 0.75, 1.0].to_vec()).unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![channel![1.0 * (2, 2) + 1.0 * (4, 4)]],
            PidBasis::Pdg,
            vec![Conv::new(ConvType::UnpolPDF, 2212); 2],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );
        let was_repaired = grid.repair();
        assert!(!was_repaired);
        // insert nothing
        let x = vec![
            0.015625, 0.03125, 0.0625, 0.125, 0.1875, 0.25, 0.375, 0.5, 0.75, 1.0,
        ];
        let mut ar = PackedArray::new(vec![1, 10, 10]);
        ar[[0, 0, 0]] = 0.;
        let sg: SubgridEnum = ImportSubgridV1::new(ar, vec![vec![0.0], x.clone(), x]).into();
        grid.subgrids_mut()[[0, 0, 0]] = sg;
        let was_repaired = grid.repair();
        assert!(was_repaired);
    }

    #[test]
    fn grid_merge_orders() {
        let mut grid = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 0.25, 0.5, 0.75, 1.0].to_vec()).unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![
                channel![1.0 * (2, 2) + 1.0 * (4, 4)],
                channel![1.0 * (1, 1) + 1.0 * (3, 3)],
            ],
            PidBasis::Pdg,
            vec![Conv::new(ConvType::UnpolPDF, 2212); 2],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );

        assert_eq!(grid.bwfl().len(), 4);
        assert_eq!(grid.channels().len(), 2);
        assert_eq!(grid.orders().len(), 1);

        let mut other = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 0.25, 0.5, 0.75, 1.0].to_vec()).unwrap(),
            vec![
                Order::new(1, 2, 0, 0, 0),
                Order::new(1, 2, 0, 1, 0),
                Order::new(0, 2, 0, 0, 0),
            ],
            vec![
                channel![1.0 * (2, 2) + 1.0 * (4, 4)],
                channel![1.0 * (1, 1) + 1.0 * (3, 3)],
            ],
            PidBasis::Pdg,
            vec![Conv::new(ConvType::UnpolPDF, 2212); 2],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );

        other.fill(0, 0.1, 0, &[90.0_f64.powi(2), 0.1, 0.2], 1.0);
        other.fill(0, 0.1, 1, &[90.0_f64.powi(2), 0.1, 0.2], 2.0);
        other.fill(1, 0.1, 0, &[90.0_f64.powi(2), 0.1, 0.2], 1.0);
        other.fill(1, 0.1, 1, &[90.0_f64.powi(2), 0.1, 0.2], 2.0);

        // merge with four non-empty subgrids
        grid.merge(other).unwrap();

        assert_eq!(grid.bwfl().len(), 4);
        assert_eq!(grid.channels().len(), 2);
        assert_eq!(grid.orders().len(), 3);
    }

    #[test]
    fn grid_merge_channels_entries() {
        let mut grid = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 0.25, 0.5, 0.75, 1.0].to_vec()).unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![
                channel![1.0 * (2, 2) + 1.0 * (4, 4)],
                channel![1.0 * (1, 1) + 1.0 * (3, 3)],
            ],
            PidBasis::Pdg,
            vec![Conv::new(ConvType::UnpolPDF, 2212); 2],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );

        assert_eq!(grid.bwfl().len(), 4);
        assert_eq!(grid.channels().len(), 2);
        assert_eq!(grid.orders().len(), 1);

        let mut other = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 0.25, 0.5, 0.75, 1.0].to_vec()).unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![
                channel![1.0 * (22, 22)],
                channel![1.0 * (2, 2) + 1.0 * (4, 4)],
            ],
            PidBasis::Pdg,
            vec![Conv::new(ConvType::UnpolPDF, 2212); 2],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );

        // fill the photon-photon entry
        other.fill(0, 0.1, 0, &[90.0_f64.powi(2), 0.1, 0.2], 3.0);

        grid.merge(other).unwrap();

        assert_eq!(grid.bwfl().len(), 4);
        assert_eq!(grid.channels().len(), 3);
        assert_eq!(grid.orders().len(), 1);
    }

    #[test]
    fn grid_merge_bins() {
        let mut grid = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 0.25, 0.5].to_vec()).unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![
                channel![1.0 * (2, 2) + 1.0 * (4, 4)],
                channel![1.0 * (1, 1) + 1.0 * (3, 3)],
            ],
            PidBasis::Pdg,
            vec![Conv::new(ConvType::UnpolPDF, 2212); 2],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );

        assert_eq!(grid.bwfl().len(), 2);
        assert_eq!(grid.channels().len(), 2);
        assert_eq!(grid.orders().len(), 1);

        let mut other = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.5, 0.75, 1.0].to_vec()).unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![
                // channels are differently sorted
                channel![1.0 * (1, 1) + 1.0 * (3, 3)],
                channel![1.0 * (2, 2) + 1.0 * (4, 4)],
            ],
            PidBasis::Pdg,
            vec![Conv::new(ConvType::UnpolPDF, 2212); 2],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );

        other.fill(0, 0.1, 0, &[90.0_f64.powi(2), 0.1, 0.2], 2.0);
        other.fill(0, 0.1, 1, &[90.0_f64.powi(2), 0.1, 0.2], 3.0);

        grid.merge(other).unwrap();

        assert_eq!(grid.bwfl().len(), 4);
        assert_eq!(grid.channels().len(), 2);
        assert_eq!(grid.orders().len(), 1);
    }

    #[test]
    fn grid_merge_channel_factors() {
        let mut grid = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 1.0].to_vec()).unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![Channel::new(vec![(vec![1, -1], 0.5), (vec![2, -2], 2.5)])],
            PidBasis::Pdg,
            vec![Conv::new(ConvType::UnpolPDF, 2212); 2],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );

        grid.merge_channel_factors();
        grid.channels().iter().all(|channel| {
            channel
                .entry()
                .iter()
                .all(|(_, fac)| (*fac - 1.0).abs() < f64::EPSILON)
        });
    }

    #[test]
    fn grid_convolutions() {
        let mut grid = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 1.0].to_vec()).unwrap(),
            vec![Order::new(0, 0, 0, 0, 0)],
            vec![channel![1.0 * (21, 21)]],
            PidBasis::Pdg,
            vec![Conv::new(ConvType::UnpolPDF, 2212); 2],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );

        // by default we assume unpolarized proton PDFs are used
        assert_eq!(
            grid.convolutions(),
            [
                Conv::new(ConvType::UnpolPDF, 2212),
                Conv::new(ConvType::UnpolPDF, 2212)
            ]
        );

        grid.convolutions_mut()[0] = Conv::new(ConvType::UnpolPDF, -2212);
        grid.convolutions_mut()[1] = Conv::new(ConvType::UnpolPDF, -2212);

        assert_eq!(
            grid.convolutions(),
            [
                Conv::new(ConvType::UnpolPDF, -2212),
                Conv::new(ConvType::UnpolPDF, -2212)
            ]
        );
    }

    #[test]
    fn evolve_info() {
        let grid =
            Grid::read(File::open("../test-data/LHCB_WP_7TEV_opt.pineappl.lz4").unwrap()).unwrap();
        let info = grid.evolve_info(&[]);

        assert_eq!(info.fac1.len(), 1);
        assert_approx_eq!(f64, info.fac1[0], 6456.443904000001, ulps = 64);

        assert_eq!(info.pids1, [-3, -1, 2, 4, 21, 22]);

        assert_eq!(info.x1.len(), 39);
        assert_approx_eq!(f64, info.x1[0], 1.9602505002391748e-5, ulps = 64);
        assert_approx_eq!(f64, info.x1[1], 2.97384953722449e-5, ulps = 64);
        assert_approx_eq!(f64, info.x1[2], 4.511438394964044e-5, ulps = 64);
        assert_approx_eq!(f64, info.x1[3], 6.843744918967896e-5, ulps = 64);
        assert_approx_eq!(f64, info.x1[4], 0.00010381172986576898, ulps = 64);
        assert_approx_eq!(f64, info.x1[5], 0.00015745605600841445, ulps = 64);
        assert_approx_eq!(f64, info.x1[6], 0.00023878782918561914, ulps = 64);
        assert_approx_eq!(f64, info.x1[7], 0.00036205449638139736, ulps = 64);
        assert_approx_eq!(f64, info.x1[8], 0.0005487795323670796, ulps = 64);
        assert_approx_eq!(f64, info.x1[9], 0.0008314068836488144, ulps = 64);
        assert_approx_eq!(f64, info.x1[10], 0.0012586797144272762, ulps = 64);
        assert_approx_eq!(f64, info.x1[11], 0.0019034634022867384, ulps = 64);
        assert_approx_eq!(f64, info.x1[12], 0.0028738675812817515, ulps = 64);
        assert_approx_eq!(f64, info.x1[13], 0.004328500638820811, ulps = 64);
        assert_approx_eq!(f64, info.x1[14], 0.006496206194633799, ulps = 64);
        assert_approx_eq!(f64, info.x1[15], 0.009699159574043398, ulps = 64);
        assert_approx_eq!(f64, info.x1[16], 0.014375068581090129, ulps = 64);
        assert_approx_eq!(f64, info.x1[17], 0.02108918668378717, ulps = 64);
        assert_approx_eq!(f64, info.x1[18], 0.030521584007828916, ulps = 64);
        assert_approx_eq!(f64, info.x1[19], 0.04341491741702269, ulps = 64);
        assert_approx_eq!(f64, info.x1[20], 0.060480028754447364, ulps = 64);
        assert_approx_eq!(f64, info.x1[21], 0.08228122126204893, ulps = 64);
        assert_approx_eq!(f64, info.x1[22], 0.10914375746330703, ulps = 64);
        assert_approx_eq!(f64, info.x1[23], 0.14112080644440345, ulps = 64);
        assert_approx_eq!(f64, info.x1[24], 0.17802566042569432, ulps = 64);
        assert_approx_eq!(f64, info.x1[25], 0.2195041265003886, ulps = 64);
        assert_approx_eq!(f64, info.x1[26], 0.2651137041582823, ulps = 64);
        assert_approx_eq!(f64, info.x1[27], 0.31438740076927585, ulps = 64);
        assert_approx_eq!(f64, info.x1[28], 0.3668753186482242, ulps = 64);
        assert_approx_eq!(f64, info.x1[29], 0.4221667753589648, ulps = 64);
        assert_approx_eq!(f64, info.x1[30], 0.4798989029610255, ulps = 64);
        assert_approx_eq!(f64, info.x1[31], 0.5397572337880445, ulps = 64);
        assert_approx_eq!(f64, info.x1[32], 0.601472197967335, ulps = 64);
        assert_approx_eq!(f64, info.x1[33], 0.6648139482473823, ulps = 64);
        assert_approx_eq!(f64, info.x1[34], 0.7295868442414312, ulps = 64);
        assert_approx_eq!(f64, info.x1[35], 0.7956242522922756, ulps = 64);
        assert_approx_eq!(f64, info.x1[36], 0.8627839323906108, ulps = 64);
        assert_approx_eq!(f64, info.x1[37], 0.9309440808717544, ulps = 64);
        assert_approx_eq!(f64, info.x1[38], 1.0, ulps = 64);

        assert_eq!(info.ren1.len(), 1);
        assert_approx_eq!(f64, info.ren1[0], 6456.443904000001, ulps = 64);
    }

    fn test_subgrid(val: f64) -> SubgridEnum {
        let mut arr = PackedArray::new(vec![1, 2, 2]);
        arr[[0, 0, 0]] = val;
        arr[[0, 1, 0]] = 2.0 * val;
        arr[[0, 0, 1]] = 3.0 * val;
        arr[[0, 1, 1]] = 0.5 * val;
        ImportSubgridV1::new(arr, vec![vec![100.0], vec![0.1, 0.5], vec![0.2, 0.6]]).into()
    }

    fn convolve_with_test_pdfs(grid: &Grid) -> Vec<f64> {
        let mut pdf1 = |pid: i32, x: f64, q2: f64| -> f64 {
            let pid_f = f64::from(pid);
            (pid_f.mul_add(0.13, 1.7) * (1.0 - x) * x.sqrt()) / (1.0 + q2.ln() * 0.05)
        };
        let mut pdf2 = |pid: i32, x: f64, q2: f64| -> f64 {
            let pid_f = f64::from(pid);
            (pid_f.mul_add(-0.09, 2.3) * (1.0 - x).powi(2)) / (1.0 + q2.ln() * 0.03)
        };
        let mut alphas = |_q2: f64| 0.118;
        let mut cache = ConvolutionCache::new(
            grid.convolutions().to_vec(),
            vec![&mut pdf1, &mut pdf2],
            &mut alphas,
        );
        grid.convolve(&mut cache, &[], &[], &[], &[(1.0, 1.0, 1.0)])
    }

    #[test]
    fn cr_factorization_basic() {
        let mat = ndarray::array![[1.0, 1.0], [1.0, -1.0], [2.0, 0.0]];
        let (c_mat, r_mat) = cr_factorization(&mat).unwrap();
        assert_eq!(c_mat.dim(), (3, 2));
        assert_eq!(r_mat.dim(), (2, 2));
        let recon = c_mat.dot(&r_mat);
        for (&a, &b) in mat.iter().zip(recon.iter()) {
            assert_approx_eq!(f64, a, b, epsilon = 1e-13);
        }

        // Complete pivoting with zero top-left block and wide dynamic range.
        let scaled = ndarray::array![[0.0, 0.0, 1e-6], [0.0, 1e6, 2e6], [0.0, 3e6, 6e6]];
        let (c2, r2) = cr_factorization(&scaled).unwrap();
        assert_eq!(c2.ncols(), 2);
        let recon2 = c2.dot(&r2);
        for (&a, &b) in scaled.iter().zip(recon2.iter()) {
            assert_approx_eq!(f64, a, b, epsilon = 1e-6);
        }

        // Edge cases.
        assert!(cr_factorization(&Array2::zeros((3, 3))).is_none());
        assert!(cr_factorization(&Array2::zeros((0, 2))).is_none());
        assert!(cr_factorization(&ndarray::array![[f64::NAN, 1.0], [1.0, 2.0]]).is_none());
    }

    #[test]
    fn grid_reduce_channels_linear_dependence() {
        let mut grid = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 1.0, 2.0].to_vec()).unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![
                channel![1.0 * (2, -2) + 1.0 * (1, -1)],
                channel![1.0 * (2, -2) + -1.0 * (1, -1)],
                channel![2.0 * (2, -2)],
            ],
            PidBasis::Pdg,
            vec![Conv::new(ConvType::UnpolPDF, 2212); 2],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );

        grid.subgrids_mut()[[0, 0, 0]] = test_subgrid(1.5);
        grid.subgrids_mut()[[0, 0, 1]] = test_subgrid(-0.7);
        grid.subgrids_mut()[[0, 0, 2]] = test_subgrid(2.3);
        grid.subgrids_mut()[[0, 1, 0]] = test_subgrid(0.4);
        grid.subgrids_mut()[[0, 1, 2]] = test_subgrid(1.1);

        let before = convolve_with_test_pdfs(&grid);
        assert!(grid.reduce_channels());
        assert_eq!(grid.channels().len(), 2);
        let after = convolve_with_test_pdfs(&grid);

        for (lhs, rhs) in before.iter().zip(after.iter()) {
            assert_approx_eq!(f64, *lhs, *rhs, epsilon = 1e-12, ulps = 64);
        }

        // Full row rank after reduction: calling again is a no-op.
        assert!(!grid.reduce_channels());
    }

    #[test]
    fn grid_reduce_channels_disjoint_bins() {
        let mut grid = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0].to_vec())
                .unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![
                channel![1.0 * (2, -2) + 0.25 * (1, -1)],
                channel![1.0 * (2, -2) + 0.50 * (1, -1)],
                channel![1.0 * (2, -2) + 0.75 * (1, -1)],
                channel![1.0 * (2, -2) + 1.00 * (1, -1)],
                channel![1.0 * (2, -2) + 1.25 * (1, -1)],
                channel![1.0 * (2, -2) + 1.50 * (1, -1)],
            ],
            PidBasis::Pdg,
            vec![Conv::new(ConvType::UnpolPDF, 2212); 2],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );

        for (bin, scale) in [1.0, 1.3, 1.6, 1.9, 2.2, 2.5].into_iter().enumerate() {
            grid.subgrids_mut()[[0, bin, bin]] = test_subgrid(scale);
        }

        let before = convolve_with_test_pdfs(&grid);
        assert!(grid.reduce_channels());
        assert_eq!(grid.channels().len(), 2);
        let after = convolve_with_test_pdfs(&grid);

        for (lhs, rhs) in before.iter().zip(after.iter()) {
            assert_approx_eq!(f64, *lhs, *rhs, epsilon = 1e-12, ulps = 64);
        }
    }

    #[test]
    fn grid_reduce_channels_mixed_subgrids_and_cancellation() {
        let mut grid = Grid::new(
            BinsWithFillLimits::from_fill_limits([0.0, 1.0, 2.0].to_vec()).unwrap(),
            vec![Order::new(0, 2, 0, 0, 0)],
            vec![channel![1.0 * (2, -2)], channel![1.0 * (2, -2)]],
            PidBasis::Pdg,
            vec![Conv::new(ConvType::UnpolPDF, 2212); 2],
            v0::default_interps(false, 2),
            vec![Kinematics::Scale(0), Kinematics::X(0), Kinematics::X(1)],
            Scales {
                ren: ScaleFuncForm::Scale(0),
                fac: ScaleFuncForm::Scale(0),
                frg: ScaleFuncForm::NoScale,
            },
        );

        // Bin 0: mixed InterpSubgridV1 + ImportSubgridV1.
        grid.fill(0, 0.5, 0, &[100.0, 0.2, 0.3], 2.5);
        grid.subgrids_mut()[[0, 0, 1]] = test_subgrid(1.25);

        // Bin 1: exact cancellation.
        grid.subgrids_mut()[[0, 1, 0]] = test_subgrid(3.0);
        grid.subgrids_mut()[[0, 1, 1]] = test_subgrid(-3.0);

        let before = convolve_with_test_pdfs(&grid);
        assert!(grid.reduce_channels());
        assert_eq!(grid.channels().len(), 1);
        assert!(grid.subgrids()[[0, 1, 0]].is_empty());
        let after = convolve_with_test_pdfs(&grid);

        for (lhs, rhs) in before.iter().zip(after.iter()) {
            assert_approx_eq!(f64, *lhs, *rhs, epsilon = 1e-12, ulps = 64);
        }
    }
}
