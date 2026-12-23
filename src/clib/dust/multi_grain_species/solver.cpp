//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares/defines @ref dust::multi_grain_species::Solver
///
//===----------------------------------------------------------------------===//

#include <cfloat>  // DBL_MAX

#include "dust/common/calc_tdust_1d.hpp"
#include "dust/common/gas_heat_cool.hpp"
#include "dust/common/misc.hpp"
#include "dust/multi_grain_species/opac_calculator.hpp"
#include "dust/multi_grain_species/solver.hpp"
#include "dust/multi_grain_species/SizeIncrementCalc.hpp"
#include "grackle.h"
#include "inject_model/grain_metal_inject_pathways.hpp"
#include "internal_units.hpp"
#include "interpolate.hpp"

namespace GRIMPL_NAMESPACE_DECL {
namespace dust::multi_grain_species {

Expected<Solver, Error> Solver::create(
    const chemistry_data& my_chemistry,
    const GrainSpeciesInfo* grain_species_info) {
  if (grain_species_info == nullptr) {
    return Unexpected(Error::msg_literal(
        "grain_species_info must be provided for dust_chemistry = 2"));
  }

  Solver out;
  out.n_dust_species_ = grain_species_info->name_map().size();
  return out;
}

/// Calculate the dust-to-gas ratio for the chiaki multi-species dust model
///
/// @param[in] my_rates Holds assorted rate data and other internal
///     configuration info.
/// @param[in] my_fields Specifies the field data.
/// @param[in] sp_densities Specifies the densities of the various species
///     that Grackle evolves in a format that allows the values to be accessed
///     with the index lookup table. Wherever possible, data should be
///     be accessed through this argument, rather than with @p my_fields
/// @param[in] idx_range Specifies the current index-range
/// @param[out] dust2gas output buffer
static void fill_dust2gas_chiaki(
    const chemistry_data_storage& my_rates, const grackle_field_data& my_fields,
    const SpeciesMultiView<const gr_float> sp_densities, IndexRange idx_range,
    double* dust2gas) {
  // Add up all dust mass densities
  for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
    dust2gas[i] = 0.0;
  }

  const GrainSpeciesInfo* grain_species_info =
      my_rates.opaque_storage->grain_species_info;
  for (int grsp_i = 0; grsp_i < grain_species_info->n_species(); grsp_i++) {
    const GrainSpeciesInfoEntry& cur_grsp_info =
        grain_species_info->species_info()[grsp_i];
    const gr_float* grsp_density =
        sp_densities.contig1d_ptr(cur_grsp_info.species_idx);

    for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
      dust2gas[i] += grsp_density[i];
    }
  }

  FortranView<const gr_float***> d(
      my_fields.density, my_fields.grid_dimension[0],
      my_fields.grid_dimension[1], my_fields.grid_dimension[2]);
  for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
    dust2gas[i] /= d(i, idx_range.j, idx_range.k);
  }
}

/// update edot, in place, to account for energy transfer between gas and dust
/// grains.
///
/// Each of the 1D arrays is only valid for the specified @p idx_range.
///
/// The rates of energy transfer are computed, from interpolation tables, at
/// the same time that @p tdust is computed (the table was computed via the
/// @ref gasGrain2_rate function)
///
/// @todo
/// Consider refactoring so that the updates to @p edot are directly computed
/// at the same time as the dust temperatures.
///
/// @param [in,out] edot 1D array being used to accumulate the net rate of
///     change in internal energy of the gas
/// @param[in] tgas 1D array of gas temperatures
/// @param[in] tdust 2D view holding dust temperatures for each dust species.
///    The value of `tdust.extent(0)` is the number of dust species.
/// @param[in] rhoH 1D array holding the Hydrogen mass density
/// @param[in] itmask_metal Specifies the iteration-mask of the @p idx_range
///     for this calculation.
/// @param[in] my_chemistry Holds various configuration parameters
/// @param[in] idx_range Specifies the current index-range
/// @param[in] d The 3D mass density array
/// @param[in] gas_grainsp_heatrate Specifies gas-to-grain heat transfer
///     rates for each modeled grain species.
inline void update_edot_dust_cooling_rate_(
    double* edot, const double* tgas, View<const double**> tdust,
    const double* rhoH, const gr_mask_type* itmask_metal,
    const chemistry_data* my_chemistry, IndexRange idx_range,
    FortranView<const gr_float***> d,
    const GrainSpeciesCollection& gas_grainsp_heatrate,
    const double* edot_contrib) {
  // TODO(gold-standard): replace the remainder of the function with:
  // > int n_grain_species = tdust.extent(0);
  // > for (int gsp_idx = 0; gsp_idx < n_grain_species; gsp_idx++) {
  // >   const double* coef = gas_grainsp_heatrate.data[gsp_idx];
  // >   for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
  // >     if (itmask_metal[i] != MASK_FALSE) {
  // >       edot[i] -= coef[i] * (tgas[i] - tdust(gsp_idx, i)) *
  // >                  d(i, idx_range.j, idx_range.k) * rhoH[i];
  // >     }
  // >   }
  // > }

  for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
    if (itmask_metal[i] != MASK_FALSE) {
      double Ldst = 0.;
      if (my_chemistry->dust_species > 0) {
        Ldst = Ldst - (gas_grainsp_heatrate.data[DustSpLUT::MgSiO3_dust][i] *
                           (tgas[i] - tdust(DustSpLUT::MgSiO3_dust, i)) +
                       gas_grainsp_heatrate.data[DustSpLUT::AC_dust][i] *
                           (tgas[i] - tdust(DustSpLUT::AC_dust, i))) *
                          d(i, idx_range.j, idx_range.k) * rhoH[i];
      }
      if (my_chemistry->dust_species > 1) {
        Ldst = Ldst - (gas_grainsp_heatrate.data[DustSpLUT::SiM_dust][i] *
                           (tgas[i] - tdust(DustSpLUT::SiM_dust, i)) +
                       gas_grainsp_heatrate.data[DustSpLUT::FeM_dust][i] *
                           (tgas[i] - tdust(DustSpLUT::FeM_dust, i)) +
                       gas_grainsp_heatrate.data[DustSpLUT::Mg2SiO4_dust][i] *
                           (tgas[i] - tdust(DustSpLUT::Mg2SiO4_dust, i)) +
                       gas_grainsp_heatrate.data[DustSpLUT::Fe3O4_dust][i] *
                           (tgas[i] - tdust(DustSpLUT::Fe3O4_dust, i)) +
                       gas_grainsp_heatrate.data[DustSpLUT::SiO2_dust][i] *
                           (tgas[i] - tdust(DustSpLUT::SiO2_dust, i)) +
                       gas_grainsp_heatrate.data[DustSpLUT::MgO_dust][i] *
                           (tgas[i] - tdust(DustSpLUT::MgO_dust, i)) +
                       gas_grainsp_heatrate.data[DustSpLUT::FeS_dust][i] *
                           (tgas[i] - tdust(DustSpLUT::FeS_dust, i)) +
                       gas_grainsp_heatrate.data[DustSpLUT::Al2O3_dust][i] *
                           (tgas[i] - tdust(DustSpLUT::Al2O3_dust, i))) *
                          d(i, idx_range.j, idx_range.k) * rhoH[i];
      }
      if (my_chemistry->dust_species > 2) {
        Ldst = Ldst - (gas_grainsp_heatrate.data[DustSpLUT::ref_org_dust][i] *
                           (tgas[i] - tdust(DustSpLUT::ref_org_dust, i)) +
                       gas_grainsp_heatrate.data[DustSpLUT::vol_org_dust][i] *
                           (tgas[i] - tdust(DustSpLUT::vol_org_dust, i)) +
                       gas_grainsp_heatrate.data[DustSpLUT::H2O_ice_dust][i] *
                           (tgas[i] - tdust(DustSpLUT::H2O_ice_dust, i))) *
                          d(i, idx_range.j, idx_range.k) * rhoH[i];
      }

      double adiff = std::fabs(Ldst - edot_contrib[i]);
      if (adiff > 1.e-12 * std::fabs(Ldst)) {
        GR_INTERNAL_ERROR("this is a problem");
      }
      edot[i] = edot[i] + Ldst;
    }
  }
}

/// Aggregates the scratch space used in @ref calc_single_tdust_gasgr_
/// (things were getting a little messy)
struct SingleSpeciesScratchPack_ {
  double* size_incr_calc_scratchbuf;
  double* mygisrf;
  double* gasgr_tdust_sp;
  /// a 1d array of `buf_len` elements used to temporarily hold the computed
  /// opacity
  double* computed_kappa;

  /// kappa and log10kappa are 2D arrays:
  /// - each is composed of `buf_len` "contiguous rows" (i.e. there's a row for
  ///   each cell in the current index-range)
  /// - each contiguous "row" is composed of `n_log10Tdust_vals` values of
  ///   `kappa` & `log10(kappa)` for a single species. To compute the opacity,
  ///   we'll be interpolating these values with respect to the
  ///   `log10Tdust_vals`
  ///
  /// @todo we can refactor to use one view (rather than kappa & log10kappa)
  View<double**> kappa, log10kappa;

  static int num_scratch_buf_elem(int nelem,
                                  const chemistry_data_storage& my_rates) {
    const GrainMetalInjectPathways* inject_pathway_props =
        my_rates.opaque_storage->inject_pathway_props;
    int n_log10Tdust_vals = static_cast<int>(
        inject_pathway_props->log10Tdust_interp_props.dimension[0]);

    int size_incr_calc_scratchbuf_sz =
        SizeIncrementCalc::num_calc_scratch_buf_entries(nelem);
    int mygisrf_sz = nelem;
    int gasgr_tdust_sp_sz = nelem;
    int computed_kappa_sz = nelem;
    int kappa_sz = n_log10Tdust_vals * nelem;
    int log10kappa_sz = kappa_sz;
    return (size_incr_calc_scratchbuf_sz + mygisrf_sz + gasgr_tdust_sp_sz +
            computed_kappa_sz + kappa_sz + log10kappa_sz);
  }

  SingleSpeciesScratchPack_(double* ptr, int nelem,
                            const chemistry_data_storage& my_rates) {
    const GrainMetalInjectPathways* inject_pathway_props =
        my_rates.opaque_storage->inject_pathway_props;
    int n_log10Tdust_vals = static_cast<int>(
        inject_pathway_props->log10Tdust_interp_props.dimension[0]);
    int kappa_sz = n_log10Tdust_vals * nelem;

    size_incr_calc_scratchbuf = ptr;
    ptr += SizeIncrementCalc::num_calc_scratch_buf_entries(nelem);
    mygisrf = ptr;
    ptr += nelem;
    gasgr_tdust_sp = ptr;
    ptr += nelem;
    computed_kappa = ptr;
    ptr += nelem;
    kappa = View<double**>(ptr, nelem, n_log10Tdust_vals);
    ptr += kappa_sz;
    log10kappa = View<double**>(ptr, nelem, n_log10Tdust_vals);
  }
};

/// helper function dedicated to computing properties associated with the
/// dust species with index @p gsp_idx
///
/// Presently, these properties include:
/// - dust temperature
/// - gasgr (partially specifies heat transfer between dust and gas)
/// - contribution to continuum linear absorption coefficient (if the
///   @p alpha_continuum arg is a nullptr, this is skipped)
/// - the ratio between the dust grain's geometric cross-section and gas mass
///
/// Rationale for Aggregating Operations
/// ------------------------------------
/// At a high-level it might seem like these properties are a loose hodge-podge
/// that should be handled separately. However a few (related) considerations
/// motivate their aggregation:
/// 1. the current model specifies that Tdust is an equilibrium temperature. In
///    other words we need to compute all terms that affect energy transfer
///    to/from the dust grains
/// 2. if we just computed Tdust here, we either need to spend a bunch of time
///    recomputing associated values or cache the associated values for later
///    use. At face value, this might not seem too burdensome until you
///    consider that there could be a set of quantities for each of the 13
///    dust grain species.
///
/// Longer Term
/// -----------
/// Longer term, the plan is to gradually refactor this function in order to
/// have it add contributions to reaction rates (in order to reduce the amount
/// of scratch memory used by this dust-model). This will involve breaking the
/// gold-standard
static void calc_single_sp_props_(
    int gsp_idx, double* tdust, double* edot, double* gasgr,
    double* alpha_continuum, double* sigma_per_gas_mass, const double* tgas,
    const double* rhoH, const gr_mask_type* itmask_metal, const double* myisrf,
    const chemistry_data& my_chemistry, const chemistry_data_storage& my_rates,
    const grackle_field_data* my_fields,
    SpeciesMultiView<const double> sp_densities, IndexRange idx_range,
    LnTLinInterpBuf logTlininterp_buf, const InternalGrUnits& internalu,
    const SizeIncrementCalc& size_incr_calculator,
    SingleSpeciesScratchPack_& scratch_pack) {
  const double mh_local_var = constants::mH_grflt;
  // currently, recomputing cmb Temperature is negligible compared to the rest
  // of the cost of this function
  const double trad = internalu_calc_Tcmb_(internalu);
  const double coolunit = internalu.coolunit;
  double nHcgs_div_rhoH = internalu_calc_dom_(internalu);

  const int buf_len = my_fields->grid_dimension[0];

  const GrainSpeciesInfo* gsp_info =
      my_rates.opaque_storage->grain_species_info;

  const GrainMetalInjectPathways& inject_pathway_props =
      *(my_rates.opaque_storage->inject_pathway_props);

  // local variables to hold relevant information for kappa interpolation
  double dlog10Tdust =
      inject_pathway_props.log10Tdust_interp_props.parameter_spacing[0];
  const double* log10Tdust_vals =
      inject_pathway_props.log10Tdust_interp_props.parameters[0];
  int n_log10Tdust_vals = static_cast<int>(
      inject_pathway_props.log10Tdust_interp_props.dimension[0]);

  // compute sigma_per_gas_mass & opacity table

  const GrainSpeciesInfoEntry& cur_gsp_info = gsp_info->species_info()[gsp_idx];

  size_incr_calculator.calc_props(
      my_chemistry.grain_growth, itmask_metal, inject_pathway_props.n_pathways,
      my_fields->grid_dimension, idx_range, my_fields->density,
      sp_densities.contig1d_ptr(cur_gsp_info.species_idx),
      cur_gsp_info.bulk_density_cgs, gsp_idx, inject_pathway_props,
      sigma_per_gas_mass, scratch_pack.kappa.data(),
      scratch_pack.size_incr_calc_scratchbuf);

  // Calculate heating from interstellar radiation field
  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask_metal[i] != MASK_FALSE) {
      scratch_pack.mygisrf[i] = my_rates.gamma_isrf2 * sigma_per_gas_mass[i];
    }
  }

  // Look up gas to grain heat transfer rates
  double fac = coolunit / mh_local_var;
  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask_metal[i] != MASK_FALSE) {
      double fv2k = logTlininterp_buf.interp(my_rates.gas_grain2, i);

      gasgr[i] = fv2k * sigma_per_gas_mass[i];
      scratch_pack.gasgr_tdust_sp[i] = gasgr[i] * fac;
    }
  }

  // fill up log10kappa (with values for the current grain-speces) so that
  // we can create the appropriate opacity calculator
  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask_metal[i] != MASK_FALSE) {
      for (int j = 0; j < n_log10Tdust_vals; j++) {
        scratch_pack.log10kappa(i, j) = std::log10(scratch_pack.kappa(i, j));
      }
    }
  }

  MultiGrainGrowthOpacCalc opac_calculator(buf_len, n_log10Tdust_vals,
                                           dlog10Tdust, log10Tdust_vals,
                                           scratch_pack.log10kappa.data());

  calc_tdust_1d(tdust, tgas, rhoH, nHcgs_div_rhoH, scratch_pack.gasgr_tdust_sp,
                scratch_pack.mygisrf, myisrf, itmask_metal, trad, buf_len,
                scratch_pack.computed_kappa, idx_range, opac_calculator);

  // if alpha_continuum is provided, update it with opacity from calc_tdust_1d
  FortranView<const gr_float***> d(
      my_fields->density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  if (alpha_continuum != nullptr) {
    for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
      if (itmask_metal[i] != MASK_FALSE) {
        double tmp =
            d(i, idx_range.j, idx_range.k) * nHcgs_div_rhoH * mh_local_var;
        alpha_continuum[i] += scratch_pack.computed_kappa[i] * tmp;
      }
    }
  }

  // update edot to account for energy transfer between gas and dust
  if (edot != nullptr) {
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask_metal[i] != MASK_FALSE) {
        edot[i] -= (gasgr[i] * (tgas[i] - tdust[i])) *
                   d(i, idx_range.j, idx_range.k) * rhoH[i];
      }
    }
  }
}

int Solver::num_scratch_buf_elem_Tdust(
    int nelem, const chemistry_data_storage& my_rates) const noexcept {
  int top_level_scratch_sz = 3 * nelem;
  int state_scratch_size =
      SizeIncrementCalc::num_state_scratch_buf_entries(nelem);
  int inner_scratch_size =
      SingleSpeciesScratchPack_::num_scratch_buf_elem(nelem, my_rates);
  return top_level_scratch_sz + state_scratch_size + inner_scratch_size;
}

bool Solver::calc_target_Tdust(
    int Tdust_id, double* Tdust, const double* tgas, const double* metallicity,
    const double* rhoH, const gr_mask_type* itmask,
    const InternalGrUnits& internalu, const chemistry_data& my_chemistry,
    const chemistry_data_storage& my_rates, const grackle_field_data& my_fields,
    SpeciesMultiView<const gr_float> sp_densities, const IndexRange& idx_range,
    const LnTLinInterpBuf& logTlininterp_buf, double* scratch_ptr) const {
  if (Tdust_id < 0 || Tdust_id >= n_dust_species_) {
    return false;
  }

  const GrainMetalInjectPathways* inject_pathway_props =
      my_rates.opaque_storage->inject_pathway_props;

  int buf_len = my_fields.grid_dimension[0];
  // define top-level variables from scratch ptr
  double* gasgr = scratch_ptr;
  scratch_ptr += buf_len;
  double* myisrf = scratch_ptr;
  scratch_ptr += buf_len;
  double* sigma_per_gas_mass = scratch_ptr;
  scratch_ptr += buf_len;

  // construct SizeIncrementCalc (this precomputes some values and stores those
  // values using some of the scratch space)
  SizeIncrementCalc size_incr_calculator(
      idx_range, itmask, &my_chemistry, &my_fields,
      inject_pathway_props->n_pathways, scratch_ptr);
  scratch_ptr += SizeIncrementCalc::num_state_scratch_buf_entries(buf_len);

  // now setup the internal scratch-pad
  SingleSpeciesScratchPack_ scratch_pack(scratch_ptr, buf_len, my_rates);

  fill_isrf_buf(my_chemistry, my_fields, idx_range, myisrf);

  calc_single_sp_props_(Tdust_id, Tdust, nullptr, gasgr, nullptr,
                        sigma_per_gas_mass, tgas, rhoH, itmask, myisrf,
                        my_chemistry, my_rates, &my_fields, sp_densities,
                        idx_range, logTlininterp_buf, internalu,
                        size_incr_calculator, scratch_pack);
  return true;
}

void Solver::lookup_dust_rxn_rates1d(
    IndexRange idx_range, View<const double**> tdust, const double* dust2gas,
    double dom, const gr_mask_type* itmask_metal, chemistry_data* my_chemistry,
    chemistry_data_storage* my_rates, grackle_field_data* my_fields,
    SpeciesMultiView<const gr_float> sp_densities,
    LnTLinInterpBuf logTlininterp_buf, FullRxnRateBuf rxn_rate_buf,
    GrainSpeciesCollection grain_sigma_per_gas_mass) const {
  const double dlogTdust =
      (std::log(my_chemistry->DustTemperatureEnd) -
       std::log(my_chemistry->DustTemperatureStart)) /
      (double)(my_chemistry->NumberOfDustTemperatureBins - 1);

  // h2dust is the buffer that gets filled with the rate for forming
  // molecular hydrogen on dust grains
  double* h2dust = FullRxnRateBuf_h2dust(&rxn_rate_buf);

  const double dlogtem = common_1D_rate_table_lnT_step(*my_chemistry);

  // The Fortran version of this function implicitly assumed that the
  // following condition was satisfied when my_chemistry->dust_species > 0
  // (we are just making it more explicit)
  GRIMPL_REQUIRE(my_chemistry->metal_chemistry == 1, "sanity-check!");

  FortranView<const gr_float***> d(
      my_fields->density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

  grackle::impl::GrainSpeciesInfo* gsp_info =
      my_rates->opaque_storage->grain_species_info;
  GRIMPL_REQUIRE(gsp_info != nullptr, "sanity check!");

  int n_grain_species = gsp_info->n_species();

  // Compute grain size increment (ideally, these values would be cached)
  {
    const GrainMetalInjectPathways* inject_pathway_props =
        my_rates->opaque_storage->inject_pathway_props;
    const int n_pathways = inject_pathway_props->n_pathways;

    int state_scratch_size = SizeIncrementCalc::num_state_scratch_buf_entries(
        my_fields->grid_dimension[0]);
    int tot_scratch_size = SizeIncrementCalc::num_calc_scratch_buf_entries(
                               my_fields->grid_dimension[0]) +
                           state_scratch_size;

    std::vector<double> scratch_buf(tot_scratch_size);

    // Step 1: construct the size increment calculator
    SizeIncrementCalc size_incr_calculator(idx_range, itmask_metal,
                                           my_chemistry, my_fields, n_pathways,
                                           scratch_buf.data());
    double* calc_scratch_buf = scratch_buf.data() + state_scratch_size;

    for (int gsp_idx = 0; gsp_idx < n_grain_species; gsp_idx++) {
      const GrainSpeciesInfoEntry& cur_gsp_info =
          gsp_info->species_info()[gsp_idx];
      double bulk_density = cur_gsp_info.bulk_density_cgs;
      const gr_float* grsp_density =
          sp_densities.contig1d_ptr(cur_gsp_info.species_idx);

      size_incr_calculator.calc_props<false>(
          my_chemistry->grain_growth, itmask_metal,
          inject_pathway_props->n_pathways, my_fields->grid_dimension,
          idx_range, my_fields->density, grsp_density, bulk_density, gsp_idx,
          *inject_pathway_props, grain_sigma_per_gas_mass.data[gsp_idx],
          nullptr, calc_scratch_buf);
    }
  }

  // Look-up rate for H2 formation on dust
  // -------------------------------------
  // in this branch, we are effectively computing:
  //   h2dust[i]
  //     = ∑ₛ coef_fnₛ(Tgas[i], Tdustₛ[i]) * grain_sigma_per_gas_massₛ[i]
  // where, the "s" subscript corresponds to a dust species.
  //
  // In practice, `coef_fnₛ` is implemented through 2D interpolation
  // of tabulated values

  // load properties of the interpolation table
  InterpGridProps& interp_props =
      my_rates->opaque_storage->h2dust_grain_interp_props;

  // load the tables that we are interpolating over
  //
  // TODO: remove these local variables
  // - strictly speaking, these local variables are **NOT** necessary even
  //   now. They just exist for expositionary purposes
  // - we should only delete these local variables **AFTER** the struct
  //   members holding the values have better names
  // - both of the following:
  //     1. the choice to **ONLY** use silicate & carbonaceous coefficients
  //        for computing H2 formation rates (when several species are
  //        neither silicates nor carbonaceous)
  //     2. the choice of which coefficients to user for each grain species
  //   all seem a little strange (perhaps even questionable)... We go into
  //   more detail in a comment when we initialize the grain species
  //   information
  const double* h2rate_silicate_coef_table = my_rates->h2dustS;
  const double* h2rate_carbonaceous_coef_table = my_rates->h2dustC;

  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask_metal[i] != MASK_FALSE) {
      double summed_h2dust = 0.0;
      for (int gsp_idx = 0; gsp_idx < n_grain_species; gsp_idx++) {
        const double* coef_table =
            gsp_info->species_info()[gsp_idx].h2dust_uses_carbonaceous_table
                ? h2rate_carbonaceous_coef_table
                : h2rate_silicate_coef_table;
        // take the natural log of the grain species's Temperature
        double logTdust = std::log(tdust(gsp_idx, i));
        double coef = interpolate_2d(
            logTdust, logTlininterp_buf.logtem[i], interp_props.dimension,
            interp_props.parameters[0], dlogTdust, interp_props.parameters[1],
            dlogtem, interp_props.data_size, coef_table);
        double sigma_per_gas_mass = grain_sigma_per_gas_mass.data[gsp_idx][i];
        summed_h2dust += coef * sigma_per_gas_mass;
      }
      h2dust[i] = summed_h2dust;
    }
  }

  // Compute net grain growth rates
  // ------------------------------
  double* const* grain_growth_rates =
      FullRxnRateBuf_grain_growth_bufs(&rxn_rate_buf);

  if (my_chemistry->grain_growth == 0) {
    // explicitly set the the grain growth rates to zero
    // -> this simplifies bookkeeping in other parts of the code. In other
    //    words, we are either using the chiaki dust model or we aren't
    // -> strictly speaking, skipping updates of dust grain species when
    //    grain_growth would be faster (especially in the context of the
    //    newton-raphson solver), but we really only support the chiaki
    //    dust-model without grain growth for the sake of debugging
    for (int gsp_idx = 0; gsp_idx < n_grain_species; gsp_idx++) {
      double* ptr = grain_growth_rates[gsp_idx];
      for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
        // ignoring itmask_metal isn't great, but it's ok in this case because
        // the buffers are ALWAYS 0 (since growth is disabled)
        // -> the impetus for the bypassing the itmask_metal check was
        //    the fact that our tests keep on timing out on circleci
        ptr[i] = 0.0;
      }
    }
  } else if (my_chemistry->grain_growth == 1) {
    int64_t nratec_single_elem_arr[1] = {
        static_cast<int64_t>(my_chemistry->NumberOfTemperatureBins)};
    // NOTE: an earlier version of this logic included a large block of
    //       commented code that appeared to calculate growth rates for
    //       the MgSiO3 dust grain species
    //  - the block included a comment stating that
    //    "Formulation from Nozawa et al. (2003, 2012)"
    //  - importantly, this logic totally deviated from the highly
    //    standard logic that we currently use for computing growth rates
    //    MgSiO3 and all other grain species

    // iterate over the grain species
    for (int gsp_idx = 0; gsp_idx < n_grain_species; gsp_idx++) {
      //  get the number of ingredients for the current grain species &
      //  the actual ingredient list
      int n_ingred = gsp_info->species_info()[gsp_idx].n_growth_ingredients;
      const GrainGrowthIngredient* ingredient_l =
          gsp_info->species_info()[gsp_idx].growth_ingredients;

      // preload views of each ingredient's current mass density &
      // precompute the divisor divided by the mass density
      FortranView<const gr_float***>
          ingred_view[grackle::impl::max_ingredients_per_grain_species];
      double ingred_divisor[grackle::impl::max_ingredients_per_grain_species];

      for (int ingred_idx = 0; ingred_idx < n_ingred; ingred_idx++) {
        const gr_float* ptr =
            sp_densities.contig1d_ptr(ingredient_l[ingred_idx].species_idx);
        ingred_view[ingred_idx] = FortranView<const gr_float***>(
            ptr, my_fields->grid_dimension[0], my_fields->grid_dimension[1],
            my_fields->grid_dimension[2]);

        // load the particle mass for the current ingredient
        double mparticle_amu = ingredient_l[ingred_idx].mparticle_amu;
        // load the stoichiometric coefficient
        double coef = ingredient_l[ingred_idx].coef;
        ingred_divisor[ingred_idx] = std::pow(mparticle_amu, 1.5) * coef;
      }

      // preload the grain species's grain_sigma_per_gas_mass
      const double* sigma_per_gas_mass = grain_sigma_per_gas_mass.data[gsp_idx];

      // compute the growth rate at each location in idx_range
      for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
        if (itmask_metal[i] != MASK_FALSE) {
          // calculate the factor that depends on the limiting reactant
          double limiting_factor = DBL_MAX;  // <- max finite value
          for (int ingred_idx = 0; ingred_idx < n_ingred; ingred_idx++) {
            limiting_factor =
                std::fmin(limiting_factor,
                          ingred_view[ingred_idx](i, idx_range.j, idx_range.k) /
                              ingred_divisor[ingred_idx]);
          }
          // if ingredient_l is empty, set limiting_factor to 0
          limiting_factor *= (n_ingred > 0);

          // finally, we're ready to compute the rate
          double kd = interpolate_1d(
              logTlininterp_buf.logtem[i], nratec_single_elem_arr,
              interp_props.parameters[1], dlogtem, nratec_single_elem_arr[0],
              my_rates->grain_growth_rate);

          grain_growth_rates[gsp_idx][i] = kd * sigma_per_gas_mass[i] *
                                           d(i, idx_range.j, idx_range.k) *
                                           limiting_factor;
        }
      }  // idx_range loop
    }  // n_grain_species loop
  }
}

void Solver::calc_Tdust_and_chem_contrib(
    double* edot, double* alpha_continuum, FullRxnRateBuf* rxn_rate_buf,
    double* dust2gas, View<double**> tdust, const double* tgas,
    const double* rhoH, const double* nelec_times_mH, const double* metallicity,
    const gr_mask_type* itmask, const gr_mask_type* itmask_metal,
    chemistry_data* my_chemistry, chemistry_data_storage* my_rates,
    grackle_field_data* my_fields,
    const SpeciesMultiView<const gr_float> sp_densities,
    InternalGrUnits internalu, IndexRange idx_range,
    LnTLinInterpBuf logTlininterp_buf) const {
  // Reducing scratch space usage:
  // - The function is currently structured to perform the following operations
  //   - compute dust-temperature/opacity/grain-properties
  //   - use opacity to update alpha_continuum
  //   - use properties to compute edot contributions
  //   - use properties to compute any rxn rates
  // - because the function is currently structured to perform each of the
  //   operation for all dust species before moving onto the next operation
  //   (and again performing the operation for all dust species), we need
  //   scratch space to retain all computed properties for each species
  // - instead, we should probably loop over dust species and then perform the
  //   above operations within the loop, but just for the current dust species
  // - this is going to take a little work, but could eliminate the vast
  //   majority of all scratch space (we probably want to retain a little
  //   scratch for better CPU performance)

  const double dom = internalu_calc_dom_(internalu);
  const double dom_inv = 1. / dom;
  int buf_len = my_fields->grid_dimension[0];
  int n_grain_species =
      my_rates->opaque_storage->grain_species_info->n_species();

  // holds values of the interstellar radiation field
  std::vector<double> myisrf(my_fields->grid_dimension[0]);
  fill_isrf_buf(*my_chemistry, *my_fields, idx_range, myisrf.data());

  FortranView<gr_float***> d(my_fields->density, my_fields->grid_dimension[0],
                             my_fields->grid_dimension[1],
                             my_fields->grid_dimension[2]);

  // declare unused dummy variables
  std::vector<double> kappa_tot(1);

  // buffers of intermediate quantities used within dust-routines (for
  // calculating quantites related to heating/cooling)
  // holds the geometric cross section per gas mass for actively evolved
  // species
  GrainSpeciesCollection grain_sigma_per_gas_mass =
      new_GrainSpeciesCollection(my_fields->grid_dimension[0]);

  // holds the gas/grain-species heat transfer rates
  GrainSpeciesCollection gas_grainsp_heatrate =
      new_GrainSpeciesCollection(my_fields->grid_dimension[0]);

  fill_dust2gas_chiaki(*my_rates, *my_fields, sp_densities, idx_range,
                       dust2gas);

  // allocate scratch-space for computing properties of a single dust species
  int state_scratch_size =
      SizeIncrementCalc::num_state_scratch_buf_entries(buf_len);
  int tot_scratch_size =
      state_scratch_size +
      SingleSpeciesScratchPack_::num_scratch_buf_elem(buf_len, *my_rates);
  std::vector<double> scratch_buf(tot_scratch_size);

  SizeIncrementCalc size_incr_calculator(
      idx_range, itmask_metal, my_chemistry, my_fields,
      my_rates->opaque_storage->inject_pathway_props->n_pathways,
      scratch_buf.data());

  SingleSpeciesScratchPack_ scratch_pack(
      scratch_buf.data() + state_scratch_size, buf_len, *my_rates);

  std::vector<double> edot_contrib(buf_len);

  // calculate properties that vary for each dust species:
  // - dust temperature
  // - gasgr (partially specifies heat transfer between dust and gas)
  // - contribution to continuum linear absorption coefficient (if the
  //   @p alpha_continuum arg is a nullptr, this is skipped)
  // - the ratio between the dust grain's geometric cross-section and gas mass
  for (int gsp_idx = 0; gsp_idx < n_grain_species; gsp_idx++) {
    calc_single_sp_props_(gsp_idx, tdust.contig1d_ptr(gsp_idx),
                          edot_contrib.data(),
                          gas_grainsp_heatrate.data[gsp_idx], alpha_continuum,
                          grain_sigma_per_gas_mass.data[gsp_idx], tgas, rhoH,
                          itmask_metal, myisrf.data(), *my_chemistry, *my_rates,
                          my_fields, sp_densities, idx_range, logTlininterp_buf,
                          internalu, size_incr_calculator, scratch_pack);
  }

  // add edot contributions
  if (edot != nullptr) {
    // in the near-future, we're probably going to hoist the relevant logic
    // out of this function and update edot as we compute tdust for each
    // dust species
    update_edot_dust_cooling_rate_(edot, tgas, tdust, rhoH, itmask_metal,
                                   my_chemistry, idx_range, d,
                                   gas_grainsp_heatrate, edot_contrib.data());

    dust_gas_edot::update_edot_dustsp_indepenent_rates(
        edot, dust2gas, tgas, rhoH, nelec_times_mH, itmask, my_chemistry,
        my_rates, idx_range, logTlininterp_buf, dom_inv, myisrf.data());
  }

  // compute chemical reaction rates (namely H2-formation on dust)
  if (rxn_rate_buf != nullptr) {
    // todo: we can do some refactoring when it comes to the chiaki mutlti
    //       grain growth model
    // -> in the current implementation, we are computing the values for the
    //    grain_sigma_per_gas_mass buffers more than once
    // -> more generally, in order to reduce the size/number of temporary
    //    buffers, we should probably integrate the logic
    lookup_dust_rxn_rates1d(idx_range, tdust, dust2gas, dom, itmask_metal,
                            my_chemistry, my_rates, my_fields, sp_densities,
                            logTlininterp_buf, *rxn_rate_buf,
                            grain_sigma_per_gas_mass);
  }

  // Free memory
  drop_GrainSpeciesCollection(&grain_sigma_per_gas_mass);
  drop_GrainSpeciesCollection(&gas_grainsp_heatrate);
}

}  // namespace dust::multi_grain_species
}  // namespace GRIMPL_NAMESPACE_DECL