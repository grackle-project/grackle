//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares/defines @ref dust::passive::Solver
///
//===----------------------------------------------------------------------===//

#include "dust/common/calc_tdust_1d.hpp"
#include "dust/common/gas_heat_cool.hpp"
#include "dust/common/misc.hpp"
#include "dust/passive/solver.hpp"
#include "dust/passive/analytic_opac.hpp"
#include "support/status_reporting.hpp"

namespace GRIMPL_NAMESPACE_DECL {
namespace dust::passive {

Solver::Solver() = default;

/// Calculate the dust-to-gas ratio for the passive/classic dust model
///
/// @param[in] metallicity 1d array of metallicities
/// @param[in] itmask The iteration-mask of the @p idx_range
/// @param[in] my_chemistry holds a number of configuration parameters.
/// @param[in] my_fields Specifies the field data.
/// @param[in] idx_range Specifies the current index-range
/// @param[out] dust2gas output buffer
static void fill_dust2gas_passive(const double* metallicity,
                                  const gr_mask_type* itmask,
                                  const chemistry_data& my_chemistry,
                                  const grackle_field_data& my_fields,
                                  IndexRange idx_range, double* dust2gas) {
  if (my_chemistry.use_dust_density_field == 1) {
    FortranView<const gr_float***> d(
        my_fields.density, my_fields.grid_dimension[0],
        my_fields.grid_dimension[1], my_fields.grid_dimension[2]);
    FortranView<const gr_float***> dust(
        my_fields.dust_density, my_fields.grid_dimension[0],
        my_fields.grid_dimension[1], my_fields.grid_dimension[2]);
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask[i] != MASK_FALSE) {
        // it may be faster to remove this branching
        dust2gas[i] =
            dust(i, idx_range.j, idx_range.k) / d(i, idx_range.j, idx_range.k);
      }
    }
  } else {
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      dust2gas[i] = my_chemistry.local_dust_to_gas_ratio * metallicity[i];
    }
  }
}

static int n_tdust_gasgr_scratch_buf_elem(int nelem) { return 3 * nelem; }

/// calculate tdust and gasgr
///
/// the number of elements held by scratch_buf argument is given by
/// ``n_tdust_gasgr_scratch_buf_elem(buf_len);``
static void calc_tdust_gasgr(
    double* tdust, const double* tgas, const double* metallicity,
    const double* dust2gas, const double* nh, const gr_mask_type* itmask_metal,
    int buf_len, const InternalGrUnits& internalu, double* gasgr,
    const double* myisrf, const chemistry_data* my_chemistry,
    const chemistry_data_storage* my_rates, IndexRange idx_range,
    const LnTLinInterpBuf& logTlininterp_buf, double* scratch_buf) {
  const double mh_local_var = constants::mH_grflt;
  const double trad = internalu_calc_Tcmb_(internalu);
  const double coolunit = internalu.coolunit;

  // construct local variables from scratch space
  double* mygisrf = scratch_buf;
  double* kptot = scratch_buf + buf_len;
  double* gasgr_tdust = scratch_buf + 2 * buf_len;

  // Calculate heating from interstellar radiation field
  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask_metal[i] != MASK_FALSE) {
      mygisrf[i] = my_rates->gamma_isrf *
                   my_chemistry->local_dust_to_gas_ratio / dust2gas[i] *
                   metallicity[i];
    }
  }

  // Look up gas to grain heat transfer rates
  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask_metal[i] != MASK_FALSE) {
      gasgr[i] = my_rates->gas_grain[logTlininterp_buf.indixe[i] - 1] +
                 logTlininterp_buf.tdef[i] *
                     (my_rates->gas_grain[logTlininterp_buf.indixe[i] + 1 - 1] -
                      my_rates->gas_grain[logTlininterp_buf.indixe[i] - 1]);

      gasgr_tdust[i] =
          (dust2gas[i] / metallicity[i]) * gasgr[i] * coolunit / mh_local_var;
    }
  }

  // Compute dust temperature
  AnalyticOpacCalc calculator(Tdust_detail::passive_dust_model_T_sublimation);
  calc_tdust_1d(tdust, tgas, nh, gasgr_tdust, mygisrf, myisrf, itmask_metal,
                trad, buf_len, kptot, idx_range, calculator);
}

int Solver::num_scratch_buf_elem_Tdust(
    int nelem, const chemistry_data_storage& my_rates) const noexcept {
  int top_level_scratch_sz = 3 * nelem;
  return n_tdust_gasgr_scratch_buf_elem(nelem) + top_level_scratch_sz;
}

bool Solver::calc_target_Tdust(
    int Tdust_id, double* Tdust, const double* tgas, const double* metallicity,
    const double* nH, const gr_mask_type* itmask,
    const InternalGrUnits& internalu, const chemistry_data& my_chemistry,
    const chemistry_data_storage& my_rates, const grackle_field_data& my_fields,
    SpeciesMultiView<const gr_float> sp_densities, const IndexRange& idx_range,
    const LnTLinInterpBuf& logTlininterp_buf, double* scratch_ptr) const {
  if (Tdust_id != 0) {
    return false;
  }

  int buf_len = my_fields.grid_dimension[0];
  double* dust2gas = scratch_ptr;
  scratch_ptr += buf_len;
  double* myisrf = scratch_ptr;
  scratch_ptr += buf_len;
  double* gasgr = scratch_ptr;
  scratch_ptr += buf_len;
  double* inner_scratch_buf = scratch_ptr;

  fill_dust2gas_passive(metallicity, itmask, my_chemistry, my_fields, idx_range,
                        dust2gas);
  fill_isrf_buf(my_chemistry, my_fields, idx_range, myisrf);
  calc_tdust_gasgr(Tdust, tgas, metallicity, dust2gas, nH, itmask, buf_len,
                   internalu, gasgr, myisrf, &my_chemistry, &my_rates,
                   idx_range, logTlininterp_buf, inner_scratch_buf);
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

  const double logTdust_start = std::log(my_chemistry->DustTemperatureStart);
  const double logTdust_end = std::log(my_chemistry->DustTemperatureEnd);
  // construct a view the h2dust interpolation table
  FortranView<double**> h2dusta(my_rates->h2dust,
                                my_chemistry->NumberOfTemperatureBins,
                                my_chemistry->NumberOfDustTemperatureBins);

  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask_metal[i] != MASK_FALSE) {
      // Assume dust melts at Tdust > DustTemperatureEnd, in the context of
      // computing the H2 formation rate
      //
      // important: at the time of writing, when using a generic dust
      // density field (i.e. my_chemistry->use_dust_density_field == 1),
      // we don't mutate that density field. This contrasts with Grackle's
      // behavior when tracking dust species fields.
      if (tdust(0, i) > my_chemistry->DustTemperatureEnd) {
        h2dust[i] = tiny8;
      } else {
        // Get log dust temperature

        double logTdust =
            fclamp(std::log(tdust(0, i)), logTdust_start, logTdust_end);

        // Find index into table and precompute interpolation values

        long long d_indixe = clamp(
            (long long)((logTdust - logTdust_start) / dlogTdust) + 1LL, 1LL,
            (long long)(my_chemistry->NumberOfDustTemperatureBins) - 1LL);
        double d_t1 = (logTdust_start + (d_indixe - 1) * dlogTdust);
        double d_t2 = (logTdust_start + d_indixe * dlogTdust);
        double d_tdef = (logTdust - d_t1) / (d_t2 - d_t1);

        // Get rate from 2D interpolation

        double dusti1 =
            h2dusta(logTlininterp_buf.indixe[i] - 1, d_indixe - 1) +
            (h2dusta(logTlininterp_buf.indixe[i], d_indixe - 1) -
             h2dusta(logTlininterp_buf.indixe[i] - 1, d_indixe - 1)) *
                logTlininterp_buf.tdef[i];
        double dusti2 = h2dusta(logTlininterp_buf.indixe[i] - 1, d_indixe) +
                        (h2dusta(logTlininterp_buf.indixe[i], d_indixe) -
                         h2dusta(logTlininterp_buf.indixe[i] - 1, d_indixe)) *
                            logTlininterp_buf.tdef[i];
        h2dust[i] = dusti1 + (dusti2 - dusti1) * d_tdef;

        // Multiply by dust to gas ratio

        h2dust[i] = h2dust[i] * dust2gas[i];
      }
    }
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
  const double dom = internalu_calc_dom_(internalu);
  const double dom_inv = 1. / dom;

  // holds values of the interstellar radiation field
  std::vector<double> myisrf(my_fields->grid_dimension[0]);
  fill_isrf_buf(*my_chemistry, *my_fields, idx_range, myisrf.data());

  FortranView<gr_float***> d(my_fields->density, my_fields->grid_dimension[0],
                             my_fields->grid_dimension[1],
                             my_fields->grid_dimension[2]);

  // 1d array of Hydrogen number densities
  // TODO(gold-standard): get rid of this buffer
  // -> accessing this buffer vs recomputing the value each time has a very
  //    small impact on rruntime
  // -> Getting rid of the buffer reduces cache complexity and simplifies logic
  //    (in fact, its plausible that getting rid of this could speed things up)
  std::vector<double> nH(my_fields->grid_dimension[0]);
  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask[i] != MASK_FALSE) {
      nH[i] = rhoH[i] * dom;
    }
  }

  // holds the gas/dust heat transfer rates
  std::vector<double> gasgr(my_fields->grid_dimension[0]);

  // the use `itmask` over `itmask_metal` is currently required by
  // Photo-electric heating
  fill_dust2gas_passive(metallicity, itmask, *my_chemistry, *my_fields,
                        idx_range, dust2gas);

  // compute dust temperature and cooling due to dust
  int buf_len = tdust.extent(1);
  int scratch_size = n_tdust_gasgr_scratch_buf_elem(buf_len);
  std::vector<double> scratch_buf(scratch_size);
  calc_tdust_gasgr(tdust.contig1d_ptr(0), tgas, metallicity, dust2gas,
                   nH.data(), itmask_metal, buf_len, internalu, gasgr.data(),
                   myisrf.data(), my_chemistry, my_rates, idx_range,
                   logTlininterp_buf, scratch_buf.data());

  // this is the place where we would add dust opacity to alpha_continuum,
  // the continuum linear absorption coefficient
  // -> we explicitly don't add opacity in this solver. When Gen Chiaki was
  //    initially added the ability to add dust opacity for his
  //    multi-grain-species he added a comment regarding this mode:
  //    "dust opacity is overestimated at Td > 50 K. We better not include
  //    dust opacity."
  // -> if we do decide to add dust opacity to alpha_continuum in the future,
  //    we should be sure to double-check whether the opacity needs to be
  //    multiplied by the gas mass density or dust mass density

  // declare unused dummy variables
  GrainSpeciesCollection grain_sigma_per_gas_mass;
  GrainSpeciesCollection gas_grainsp_heatrate;

  // add edot contributions
  if (edot != nullptr) {
    // in the near future, we're probably going to hoist the relevant loop
    // out of the following function and place it right here
    // -> the following line suppresses a false positive warning pertaining to
    //    gas_grainsp_heatrate that arises because clang-tidy/gcc can't infer
    //    that my_chemistry->dust_chemistry == 1
    GR_INTERNAL_REQUIRE(my_chemistry->dust_chemistry == 1, "sanity check");
    dust_gas_edot::update_edot_dust_cooling_rate(
        edot, tgas, tdust, dust2gas, rhoH, itmask_metal, my_chemistry,
        idx_range, d, gasgr.data(), gas_grainsp_heatrate);

    dust_gas_edot::update_edot_dustsp_indepenent_rates(
        edot, dust2gas, tgas, rhoH, nelec_times_mH, itmask, my_chemistry,
        my_rates, idx_range, logTlininterp_buf, dom_inv, myisrf.data());
  }

  // try to compute chemical reaction rates (namely H2-formation on dust)
  if (rxn_rate_buf != nullptr) {
    lookup_dust_rxn_rates1d(idx_range, tdust, dust2gas, dom, itmask_metal,
                            my_chemistry, my_rates, my_fields, sp_densities,
                            logTlininterp_buf, *rxn_rate_buf,
                            grain_sigma_per_gas_mass);
  }
}

}  // namespace dust::passive
}  // namespace GRIMPL_NAMESPACE_DECL