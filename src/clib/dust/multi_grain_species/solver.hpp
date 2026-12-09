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

#ifndef DUST_MULTI_GRAIN_SPECIES_SOLVER_HPP
#define DUST_MULTI_GRAIN_SPECIES_SOLVER_HPP

#include "dust/grain_species_info.hpp"
#include "field_adaptor.hpp"
#include "full_rxn_rate_buf.hpp"
#include "grackle.h"
#include "internal_units.hpp"
#include "lnT_prep.hpp"
#include "support/config.hpp"
#include "support/error.hpp"
#include "support/expected.hpp"
#include "support/index_helper.hpp"
#include "support/View.hpp"

namespace GRIMPL_NAMESPACE_DECL {
namespace dust::multi_grain_species {

/// @brief core solver for chiaki multi-grain-species-solver
///
/// This is a `DustSolverType`. For a more details, see the docstring of
/// @ref DustSolver
class Solver {
  // in the future, we'll probably track additional configuration data

  /// number of dynamically evolved grain species
  int n_dust_species_;

  Solver() = default;  // <- only used by factory method

public:
  /// @brief factory method
  ///
  /// @param my_chemistry holds a number of configuration parameters
  /// @param grain_species_info Should only be provided if we're using the
  ///     Chiaki multi-grain-species dust model
  ///
  /// @note
  /// Passing a pre-built @p grain_species_info feels a little awkward. We
  /// probably want to rethink things in the future (it's not yet obvious what
  /// the best alternate is)
  static Expected<Solver, Error> create(
      const chemistry_data& my_chemistry,
      const GrainSpeciesInfo* grain_species_info);

  // Methods of the DustSolverType Interface
  // ---------------------------------------
  // The source of truth for the interfaces and documentation of these methods
  // can found within the declaration of DustSolver

  bool any_dust_rxn_rates() const noexcept { return true; }
  int n_dust_temps() const noexcept { return n_dust_species_; }

  int num_scratch_buf_elem_Tdust(
      int nelem, const chemistry_data_storage& my_rates) const noexcept;

  bool calc_target_Tdust(int Tdust_id, double* Tdust, const double* tgas,
                         const double* metallicity, const double* nH,
                         const gr_mask_type* itmask,
                         const InternalGrUnits& internalu,
                         const chemistry_data& my_chemistry,
                         const chemistry_data_storage& my_rates,
                         const grackle_field_data& my_fields,
                         SpeciesMultiView<const gr_float> sp_densities,
                         const IndexRange& idx_range,
                         const LnTLinInterpBuf& logTlininterp_buf,
                         double* scratch_ptr) const;

  void lookup_dust_rxn_rates1d(
      IndexRange idx_range, View<const double**> tdust, const double* dust2gas,
      double dom, const gr_mask_type* itmask_metal,
      chemistry_data* my_chemistry, chemistry_data_storage* my_rates,
      grackle_field_data* my_fields,
      SpeciesMultiView<const gr_float> sp_densities,
      LnTLinInterpBuf logTlininterp_buf, FullRxnRateBuf rxn_rate_buf,
      GrainSpeciesCollection grain_sigma_per_gas_mass) const;

  void calc_all_tdust_gasgr_1d(
      const double* tgas, View<double**> tdust, const double* metallicity,
      const double* dust2gas, const double* nh, double* gasgr_tdust,
      const gr_mask_type* itmask_metal, InternalGrUnits internalu,
      double* gasgr, const double* myisrf, double* kptot,
      chemistry_data* my_chemistry, chemistry_data_storage* my_rates,
      const grackle_field_data* my_fields,
      SpeciesMultiView<const gr_float> sp_densities, IndexRange idx_range,
      GrainSpeciesCollection gas_grainsp_heatrate,
      LnTLinInterpBuf logTlininterp_buf,
      GrainSpeciesCollection grain_kappa) const {
    int scratch_sz =
        num_scratch_buf_elem_Tdust(my_fields->grid_dimension[0], *my_rates);
    std::vector<double> scratch_buf(scratch_sz);

    for (int gsp_idx = 0; gsp_idx < n_dust_species_; gsp_idx++) {
      calc_target_Tdust(gsp_idx, tdust.contig1d_ptr(gsp_idx), tgas, metallicity,
                        nh, itmask_metal, internalu, *my_chemistry, *my_rates,
                        *my_fields, sp_densities, idx_range, logTlininterp_buf,
                        scratch_buf.data());
    }
  }

  void calc_Tdust_and_chem_contrib(
      double* edot, double* alpha_continuum, FullRxnRateBuf* rxn_rate_buf,
      double* dust2gas, View<double**> tdust, const double* tgas,
      const double* rhoH, const double* nelec_times_mH,
      const double* metallicity, const gr_mask_type* itmask,
      const gr_mask_type* itmask_metal, chemistry_data* my_chemistry,
      chemistry_data_storage* my_rates, grackle_field_data* my_fields,
      const SpeciesMultiView<const gr_float> sp_densities,
      InternalGrUnits internalu, IndexRange idx_range,
      LnTLinInterpBuf logTlininterp_buf) const;
};

}  // namespace dust::multi_grain_species
}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // DUST_MULTI_GRAIN_SPECIES_SOLVER_HPP