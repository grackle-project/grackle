//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Implements the cool_multi_time function
///
//===----------------------------------------------------------------------===//

// This file was initially generated automatically during conversion of the
// cool_multi_time_g function from FORTRAN to C++

#include <vector>

#include "cool/cool1d_multi.hpp"
#include "cool_multi_time.hpp"
#include "field_adaptor.hpp"
#include "gas_props.hpp"
#include "grackle.h"
#include "support/index_helper.hpp"
#include "internal_units.hpp"
#include "internal_types.hpp"
#include "lnT_prep.hpp"
#include "mask.hpp"
#include "opaque_storage.hpp"
#include "radiative/photo_rate_storage.hpp"
#include "scale_fields.hpp"
#include "support/config.hpp"

namespace GRIMPL_NAMESPACE_DECL {

void cool_multi_time(
  gr_float* cooltime_data_, InternalGrUnits internalu,
  chemistry_data* my_chemistry, chemistry_data_storage* my_rates,
  grackle_field_data* my_fields, const PhotoRateStorage& my_uvb_rates
)
{
  const IndexHelper idx_helper = build_index_helper_(my_fields);



  OMP_PRAGMA("omp parallel")
  {
    // each OMP thread separately initializes/allocates variables defined in
    // the current scope and then enters the for-loop

    FieldAdaptorManager field_adaptor_mgr(
        my_fields, my_rates->opaque_storage->sp_kind_map);

    FortranView<gr_float***> cooltime(cooltime_data_, my_fields->grid_dimension[0], my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

    GrainSpeciesCollection grain_temperatures =
      new_GrainSpeciesCollection(my_fields->grid_dimension[0]);

    LnTLinInterpBuf logTlininterp_buf =
      new_LnTLinInterpBuf(my_fields->grid_dimension[0]);
 
    CoolHeatScratchBuf coolingheating_buf =
      new_CoolHeatScratchBuf(my_fields->grid_dimension[0]);

    // the following variables aren't embedded because they are structs or are
    // used in a number of different internal routines. Sorting these into
    // additional structs (or leaving them free-standing) will become more
    // obvious as we transcribe more routines.

    std::vector<double> tgas(my_fields->grid_dimension[0]);
    std::vector<double> mmw(my_fields->grid_dimension[0]);
    std::vector<double> metallicity(my_fields->grid_dimension[0]);
    std::vector<double> dust2gas(my_fields->grid_dimension[0]);
    std::vector<double> rhoH(my_fields->grid_dimension[0]);
    std::vector<double> nelec_times_mH(my_fields->grid_dimension[0]);
    std::vector<double> edot(my_fields->grid_dimension[0]);
    std::vector<double> alpha_continuum(my_fields->grid_dimension[0]);

    // allocate the buffer that holds the computed dust temperatures
    int n_dust_temps = my_rates->opaque_storage->dust_solver.n_dust_temps();
    std::vector<double> tdust_(n_dust_temps * my_fields->grid_dimension[0]);
    View<double**> tdust;
    if (n_dust_temps > 0) {
      tdust = View<double**>(tdust_.data(), n_dust_temps,
                             my_fields->grid_dimension[0]);
    }

    // Iteration mask for multi_cool
    std::vector<gr_mask_type> itmask(my_fields->grid_dimension[0]);
    std::vector<gr_mask_type> itmask_metal(my_fields->grid_dimension[0]);

    // create views of density and internal energy fields to support 3D access
    FortranView<gr_float***> d(my_fields->density,
                                       my_fields->grid_dimension[0],
                                       my_fields->grid_dimension[1],
                                       my_fields->grid_dimension[2]);
    FortranView<gr_float***> specific_eint(
        my_fields->internal_energy, my_fields->grid_dimension[0],
        my_fields->grid_dimension[1], my_fields->grid_dimension[2]);


    // The following for-loop is a flattened loop over every k,j combination.
    // OpenMP divides this loop between all threads. Within the loop, we
    // complete calculations for the constructed index-range construct
    // (an index range corresponds to an "i-slice")
    OMP_PRAGMA("omp for")
    for (int t = 0; t < idx_helper.outer_ind_size; t++) {
      const IndexRange idx_range = make_idx_range_(t, &idx_helper);
      const int k = idx_range.k; // use 0-based index
      const int j = idx_range.j; // use 0-based index

      SpeciesMultiView<gr_float> species_densities
          = field_adaptor_mgr.get_species_data(idx_range);

      // Convert densities from comoving to 'proper'
      if (internalu.extfields_in_comoving == 1)  {
        gr_float factor = (gr_float)(std::pow(internalu.a_value,(-3)) );
        scale_fields(factor, idx_range, my_chemistry, my_fields,
                     species_densities, my_rates);
      }

      for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
        itmask[i] = MASK_TRUE;
      }

      // compute gas properties (tgas, mmw, rhoH, metallicity, nelec_times_mH)
      // and fill up logTlinterp_buf
      extended_gas_props(tgas.data(), mmw.data(), rhoH.data(),
                         metallicity.data(), nelec_times_mH.data(),
                         logTlininterp_buf, itmask.data(),
                         my_chemistry, &my_rates->cloudy_primordial,
                         my_fields, internalu, idx_range, nullptr);

      // Adjust itmask based on Tfloor and fill itmask_metal
      mask::adjust_from_Tfloor(itmask.data(), tgas.data(), idx_range,
                               my_chemistry, my_fields);
      mask::fill_itmask_metal(itmask_metal.data(), itmask.data(),
                              metallicity.data(), idx_range,
                              my_chemistry);

      // Initialize edot (and alpha_continuum)
      // -> we're setting edot to tiny_fortran_val to avoid a divide-by-zero
      //    when Tfloor is relevant. The more robust solution is explicitly
      //    avoid dividing by zero when computing cooltime
      for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
        edot[i] = (itmask[i] == MASK_FALSE) ? tiny_fortran_val : 0.0;
        alpha_continuum[i] = 0.0;  // <- this is redundant (its already 0)
      }

      // now, handle specifics of our dust model. This includes:
      // - computing Tdust (tdust or grain_temperatures may be filled)
      // - computing dust2gas (for some dust models)
      // - add contributions to alpha_continuum (for some dust models)
      // - add contributions to edot from dust
      // (we skip calculation of reaction rates)
      my_rates->opaque_storage->dust_solver.calc_Tdust_and_chem_contrib(
          edot.data(), alpha_continuum.data(), nullptr, dust2gas.data(),
          tdust, tgas.data(), rhoH.data(),
          nelec_times_mH.data(), metallicity.data(), itmask.data(),
          itmask_metal.data(), my_chemistry, my_rates, my_fields,
          species_densities, internalu, idx_range, logTlininterp_buf);

      // compute edot
      cool1d_multi(
          edot.data(), alpha_continuum.data(), tgas.data(), mmw.data(),
          metallicity.data(), rhoH.data(), nelec_times_mH.data(), itmask.data(),
          itmask_metal.data(), my_chemistry, my_rates, my_fields,
          species_densities, my_uvb_rates, internalu, idx_range,
          logTlininterp_buf, coolingheating_buf);

      // Compute the cooling time on the slice
      //   (the gamma used here is the same as used to calculate the pressure
      //    in cool1d_multi_g)

      for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
        // todo: directly compute energy density (may break gold standard)
        double p = GRIMPL_NS::calc_pressure(my_chemistry->Gamma,
                                            d(i, j, k),
                                            specific_eint(i, j, k));
        double energy = std::fmax(p/(my_chemistry->Gamma-1.),
                                  tiny_fortran_val);
        cooltime(i,j,k) = (gr_float)(energy/edot[i]);
      }

      // Convert densities back to comoving from 'proper'
      if (internalu.extfields_in_comoving == 1)  {
        gr_float factor = (gr_float)(std::pow(internalu.a_value,3) );
        scale_fields(factor, idx_range, my_chemistry, my_fields,
                     species_densities, my_rates);
      }

    }

    // cleanup temporaries
    drop_GrainSpeciesCollection(&grain_temperatures);
    drop_LnTLinInterpBuf(&logTlininterp_buf);
    drop_CoolHeatScratchBuf(&coolingheating_buf);

  }  // OMP_PRAGMA("omp parallel")


  return;
}

}  // namespace GRIMPL_NAMESPACE_DECL
