/***********************************************************************
/
/ Calculate dust temperature field
/
/
/ Copyright (c) Grackle Development Team. All rights reserved.
/
/ Distributed under the terms of the Enzo Public Licence.
/
/ The full license is in the file LICENSE, distributed with this 
/ software.
************************************************************************/

#include <cstdio>
#include <vector>

#include "LUT.hpp"
#include "dust/solver.hpp"
#include "field_adaptor.hpp"
#include "gas_props.hpp"
#include "grackle.h"
#include "internal_units.hpp"
#include "opaque_storage.hpp"
#include "phys_constants.hpp"
#include "support/index_helper.hpp"
#include "lnT_prep.hpp"
#include "mask.hpp"
#include "scale_fields.hpp"
#include "support/View.hpp"
#include "support/status_reporting.hpp"

namespace GRIMPL_NAMESPACE_DECL {

/// Calculate dust heat balance to get the dust temperature.
///
/// @par History
/// written by: Britton Smith July 2011
void calc_tdust_3d(
  gr_float* dust_temp_data_,
  chemistry_data* my_chemistry, chemistry_data_storage* my_rates,
  grackle_field_data* my_fields, InternalGrUnits internalu
)
{

  const DensityUnitKind du_kind = (internalu.extfields_in_comoving == 1) ?
    DensityUnitKind::COMOVING : DensityUnitKind::PROPER;

  const double mh_local_var = constants::mH_grflt;

  // Loop over zones, and do an entire i-column in one go
  const IndexHelper idx_helper = build_index_helper_(my_fields);

  const DustSolver& dust_solver = my_rates->opaque_storage->dust_solver;

  const int n_dust_temps = dust_solver.n_dust_temps();
  if (n_dust_temps < 1) {
    GR_INTERNAL_ERROR("PROGRAMMING ERROR: this shouldn't be reachable!");
  } else if (n_dust_temps > DustSpLUT::NUM_ENTRIES) {
    GR_INTERNAL_ERROR("PROGRAMMING ERROR: there's an issue (or dust models "
                      "were changed & the function must be updated)");
  }

  // in the near future, we are going to refactor this function to ONLY
  // calculate a single kind of dust temperature.

  gr_float* Td_ptrs[DustSpLUT::NUM_ENTRIES];
  for (int tdust_id = 0; tdust_id < n_dust_temps; tdust_id++) {
    Td_ptrs[tdust_id] = nullptr;
  }

  if (my_chemistry->dust_chemistry == 2) {
    int expected_count = 0;
    if (my_chemistry->dust_species > 0)  {
      expected_count += 2;
      static_assert(DustSpLUT::MgSiO3_dust == 0 && DustSpLUT::AC_dust == 1);
      Td_ptrs[DustSpLUT::MgSiO3_dust] = my_fields->MgSiO3_dust_temperature;
      Td_ptrs[DustSpLUT::AC_dust] = my_fields->AC_dust_temperature;
    }
    if (my_chemistry->dust_species > 1)  {
      expected_count += 8;
      static_assert(DustSpLUT::SiM_dust == 2 && DustSpLUT::FeM_dust == 3);
      Td_ptrs[DustSpLUT::SiM_dust] = my_fields->SiM_dust_temperature;
      Td_ptrs[DustSpLUT::FeM_dust] = my_fields->FeM_dust_temperature;
      Td_ptrs[DustSpLUT::Mg2SiO4_dust] = my_fields->Mg2SiO4_dust_temperature;
      Td_ptrs[DustSpLUT::Fe3O4_dust] = my_fields->Fe3O4_dust_temperature;
      Td_ptrs[DustSpLUT::SiO2_dust] = my_fields->SiO2_dust_temperature;
      Td_ptrs[DustSpLUT::MgO_dust] = my_fields->MgO_dust_temperature;
      Td_ptrs[DustSpLUT::FeS_dust] = my_fields->FeS_dust_temperature;
      Td_ptrs[DustSpLUT::Al2O3_dust] = my_fields->Al2O3_dust_temperature;
    }
    if (my_chemistry->dust_species > 2)  {
      expected_count += 3;
      Td_ptrs[DustSpLUT::ref_org_dust] = my_fields->ref_org_dust_temperature;
      Td_ptrs[DustSpLUT::vol_org_dust] = my_fields->vol_org_dust_temperature;
      Td_ptrs[DustSpLUT::H2O_ice_dust] = my_fields->H2O_ice_dust_temperature;
    }
    GR_INTERNAL_REQUIRE(n_dust_temps == expected_count && n_dust_temps > 0,
                        "sanity check failed");
  } else if (n_dust_temps == 1) {
    Td_ptrs[0] = dust_temp_data_;
    GR_INTERNAL_REQUIRE(n_dust_temps == 1, "sanity check failed");
  } else {
    GR_INTERNAL_ERROR("PROGRAMMING ERROR: unexpected situation");
  }

  // this is put in place to suppress a linter warning
  for (int tdust_id = 0; tdust_id < n_dust_temps; tdust_id++) {
    GR_INTERNAL_REQUIRE(Td_ptrs[tdust_id] != nullptr, "sanity check failed");
  }

  OMP_PRAGMA("omp parallel")
  {
    // each OMP thread separately initializes/allocates variables defined in
    // the current scope and then enters the for-loop

    FieldAdaptorManager field_adaptor_mgr(
        my_fields, my_rates->opaque_storage->sp_kind_map);

    FortranView<gr_float***> d(my_fields->density, my_fields->grid_dimension[0], my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
    FortranView<gr_float***> HI(my_fields->HI_density, my_fields->grid_dimension[0], my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
    FortranView<gr_float***> HII(my_fields->HII_density, my_fields->grid_dimension[0], my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
    FortranView<gr_float***> H2I(my_fields->H2I_density, my_fields->grid_dimension[0], my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
    FortranView<gr_float***> H2II(my_fields->H2II_density, my_fields->grid_dimension[0], my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

    FortranView<gr_float***> tdust_out_views[DustSpLUT::NUM_ENTRIES];
    for (int tdust_id = 0; tdust_id < n_dust_temps; tdust_id++) {
      tdust_out_views[tdust_id] = FortranView<gr_float***>(
          Td_ptrs[tdust_id], my_fields->grid_dimension[0],
          my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
    }

    // buffers that store values computed within an index-range
    std::vector<double> metallicity(my_fields->grid_dimension[0]);
    std::vector<double> tgas(my_fields->grid_dimension[0]);
    std::vector<double> nh(my_fields->grid_dimension[0]);
    std::vector<double> dummy_mmw(my_fields->grid_dimension[0]);
    std::vector<double> dummy_rhoH(my_fields->grid_dimension[0]);
    std::vector<double> dummy_nelec_times_mH(my_fields->grid_dimension[0]);
    std::vector<gr_mask_type> itmask(my_fields->grid_dimension[0]);
    std::vector<gr_mask_type> itmask_metal(my_fields->grid_dimension[0]);

    // allocate scratch buffer use within DustSolver::calc_target_Tdust
    int scratch_sz = dust_solver.num_scratch_buf_elem_Tdust(
        my_fields->grid_dimension[0], *my_rates);
    std::vector<double> scratch_buf(scratch_sz);

    // allocate the buffer that holds the computed dust temperatures
    std::vector<double> tdust(my_fields->grid_dimension[0]);

    LnTLinInterpBuf logTlininterp_buf =
      new_LnTLinInterpBuf(my_fields->grid_dimension[0]);

    // The following for-loop is a flattened loop over every k,j combination.
    // OpenMP divides this loop between all threads. Within the loop, we
    // complete calculations for the constructed index-range construct
    // (an index range corresponds to an "i-slice")
    OMP_PRAGMA("omp for schedule(runtime)")
    for (int t = 0; t < idx_helper.outer_ind_size; t++) {
      // construct an index-range corresponding to "i-slice"
      const IndexRange idx_range = make_idx_range_(t, &idx_helper);
      const int k = idx_range.k;
      const int j = idx_range.j;

      SpeciesMultiView<gr_float> sp_densities
          = field_adaptor_mgr.get_species_data(idx_range);

      // compute gas properties (tgas and metallicity) & fill up logTlinterp_buf
      // - compared to earlier iterations of this code path:
      //   - this computes/records a few unneeded quantities
      //   - it saves an allocation of a temporary temperature buffer the size
      //     of a field (this is potentially significant)
      //   - the temperature calculation is FAR more consistent with the
      //     calculation during the normal chemistry/cooling solve
      // - we can always introduce more optimized logic later that bypasses the
      //   unnecessary work (i.e. calculating nelec_times_mH)
      for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
        itmask[i] = MASK_TRUE;
      }

      extended_gas_props(tgas.data(), dummy_mmw.data(), dummy_rhoH.data(),
                         metallicity.data(), dummy_nelec_times_mH.data(),
                         logTlininterp_buf, itmask.data(),
                         my_chemistry, &my_rates->cloudy_primordial,
                         my_fields, internalu, idx_range, nullptr, du_kind);

      // Convert densities to 'proper' from comoving
      // -> we do this **AFTER** computing extended gas props because we're
      //    **ONLY** converting a subset of density fields. In some places,
      //    (namely the metallicity calculation) this poses a problem the
      //    extended gas prop calculation
      if (internalu.extfields_in_comoving == 1)  {
        gr_float factor = (gr_float)(1.0)/(gr_float)std::pow(internalu.a_value,3);
        scale_fields_dust(factor, idx_range, my_chemistry, my_fields,
                          sp_densities, my_rates); 
      }

      mask::fill_itmask_metal(itmask_metal.data(), itmask.data(),
                              metallicity.data(), idx_range,
                              my_chemistry);

      for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
        if(itmask_metal[i] != MASK_FALSE)  {
          // Compute hydrogen number density
          nh[i] = HI(i,j,k) + HII(i,j,k);
          if (my_chemistry->primordial_chemistry > 1)  {
            nh[i] = nh[i] + H2I(i,j,k) + H2II(i,j,k);
          }

          // We have not converted to proper, so use urho and not dom
          nh[i] = nh[i] * internalu.urho / mh_local_var;
        }
      }

      for (int tdust_id = 0; tdust_id < n_dust_temps; tdust_id++) {
        // compute dust temperatures in the index-range
        dust_solver.calc_target_Tdust(
            tdust_id, tdust.data(), tgas.data(), metallicity.data(), nh.data(),
            itmask_metal.data(), internalu, *my_chemistry, *my_rates,
            *my_fields, sp_densities, idx_range, logTlininterp_buf,
            scratch_buf.data());

        // copy the computed values to the output buffer
        FortranView<gr_float***> tdust_out = tdust_out_views[tdust_id];
        for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
          if (itmask_metal[i] != MASK_FALSE) {
            tdust_out(i,j,k) = tdust[i];
          }
        }
      }


      // Convert densities back to comoving from 'proper'
      if (internalu.extfields_in_comoving == 1)  {
        gr_float factor = (gr_float)std::pow(internalu.a_value,3);
        scale_fields_dust(factor, idx_range, my_chemistry, my_fields,
                          sp_densities, my_rates); 
      }

    }
  }  // OMP_PRAGMA("omp parallel")

  return;
}

}  // namespace GRIMPL_NAMESPACE_DECL

extern "C" int local_calculate_dust_temperature(
    chemistry_data *my_chemistry, chemistry_data_storage *my_rates,
    code_units *my_units, grackle_field_data *my_fields,
    gr_float *dust_temperature)
{

  if (!my_chemistry->use_grackle)
    return GR_SUCCESS;

  if (my_chemistry->dust_chemistry < 1)
    return GR_SUCCESS;

  GRIMPL_NS::InternalGrUnits internalu = GRIMPL_NS::new_internalu_(my_units);

  GRIMPL_NS::calc_tdust_3d(
    dust_temperature, my_chemistry, my_rates,
    my_fields, internalu
  );

  return GR_SUCCESS;
}

extern "C" int calculate_dust_temperature(code_units *my_units,
                                          grackle_field_data *my_fields,
                                          gr_float *dust_temperature)
{
  if (local_calculate_dust_temperature(
          grackle_data, &grackle_rates, my_units,
          my_fields, dust_temperature) != GR_SUCCESS) {
    std::fprintf(stderr, "Error in local_calculate_dust_temperature.\n");
    return GR_FAIL;
  }
  return GR_SUCCESS;
}
