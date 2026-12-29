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

namespace {

struct Context_ {
  int Tdust_id;
  bool is_v1;
  const char* api_fn_name;
};

}  // anonymous namespace

/// Calculate dust heat balance to get the dust temperature.
///
/// @par History
/// written by: Britton Smith July 2011
int calc_tdust_3d(gr_float* dust_temp_data_, const chemistry_data* my_chemistry,
                  const chemistry_data_storage* my_rates,
                  const code_units* my_units, grackle_field_data* my_fields,
                  Context_ ctx) {
  if (!my_chemistry->use_grackle) {
    return GR_SUCCESS;
  }

  const DustSolver& dust_solver = my_rates->opaque_storage->dust_solver;

  auto [Tdust_id, is_v1, api_fn_name] = ctx;

  // check validity of arguments
  {
    int dc = my_chemistry->dust_chemistry;
    if (dc < 0 || dc > 2) {
      // it shouldn't even be possible to initialize my_rates in this scenario,
      // (but we'll check it to be safe)
      std::fprintf(stderr, "err in %s: dust_chemistry=%d isn't supported\n",
                   api_fn_name, dc);
    } else if (is_v1) {
      // VERSION 1 ARG CHECKING
      // ----------------------
      if (my_chemistry->dust_chemistry == 0) {
        return GR_SUCCESS;
      } else if (my_chemistry->dust_chemistry != 1) {
        std::fprintf(
            stderr,
            "err in %s: v1 api ONLY supports dust_chemistry vals of 0 or 1\n",
            api_fn_name);
        return GR_FAIL;
      } else {
        Tdust_id = 0;
      }
    } else {
      // VERSION 2 ARG CHECKING
      // ----------------------

      if (my_chemistry->dust_chemistry == 0) {
        // It's not obvious how best to handle this case dust_chemistry == 0.
        //
        // There are 2 schools of thought:
        // 1. Report an error (what we currently do). This is consistent with
        //    our practice of reporting an error if the caller provides an
        //    invalid Tdust_id (any Tdust_id is invalid for dust_chemistry == 0)
        // 2. Report success for consistency with behavior of version 1
        std::fprintf(stderr,
                     "err in %s: v2 api doesn't support dust_chemistry=0",
                     api_fn_name);
        return GR_FAIL;
      } else if (Tdust_id < 0 || Tdust_id >= dust_solver.n_dust_temps()) {
        std::fprintf(stderr,
                     "err in %s: invalid Tdust_id (%d). It should satisfy "
                     "0 <= Tdust_id < %d for current configuration.\n",
                     api_fn_name, Tdust_id, dust_solver.n_dust_temps());
        return GR_FAIL;
      }
    }
  }

  GRIMPL_NS::InternalGrUnits internalu = GRIMPL_NS::new_internalu_(my_units);
  const DensityUnitKind du_kind = (internalu.extfields_in_comoving == 1)
                                      ? DensityUnitKind::COMOVING
                                      : DensityUnitKind::PROPER;

  // Loop over zones, and do an entire i-column in one go
  const IndexHelper idx_helper = build_index_helper_(my_fields);

  OMP_PRAGMA("omp parallel") {
    // each OMP thread separately initializes/allocates variables defined in
    // the current scope and then enters the for-loop

    FieldAdaptorManager field_adaptor_mgr(
        my_fields, my_rates->opaque_storage->sp_kind_map);

    FortranView<gr_float***> Tdust_out(
        dust_temp_data_, my_fields->grid_dimension[0],
        my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

    // buffers that store values computed within an index-range
    std::vector<double> metallicity(my_fields->grid_dimension[0]);
    std::vector<double> tgas(my_fields->grid_dimension[0]);
    std::vector<double> dummy_mmw(my_fields->grid_dimension[0]);
    std::vector<double> rhoH(my_fields->grid_dimension[0]);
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

      SpeciesMultiView<gr_float> sp_densities =
          field_adaptor_mgr.get_species_data(idx_range);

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

      extended_gas_props(tgas.data(), dummy_mmw.data(), rhoH.data(),
                         metallicity.data(), dummy_nelec_times_mH.data(),
                         logTlininterp_buf, itmask.data(), my_chemistry,
                         &my_rates->cloudy_primordial, my_fields, internalu,
                         idx_range, nullptr, du_kind);

      // Convert densities to 'proper' from comoving
      // -> we do this **AFTER** computing extended gas props because we're
      //    **ONLY** converting a subset of density fields. In some places,
      //    (namely the metallicity calculation) this poses a problem the
      //    extended gas prop calculation
      if (internalu.extfields_in_comoving == 1) {
        gr_float factor =
            (gr_float)(1.0) / (gr_float)std::pow(internalu.a_value, 3);
        scale_fields_dust(factor, idx_range, my_chemistry, my_fields,
                          sp_densities, my_rates);

        for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
          if (itmask[i] != MASK_FALSE) {
            rhoH[i] *= factor;
          }
        }
      } else {
        // we do this for historical consistency...
        // -> I'm not convinced this is correct
        double factor = (internalu.urho / constants::mH_grflt) /
                        internalu_calc_dom_(internalu);
        for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
          if (itmask[i] != MASK_FALSE) {
            rhoH[i] *= factor;
          }
        }
      }

      mask::fill_itmask_metal(itmask_metal.data(), itmask.data(),
                              metallicity.data(), idx_range, my_chemistry);

      // compute dust temperatures in the index-range
      dust_solver.calc_target_Tdust(
          Tdust_id, tdust.data(), tgas.data(), metallicity.data(), rhoH.data(),
          itmask_metal.data(), internalu, *my_chemistry, *my_rates, *my_fields,
          sp_densities, idx_range, logTlininterp_buf, scratch_buf.data());

      // copy the computed values to the output buffer
      for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
        if (itmask_metal[i] != MASK_FALSE) {
          Tdust_out(i, j, k) = tdust[i];
        }
      }

      // Convert densities back to comoving from 'proper'
      if (internalu.extfields_in_comoving == 1) {
        gr_float factor = (gr_float)std::pow(internalu.a_value, 3);
        scale_fields_dust(factor, idx_range, my_chemistry, my_fields,
                          sp_densities, my_rates);
      }
    }
  }  // OMP_PRAGMA("omp parallel")

  return GR_SUCCESS;
}

}  // namespace GRIMPL_NAMESPACE_DECL

extern "C" int local_calculate_dust_temperature1(
    chemistry_data* my_chemistry, chemistry_data_storage* my_rates,
    code_units* my_units, grackle_field_data* my_fields,
    gr_float* dust_temperature) {
  return GRIMPL_NS::calc_tdust_3d(
      dust_temperature, my_chemistry, my_rates, my_units, my_fields,
      GRIMPL_NS::Context_{-1, true, "local_calculate_dust_temperature1"});
}

extern "C" int calculate_dust_temperature1(code_units* my_units,
                                           grackle_field_data* my_fields,
                                           gr_float* dust_temperature) {
  return GRIMPL_NS::calc_tdust_3d(
      dust_temperature, grackle_data, &grackle_rates, my_units, my_fields,
      GRIMPL_NS::Context_{-1, true, "calculate_dust_temperature1"});
}

extern "C" int local_calculate_dust_temperature2(
    chemistry_data* my_chemistry, chemistry_data_storage* my_rates,
    code_units* my_units, grackle_field_data* my_fields,
    gr_float* dust_temperature, int Tdust_id) {
  return GRIMPL_NS::calc_tdust_3d(
      dust_temperature, my_chemistry, my_rates, my_units, my_fields,
      GRIMPL_NS::Context_{Tdust_id, false,
                          "local_calculate_dust_temperature2"});
}

extern "C" int calculate_dust_temperature2(code_units* my_units,
                                           grackle_field_data* my_fields,
                                           gr_float* dust_temperature,
                                           int Tdust_id) {
  return GRIMPL_NS::calc_tdust_3d(
      dust_temperature, grackle_data, &grackle_rates, my_units, my_fields,
      GRIMPL_NS::Context_{Tdust_id, false, "calculate_dust_temperature2"});
}