/***********************************************************************
/
/ Solve the chemistry and cooling
/
/
/ Copyright (c) 2013, Enzo/Grackle Development Team.
/
/ Distributed under the terms of the Enzo Public Licence.
/
/ The full license is in the file LICENSE, distributed with this 
/ software.
************************************************************************/

#include <cstddef>
#include <cstdio>
#include <vector>
#include "grackle.h"
#include "h2_shielding_length.hpp"
#include "internal_units.hpp"
#include "radiative/photo_rate_storage.hpp"
#include "radiative/update_UVbackground_rates.hpp"
#include "solve_rate_cool.hpp"

extern "C" int local_solve_chemistry(chemistry_data *my_chemistry,
                                     chemistry_data_storage *my_rates,
                                     code_units *my_units,
                                     grackle_field_data *my_fields,
                                     double dt_value)
{

  /* Return if this doesn't concern us. */

  if (!my_chemistry->use_grackle)
    return GR_SUCCESS;

  // Update UV background rates (if applicable) & copy values into my_uvb_rates
  // -> the default constructor for my_uvb_rates sets each rate to 0
  GRIMPL_NS::PhotoRateStorage my_uvb_rates;

  if (my_chemistry->UVbackground == 1) {
    if (grackle::impl::update_UVbackground_rates(
          my_chemistry, my_rates, &my_uvb_rates, my_units) != GR_SUCCESS) {
      std::fprintf(stderr, "Error in update_UVbackground_rates.\n");
      return GR_FAIL;
    }
  } else {
    my_uvb_rates.update_with_rates_from_storage(*my_rates);
  }

  GRIMPL_NS::InternalGrUnits internalu = GRIMPL_NS::new_internalu_(my_units);

  if (my_chemistry->H2_self_shielding == 1 && my_fields->grid_rank != 3) {
    std::fprintf(stderr,
                 "Error in local_solve_chemistry: H2 self-shielding option 1 "
                 "will only work for 3D Cartesian grids. Use option 2 "
                 "to provide an array of shielding lengths with "
                 "H2_self_shielding_length or option 3 to use the "
                 "local Jeans length.\n");
    return GR_FAIL;
  }

  /* When H2_self_shielding == 1, the shielding length of every zone is
   * computed up front (it depends on the density of neighboring zones) and is
   * stored in a temporary buffer. The solver reads the buffer through the
   * H2_self_shielding_length field, exactly like the lengths that the user
   * supplies when H2_self_shielding == 2.
   * -> the buffer is attached to a shallow copy of my_fields, so that the
   *    struct provided by the caller is never modified */

  std::vector<gr_float> h2_shielding_length;
  grackle_field_data fields_with_h2_length;
  grackle_field_data *solver_fields = my_fields;

  if ((my_chemistry->H2_self_shielding == 1) &&
      (my_chemistry->primordial_chemistry > 1)) {
    if (my_fields->grid_dx <= 0) {
      std::fprintf(stderr,
                   "Error in local_solve_chemistry: H2 self-shielding option 1 "
                   "and primordial chemistry options of 2 or more require that "
                   "grid_dx has a positive value.\n");
      return GR_FAIL;
    }

    const int *dim = my_fields->grid_dimension;
    h2_shielding_length.assign(
      static_cast<std::size_t>(dim[0]) * dim[1] * dim[2], 0.);
    GRIMPL_NS::calc_h2_sobolev_shielding_length(
      my_fields, internalu, h2_shielding_length.data());

    fields_with_h2_length = *my_fields;
    fields_with_h2_length.H2_self_shielding_length = h2_shielding_length.data();
    solver_fields = &fields_with_h2_length;
  }

  /* Call the routine to solve cooling equations. */

  int ierr = grackle::impl::solve_rate_cool(
    dt_value, internalu,
    my_chemistry, my_rates, solver_fields, &my_uvb_rates
  );

  if (ierr != GR_SUCCESS) {
    std::fprintf(stderr, "Error in solve_rate_cool.\n");
  }

  return ierr;

}

extern "C" int solve_chemistry(code_units *my_units,
                               grackle_field_data *my_fields,
                               double dt_value)
{
  if (local_solve_chemistry(grackle_data, &grackle_rates,
                            my_units, my_fields, dt_value) != GR_SUCCESS) {
    std::fprintf(stderr, "Error in local_solve_chemistry.\n");
    return GR_FAIL;
  }
  return GR_SUCCESS;
}
