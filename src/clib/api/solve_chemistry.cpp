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

#include <cstdio>
#include "grackle.h"
#include "internal_units.hpp"
#include "radiative/photo_rate_storage.hpp"
#include "radiative/update_UVbackground_rates.hpp"
#include "self_shielding_err_check.hpp"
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

  /* Error checking for H2 shielding approximation */
  if (grackle::impl::self_shielding_err_check(my_chemistry, my_fields,
                                              "local_solve_chemistry")
      != GR_SUCCESS) {
    return GR_FAIL;
  }

  /* Call the routine to solve cooling equations. */

  int ierr = grackle::impl::solve_rate_cool(
    dt_value, internalu,
    my_chemistry, my_rates, my_fields, &my_uvb_rates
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
