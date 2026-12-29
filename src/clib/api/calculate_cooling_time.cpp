/***********************************************************************
/
/ Calculate cooling time field
/
/
/ Copyright (c) 2013, Enzo/Grackle Development Team.
/
/ Distributed under the terms of the Enzo Public Licence.
/
/ The full license is in the file LICENSE, distributed with this 
/ software.
************************************************************************/

#include <algorithm>
#include <cstdio>
#include "grackle.h"
#include "cool_multi_time.hpp"
#include "internal_units.hpp"
#include "radiative/photo_rate_storage.hpp"
#include "radiative/update_UVbackground_rates.hpp"

extern "C" int local_calculate_cooling_time(chemistry_data *my_chemistry,
                                            chemistry_data_storage *my_rates,
                                            code_units *my_units,
                                            grackle_field_data *my_fields,
                                            gr_float *cooling_time)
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

  /* The cooling routines construct 3D views, but callers only supply
   * grid_rank dimensions. Give each missing axis an extent of one. */
  int dimensions[3] = {1, 1, 1};
  grackle_field_data padded_fields;
  if (my_fields->grid_rank < 3) {
    std::copy_n(my_fields->grid_dimension, my_fields->grid_rank, dimensions);
    padded_fields = *my_fields;
    padded_fields.grid_dimension = dimensions;
    my_fields = &padded_fields;
  }

  /* Solve cooling equations. */
  GRIMPL_NS::cool_multi_time(
    cooling_time, internalu, my_chemistry, my_rates,
    my_fields, my_uvb_rates
  );
 
  return GR_SUCCESS;
}

extern "C" int calculate_cooling_time(code_units *my_units,
                                      grackle_field_data *my_fields,
                                      gr_float *cooling_time)
{
  if (local_calculate_cooling_time(grackle_data, &grackle_rates, my_units,
                                   my_fields, cooling_time) != GR_SUCCESS) {
    std::fprintf(stderr, "Error in local_calculate_cooling_time.\n");
    return GR_FAIL;
  }
  return GR_SUCCESS;
}
