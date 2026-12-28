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
#include "update_UVbackground_rates.hpp"

extern "C" int local_calculate_cooling_time(chemistry_data *my_chemistry,
                                            chemistry_data_storage *my_rates,
                                            code_units *my_units,
                                            grackle_field_data *my_fields,
                                            gr_float *cooling_time)
{
 
  /* Return if this doesn't concern us. */

  if (!my_chemistry->use_grackle)
    return GR_SUCCESS;

  /* Update UV background rates. */
  photo_rate_storage my_uvb_rates;

  my_uvb_rates.k24 = my_uvb_rates.k25 = my_uvb_rates.k26 =
    my_uvb_rates.k27 = my_uvb_rates.k28 = my_uvb_rates.k29 =
    my_uvb_rates.k30 = my_uvb_rates.k31 =
    my_uvb_rates.kphCI_bg = my_uvb_rates.kphOI_bg =
    my_uvb_rates.kdissCO_bg = my_uvb_rates.kdissOH_bg =
    my_uvb_rates.kdissH2O_bg = my_uvb_rates.piHI =
    my_uvb_rates.piHeI = my_uvb_rates.piHeII = my_uvb_rates.crsHI =
    my_uvb_rates.crsHeI = my_uvb_rates.crsHeII =
    my_uvb_rates.comp_xray = my_uvb_rates.temp_xray = 0.;

  if (my_chemistry->UVbackground == 1) {
    if (grackle::impl::update_UVbackground_rates(
          my_chemistry, my_rates, &my_uvb_rates, my_units) != GR_SUCCESS) {
      std::fprintf(stderr, "Error in update_UVbackground_rates.\n");
      return GR_FAIL;
    }
  }
  else {
    my_uvb_rates.k24       = my_rates->k24;
    my_uvb_rates.k25       = my_rates->k25;
    my_uvb_rates.k26       = my_rates->k26;
    my_uvb_rates.k27       = my_rates->k27;
    my_uvb_rates.k28       = my_rates->k28;
    my_uvb_rates.k29       = my_rates->k29;
    my_uvb_rates.k30       = my_rates->k30;
    my_uvb_rates.k31       = my_rates->k31;
    my_uvb_rates.kphCI_bg  = my_rates->kphCI_bg;
    my_uvb_rates.kphOI_bg  = my_rates->kphOI_bg;
    my_uvb_rates.kdissCO_bg = my_rates->kdissCO_bg;
    my_uvb_rates.kdissOH_bg = my_rates->kdissOH_bg;
    my_uvb_rates.kdissH2O_bg = my_rates->kdissH2O_bg;
    my_uvb_rates.piHI      = my_rates->piHI;
    my_uvb_rates.piHeI     = my_rates->piHeI;
    my_uvb_rates.piHeII    = my_rates->piHeII;
    my_uvb_rates.crsHI     = my_rates->crsHI;
    my_uvb_rates.crsHeI    = my_rates->crsHeI;
    my_uvb_rates.crsHeII   = my_rates->crsHeII;
    my_uvb_rates.comp_xray = my_rates->comp_xray;
    my_uvb_rates.temp_xray = my_rates->temp_xray;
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
