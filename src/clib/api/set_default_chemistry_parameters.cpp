/***********************************************************************
/
/ Set default parameter values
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
#include <utility>
#include "grackle.h"
#include "grackle_macros.h"

// NOLINTBEGIN(cppcoreguidelines-avoid-non-const-global-variables)
// set the global variables
int grackle_verbose = FALSE;

chemistry_data *grackle_data = nullptr;
chemistry_data_storage grackle_rates;
// NOLINTEND(cppcoreguidelines-avoid-non-const-global-variables)

extern "C" int local_initialize_chemistry_parameters(chemistry_data *my_chemistry)
{
  if (my_chemistry == nullptr){
    return GR_FAIL;
  }
  // assign the default value to each field of my_chemistry
  #define ENTRY(FIELD, TYPE, DEFAULT_VAL) my_chemistry->FIELD = DEFAULT_VAL;
  #include "grackle_chemistry_data_fields.def"
  #undef ENTRY
  return GR_SUCCESS;
}

extern "C" int set_default_chemistry_parameters(chemistry_data *my_grackle)
{
  grackle_data = my_grackle;
  return local_initialize_chemistry_parameters(my_grackle);
}

extern "C" int gr_initialize_field_data(grackle_field_data *my_fields)
{
  if (my_fields == nullptr) {
    std::fprintf(stderr, "gr_initial_field_data was passed a NULL pointer\n");
    return GR_FAIL;
  }

  my_fields->grid_rank = -1;
  my_fields->grid_dimension = nullptr;
  my_fields->grid_start = nullptr;
  my_fields->grid_end = nullptr;
  my_fields->grid_dx = -1.0;

  // below, we use X-Macros to modify all members of my_fields, which are used
  // to hold datafields, to have values of NULL

  // part 1: modify species-field members that grackle can evolve

  #define ENTRY_SINGLE(SP_NAME) my_fields->SP_NAME ## _density = nullptr;
  #define ENTRY_AGGREGATED(NAME) /* ... */
  #define ENTRY(NAME, DUMMY_ARG, FLAVOR) ENTRY_##FLAVOR(NAME)
  #include "field_data_evolved_species.def"
  #undef ENTRY_SINGLE
  #undef ENTRY_AGGREGATED
  #undef ENTRY

  // part 2: modify all other field members
  #define ENTRY(MEMBER_NAME) my_fields->MEMBER_NAME = nullptr;
  #include "field_data_misc_fdatamembers.def"
  #undef ENTRY

  // Part 3: modify aggregated field slots
  std::pair<gr_float**, int> pairs[] = {
    {my_fields->dyn_metalsp_density, GRIMPL_MAX_DYN_METALSP},
    {my_fields->dyn_dustsp_density, GRIMPL_MAX_DYN_DUSTSP},
    {my_fields->inject_pathway_metal_density, GRIMPL_MAX_INJ_PATHWAYS},
    {my_fields->radiative_rxn_rates, GRIMPL_MAX_EXT_RAD_RXN_RATES}
  };
  for (const std::pair<gr_float**, int>& pair: pairs) {
    auto [ptr_arr, len] = pair;
    for (int i = 0; i < len; i++) {
      ptr_arr[i] = nullptr;
    }
  }

  return GR_SUCCESS;
}
