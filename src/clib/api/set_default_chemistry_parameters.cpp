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
#include "field_adaptor.hpp"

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

  // the remainder of this function set each member of my_fields for tracking
  // fields to be a nullptr

  // part 1: modify each field member that can hold a density field for a
  // primordial species members that grackle can evolve.
  // ->  other kinds of dynamically evolved species are handled separately
  //     because they are aggregated into arrays of pointers
  GRIMPL_NS::for_each_primsp_dens(my_fields,
                                  [](int i, gr_float*& ptr) {ptr = nullptr;});

  // part 2: modify all other members that track an individual field
  // -> we use X-macros for this purpose
  #define ENTRY(MEMBER_NAME, DUMMY_ARG) my_fields->MEMBER_NAME = nullptr;
  #include "field_data_misc_fdatamembers.def"
  #undef ENTRY

  // Part 3: modify all members that track aggregated field slots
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
