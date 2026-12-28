//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares the function to initialize the UV background data
///
//===----------------------------------------------------------------------===//

#ifndef RADIATIVE_INITIALIZE_UVBACKGROUND_DATA_HPP
#define RADIATIVE_INITIALIZE_UVBACKGROUND_DATA_HPP

#include "grackle.h"
#include "ratequery.hpp"
#include "support/error.hpp"
#include "support/expected.hpp"
#include "support/config.hpp"

namespace GRIMPL_NAMESPACE_DECL {

/// Initialize UV Background data
int initialize_UVbackground_data(chemistry_data* my_chemistry,
                                 chemistry_data_storage* my_rates);

/// deallocate memory associated with UVBtable struct
void free_UVBtable(UVBtable* table);

/// @brief add UVBackground-related recipes to ratequery-registry
Expected<void, Error> add_UVbkg_recipies_to_RegBuilder(
    ratequery::RegBuilder& builder, const chemistry_data& my_chemistry);

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // RADIATIVE_INITIALIZE_UVBACKGROUND_DATA_HPP
