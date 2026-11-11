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

#ifndef UVBKG_INITIALIZE_UVBACKGROUND_DATA_HPP
#define UVBKG_INITIALIZE_UVBACKGROUND_DATA_HPP

#include "grackle.h"
#include "support/config.hpp"

namespace GRIMPL_NAMESPACE_DECL {

/// Initialize UV Background data
int initialize_UVbackground_data(chemistry_data* my_chemistry,
                                 chemistry_data_storage* my_rates);

/// deallocate memory associated with UVBtable struct
void free_UVBtable(UVBtable* table);

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // UVBKG_INITIALIZE_UVBACKGROUND_DATA_HPP
