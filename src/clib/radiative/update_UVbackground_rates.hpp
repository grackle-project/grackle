//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Forward declare the @ref GRIMPL_NS::update_UVbackground_rates function
///
//===----------------------------------------------------------------------===//

#ifndef RADIATIVE_UPDATE_UVBACKGROUND_RATES_HPP
#define RADIATIVE_UPDATE_UVBACKGROUND_RATES_HPP

#include "grackle.h"
#include "support/config.hpp"
#include "radiative/photo_rate_storage.hpp"

namespace GRIMPL_NAMESPACE_DECL {

/// Update UV background rates to current redshift
int update_UVbackground_rates(const chemistry_data* my_chemistry,
                              const chemistry_data_storage* my_rates,
                              PhotoRateStorage* my_uvb_rates,
                              const code_units* my_units);

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // RADIATIVE_UPDATE_UVBACKGROUND_RATES_HPP
