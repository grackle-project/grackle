//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// declares/defines the @ref GRIMPL_NS::PhotoRateStorage type
///
//===----------------------------------------------------------------------===//

#ifndef RADIATIVE_PHOTO_RATE_STORAGE_HPP
#define RADIATIVE_PHOTO_RATE_STORAGE_HPP

#include "grackle.h"
#include "LUT.hpp"
#include "support/config.hpp"

namespace GRIMPL_NAMESPACE_DECL {

/// @brief Tracks the photo-rates used in the current grackle calculation
///
/// At the start of a calculation involving photo-rates, an object of this type
/// is typically filled with values based on the model of the UV background and
/// then is forwarded onto internal function
///
/// @note
/// This internal type was originally declared in a public header file (but
/// wasn't used in ANY of Grackle's Public APIs (i.e. it's not a member of any
/// public struct AND it's not passed to any public API function)
struct PhotoRateStorage {
  /// array of photo-reaction rates (accessed using PhotoRxnLUT)
  double photo_rxn_rates[PhotoRxnLUT::NUM_ENTRIES];

  // the rest of the data members are cooling-related

  double piHI;
  double piHeI;
  double piHeII;

  // spectrum averaged absorption cross sections
  double crsHI;
  double crsHeI;
  double crsHeII;

  // X-ray compton heating coefficient
  double comp_xray;
  // X-ray compton heating temperature (K)
  double temp_xray;

  /// @brief default constructor
  PhotoRateStorage()
      : photo_rxn_rates{},  // <- this syntax fills the array with zeros
        piHI{0.},
        piHeI{0.},
        piHeII{0.},
        crsHI{0.},
        crsHeI{0.},
        crsHeII{0.},
        comp_xray{0.},
        temp_xray{0.} {}

  /// @brief Updates `this` to use values from @ref my_rates
  void update_with_rates_from_storage(const chemistry_data_storage& my_rates) {
    photo_rxn_rates[PhotoRxnLUT::k24] = my_rates.k24;
    photo_rxn_rates[PhotoRxnLUT::k25] = my_rates.k25;
    photo_rxn_rates[PhotoRxnLUT::k26] = my_rates.k26;
    photo_rxn_rates[PhotoRxnLUT::k27] = my_rates.k27;
    photo_rxn_rates[PhotoRxnLUT::k28] = my_rates.k28;
    photo_rxn_rates[PhotoRxnLUT::k29] = my_rates.k29;
    photo_rxn_rates[PhotoRxnLUT::k30] = my_rates.k30;
    photo_rxn_rates[PhotoRxnLUT::k31] = my_rates.k31;
    photo_rxn_rates[PhotoRxnLUT::kphCI] = my_rates.kphCI_bg;
    photo_rxn_rates[PhotoRxnLUT::kphOI] = my_rates.kphOI_bg;
    photo_rxn_rates[PhotoRxnLUT::kdissCO] = my_rates.kdissCO_bg;
    photo_rxn_rates[PhotoRxnLUT::kdissOH] = my_rates.kdissOH_bg;
    photo_rxn_rates[PhotoRxnLUT::kdissH2O] = my_rates.kdissH2O_bg;

    piHI = my_rates.piHI;
    piHeI = my_rates.piHeI;
    piHeII = my_rates.piHeII;
    crsHI = my_rates.crsHI;
    crsHeI = my_rates.crsHeI;
    crsHeII = my_rates.crsHeII;
    comp_xray = my_rates.comp_xray;
    temp_xray = my_rates.temp_xray;
  }
};

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // RADIATIVE_PHOTO_RATE_STORAGE_HPP
