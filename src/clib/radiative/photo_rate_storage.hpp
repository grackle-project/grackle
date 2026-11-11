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
  // Radiative rates for 6-species.
  double k24;
  double k25;
  double k26;
  // Radiative rates for 9-species.
  double k27;
  double k28;
  double k29;
  double k30;
  double k31;

  // Radiative rates for metal species.
  double kphCI_bg;
  double kphOI_bg;
  double kdissCO_bg;
  double kdissOH_bg;
  double kdissH2O_bg;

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
      : k24{0.},
        k25{0.},
        k26{0.},
        k27{0.},
        k28{0.},
        k29{0.},
        k30{0.},
        k31{0.},
        kphCI_bg{0.},
        kphOI_bg{0.},
        kdissCO_bg{0.},
        kdissOH_bg{0.},
        kdissH2O_bg{0.},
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
    k24 = my_rates.k24;
    k25 = my_rates.k25;
    k26 = my_rates.k26;
    k27 = my_rates.k27;
    k28 = my_rates.k28;
    k29 = my_rates.k29;
    k30 = my_rates.k30;
    k31 = my_rates.k31;
    kphCI_bg = my_rates.kphCI_bg;
    kphOI_bg = my_rates.kphOI_bg;
    kdissCO_bg = my_rates.kdissCO_bg;
    kdissOH_bg = my_rates.kdissOH_bg;
    kdissH2O_bg = my_rates.kdissH2O_bg;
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
