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
};

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // RADIATIVE_PHOTO_RATE_STORAGE_HPP
