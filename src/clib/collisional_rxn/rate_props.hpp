//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Defines machinery to help initialize collisional rates
///
//===----------------------------------------------------------------------===//

#ifndef COLLISIONAL_RATE_PROPS_HPP
#define COLLISIONAL_RATE_PROPS_HPP

#include "grackle.h"
#include "grackle_rate_functions.h"
#include "collisional_rxn/internal_rates.hpp"
#include "support/config.hpp"
#include "LUT.hpp"  // CollisionalRxnLUT

// this function pointer type is defined inside an extern "C" block because all
// described functions have C linkage
extern "C" {

/// describes the signature of a generic function used  that is used to diges
/// the type of a generic temperature dependent rate function
typedef double (*rate_function)(double T, double k_unit,
                                chemistry_data* my_chemistry);

}  // extern "C"

namespace GRIMPL_NAMESPACE_DECL {

/// holds properties about a collisional rate.
///
/// In the future, it may be useful to track more information (e.g.
/// reactants, products, the reaction name)
struct KColProp {
  /// string literal specifying the rate's name
  const char* name;

  /// holds the LUT (lookup table) index associated with the rate.
  ///
  /// (We could potentially refactor to avoid tracking this)
  int kcol_lut_index;

  /// pointer to the function used for computing the rate
  rate_function fn_ptr;

  /// specifies whether this is a 2-body or 3-body rate
  bool is_2body;

  /// string-literal encoding the chemical equation that describes the
  /// reaction
  const char* eqn_str;
};

/// invokes the callback for each "standard" collisional rate relevant to that
/// may be relevant to the chemical network specified by
/// @p primordial_chemistry and @p metal_chemistry
///
/// @param primordial_chemistry the configuration parameter specified by
///     @ref my_chemistry::primordial_chemisry
/// @param metal_chemistry the configuration parameter specified by
///     @ref my_chemistry::metal_chemistry
/// @param cb The callback function called on every @ref KColProp instance
///
/// Why doesn't this function directly use my_chemistry?
/// ----------------------------------------------------
/// The answer is: to simplify testing.
///
/// In the event that new parameters are added to @ref chemistry_data that
/// should be considered here, we should probably bundle the relevant
/// parameters together in a local struct. At face value, it may seem simpler
/// pass @ref chemistry_data into this function... But keep in mind that any
/// test that calls this function should really call all of the interface
/// functions for initializing @ref chemistry_data, which will internally call
/// this function. Thus, it's impossible to test this function in isolation
template <typename Fn>
constexpr int visit_rate_props(int primordial_chemistry, int metal_chemistry,
                               Fn cb) {
  if (primordial_chemistry > 0) {
    cb(KColProp{"k1", CollisionalRxnLUT::k1, &k1_rate, true,
                "HI + e -> HII + 2e"});
    cb(KColProp{"k2", CollisionalRxnLUT::k2, &k2_rate, true,
                "HII + e -> HI + photon"});
    cb(KColProp{"k3", CollisionalRxnLUT::k3, &k3_rate, true,
                "HeI + e -> HeII + 2e"});
    cb(KColProp{"k4", CollisionalRxnLUT::k4, &k4_rate, true,
                "HeII + e -> HeI + photon"});
    cb(KColProp{"k5", CollisionalRxnLUT::k5, &k5_rate, true,
                "HeII + e -> HeIII + 2e"});
    cb(KColProp{"k6", CollisionalRxnLUT::k6, &k6_rate, true,
                "HeIII + e -> HeII + photon"});

    //--------New H Ionization Rates--------
    cb(KColProp{"k57", CollisionalRxnLUT::k57, &k57_rate, true,
                "HI + HI -> HII + HI + e"});
    cb(KColProp{"k58", CollisionalRxnLUT::k58, &k58_rate, true,
                "HI + HeI -> HII + HeI + e"});
  }

  if (primordial_chemistry > 1) {
    cb(KColProp{"k7", CollisionalRxnLUT::k7, &k7_rate, true,
                "HI + e -> HM + photon"});
    cb(KColProp{"k8", CollisionalRxnLUT::k8, &k8_rate, true,
                "HI + HM -> H2I + e"});
    cb(KColProp{"k9", CollisionalRxnLUT::k9, &k9_rate, true,
                "HI + HII -> H2II + photon"});
    cb(KColProp{"k10", CollisionalRxnLUT::k10, &k10_rate, true,
                "H2II + HI -> H2I + HII"});
    cb(KColProp{"k11", CollisionalRxnLUT::k11, &k11_rate, true,
                "H2I + HII -> H2II + HI"});
    cb(KColProp{"k12", CollisionalRxnLUT::k12, &k12_rate, true,
                "H2I + e -> 2HI + e"});
    cb(KColProp{"k14", CollisionalRxnLUT::k14, &k14_rate, true,
                "HM + e -> HI + 2e"});
    cb(KColProp{"k15", CollisionalRxnLUT::k15, &k15_rate, true,
                "HM + HI -> 2HI + e"});
    cb(KColProp{"k16", CollisionalRxnLUT::k16, &k16_rate, true,
                "HM + HII -> 2HI"});
    cb(KColProp{"k17", CollisionalRxnLUT::k17, &k17_rate, true,
                "HM + HI -> H2I + e"});
    cb(KColProp{"k18", CollisionalRxnLUT::k18, &k18_rate, true,
                "H2II + e -> 2HI"});
    cb(KColProp{"k19", CollisionalRxnLUT::k19, &k19_rate, true,
                "H2II + HM -> H2I + HI"});
    cb(KColProp{"k20", CollisionalRxnLUT::k20, &k20_rate, true, nullptr});

    //--------Calculate 3-body H2 rate--------

    // Calculated by the same method as done in the original code. First is the
    // fit to A.E. Orel 1987, J.Chem.Phys., 87, 314, which is matched to the 1/T
    // of Palla e tal (1983) -- which is four times smaller than the Palla rate.

    // Varying threebody and corresponding collisional dissociation rates from
    // Simon.
    cb(KColProp{"k13", CollisionalRxnLUT::k13, &k13_rate, true,
                "H2I + HI -> 3HI"});
    cb(KColProp{"k21", CollisionalRxnLUT::k21, &k21_rate, false,
                "2HI + H2I -> H2I + H2I"});
    cb(KColProp{"k22", CollisionalRxnLUT::k22, &k22_rate, false,
                "2HI + HI -> H2I + HI"});

    cb(KColProp{"k23", CollisionalRxnLUT::k23, &k23_rate, true, nullptr});

    // todo: cleanup handling of k20, k21, & k23 (they're never used)
  }

  if (primordial_chemistry > 2) {  // Deuterium Rates
    cb(KColProp{"k50", CollisionalRxnLUT::k50, &k50_rate, true,
                "HII + DI -> HI + DII"});
    cb(KColProp{"k51", CollisionalRxnLUT::k51, &k51_rate, true,
                "HI + DII -> HII + DI"});
    cb(KColProp{"k52", CollisionalRxnLUT::k52, &k52_rate, true,
                "H2I + DII -> HDI + HII"});
    cb(KColProp{"k53", CollisionalRxnLUT::k53, &k53_rate, true,
                "HDI + HII -> H2I + DII"});
    cb(KColProp{"k54", CollisionalRxnLUT::k54, &k54_rate, true,
                "H2I + DI -> HDI + HI"});
    cb(KColProp{"k55", CollisionalRxnLUT::k55, &k55_rate, true,
                "HDI + HI -> H2I + DI"});
    cb(KColProp{"k56", CollisionalRxnLUT::k56, &k56_rate, true,
                "DI + HM -> HDI + e"});
  }

  if (primordial_chemistry > 3) {
    cb(KColProp{"k125", CollisionalRxnLUT::k125, &k125_rate_, true,
                "HDII +  HI   ->  HII  +  HDI"});
    cb(KColProp{"k129", CollisionalRxnLUT::k129, &k129_rate_, true,
                "DI   +  HII  ->  HDII +  photon"});
    cb(KColProp{"k130", CollisionalRxnLUT::k130, &k130_rate_, true,
                "DII  +  HI   ->  HDII +  photon"});
    cb(KColProp{"k131", CollisionalRxnLUT::k131, &k131_rate_, true,
                "HDII +  e    ->  HI   +  DI"});
    cb(KColProp{"k132", CollisionalRxnLUT::k132, &k132_rate_, true,
                "DI   +  e    ->  DM   +  photon"});
    cb(KColProp{"k133", CollisionalRxnLUT::k133, &k133_rate_, true,
                "DII  +  DM   ->  DI   +  DI"});
    cb(KColProp{"k134", CollisionalRxnLUT::k134, &k134_rate_, true,
                "HII  +  DM   ->  DI   +  HI"});
    cb(KColProp{"k135", CollisionalRxnLUT::k135, &k135_rate_, true,
                "HM   +  DI   ->  HI   +  DM"});
    cb(KColProp{"k136", CollisionalRxnLUT::k136, &k136_rate_, true,
                "DM   +  HI   ->  DI   +  HM"});
    cb(KColProp{"k137", CollisionalRxnLUT::k137, &k137_rate_, true,
                "DM   +  HI   ->  HDI  +  e"});

    cb(KColProp{"k148", CollisionalRxnLUT::k148, &k148_rate_, true,
                "HeI    +  HII  ->  HeHII  +  photon"});
    cb(KColProp{"k149", CollisionalRxnLUT::k149, &k149_rate_, true,
                "HeI    +  HII  ->  HeHII  +  photon"});
    cb(KColProp{"k150", CollisionalRxnLUT::k150, &k150_rate_, true,
                "HeI    +  H2II ->  HeHII  +  HI"});
    cb(KColProp{"k151", CollisionalRxnLUT::k151, &k151_rate_, true,
                "HeII   +  HI   ->  HeHII  +  photon"});
    cb(KColProp{"k152", CollisionalRxnLUT::k152, &k152_rate_, true,
                "HeHII  +  HI   ->  HeI    +  H2II"});
    cb(KColProp{"k153", CollisionalRxnLUT::k153, &k153_rate_, true,
                "HeHII  +  e    ->  HeI    +  HI"});
  }

  if (metal_chemistry == 1) {
    // TODO: at the time of writing, there is an implicit assumption that
    //       primordial_chemistry must be 4. If that continues to be a
    //       requirement, we should make sure it is clearly enforced!
    cb(KColProp{"kz15", CollisionalRxnLUT::kz15, &kz15_rate_, true,
                "HI     +  CHI  ->  CI     +  H2I"});
    cb(KColProp{"kz16", CollisionalRxnLUT::kz16, &kz16_rate_, true,
                "HI     +  CH2I ->  CHI    +  H2I"});
    cb(KColProp{"kz17", CollisionalRxnLUT::kz17, &kz17_rate_, true,
                "HI     +  OHI  ->  H2I    +  OI"});
    cb(KColProp{"kz18", CollisionalRxnLUT::kz18, &kz18_rate_, true,
                "HI     +  H2OI ->  OHI    +  H2I"});
    cb(KColProp{"kz19", CollisionalRxnLUT::kz19, &kz19_rate_, true,
                "HI     +  O2I  ->  OHI    +  OI"});
    cb(KColProp{"kz20", CollisionalRxnLUT::kz20, &kz20_rate_, true,
                "CI     +  H2I  ->  CHI    +  HI"});
    cb(KColProp{"kz21", CollisionalRxnLUT::kz21, &kz21_rate_, true,
                "OI     +  H2I  ->  OHI    +  HI"});
    cb(KColProp{"kz22", CollisionalRxnLUT::kz22, &kz22_rate_, true,
                "HII    +  OI   ->  OII    +  HI"});
    cb(KColProp{"kz23", CollisionalRxnLUT::kz23, &kz23_rate_, true,
                "H2I    +  CHI  ->  CH2I   +  HI"});
    cb(KColProp{"kz24", CollisionalRxnLUT::kz24, &kz24_rate_, true,
                "H2I    +  OHI  ->  H2OI   +  HI"});
    cb(KColProp{"kz25", CollisionalRxnLUT::kz25, &kz25_rate_, true,
                "OHI    +  OHI  ->  H2OI   +  OI"});
    cb(KColProp{"kz26", CollisionalRxnLUT::kz26, &kz26_rate_, true,
                "OHI    +  COI  ->  CO2I   +  HI"});
    cb(KColProp{"kz27", CollisionalRxnLUT::kz27, &kz27_rate_, true,
                "CI     +  HI   ->  CHI    +  photon"});
    cb(KColProp{"kz28", CollisionalRxnLUT::kz28, &kz28_rate_, true,
                "CI     +  OHI  ->  COI    +  HI"});
    cb(KColProp{"kz29", CollisionalRxnLUT::kz29, &kz29_rate_, true,
                "CI     +  O2I  ->  COI    +  OI"});
    cb(KColProp{"kz30", CollisionalRxnLUT::kz30, &kz30_rate_, true,
                "OI     +  HI   ->  OHI    +  photon"});
    cb(KColProp{"kz31", CollisionalRxnLUT::kz31, &kz31_rate_, true,
                "OI     +  OI   ->  O2I    +  photon"});
    cb(KColProp{"kz32", CollisionalRxnLUT::kz32, &kz32_rate_, true,
                "OI     +  CHI  ->  COI    +  HI"});
    cb(KColProp{"kz33", CollisionalRxnLUT::kz33, &kz33_rate_, true,
                "OI     +  OHI  ->  O2I    +  HI"});
    cb(KColProp{"kz34", CollisionalRxnLUT::kz34, &kz34_rate_, true,
                "HII    +  OHI  ->  OHII   +  HI"});
    cb(KColProp{"kz35", CollisionalRxnLUT::kz35, &kz35_rate_, true,
                "HII    +  H2OI ->  H2OII  +  HI"});
    cb(KColProp{"kz36", CollisionalRxnLUT::kz36, &kz36_rate_, true,
                "HII    +  O2I  ->  O2II   +  HI"});
    cb(KColProp{"kz37", CollisionalRxnLUT::kz37, &kz37_rate_, true,
                "CII    +  OHI  ->  COII   +  HI"});
    cb(KColProp{"kz38", CollisionalRxnLUT::kz38, &kz38_rate_, true,
                "CII    +  O2I  ->  OII    +  COI"});
    cb(KColProp{"kz39", CollisionalRxnLUT::kz39, &kz39_rate_, true,
                "OII    +  HI   ->  HII    +  OI"});
    cb(KColProp{"kz40", CollisionalRxnLUT::kz40, &kz40_rate_, true,
                "OII    +  H2I  ->  OHII   +  HI"});
    cb(KColProp{"kz41", CollisionalRxnLUT::kz41, &kz41_rate_, true,
                "OHII   +  H2I  ->  H2OII  +  HI"});
    cb(KColProp{"kz42", CollisionalRxnLUT::kz42, &kz42_rate_, true,
                "H2OII  +  H2I  ->  H3OII  +  HI"});
    cb(KColProp{"kz43", CollisionalRxnLUT::kz43, &kz43_rate_, true,
                "COII   +  HI   ->  HII    +  COI"});
    cb(KColProp{"kz44", CollisionalRxnLUT::kz44, &kz44_rate_, true,
                "CII    +  e    ->  CI     +  photon"});
    cb(KColProp{"kz45", CollisionalRxnLUT::kz45, &kz45_rate_, true,
                "OII    +  e    ->  OI     +  photon"});
    cb(KColProp{"kz46", CollisionalRxnLUT::kz46, &kz46_rate_, true,
                "H2OII  +  e    ->  OHI    +  HI"});
    cb(KColProp{"kz47", CollisionalRxnLUT::kz47, &kz47_rate_, true,
                "H2OII  +  e    ->  OI     +  H2I"});
    cb(KColProp{"kz48", CollisionalRxnLUT::kz48, &kz48_rate_, true,
                "H3OII  +  e    ->  H2OI   +  HI"});
    cb(KColProp{"kz49", CollisionalRxnLUT::kz49, &kz49_rate_, true,
                "H3OII  +  e    ->  OHI    +  2HI"});
    cb(KColProp{"kz50", CollisionalRxnLUT::kz50, &kz50_rate_, true,
                "O2II   +  e    ->  OI     +  OI"});
    cb(KColProp{"kz51", CollisionalRxnLUT::kz51, &kz51_rate_, true,
                "H2I    +  CI   ->  CH2I   +  photon"});
    cb(KColProp{"kz52", CollisionalRxnLUT::kz52, &kz52_rate_, true,
                "SiI    +  OHI  ->  SiOI   +  HI"});
    cb(KColProp{"kz53", CollisionalRxnLUT::kz53, &kz53_rate_, true,
                "SiI    +  O2I  ->  SiOI   +  OI"});
    cb(KColProp{"kz54", CollisionalRxnLUT::kz54, &kz54_rate_, true,
                "SiOI   +  OHI  ->  SiO2I  +  HI"});
  }

  return GR_SUCCESS;
}

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // COLLISIONAL_RATE_PROPS_HPP
