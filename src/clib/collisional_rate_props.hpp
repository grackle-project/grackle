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
  /// holds the LUT (lookup table) index associated with the rate.
  ///
  /// (We could potentially refactor to avoid tracking this)
  int kcol_lut_index;

  /// pointer to the function used for computing the rate
  rate_function fn_ptr;

  /// specifies whether this is a 2-body or 3-body rate
  bool is_2body;
};

/// describes the signature of the callback function that is used to digest each
/// instances of `KColProp`.
///
/// As is standard for C-like callback functions, a callback function accepts
/// a function-specific `void*` context that is used argument to pass extra
/// information to the callback and track information between calls to the
/// callback
typedef void visit_kcol_prop_callback(struct KColProp rate_prop, void* ctx);

/// calls visit_kcol_prop_callback for each rate relevant to the Chemical
/// Network configuration specifier by `my_chemistry`
///
/// @param[in] my_chemistry Specifies grackle's configuration
/// @param[in] cb The callback function called on every @ref KColProp instance
/// @param[in,out] ctx A pointer to user-defined data that is passed into the
///     callback function
///
/// Implementation Notes
/// ====================
/// If we are willing to more fully embrace C++, it would be a lot more
/// idiomatic to eliminate the `context` argument and make `fn` a template
/// argument
inline int visit_rate_props(const chemistry_data* my_chemistry,
                            visit_kcol_prop_callback* cb, void* ctx) {
  if (my_chemistry->primordial_chemistry > 0) {
    cb(KColProp{CollisionalRxnLUT::k1, &k1_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k2, &k2_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k3, &k3_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k4, &k4_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k5, &k5_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k6, &k6_rate, true}, ctx);

    //--------New H Ionization Rates--------
    cb(KColProp{CollisionalRxnLUT::k57, &k57_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k58, &k58_rate, true}, ctx);
  }

  if (my_chemistry->primordial_chemistry > 1) {
    cb(KColProp{CollisionalRxnLUT::k7, &k7_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k8, &k8_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k9, &k9_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k10, &k10_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k11, &k11_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k12, &k12_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k14, &k14_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k15, &k15_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k16, &k16_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k17, &k17_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k18, &k18_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k19, &k19_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k20, &k20_rate, true}, ctx);

    //--------Calculate 3-body H2 rate--------

    // Calculated by the same method as done in the original code. First is the
    // fit to A.E. Orel 1987, J.Chem.Phys., 87, 314, which is matched to the 1/T
    // of Palla e tal (1983) -- which is four times smaller than the Palla rate.

    // Varying threebody and corresponding collisional dissociation rates from
    // Simon.
    cb(KColProp{CollisionalRxnLUT::k13, &k13_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k21, &k21_rate, false}, ctx);
    cb(KColProp{CollisionalRxnLUT::k22, &k22_rate, false}, ctx);

    cb(KColProp{CollisionalRxnLUT::k23, &k23_rate, true}, ctx);

    // todo: cleanup handling of k20, k21, & k23 (they're never used)
  }

  if (my_chemistry->primordial_chemistry > 2) {  // Deuterium Rates
    cb(KColProp{CollisionalRxnLUT::k50, &k50_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k51, &k51_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k52, &k52_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k53, &k53_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k54, &k54_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k55, &k55_rate, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k56, &k56_rate, true}, ctx);
  }

  if (my_chemistry->primordial_chemistry > 3) {
    cb(KColProp{CollisionalRxnLUT::k125, &k125_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k129, &k129_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k130, &k130_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k131, &k131_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k132, &k132_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k133, &k133_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k134, &k134_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k135, &k135_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k136, &k136_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k137, &k137_rate_, true}, ctx);

    cb(KColProp{CollisionalRxnLUT::k148, &k148_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k149, &k149_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k150, &k150_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k151, &k151_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k152, &k152_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::k153, &k153_rate_, true}, ctx);
  }

  if (my_chemistry->metal_chemistry == 1) {
    // TODO: at the time of writing, there is an implicit assumption that
    //       primordial_chemistry must be 4. If that continues to be a
    //       requirement, we should make sure it is clearly enforced!
    cb(KColProp{CollisionalRxnLUT::kz15, &kz15_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz16, &kz16_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz17, &kz17_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz18, &kz18_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz19, &kz19_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz20, &kz20_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz21, &kz21_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz22, &kz22_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz23, &kz23_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz24, &kz24_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz25, &kz25_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz26, &kz26_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz27, &kz27_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz28, &kz28_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz29, &kz29_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz30, &kz30_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz31, &kz31_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz32, &kz32_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz33, &kz33_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz34, &kz34_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz35, &kz35_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz36, &kz36_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz37, &kz37_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz38, &kz38_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz39, &kz39_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz40, &kz40_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz41, &kz41_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz42, &kz42_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz43, &kz43_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz44, &kz44_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz45, &kz45_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz46, &kz46_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz47, &kz47_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz48, &kz48_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz49, &kz49_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz50, &kz50_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz51, &kz51_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz52, &kz52_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz53, &kz53_rate_, true}, ctx);
    cb(KColProp{CollisionalRxnLUT::kz54, &kz54_rate_, true}, ctx);
  }

  return GR_SUCCESS;
}

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // COLLISIONAL_RATE_PROPS_HPP
