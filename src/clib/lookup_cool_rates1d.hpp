//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Implements the lookup_cool_rates1d function.
///
//===----------------------------------------------------------------------===//

// This file was initially generated automatically during conversion of the
// lookup_cool_rates1d_g function from FORTRAN to C++

#ifndef LOOKUP_COOL_RATES1D_HPP
#define LOOKUP_COOL_RATES1D_HPP

#include "grackle.h"
#include "field_adaptor.hpp"
#include "fortran_func_decls.h"
#include "full_rxn_rate_buf.hpp"
#include "internal_types.hpp"
#include "math/misc.hpp"
#include "opaque_storage.hpp"
#include "radiative/lookup_rxn_rates.hpp"
#include "radiative/photo_rate_storage.hpp"

namespace grackle::impl {

/// interpolate terms used to compute heating due to H2 formation for each each
/// index in the index-range that is also selected by the given itmask
///
/// @param[out] chemheatrates_buf A struct containing the buffers that are
///     filled by this call
/// @param[in]  idx_range Specifies the current index-range
/// @param[in]  my_rates Contains the input interpolation tables
/// @param[in]  itmask Specifies the `idx_range`'s iteration-mask for this
///    calculation
/// @param[in]  logTlininterp_buf Specifies the information related to the
///    position in the logT interpolations (for a number of chemistry zones)
///
/// @todo
/// Ideally, we wouldn't need to pass in the full
/// grackle::impl::ChemHeatingRates and chemistry_data_storage structs, and
/// we could pass in just what we need
inline void interpolate_h2_heating_terms_(
    grackle::impl::ChemHeatingRates chemheatrates_buf, IndexRange idx_range,
    chemistry_data_storage* my_rates, const gr_mask_type* itmask,
    grackle::impl::LnTLinInterpBuf logTlininterp_buf) {
  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask[i] != MASK_FALSE) {
      chemheatrates_buf.n_cr_n[i] =
          my_rates->n_cr_n[logTlininterp_buf.indixe[i] - 1] +
          (my_rates->n_cr_n[logTlininterp_buf.indixe[i]] -
           my_rates->n_cr_n[logTlininterp_buf.indixe[i] - 1]) *
              logTlininterp_buf.tdef[i];
      chemheatrates_buf.n_cr_d1[i] =
          my_rates->n_cr_d1[logTlininterp_buf.indixe[i] - 1] +
          (my_rates->n_cr_d1[logTlininterp_buf.indixe[i]] -
           my_rates->n_cr_d1[logTlininterp_buf.indixe[i] - 1]) *
              logTlininterp_buf.tdef[i];
      chemheatrates_buf.n_cr_d2[i] =
          my_rates->n_cr_d2[logTlininterp_buf.indixe[i] - 1] +
          (my_rates->n_cr_d2[logTlininterp_buf.indixe[i]] -
           my_rates->n_cr_d2[logTlininterp_buf.indixe[i] - 1]) *
              logTlininterp_buf.tdef[i];
    }
  }
}

/// interpolate the "standard" collisional reaction rates for each each index
/// in the index-range that is also selected by the given itmask
///
/// @param[out] rxn_rate_buf A struct containing the buffers that are filled by
///    this function
/// @param[in] idx_range Specifies the current index-range
/// @param[in] kcol_rate_tables The 1D tables of "standard" collisional
///    reaction rates
/// @param[in] kcol_lut_indices A list of indices corresponding to the reaction
///    rates that need to be interpolated
/// @param[in] n_rates The number of elements in kcol_lut_indices
/// @param[in] itmask Specifies the `idx_range`'s iteration-mask for this
///    calculation
/// @param[in] logTlininterp_buf Specifies the information related to the
///    position in the logT interpolations (for a number of chemistry zones)
inline void interpolate_kcol_rate_tables_(
    FullRxnRateBuf rxn_rate_buf, IndexRange idx_range,
    grackle::impl::CollisionalRxnRateCollection kcol_rate_tables,
    int* kcol_lut_indices, int n_rates, const gr_mask_type* itmask,
    grackle::impl::LnTLinInterpBuf logTlininterp_buf) {
  // TODO: make this more efficient
  // -> to accomplish this, we probably need to account for the fact that all
  //    of the buffers within grackle::impl::CollisionalRxnRateCollection are
  //    allocated as a single buffer (in other words, they can be treated as a
  //    monolithic 2D array)
  // -> to maximize performance, we may want to change order of values in the
  //    tables and possibly change transpose the data layout. But, we may want
  //    to get GPU support working before we head down this path
  double* const* kcol_buf = FullRxnRateBuf_kcol_bufs(&rxn_rate_buf);

  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask[i] != MASK_FALSE) {
      for (int counter = 0; counter < n_rates; counter++) {
        int idx = kcol_lut_indices[counter];
        const double* table = kcol_rate_tables.data[idx];

        kcol_buf[idx][i] = table[logTlininterp_buf.indixe[i] - 1] +
                           (table[logTlininterp_buf.indixe[i]] -
                            table[logTlininterp_buf.indixe[i] - 1]) *
                               logTlininterp_buf.tdef[i];
      }
    }
  }
}

/// interpolate collisional reaction rates for each each index in the
/// index-range that is also selected by the given itmask
///
/// @param[out] rxn_rate_buf A struct containing the buffers that are filled by
///    this function
/// @param[in] idx_range Specifies the current index-range
/// @param[in] tgas1d specifies the gas temperatures for the `idx_range`
/// @param[in] itmask Specifies the `idx_range`'s iteration-mask for this
///    calculation
/// @param[in] my_chemistry holds a number of configuration parameters
/// @param[in] my_rates Contains the input interpolation tables
/// @param[in] my_fields specifies the field data
/// @param[in] logTlininterp_buf Specifies the information related to the
///    position in the logT interpolations (for a number of chemistry zones)
inline void interpolate_collisional_rxn_rates_(
    FullRxnRateBuf rxn_rate_buf, IndexRange idx_range, const double* tgas1d,
    const gr_mask_type* itmask, double dom, chemistry_data* my_chemistry,
    grackle_field_data* my_fields, chemistry_data_storage* my_rates,
    grackle::impl::LnTLinInterpBuf logTlininterp_buf) {
  // There are 2 parts to this function
  // ----------------------------------

  // Part 1: Handle interpolations for most collisional rxn rates
  interpolate_kcol_rate_tables_(
      rxn_rate_buf, idx_range, *(my_rates->opaque_storage->kcol_rate_tables),
      my_rates->opaque_storage->used_kcol_rate_indices,
      my_rates->opaque_storage->n_kcol_rate_indices, itmask, logTlininterp_buf);

  // Part 2: possibly override k13 using density dependent values
  if (my_chemistry->primordial_chemistry > 1) {
    FortranView<gr_float***> HI(
        my_fields->HI_density, my_fields->grid_dimension[0],
        my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

    // construct the view of the k13 table
    FortranView<double**> k13dda(my_rates->k13dd,
                                 my_chemistry->NumberOfTemperatureBins, 14);

    // define an inline function to fill an array with the 14 interpolated
    // k13dda values for an arbitrary `i`
    // -> important: `i` must satisfy: `itmask[i] != MASK_FALSE` (so that
    //    logTlininterp_buf.indixe[i] corresponds to a valid index)
    auto fill_k13dd_buf_fn = [k13dda, logTlininterp_buf](int i, double* out) {
      for (int n1 = 0; n1 < 14; n1++) {
        out[n1] = k13dda(logTlininterp_buf.indixe[i] - 1, n1) +
                  (k13dda(logTlininterp_buf.indixe[i], n1) -
                   k13dda(logTlininterp_buf.indixe[i] - 1, n1)) *
                      logTlininterp_buf.tdef[i];
      }
    };

    //   If using H2, and using the density-dependent collisional
    //     H2 dissociation rate, then replace the the density-independant
    //        k13 rate with the new one.
    // May/00: there appears to be a problem with the density-dependent
    //     collisional rates.  Currently turned off until further notice.

#define USE_DENSITY_DEPENDENT_H2_DISSOCIATION_RATE
#ifdef USE_DENSITY_DEPENDENT_H2_DISSOCIATION_RATE
    double* const* kcol_buf = FullRxnRateBuf_kcol_bufs(&rxn_rate_buf);
    if (my_chemistry->three_body_rate == 0) {
      for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
        if (itmask[i] != MASK_FALSE) {
          double nh = std::fmin(HI(i, idx_range.j, idx_range.k) * dom, 1.0e9);
          kcol_buf[CollisionalRxnLUT::k13][i] = tiny8;
          if (tgas1d[i] >= 500. && tgas1d[i] < 1.0e6) {
            // define a local buffer and fill it with values
            double k13dd[14];
            fill_k13dd_buf_fn(i, k13dd);

            // Direct collisional dissociation
            double k13_CID =
                k13dd[0] -
                k13dd[1] / (1. + std::pow((nh / k13dd[4]), k13dd[6])) +
                k13dd[2] -
                k13dd[3] / (1. + std::pow((nh / k13dd[5]), k13dd[6]));
            k13_CID = std::fmax(std::pow(10., k13_CID), tiny8);
            // Dissociative tunnelling
            double k13_DT =
                k13dd[7] -
                k13dd[8] / (1. + std::pow((nh / k13dd[11]), k13dd[13])) +
                k13dd[9] -
                k13dd[10] / (1. + std::pow((nh / k13dd[12]), k13dd[13]));
            k13_DT = std::fmax(std::pow(10., k13_DT), tiny8);
            //
            kcol_buf[CollisionalRxnLUT::k13][i] = k13_DT + k13_CID;
          }
        }
      }
    }
    // #define USE_PALLA_SALPETER_STAHLER1983
    // #ifdef USE_PALLA_SALPETER_STAHLER1983
    //            if (ispecies .gt. 1 .and. ithreebody .eq. 1) then
    //               do i = is+1, ie+1
    //                  if (itmask(i)) then
    //                  nh = (HI(i,j,k) + H2I(i,j,k)/2._DKIND)*dom
    //                  k13ind = 1._DKIND / (1._DKIND + nh / k13dd(i,3))
    //                  k13(i) = 10._DKIND**(
    //     &                     (1._DKIND-k13ind) * k13dd(i,2)
    //     &                             + k13ind  * k13dd(i,1) )
    //                  endif
    //               enddo
    //            endif
    // #endif
#endif  //  USE_DENSITY_DEPENDENT_H2_DISSOCIATION_RATE
  }
}

/// This routine uses the gas temperature to calculate rate at each location
/// in the specified index range.
///
/// In more detail, this function:
/// - computes collisional reaction rates
/// - shielding-adjusted photo-reaction rates
/// - a few heating/cooling rates
///
/// All dust-related reaction rates are computed in a separate function
///
/// @param[in] idx_range Specifies the current index-range
/// @param[in] tgas1d specifies the gas temperatures for the @p idx_range
/// @param[in] mmw specifies the mean molecular weight for the @p idx_range
/// @param[in] dom a standard quantity used throughout the codebase
/// @param[in] dx_cgs The width of a cell in comoving cm (I think). Used in
///     certain self-shielding calculations.
/// @param[in] c_ljeans Coefficient used for computing the Jeans length
/// @param[in] itmask Specifies the general iteration-mask of the @p idx_range
///     for this calculation.
/// @param[in] itmask_metal Specifies the iteration-mask of the @p idx_range for
///     performing metal and dust calculations.
/// @param[in] my_chemistry holds a number of configuration parameters.
/// @param[in] my_rates Holds assorted rate data and other internal
///     configuration info.
/// @param[in] my_fields Specifies the field data.
/// @param[in] species_densities Specifies the densities of the various species
///     that Grackle evolves (if any) in a format that allows the values to be
///     accessed with the index lookup table. Wherever possible, data should be
///     be accessed through this argument, rather than with @p my_fields
/// @param[in] my_uvb_rates Holds precomputed photorates that depend on the UV
///     background. These rates do not include the effects of self-shielding.
/// @param[in] internalu Specifies Grackle's internal unit-system
/// @param[in] logTlininterp_buf Hold values for each location in @p idx_range
///     that are used to linearly interpolate tables with respect to the natural
///     log of @p tgas1d.
/// @param[out] rxn_rate_buf output buffers to be filled with computed reaction
///    rates for @p idx_range
/// @param[out] chemheatrates_buf Buffers that are filled with interpolated
///     values that are used to compute heating from certain chemical reactions.
inline void lookup_cool_rates1d(
    IndexRange idx_range, const double* tgas1d, const double* mmw, double dom,
    double dx_cgs, double c_ljeans, const gr_mask_type* itmask,
    const gr_mask_type* itmask_metal, chemistry_data* my_chemistry,
    chemistry_data_storage* my_rates, grackle_field_data* my_fields,
    SpeciesMultiView<const gr_float> species_densities,
    const PhotoRateStorage& my_uvb_rates, InternalGrUnits internalu,
    grackle::impl::LnTLinInterpBuf logTlininterp_buf,
    FullRxnRateBuf rxn_rate_buf,
    grackle::impl::ChemHeatingRates chemheatrates_buf) {
  // Construct views of fields referenced in several parts of this function.

  // Linearly Interpolate the Collisional Rxn Rates
  // ----------------------------------------------

  // interpolate all collisional reaction rates
  interpolate_collisional_rxn_rates_(rxn_rate_buf, idx_range, tgas1d, itmask,
                                     dom, my_chemistry, my_fields, my_rates,
                                     logTlininterp_buf);

  // Deal with the photo reaction rates
  // ----------------------------------
  radiative::lookup_rxn_rates(idx_range, tgas1d, mmw, dom, dx_cgs, c_ljeans,
                              itmask, itmask_metal, *my_chemistry, my_fields,
                              my_uvb_rates, internalu, rxn_rate_buf);

  // interpolate terms used to compute H2 formation heating terms.
  // (this is honestly a little out of place in this function)
  if (my_chemistry->primordial_chemistry > 1) {
    interpolate_h2_heating_terms_(chemheatrates_buf, idx_range, my_rates,
                                  itmask, logTlininterp_buf);
  }
}

}  // namespace grackle::impl

#endif  // LOOKUP_COOL_RATES1D_HPP
