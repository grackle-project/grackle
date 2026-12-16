//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// declares/implements functions for computing particular species time
/// derivatives or associated properties
///
//===----------------------------------------------------------------------===//

#ifndef MISC_RHOSPDOT_PROPS_HPP
#define MISC_RHOSPDOT_PROPS_HPP

#include "grackle.h"             // gr_float
#include "fortran_func_decls.h"  // gr_mask_int
#include "field_adaptor.hpp"
#include "full_rxn_rate_buf.hpp"
#include "internal_units.hpp"
#include "lnT_prep.hpp"
#include "opaque_storage.hpp"
#include "support/config.hpp"
#include "support/index_helper.hpp"

namespace GRIMPL_NAMESPACE_DECL {

/// computes the rate of change in the electron and HI mass densities (so that
/// they can be used to limit the max timestep)
///
/// @param[out] dedot Time derivatives of free electron mass density
/// @param[out] HIdot Time derivatives of HI mass density
/// @param[in] anydust Indicates whether we are modelling dust
/// @param[in] rhoH Indicates the mass density of all Hydrogen
/// @param[in] itmask Specifies the `idx_range`'s iteration-mask for this
///    calculation
/// @param[in] itmask_metal Specifies the general metal-focused iteration-mask
///     of the @p idx_range for this calculation. Essentially, it is used to
///     skip metal-related calculations in zones that are extremely metal-poor
///     (or even metal-free).
/// @param[in] my_chemistry Holds a number of configuration parameters
/// @param[in] my_rates Holds assorted rate data and other internal
///     configuration info.
/// @param[in] sp_densities Specifies the densities of the various species
///     that Grackle evolves (if any) in a format that allows the values to be
///     accessed with the index lookup table. Wherever possible, data should be
///     be accessed through this argument, rather than with @p my_fields
/// @param[in] idx_range Specifies the current index-range
/// @param[in] rxn_rate_buf Holds pre-computed reaction rates for each location
///    in `idx_range`.
inline void calc_dedot_HIdot(double* dedot, double* HIdot, gr_mask_type anydust,
                             const double* rhoH, const gr_mask_type* itmask,
                             const gr_mask_type* itmask_metal,
                             const chemistry_data* my_chemistry,
                             const chemistry_data_storage* my_rates,
                             const SpeciesMultiView<const gr_float>& sp_dens,
                             const IndexRange& idx_range,
                             const FullRxnRateBuf& rxn_rate_buf) {
  if (my_chemistry->primordial_chemistry == 0) {
    return;
  }

  const PartMap<SpKind>& sp_kind_map = my_rates->opaque_storage->sp_kind_map;

  int p_off = sp_kind_map.part_bounds(SpKind::PRIMORDIAL).start;
  GR_INTERNAL_REQUIRE(p_off >= 0, "sanity check failed!");

  const gr_float* de = sp_dens.contig1d_ptr(p_off + PrimordialSpLUT::e);
  const gr_float* HI = sp_dens.contig1d_ptr(p_off + PrimordialSpLUT::HI);
  const gr_float* HII = sp_dens.contig1d_ptr(p_off + PrimordialSpLUT::HII);
  const gr_float* HeI = sp_dens.contig1d_ptr(p_off + PrimordialSpLUT::HeI);
  const gr_float* HeII = sp_dens.contig1d_ptr(p_off + PrimordialSpLUT::HeII);
  const gr_float* HeIII = sp_dens.contig1d_ptr(p_off + PrimordialSpLUT::HeIII);

  // locals
  const double* h2dust = FullRxnRateBuf_h2dust(&rxn_rate_buf);
  const double* const* kcol_buf = FullRxnRateBuf_kcol_bufs(&rxn_rate_buf);
  const double* const* kph_buf = FullRxnRateBuf_kph_bufs(&rxn_rate_buf);

  if (my_chemistry->primordial_chemistry == 1) {
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask[i] != MASK_FALSE) {
        // Compute the electron density rate-of-change

        dedot[i] = +kcol_buf[CollisionalRxnLUT::k1][i] * HI[i] * de[i] +
                   kcol_buf[CollisionalRxnLUT::k3][i] * HeI[i] * de[i] / 4. +
                   kcol_buf[CollisionalRxnLUT::k5][i] * HeII[i] * de[i] / 4. -
                   kcol_buf[CollisionalRxnLUT::k2][i] * HII[i] * de[i] -
                   kcol_buf[CollisionalRxnLUT::k4][i] * HeII[i] * de[i] / 4. -
                   kcol_buf[CollisionalRxnLUT::k6][i] * HeIII[i] * de[i] / 4. +
                   kcol_buf[CollisionalRxnLUT::k57][i] * HI[i] * HI[i] +
                   kcol_buf[CollisionalRxnLUT::k58][i] * HI[i] * HeI[i] / 4. +
                   (kph_buf[PhotoRxnLUT::k24][i] * HI[i] +
                    kph_buf[PhotoRxnLUT::k25][i] * HeII[i] / 4. +
                    kph_buf[PhotoRxnLUT::k26][i] * HeI[i] / 4.);

        // Compute the HI density rate-of-change

        HIdot[i] = -kcol_buf[CollisionalRxnLUT::k1][i] * HI[i] * de[i] +
                   kcol_buf[CollisionalRxnLUT::k2][i] * HII[i] * de[i] -
                   kcol_buf[CollisionalRxnLUT::k57][i] * HI[i] * HI[i] -
                   kcol_buf[CollisionalRxnLUT::k58][i] * HI[i] * HeI[i] / 4. -
                   kph_buf[PhotoRxnLUT::k24][i] * HI[i];
      }
    }
  } else {
    // Include molecular hydrogen rates for HIdot

    const gr_float* HM = sp_dens.contig1d_ptr(p_off + PrimordialSpLUT::HM);
    const gr_float* H2I = sp_dens.contig1d_ptr(p_off + PrimordialSpLUT::H2I);
    const gr_float* H2II = sp_dens.contig1d_ptr(p_off + PrimordialSpLUT::H2II);

    // start calculating HIdot and edot
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask[i] != MASK_FALSE) {
        HIdot[i] =
            -kcol_buf[CollisionalRxnLUT::k1][i] * de[i] * HI[i] -
            kcol_buf[CollisionalRxnLUT::k7][i] * de[i] * HI[i] -
            kcol_buf[CollisionalRxnLUT::k8][i] * HM[i] * HI[i] -
            kcol_buf[CollisionalRxnLUT::k9][i] * HII[i] * HI[i] -
            kcol_buf[CollisionalRxnLUT::k10][i] * H2II[i] * HI[i] / 2. -
            2. * kcol_buf[CollisionalRxnLUT::k22][i] * std::pow(HI[i], 2) *
                HI[i] +
            kcol_buf[CollisionalRxnLUT::k2][i] * HII[i] * de[i] +
            2. * kcol_buf[CollisionalRxnLUT::k13][i] * HI[i] * H2I[i] / 2. +
            kcol_buf[CollisionalRxnLUT::k11][i] * HII[i] * H2I[i] / 2. +
            2. * kcol_buf[CollisionalRxnLUT::k12][i] * de[i] * H2I[i] / 2. +
            kcol_buf[CollisionalRxnLUT::k14][i] * HM[i] * de[i] +
            kcol_buf[CollisionalRxnLUT::k15][i] * HM[i] * HI[i] +
            2. * kcol_buf[CollisionalRxnLUT::k16][i] * HM[i] * HII[i] +
            2. * kcol_buf[CollisionalRxnLUT::k18][i] * H2II[i] * de[i] / 2. +
            kcol_buf[CollisionalRxnLUT::k19][i] * H2II[i] * HM[i] / 2. -
            kcol_buf[CollisionalRxnLUT::k57][i] * HI[i] * HI[i] -
            kcol_buf[CollisionalRxnLUT::k58][i] * HI[i] * HeI[i] / 4. -
            kph_buf[PhotoRxnLUT::k24][i] * HI[i] +
            2.0 * kph_buf[PhotoRxnLUT::k31][i] * H2I[i] / 2.0;

        // Add H2 formation on dust grains

        if (anydust != MASK_FALSE && itmask[i] != MASK_FALSE) {
          HIdot[i] = HIdot[i] - 2. * h2dust[i] * rhoH[i] * HI[i];
        }

        // Compute the electron density rate-of-change

        dedot[i] = +kcol_buf[CollisionalRxnLUT::k1][i] * HI[i] * de[i] +
                   kcol_buf[CollisionalRxnLUT::k3][i] * HeI[i] * de[i] / 4. +
                   kcol_buf[CollisionalRxnLUT::k5][i] * HeII[i] * de[i] / 4. +
                   kcol_buf[CollisionalRxnLUT::k8][i] * HM[i] * HI[i] +
                   kcol_buf[CollisionalRxnLUT::k15][i] * HM[i] * HI[i] +
                   kcol_buf[CollisionalRxnLUT::k17][i] * HM[i] * HII[i] +
                   kcol_buf[CollisionalRxnLUT::k14][i] * HM[i] * de[i] -
                   kcol_buf[CollisionalRxnLUT::k2][i] * HII[i] * de[i] -
                   kcol_buf[CollisionalRxnLUT::k4][i] * HeII[i] * de[i] / 4. -
                   kcol_buf[CollisionalRxnLUT::k6][i] * HeIII[i] * de[i] / 4. -
                   kcol_buf[CollisionalRxnLUT::k7][i] * HI[i] * de[i] -
                   kcol_buf[CollisionalRxnLUT::k18][i] * H2II[i] * de[i] / 2. +
                   kcol_buf[CollisionalRxnLUT::k57][i] * HI[i] * HI[i] +
                   kcol_buf[CollisionalRxnLUT::k58][i] * HI[i] * HeI[i] / 4. +
                   (kph_buf[PhotoRxnLUT::k24][i] * HI[i] +
                    kph_buf[PhotoRxnLUT::k25][i] * HeII[i] / 4. +
                    kph_buf[PhotoRxnLUT::k26][i] * HeI[i] / 4.);
      }
    }
  }

  // Add contribution from HDI photo-dissociation
  if (my_chemistry->primordial_chemistry > 2) {
    const gr_float* HDI = sp_dens.contig1d_ptr(p_off + PrimordialSpLUT::HDI);

    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask[i] != MASK_FALSE) {
        HIdot[i] += kph_buf[PhotoRxnLUT::k31][i] * HDI[i] / 3.0;
      }
    }
  }

  // Add photo-ionization/photo-dissociation of metal species (UV background
  // + radiative transfer)

  if (my_chemistry->metal_chemistry > 0) {
    int m_offset = sp_kind_map.part_bounds(SpKind::METAL).start;
    const gr_float* CI = sp_dens.contig1d_ptr(m_offset + MetalSpLUT::CI);
    const gr_float* OI = sp_dens.contig1d_ptr(m_offset + MetalSpLUT::OI);
    const gr_float* OHI = sp_dens.contig1d_ptr(m_offset + MetalSpLUT::OHI);
    const gr_float* H2OI = sp_dens.contig1d_ptr(m_offset + MetalSpLUT::H2OI);

    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask[i] != MASK_FALSE) {
        dedot[i] = dedot[i] + kph_buf[PhotoRxnLUT::kphCI][i] * CI[i] / 12.0 +
                   kph_buf[PhotoRxnLUT::kphOI][i] * OI[i] / 16.0;
        HIdot[i] = HIdot[i] + kph_buf[PhotoRxnLUT::kdissOH][i] * OHI[i] / 17.0 +
                   kph_buf[PhotoRxnLUT::kdissH2O][i] * H2OI[i] / 18.0;
      }
    }
  }
}

/// updates edot with contributions from chemical reactions
///
/// At the time of writing, these contributions is just H2 formation heating
///
/// @param[in,out] edot Specifies the time derivative of internal energy
///    density for each location in `idx_range`
/// @param[in] anydust Indicates whether we are modelling dust
/// @param[in] rhoH Indicates the mass density of all Hydrogen
/// @param[in] itmask Specifies the `idx_range`'s iteration-mask for this
///    calculation
/// @param[in] itmask_metal Specifies the general metal-focused iteration-mask
///     of the @p idx_range for this calculation. Essentially, it is used to
///     skip metal-related calculations in zones that are extremely metal-poor
///     (or even metal-free).
/// @param[in] internalu Specifies Grackle's internal unit-system
/// @param[in] my_chemistry Holds a number of configuration parameters
/// @param[in] my_rates Holds assorted rate data and other internal
///     configuration info.
/// @param[in] sp_densities Specifies the densities of the various species
///     that Grackle evolves (if any) in a format that allows the values to be
///     accessed with the index lookup table. Wherever possible, data should be
///     be accessed through this argument, rather than with @p my_fields
/// @param[in] idx_range Specifies the current index-range
/// @param[in] logTlininterp_buf Hold values for each location in @p idx_range
///     that are used to linearly interpolate tables with respect to the natural
///     log of @p tgas1d.
/// @param[in] rxn_rate_buf Holds pre-computed reaction rates for each location
///    in `idx_range`.
/// @par History
/// written by:
/// modified1: November, 2025 by Christopher Bignamini & Matthew Abruzzo; C++
/// port
void add_chem_rxn_edot_contrib(double* edot, gr_mask_type anydust,
                               const double* rhoH, const gr_mask_type* itmask,
                               const gr_mask_type* itmask_metal,
                               const InternalGrUnits& internalu,
                               const chemistry_data* my_chemistry,
                               const chemistry_data_storage* my_rates,
                               const SpeciesMultiView<const gr_float>& sp_dens,
                               const IndexRange& idx_range,
                               const LnTLinInterpBuf& logTlininterp_buf,
                               const FullRxnRateBuf& rxn_rate_buf);

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // MISC_RHOSPDOT_PROPS_HPP
