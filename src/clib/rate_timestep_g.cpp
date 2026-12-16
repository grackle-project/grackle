//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Implements the rate_timestep_g function
///
//===----------------------------------------------------------------------===//

// This file was initially generated automatically during conversion of the
// rate_timestep_g function from FORTRAN to C++

#include <cstdio>

#include "grackle.h"
#include "fortran_func_decls.h"
#include "opaque_storage.hpp"
#include "support/index_helper.hpp"
#include "LUT.hpp"
#include "support/status_reporting.hpp"

#include "rate_timestep_g.hpp"

namespace GRIMPL_NAMESPACE_DECL {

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
inline void interpolate_h2_heating_terms_(
    ChemHeatingRates& chemheatrates_buf, IndexRange idx_range,
    const chemistry_data_storage* my_rates, const gr_mask_type* itmask,
    const LnTLinInterpBuf& lnTinterp) {
  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask[i] != MASK_FALSE) {
      chemheatrates_buf.n_cr_n[i] = lnTinterp.interp(my_rates->n_cr_n, i);
      chemheatrates_buf.n_cr_d1[i] = lnTinterp.interp(my_rates->n_cr_d1, i);
      chemheatrates_buf.n_cr_d2[i] = lnTinterp.interp(my_rates->n_cr_d2, i);
    }
  }
}

void rate_timestep_g(double* dedot, double* HIdot, gr_mask_type anydust,
                     const double* rhoH, const gr_mask_type* itmask,
                     double* edot, double chunit, double dom,
                     const chemistry_data* my_chemistry,
                     const chemistry_data_storage* my_rates,
                     const grackle_field_data* my_fields,
                     const SpeciesMultiView<const gr_float>& sp_dens,
                     const IndexRange& idx_range,
                     ChemHeatingRates chemheatrates_buf,
                     const LnTLinInterpBuf& logTlininterp_buf,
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
  FortranView<gr_float***> d(my_fields->density, my_fields->grid_dimension[0],
                             my_fields->grid_dimension[1],
                             my_fields->grid_dimension[2]);
  FortranView<gr_float***> metal(
      my_fields->metal_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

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

        if (anydust != MASK_FALSE) {
          if (metal(i, idx_range.j, idx_range.k) >
              1.e-9 * d(i, idx_range.j, idx_range.k)) {
            HIdot[i] = HIdot[i] - 2. * h2dust[i] * rhoH[i] * HI[i];
          }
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

    // H2 formation heating contributions to edot
    interpolate_h2_heating_terms_(chemheatrates_buf, idx_range, my_rates,
                                  itmask, logTlininterp_buf);

    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask[i] != MASK_FALSE) {
        // H2 formation heating

        // Equation 23 from Omukai (2000)
        double h2heatfac = std::pow(
            (1. + (chemheatrates_buf.n_cr_n[i] /
                   (dom * (HI[i] * chemheatrates_buf.n_cr_d1[i] +
                           H2I[i] * 0.5 * chemheatrates_buf.n_cr_d2[i])))),
            (-1.));

        // We only want to apply this if the formation dominates, but we
        // need to apply it outside the delta calculation.

        // formation channels: H- + H (k8, 3.53 eV), H2+ + H (k10, 1.83 eV),
        // 3-body (k22, 4.48 eV); collisional dissociation (k13, -4.48 eV)
        double H2delta =
            HI[i] *
            ((3.53 * kcol_buf[CollisionalRxnLUT::k8][i] * HM[i] +
              1.83 * kcol_buf[CollisionalRxnLUT::k10][i] * H2II[i] / 2. +
              4.48 * kcol_buf[CollisionalRxnLUT::k22][i] *
                  std::pow(HI[i], 2.)) *
                 h2heatfac -
             4.48 * kcol_buf[CollisionalRxnLUT::k13][i] * H2I[i] / 2.);

        // ! corrected by GC 202002
        // !          if(H2delta.gt.0._DKIND) then
        // !            H2delta = H2delta * h2heatfac
        // !          endif

        if (anydust != MASK_FALSE) {
          if (metal(i, idx_range.j, idx_range.k) >
              1.e-9 * d(i, idx_range.j, idx_range.k)) {
            H2delta =
                H2delta + h2dust[i] * HI[i] * rhoH[i] * (0.2 + 4.2 * h2heatfac);
          }
        }

        //        H2dmag = abs(H2delta)/(
        // &          HI(i,j,k)*( k22(i) * HI(i,j,k)**2._DKIND
        // &                    + k13(i) * H2I(i,j,k)/2._DKIND))
        //        tau = (H2dmag/1e-5_DKIND)**-1.0_DKIND
        //        tau = max(tau, 1.e-5_DKIND)
        //        atten = min((1.-exp(-tau))/tau,1._DKIND)
        double atten = 1.;
        edot[i] = edot[i] + chunit * H2delta * atten;
        //      &       + H2I(i,j,k)*( k21(i) * HI(i,j,k)**2.0_DKIND
        //      &                    - k23(i) * H2I(i,j,k))
        // H * (k22 * H^2 - k13 * H_2) + H_2 * (k21 * H^2 - k23 * H_2) */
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

  return;
}

}  // namespace GRIMPL_NAMESPACE_DECL
