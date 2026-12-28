//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Implements @ref add_chem_rxn_edot_contrib
///
//===----------------------------------------------------------------------===//

#include "grackle.h"
#include "fortran_func_decls.h"
#include "internal_units.hpp"
#include "LUT.hpp"
#include "misc_rhospdot_props.hpp"
#include "opaque_storage.hpp"
#include "support/index_helper.hpp"
#include "support/status_reporting.hpp"

namespace GRIMPL_NAMESPACE_DECL {

void add_chem_rxn_edot_contrib(double* edot, gr_mask_type anydust,
                               const double* rhoH, const gr_mask_type* itmask,
                               const gr_mask_type* itmask_metal,
                               const InternalGrUnits& internalu,
                               const chemistry_data* my_chemistry,
                               const chemistry_data_storage* my_rates,
                               const SpeciesMultiView<const gr_float>& sp_dens,
                               const IndexRange& idx_range,
                               const LnTLinInterpBuf& logTlininterp_buf,
                               const FullRxnRateBuf& rxn_rate_buf) {
  if (my_chemistry->primordial_chemistry <= 1) {
    return;
  }

  const double dom = internalu_calc_dom_(internalu);
  const double chunit = internalu_get_chunit_(internalu);

  const PartMap<SpKind>& sp_kind_map = my_rates->opaque_storage->sp_kind_map;

  int p_off = sp_kind_map.part_bounds(SpKind::PRIMORDIAL).start;
  GR_INTERNAL_REQUIRE(p_off >= 0, "sanity check failed!");

  const gr_float* HI = sp_dens.contig1d_ptr(p_off + PrimordialSpLUT::HI);
  const gr_float* HM = sp_dens.contig1d_ptr(p_off + PrimordialSpLUT::HM);
  const gr_float* H2I = sp_dens.contig1d_ptr(p_off + PrimordialSpLUT::H2I);
  const gr_float* H2II = sp_dens.contig1d_ptr(p_off + PrimordialSpLUT::H2II);

  // locals
  const double* h2dust = FullRxnRateBuf_h2dust(&rxn_rate_buf);
  const double* const* kcol_buf = FullRxnRateBuf_kcol_bufs(&rxn_rate_buf);

  // add H2 formation heating contributions to edot
  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask[i] != MASK_FALSE) {
      // H2 formation heating

      // Equation 23 from Omukai (2000)
      double n_cr_n = logTlininterp_buf.interp(my_rates->n_cr_n, i);
      double n_cr_d1 = logTlininterp_buf.interp(my_rates->n_cr_d1, i);
      double n_cr_d2 = logTlininterp_buf.interp(my_rates->n_cr_d2, i);
      double h2heatfac = std::pow(
          (1. + (n_cr_n / (dom * (HI[i] * n_cr_d1 + H2I[i] * 0.5 * n_cr_d2)))),
          (-1.));

      // We only want to apply this if the formation dominates, but we
      // need to apply it outside the delta calculation.

      // formation channels: H- + H (k8, 3.53 eV), H2+ + H (k10, 1.83 eV),
      // 3-body (k22, 4.48 eV); collisional dissociation (k13, -4.48 eV)
      double H2delta =
          HI[i] *
          ((3.53 * kcol_buf[CollisionalRxnLUT::k8][i] * HM[i] +
            1.83 * kcol_buf[CollisionalRxnLUT::k10][i] * H2II[i] / 2. +
            4.48 * kcol_buf[CollisionalRxnLUT::k22][i] * std::pow(HI[i], 2.)) *
               h2heatfac -
           4.48 * kcol_buf[CollisionalRxnLUT::k13][i] * H2I[i] / 2.);

      // ! corrected by GC 202002
      // !          if(H2delta.gt.0._DKIND) then
      // !            H2delta = H2delta * h2heatfac
      // !          endif

      if (anydust != MASK_FALSE && itmask[i] != MASK_FALSE) {
        H2delta =
            H2delta + h2dust[i] * HI[i] * rhoH[i] * (0.2 + 4.2 * h2heatfac);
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

}  // namespace GRIMPL_NAMESPACE_DECL
