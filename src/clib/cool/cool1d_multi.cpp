//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Implements the cool1d_multi_g function
///
//===----------------------------------------------------------------------===//

// This file was initially generated automatically during conversion of the
// cool1d_multi_g function from FORTRAN to C++

#include <vector>

#include "cool/cool1d_multi.hpp"
#include "chem_model/species.hpp"
#include "cool/TabMDSpCooler.hpp"
#include "LUT.hpp"
#include "dust/solver.hpp"
#include "grackle.h"
#include "grackle_macros.h"
#include "internal_units.hpp"
#include "interpolate.hpp"
#include "internal_types.hpp"
#include "interp_grid.hpp"
#include "lnT_prep.hpp"
#include "opaque_storage.hpp"
#include "phys_constants.hpp"
#include "support/config.hpp"
#include "support/View.hpp"
#include "tabulated/cool1d_cloudy.hpp"
#include "tabulated/cool1d_cloudy_old_tables.hpp"
#include "utils-cpp.hpp"

namespace GRIMPL_NAMESPACE_DECL {

/// @brief responsible for "simple" edot contributions from species
///
/// In this context "simple" could refer to either:
/// - the fact that the only relevant species are the ones involved in the
///   simplest chemical network (primordial_chemistry == 1)
/// - the fact that all included cooling contributions can generally be written
///   contribution is `term * rho_spA * rho_spB^n` where `term` is a quantity
///   interpolated with respect to the standard 1d Tgas table and `n` is 1 or 2.
///   (the notable exception here is Bremsstrahlung)
///
/// Longer term, it probably makes sense to embrace the latter definition for
/// code-organization organization purposes and performance purposes. There's
/// actually a significant opportunity for optimizing the performance of the
/// logic if we embrace the latter definition (although I remain somewhat
/// skeptical that this logic is expensive enough compared to the rest of
/// Grackle to warrant time-investment & additional complexity that derives
/// from such optimization)
class SimpleSpeciesEdotCalculator {
  int prim_offset_;

public:
  explicit SimpleSpeciesEdotCalculator(const PartMap<SpKind>& sp_kind_map) {
    int prim_offset = sp_kind_map.part_bounds(SpKind::PRIMORDIAL).start;
    if (prim_offset >= 0) {
      prim_offset_ = prim_offset;
    } else {
      // it might be more sensible to avoid constructing this object if there
      // aren't any species than implementing a null-state
      prim_offset_ = -1;
    }
  }

  int num_scratch_buf_elements(int nelem_per_buf) const {
    if (prim_offset_ < 0) {
      return 0;
    }
    return 12 * nelem_per_buf;
  }

  void update_edot(double* edot, const double* tgas, const gr_mask_type* itmask,
                   const chemistry_data_storage* my_rates,
                   const IndexRange& idx_range,
                   SpeciesMultiView<const gr_float> rhosp, double dom,
                   const LnTLinInterpBuf& lnTinterp,
                   double* scratch_ptr) const {
    if (prim_offset_ < 0) {
      return;  // no-op
    }
    int offset = prim_offset_;
    const gr_float* de = rhosp.contig1d_ptr(offset + PrimordialSpLUT::e);
    const gr_float* HI = rhosp.contig1d_ptr(offset + PrimordialSpLUT::HI);
    const gr_float* HII = rhosp.contig1d_ptr(offset + PrimordialSpLUT::HII);
    const gr_float* HeI = rhosp.contig1d_ptr(offset + PrimordialSpLUT::HeI);
    const gr_float* HeII = rhosp.contig1d_ptr(offset + PrimordialSpLUT::HeII);
    const gr_float* HeIII = rhosp.contig1d_ptr(offset + PrimordialSpLUT::HeIII);

    // get the scratch buffers
    int elem_per_buf = idx_range.i_stop;
    double* ceHI = scratch_ptr;
    scratch_ptr += elem_per_buf;
    double* ceHeI = scratch_ptr;
    scratch_ptr += elem_per_buf;
    double* ceHeII = scratch_ptr;
    scratch_ptr += elem_per_buf;
    double* ciHI = scratch_ptr;
    scratch_ptr += elem_per_buf;
    double* ciHeI = scratch_ptr;
    scratch_ptr += elem_per_buf;
    double* ciHeIS = scratch_ptr;
    scratch_ptr += elem_per_buf;
    double* ciHeII = scratch_ptr;
    scratch_ptr += elem_per_buf;
    double* reHII = scratch_ptr;
    scratch_ptr += elem_per_buf;
    double* reHeII1 = scratch_ptr;
    scratch_ptr += elem_per_buf;
    double* reHeII2 = scratch_ptr;
    scratch_ptr += elem_per_buf;
    double* reHeIII = scratch_ptr;  // NOLINT(misc-confusable-identifiers)
    scratch_ptr += elem_per_buf;
    double* brem = scratch_ptr;

    // Lookup cooling values via interpolation
    for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
      if (itmask[i] != MASK_FALSE) {
        ceHI[i] = lnTinterp.interp(my_rates->ceHI, i);
        ceHeI[i] = lnTinterp.interp(my_rates->ceHeI, i);
        ceHeII[i] = lnTinterp.interp(my_rates->ceHeII, i);
        ciHI[i] = lnTinterp.interp(my_rates->ciHI, i);
        ciHeI[i] = lnTinterp.interp(my_rates->ciHeI, i);
        ciHeIS[i] = lnTinterp.interp(my_rates->ciHeIS, i);
        ciHeII[i] = lnTinterp.interp(my_rates->ciHeII, i);
        reHII[i] = lnTinterp.interp(my_rates->reHII, i);
        reHeII1[i] = lnTinterp.interp(my_rates->reHeII1, i);
        reHeII2[i] = lnTinterp.interp(my_rates->reHeII2, i);
        reHeIII[i] = lnTinterp.interp(my_rates->reHeIII, i);
        brem[i] = lnTinterp.interp(my_rates->brem, i);
      }
    }

    // Compute the cooling function

    for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
      if (itmask[i] != MASK_FALSE) {
        edot[i] += (

            // Collisional excitations

            -ceHI[i] * HI[i] * de[i]                              // ce of HI
            - ceHeI[i] * HeII[i] * std::pow(de[i], 2) * dom / 4.  // ce of HeI
            - ceHeII[i] * HeII[i] * de[i] / 4.                    // ce of HeII

            // Collisional ionizations

            - ciHI[i] * HI[i] * de[i]                              // ci of HI
            - ciHeI[i] * HeI[i] * de[i] / 4.                       // ci of HeI
            - ciHeII[i] * HeII[i] * de[i] / 4.                     // ci of HeII
            - ciHeIS[i] * HeII[i] * std::pow(de[i], 2) * dom / 4.  // ci of HeIS

            // Recombinations

            - reHII[i] * HII[i] * de[i]           // re of HII
            - reHeII1[i] * HeII[i] * de[i] / 4.   // re of HeII
            - reHeII2[i] * HeII[i] * de[i] / 4.   // re of HeII
            - reHeIII[i] * HeIII[i] * de[i] / 4.  // re of HeIII

            // Bremsstrahlung

            - brem[i] * (HII[i] + HeII[i] / 4. + HeIII[i]) * de[i]

        );

        if (edot[i] != edot[i]) {
          OMP_PRAGMA_CRITICAL {
            eprintf("NaN in edot[1]:  %d %d %d %g %g %g %g %g %g %g %g\n", i,
                    idx_range.j, idx_range.k, edot[i], HI[i], HII[i], HeI[i],
                    HeII[i], HeIII[i], de[i], tgas[i]);
          }
        }
      }
    }
  }
};

void cool1d_multi(double* edot, double* alpha_continuum, const double* tgas,
                  const double* mmw, const double* metallicity,
                  const double* rhoH, const double* nelec_times_mH,
                  const gr_mask_type* itmask, const gr_mask_type* itmask_metal,
                  chemistry_data* my_chemistry,
                  chemistry_data_storage* my_rates,
                  grackle_field_data* my_fields,
                  SpeciesMultiView<const gr_float> sp_densities,
                  photo_rate_storage my_uvb_rates, InternalGrUnits internalu,
                  IndexRange idx_range, LnTLinInterpBuf logTlininterp_buf,
                  CoolHeatScratchBuf coolingheating_buf) {
  FortranView<gr_float***> d(my_fields->density, my_fields->grid_dimension[0],
                             my_fields->grid_dimension[1],
                             my_fields->grid_dimension[2]);
  FortranView<gr_float***> de(
      my_fields->e_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<gr_float***> HI(
      my_fields->HI_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<gr_float***> HII(
      my_fields->HII_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<gr_float***> HeI(
      my_fields->HeI_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<gr_float***> HeII(
      my_fields->HeII_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<gr_float***> HeIII(
      my_fields->HeIII_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<gr_float***> HM(
      my_fields->HM_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<gr_float***> H2I(
      my_fields->H2I_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<gr_float***> H2II(
      my_fields->H2II_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<gr_float***> HDI(
      my_fields->HDI_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<gr_float***> metal(
      my_fields->metal_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<gr_float***> Vheat(
      my_fields->volumetric_heating_rate, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<gr_float***> Mheat(
      my_fields->specific_heating_rate, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<gr_float***> photogamma(
      my_fields->RT_heating_rate, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

  // Declare some constants:
  const double mh_local_var = constants::mH_grflt;

  // Locals
  int i, iZscale, mycmbTfloor;
  double dom, qq, vibl, zr, hdlte1, hdlow1, fudge, gphdl1, dom_inv, tau,
      ciefudge, coolunit, tbase1, nSSh, nratio, nssh_he, nratio_he, fSShHI,
      fSShHeI, ih2cox;
  double comp1, comp2;

  // Performing heap allocations for all of the subsequent buffers within this
  // function is a major impediment to (i) CPU performance and (ii) adding GPU
  // support to Grackle. Future work should work on addressing this
  // - in the immediate short-term, we need to focus on aggregating these
  //   variables into logically organized structs. In a lot of cases, it
  //   may make sense to move the buffers into the existing CoolHeatScratchBuf
  //   struct.
  // - in the longer term the goal is to refactor this logic to remove as many
  //   of these buffers as possible (without crippling cache performance on
  //   CPUs)

  std::vector<double> gaHI(my_fields->grid_dimension[0]);
  std::vector<double> gaH2(my_fields->grid_dimension[0]);
  std::vector<double> gaHe(my_fields->grid_dimension[0]);
  std::vector<double> gaHp(my_fields->grid_dimension[0]);
  std::vector<double> gael(my_fields->grid_dimension[0]);
  std::vector<double> h2lte(my_fields->grid_dimension[0]);
  std::vector<double> galdl(my_fields->grid_dimension[0]);
  std::vector<double> cieY06(my_fields->grid_dimension[0]);

  std::vector<double> LCIE(my_fields->grid_dimension[0]);

  // todo: it probably makes sense to construct this object while initializing
  //       a grackle configuration (it will save a marginal amount of overhead)
  SimpleSpeciesEdotCalculator simple_sp_edot_calc(
      my_rates->opaque_storage->sp_kind_map);

  int scratch_size = std::max(
      simple_sp_edot_calc.num_scratch_buf_elements(sp_densities.extent(1)),
      TabMDSpCooler::num_scratch_buf_elements(sp_densities.extent(1)));

  std::vector<double> scratch_buf(scratch_size);

  const gr_opaque_storage& opaque_storage = *my_rates->opaque_storage;

  // Iteration mask
  std::vector<gr_mask_type> itmask_tab(my_fields->grid_dimension[0]);

  // \\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\/////////////////////////////////
  // =======================================================================

  // Set units

  dom = internalu_calc_dom_(internalu);
  dom_inv = 1. / dom;
  tbase1 = internalu.tbase1;
  coolunit = internalu.coolunit;

  zr = 1. / (internalu.a_value * internalu.a_units) - 1.;
  fudge = 1.;

  // Set compton cooling coefficients (and temperature)

  comp1 = my_rates->comp * std::pow((1. + zr), 4);
  comp2 = internalu_calc_Tcmb_(internalu);

  // multiplicative factor for including/excluding H2 cooling
  ih2cox = (double)(my_chemistry->ih2co);

  const LnTLinInterpBuf& lnTinterp = logTlininterp_buf;

  // --- 6 species cooling ---
  if (my_chemistry->primordial_chemistry != 0) {
    simple_sp_edot_calc.update_edot(edot, tgas, itmask, my_rates, idx_range,
                                    sp_densities, dom, lnTinterp,
                                    scratch_buf.data());
  }

  // --- H2 cooling ---

  if (my_chemistry->primordial_chemistry > 1) {
    // Chiaki & Wise (2019) H2 cooling rate
    if (my_chemistry->h2_cooling_rate == 3) {
      // this model is handled below (alongside calculation of species-specific
      // cooling contributions from multidimensional tables)

      // Glover & Abel (2008) H2 cooling rate
    } else if (my_chemistry->h2_cooling_rate == 2) {
      for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask[i] != MASK_FALSE) {
          gaHI[i] = lnTinterp.interp(my_rates->GAHI, i);
          gaH2[i] = lnTinterp.interp(my_rates->GAH2, i);
          gaHe[i] = lnTinterp.interp(my_rates->GAHe, i);
          gaHp[i] = lnTinterp.interp(my_rates->GAHp, i);
          gael[i] = lnTinterp.interp(my_rates->GAel, i);
          h2lte[i] = lnTinterp.interp(my_rates->H2LTE, i);
        }
      }

      for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask[i] != MASK_FALSE) {
#ifdef OPTICAL_DEPTH_FUDGE
          nH2 = 0.5 * H2I(i, idx_range.j, idx_range.k);
          nother = (HeI(i, idx_range.j, idx_range.k) +
                    HeII(i, idx_range.j, idx_range.k) +
                    HeIII(i, idx_range.j, idx_range.k)) /
                       4. +
                   HI(i, idx_range.j, idx_range.k) +
                   HII(i, idx_range.j, idx_range.k) +
                   de(i, idx_range.j, idx_range.k);
          double fH2 = nH2 / (nH2 + nother);
          fudge = std::sqrt(
              (40. *
               std::pow(
                   10.,
                   (4.8 * std::sqrt(std::max(std::log10(tgas[i]), 2.) - 2.))) /
               std::pow(fH2, 2)) /
              ((nH2 + nother) * dom));
          fudge = std::fmin(fudge, 1.);
#endif /* OPTICAL_DEPTH_FUDGE */
          // Note that this optical depth approximation comes from
          // RA04.
          if (my_chemistry->h2_optical_depth_approximation == 1) {
            fudge = std::pow(
                (0.76 * d(i, idx_range.j, idx_range.k) * dom / 8.e9), (-0.45));
            fudge = std::fmin(fudge, 1.);
          } else {
            fudge = 1.;
          }
          galdl[i] = gaHI[i] * HI(i, idx_range.j, idx_range.k) +
                     gaH2[i] * H2I(i, idx_range.j, idx_range.k) / 2. +
                     gaHe[i] * HeI(i, idx_range.j, idx_range.k) / 4. +
                     gaHp[i] * HII(i, idx_range.j, idx_range.k) +
                     gael[i] * de(i, idx_range.j, idx_range.k);
          // gphdl1 = gphdl(i)/dom
          gphdl1 = h2lte[i] / dom;
          edot[i] = edot[i] - ih2cox * fudge *
                                  H2I(i, idx_range.j, idx_range.k) * h2lte[i] /
                                  (1. + gphdl1 / galdl[i]) / (2. * dom);
        }
      }

      // Galli & Palla (1998) H2 cooling rate
    } else if (my_chemistry->h2_cooling_rate == 1) {
      for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask[i] != MASK_FALSE) {
          coolingheating_buf.gpldl[i] =
              lnTinterp.interp(my_rates->GP99LowDensityLimit, i);
          coolingheating_buf.gphdl[i] =
              lnTinterp.interp(my_rates->GP99HighDensityLimit, i);
        }
      }

      for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask[i] != MASK_FALSE) {
#define NO_OPTICAL_DEPTH_FUDGE
#ifdef OPTICAL_DEPTH_FUDGE
          nH2 = 0.5 * H2I(i, idx_range.j, idx_range.k);
          nother = (HeI(i, idx_range.j, idx_range.k) +
                    HeII(i, idx_range.j, idx_range.k) +
                    HeIII(i, idx_range.j, idx_range.k)) /
                       4. +
                   HI(i, idx_range.j, idx_range.k) +
                   HII(i, idx_range.j, idx_range.k) +
                   de(i, idx_range.j, idx_range.k);
          double fH2 = nH2 / (nH2 + nother);
          // TODO: code duplication with line 726
          fudge = std::sqrt(
              (40. *
               std::pow(
                   10.,
                   (4.8 * std::sqrt(std::max(std::log10(tgas[i]), 2.) - 2.))) /
               std::pow(fH2, 2)) /
              ((nH2 + nother) * dom)) fudge = std::fmin(fudge, 1.);
#endif /* OPTICAL_DEPTH_FUDGE */
          // Note that this optical depth approximation comes from
          // RA04.
          if (my_chemistry->h2_optical_depth_approximation == 1) {
            fudge = std::pow(
                (0.76 * d(i, idx_range.j, idx_range.k) * dom / 8.e9), (-0.45));
            fudge = std::fmin(fudge, 1.);
          } else {
            fudge = 1.;
          }
          gphdl1 = coolingheating_buf.gphdl[i] /
                   (HI(i, idx_range.j, idx_range.k) * dom);
          edot[i] = edot[i] - ih2cox * fudge *
                                  H2I(i, idx_range.j, idx_range.k) *
                                  coolingheating_buf.gphdl[i] /
                                  (1. + gphdl1 / coolingheating_buf.gpldl[i]) /
                                  (2. * dom);
        }
      }

      // Lepp & Shull (1983) H2 cooling rate
    } else if (my_chemistry->h2_cooling_rate == 0) {
      for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask[i] != MASK_FALSE) {
          coolingheating_buf.hyd01k[i] = lnTinterp.interp(my_rates->hyd01k, i);
          coolingheating_buf.h2k01[i] = lnTinterp.interp(my_rates->h2k01, i);
          coolingheating_buf.vibh[i] = lnTinterp.interp(my_rates->vibh, i);
          coolingheating_buf.roth[i] = lnTinterp.interp(my_rates->roth, i);
          coolingheating_buf.rotl[i] = lnTinterp.interp(my_rates->rotl, i);
        }
      }

      for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask[i] != MASK_FALSE) {
          qq = 1.2 * std::pow((HI(i, idx_range.j, idx_range.k) * dom), 0.77) +
               std::pow((H2I(i, idx_range.j, idx_range.k) * dom / 2.), 0.77);
          vibl =
              (HI(i, idx_range.j, idx_range.k) * coolingheating_buf.hyd01k[i] +
               H2I(i, idx_range.j, idx_range.k) / 2. *
                   coolingheating_buf.h2k01[i]) *
              dom * 8.18e-13;

#ifdef OPTICAL_DEPTH_FUDGE
          nH2 = 0.5 * H2I(i, idx_range.j, idx_range.k);
          nother = (HeI(i, idx_range.j, idx_range.k) +
                    HeII(i, idx_range.j, idx_range.k) +
                    HeIII(i, idx_range.j, idx_range.k)) /
                       4. +
                   HI(i, idx_range.j, idx_range.k) +
                   HII(i, idx_range.j, idx_range.k) +
                   de(i, idx_range.j, idx_range.k);
          double fH2 = nH2 / (nH2 + nother);
          fudge = std::sqrt(
              (40. *
               std::pow(
                   10.,
                   (4.8 * std::sqrt(std::max(std::log10(tgas[i]), 2.) - 2.))) /
               std::pow(fH2, 2)) /
              ((nH2 + nother) * dom)) fudge = std::fmin(fudge, 1.);
#endif /* OPTICAL_DEPTH_FUDGE */

          edot[i] =
              edot[i] -
              ih2cox * fudge * H2I(i, idx_range.j, idx_range.k) *
                  (coolingheating_buf.vibh[i] /
                       (1. + coolingheating_buf.vibh[i] /
                                 std::fmax(vibl, tiny_fortran_val)) +
                   coolingheating_buf.roth[i] /
                       (1. + coolingheating_buf.roth[i] /
                                 std::fmax(qq * coolingheating_buf.rotl[i],
                                           tiny_fortran_val))) /
                  2. / dom;
        }
      }
    }

    // CIE
    // cooling from H2-H2 and He-H2 collisional induced emission comes
    //- with its own radiative transfer correction as discussed in
    //- Ripamonti & Abel 2003
    if (my_chemistry->cie_cooling == 1) {
      for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask[i] != MASK_FALSE) {
          // Only calculate if H2I(i) is a substantial fraction
          if (d(i, idx_range.j, idx_range.k) * dom > 1e10) {
            double cieco = lnTinterp.interp(my_rates->cieco, i);

            tau = std::pow(((d(i, idx_range.j, idx_range.k) / 2e16) * dom),
                           2.8);  // 2e16 is in units of cm^-3
            tau = std::fmax(tau, 1.e-5);
            ciefudge = std::fmin((1. - std::exp(-tau)) / tau, 1.);
            // Matt's attempt at a second exponentialier cutoff
            tau = std::pow(((d(i, idx_range.j, idx_range.k) / 2.e18) * dom),
                           8.);  // 2e18 is in units of cm^-3
            tau = std::fmax(tau, 1.e-5);
            ciefudge = ciefudge * std::fmin((1.f - std::exp(-tau)) / tau, 1.);
            // ciefudge, which is applied to the continuum, is applied to edot
            edot[i] = ciefudge *
                      (edot[i] - H2I(i, idx_range.j, idx_range.k) *
                                     (d(i, idx_range.j, idx_range.k) * cieco));
          }
        }
      }
      // CIE H2 cooling using Yoshida et al. (2006)
    } else if (my_chemistry->cie_cooling == 2) {
      for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask[i] != MASK_FALSE) {
          cieY06[i] = lnTinterp.interp(my_rates->cieY06, i);
          LCIE[i] = -cieY06[i] *
                    std::pow((H2I(i, idx_range.j, idx_range.k) / 2.e0), 2);
          edot[i] = edot[i] + LCIE[i];
        }
      }
    }
  }

  // --- Cooling from HD ---

  if (my_chemistry->primordial_chemistry > 2) {
    // Chiaki & Wise (2019) HD cooling rate
    if (my_chemistry->hd_cooling_rate == 1) {
      // this model is handled below (alongside calculation of species-specific
      // cooling contributions from multidimensional tables)

      // Coppola et al (2011) and Wrathmall, Gusdorf, & Flower (2007) HD cooling
      // rate
    } else if (my_chemistry->hd_cooling_rate == 0) {
      for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask[i] != MASK_FALSE) {
          // CMB cooling floor
          if (tgas[i] > comp2) {
            coolingheating_buf.hdlte[i] = lnTinterp.interp(my_rates->HDlte, i);
            coolingheating_buf.hdlow[i] = lnTinterp.interp(my_rates->HDlow, i);
          } else {
            coolingheating_buf.hdlte[i] = tiny_fortran_val;
            coolingheating_buf.hdlow[i] = tiny_fortran_val;
          }
        }
      }

      for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask[i] != MASK_FALSE) {
          // old (incorrect) way:
          //              hdlte1 = hdlte(i)/(HDI(i,j,k)*dom/2._DKIND)
          //              hdlow1 = max(hdlow(i), tiny)
          //              edot(i) = edot(i) - HDI(i,j,k)*
          //    .                     (hdlte1/(1._DKIND +
          //    hdlte1/hdlow1)/(2._DKIND*dom))
          // new (correct) way: (april 4, 2007)
          hdlte1 = coolingheating_buf.hdlte[i] /
                   (HI(i, idx_range.j, idx_range.k) * dom);
          hdlow1 = std::fmax(coolingheating_buf.hdlow[i], tiny_fortran_val);
          edot[i] = edot[i] -
                    HDI(i, idx_range.j, idx_range.k) *
                        (coolingheating_buf.hdlte[i] / (1. + hdlte1 / hdlow1)) /
                        (3. * dom);
        }
      }
    }
  }

  // --- Compute (external) radiative heating terms ---
  // Photoionization heating

  if (my_chemistry->primordial_chemistry > 0) {
    if (my_chemistry->self_shielding_method == 0) {  // no shielding
      for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask[i] != MASK_FALSE) {
          edot[i] =
              edot[i] +
              (double)(my_chemistry->ipiht) *
                  (my_uvb_rates.piHI *
                       HI(i, idx_range.j, idx_range.k)  // pi of HI
                   + my_uvb_rates.piHeI * HeI(i, idx_range.j, idx_range.k) *
                         0.25  // pi of HeI
                   + my_uvb_rates.piHeII * HeII(i, idx_range.j, idx_range.k) *
                         0.25  // pi of HeII
                   ) /
                  dom;
        }
      }

    } else if (my_chemistry->self_shielding_method == 1) {
      // approximate self shielding using Eq. 13 and 14 from
      // Rahmati et. al. 2013 (MNRAS, 430, 2427-2445)
      // to shield HI, while leaving HeI and HeII optically thin

      for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask[i] != MASK_FALSE) {
          if (my_uvb_rates.k24 < tiny8) {
            fSShHI = 1.;
          } else {
            nSSh = 6.73e-3 *
                   std::pow((my_uvb_rates.crsHI / 2.49e-18), (-2. / 3.)) *
                   std::pow((tgas[i] / 1.0e4), (0.17)) *
                   std::pow((my_uvb_rates.k24 / tbase1 / 1.0e-12), (2. / 3.));
            nratio = (HI(i, idx_range.j, idx_range.k) +
                      HII(i, idx_range.j, idx_range.k)) *
                     dom / nSSh;
            fSShHI = 0.98 * std::pow((1. + std::pow(nratio, (1.64))), (-2.28)) +
                     0.02 * std::pow((1. + nratio), (-0.84));
          }

          edot[i] =
              edot[i] + (double)(my_chemistry->ipiht) *
                            (my_uvb_rates.piHI *
                                 HI(i, idx_range.j, idx_range.k) * fSShHI +
                             my_uvb_rates.piHeI *
                                 HeI(i, idx_range.j, idx_range.k) * 0.25 +
                             my_uvb_rates.piHeII *
                                 HeII(i, idx_range.j, idx_range.k) * 0.25) /
                            dom;
        }
      }

    } else if (my_chemistry->self_shielding_method == 2) {
      // Better self-shielding in HI using Eq. 13 and 14 from
      // Rahmati et. al. 2013 (MNRAS, 430, 2427-2445)
      // approximate self shielding in HeI and HeII

      for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask[i] != MASK_FALSE) {
          // HI self shielding ratio
          if (my_uvb_rates.k24 < tiny8) {
            fSShHI = 1.;
          } else {
            nSSh = 6.73e-3 *
                   std::pow((my_uvb_rates.crsHI / 2.49e-18), (-2. / 3.)) *
                   std::pow((tgas[i] / 1.0e4), (0.17)) *
                   std::pow((my_uvb_rates.k24 / tbase1 / 1.0e-12), (2. / 3.));
            nratio = (HI(i, idx_range.j, idx_range.k) +
                      HII(i, idx_range.j, idx_range.k)) *
                     dom / nSSh;
            fSShHI = 0.98 * std::pow((1. + std::pow(nratio, (1.64))), (-2.28)) +
                     0.02 * std::pow((1. + nratio), (-0.84));
          }

          // HeI self shielding ratio
          if (my_uvb_rates.k26 < tiny8) {
            fSShHeI = 1.;
          } else {
            nssh_he =
                6.73e-3 *
                std::pow((my_uvb_rates.crsHeI / 2.49e-18), (-2. / 3.)) *
                std::pow((tgas[i] / 1.0e4), (0.17)) *
                std::pow((my_uvb_rates.k26 / tbase1 / 1.0e-12), (2. / 3.));
            nratio_he = 0.25 *
                        (HeI(i, idx_range.j, idx_range.k) +
                         HeII(i, idx_range.j, idx_range.k) +
                         HeIII(i, idx_range.j, idx_range.k)) *
                        dom / nssh_he;
            fSShHeI =
                0.98 * std::pow((1. + std::pow(nratio_he, (1.64))), (-2.28)) +
                0.02 * std::pow((1. + nratio_he), (-0.84));
          }

          edot[i] = edot[i] +
                    (double)(my_chemistry->ipiht) *
                        (my_uvb_rates.piHI * HI(i, idx_range.j, idx_range.k) *
                             fSShHI +
                         my_uvb_rates.piHeI * HeI(i, idx_range.j, idx_range.k) *
                             0.25 * fSShHeI +
                         my_uvb_rates.piHeII *
                             HeII(i, idx_range.j, idx_range.k) * 0.25) /
                        dom;
        }
      }

    } else if (my_chemistry->self_shielding_method == 3) {
      // shielding using Eq. 13 and 14 from
      // Rahmati et. al. 2013 (MNRAS, 430, 2427-2445)
      // in HI and HeI, but ignoring HeII heating entirely

      for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask[i] != MASK_FALSE) {
          // HI self shielding ratio
          if (my_uvb_rates.k24 < tiny8) {
            fSShHI = 1.;
          } else {
            nSSh = 6.73e-3 *
                   std::pow((my_uvb_rates.crsHI / 2.49e-18), (-2. / 3.)) *
                   std::pow((tgas[i] / 1.0e4), (0.17)) *
                   std::pow((my_uvb_rates.k24 / tbase1 / 1.0e-12), (2. / 3.));
            nratio = (HI(i, idx_range.j, idx_range.k) +
                      HII(i, idx_range.j, idx_range.k)) *
                     dom / nSSh;
            fSShHI = 0.98 * std::pow((1. + std::pow(nratio, (1.64))), (-2.28)) +
                     0.02 * std::pow((1. + nratio), (-0.84));
          }

          // HeI self shielding ratio
          if (my_uvb_rates.k26 < tiny8) {
            fSShHeI = 1.;
          } else {
            nssh_he =
                6.73e-3 *
                std::pow((my_uvb_rates.crsHeI / 2.49e-18), (-2. / 3.)) *
                std::pow((tgas[i] / 1.0e4), (0.17)) *
                std::pow((my_uvb_rates.k26 / tbase1 / 1.0e-12), (2. / 3.));
            nratio_he = 0.25 *
                        (HeI(i, idx_range.j, idx_range.k) +
                         HeII(i, idx_range.j, idx_range.k) +
                         HeIII(i, idx_range.j, idx_range.k)) *
                        dom / nssh_he;
            fSShHeI =
                0.98 * std::pow((1. + std::pow(nratio_he, (1.64))), (-2.28)) +
                0.02 * std::pow((1. + nratio_he), (-0.84));
          }

          edot[i] =
              edot[i] + (double)(my_chemistry->ipiht) *
                            (my_uvb_rates.piHI *
                                 HI(i, idx_range.j, idx_range.k) * fSShHI +
                             my_uvb_rates.piHeI *
                                 HeI(i, idx_range.j, idx_range.k) * fSShHeI) /
                            dom;

          // Ignoring HeII heating (HeII heating rate -> 0)
        }
      }
    }
  }

  // --- Cloudy primordial cooling and heating ---

  if (my_chemistry->primordial_chemistry == 0) {
    iZscale = 0;
    mycmbTfloor = 0;
    grackle::impl::cool1d_cloudy(rhoH, metallicity, logTlininterp_buf.logtem,
                                 edot, comp2, dom, zr, mycmbTfloor,
                                 my_chemistry->UVbackground, iZscale, itmask,
                                 my_rates->cloudy_primordial, idx_range);
  }

  // Compton cooling or heating and X-ray compton heating

  for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
    if (itmask[i] != MASK_FALSE) {
      edot[i] = edot[i]

                // Compton cooling or heating

                - comp1 * (tgas[i] - comp2) * nelec_times_mH[i] * dom_inv

                // X-ray compton heating

                - my_uvb_rates.comp_xray * (tgas[i] - my_uvb_rates.temp_xray) *
                      nelec_times_mH[i] * dom_inv;
    }
  }

  // Photoheating from radiative transfer

  if (my_chemistry->use_radiative_transfer == 1) {
    for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
      if (itmask[i] != MASK_FALSE) {
        edot[i] = edot[i] + (double)(my_chemistry->ipiht) *
                                photogamma(i, idx_range.j, idx_range.k) /
                                coolunit * HI(i, idx_range.j, idx_range.k) /
                                dom;

        if (edot[i] != edot[i]) {
          OMP_PRAGMA_CRITICAL {
            eprintf(
                "NaN in edot[2]:  %d %d %d %g %g %g %g %g %g %g %g %g %g \n", i,
                idx_range.j, idx_range.k, edot[i],
                photogamma(i, idx_range.j, idx_range.k),
                HI(i, idx_range.j, idx_range.k),
                de(i, idx_range.j, idx_range.k), d(i, idx_range.j, idx_range.k),
                tgas[i], dom, internalu.urho, internalu.a_value, mh_local_var);
          }
        }
      }
    }
  }

  // --- Cloudy metal cooling and heating ---

  if (my_chemistry->metal_cooling == 1) {
    // Determine if the temperature is above the threshold to do tabulated
    // cooling.
    for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
      itmask_tab[i] = itmask_metal[i];
      if (itmask_tab[i] != MASK_FALSE) {
        if ((my_chemistry->tabulated_cooling_minimum_temperature > 0.0e0) &&
            (tgas[i] < my_chemistry->tabulated_cooling_minimum_temperature)) {
          itmask_tab[i] = MASK_FALSE;
        }
      }
    }

    if (my_rates->cloudy_data_new == 1) {
      iZscale = 1;
      grackle::impl::cool1d_cloudy(
          rhoH, metallicity, logTlininterp_buf.logtem, edot, comp2, dom, zr,
          my_chemistry->cmb_temperature_floor, my_chemistry->UVbackground,
          iZscale, itmask_tab.data(), my_rates->cloudy_metal, idx_range);

    } else {
      grackle::impl::cool1d_cloudy_old_tables(
          rhoH, metallicity, logTlininterp_buf.logtem, edot, comp2, dom, zr,
          itmask_tab.data(), my_chemistry, my_rates->cloudy_metal,
          my_fields->density, my_fields->e_density, my_fields, idx_range);
    }
  }

  // computing species-specific cooling contributions from multidim tables
  // - the specifics depend on how the object was configured
  opaque_storage.assorted_multidim_tabulated_sp_cool.add_contrib(
      edot, d, logTlininterp_buf.logtem, itmask, itmask_metal, my_chemistry,
      sp_densities, idx_range, internalu, scratch_buf.data());

  // Add user-provided volumetric and/or specific heating terms

  if (my_chemistry->use_volumetric_heating_rate == 1) {
    for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
      if (itmask[i] != MASK_FALSE) {
        edot[i] = edot[i] + Vheat(i, idx_range.j, idx_range.k) / coolunit /
                                std::pow(dom, 2);
      }
    }
  }

  if (my_chemistry->use_specific_heating_rate == 1) {
    for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
      if (itmask[i] != MASK_FALSE) {
        edot[i] = edot[i] + Mheat(i, idx_range.j, idx_range.k) *
                                d(i, idx_range.j, idx_range.k) * mh_local_var /
                                coolunit / dom;
      }
    }
  }

  // Continuum opacity

  // Add primordial contributions to the continuum linear absorption coefs
  // -> Gen Chiaki added this logic. If section 2.2.3 of Chiaki & Wise (2019)
  //    accurately describes this logic, then this should be a Planck mean
  //    opacity
  if (my_chemistry->use_primordial_continuum_opacity == 1) {
    const InterpGrid& interp_grid = opaque_storage.alphap;
    for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
      if (itmask[i] != MASK_FALSE) {
        // log10_rho specifies the log10(proper mass density g/cm^3)
        // -> should this actually use the metal-free mass density?
        double log10_rho =
            std::log10(d(i, idx_range.j, idx_range.k) * dom * constants::mH);
        double log10_T = logTlininterp_buf.logtem[i] * constants::inv_ln10;
        double log10_a =
            interpolate_2d(log10_rho, log10_T, interp_grid.props.dimension,
                           interp_grid.props.parameters[0],
                           interp_grid.props.parameter_spacing[0],
                           interp_grid.props.parameters[1],
                           interp_grid.props.parameter_spacing[1],
                           interp_grid.props.data_size, interp_grid.data);

        alpha_continuum[i] += std::pow(10.0, log10_a);
      }
    }
  }

  // todo: stop allocating a buffer for tau_con
  std::vector<double> tau_con(my_fields->grid_dimension[0]);
  for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
    if (itmask[i] != MASK_FALSE) {
      // compute the shielding length for continuum opacity
      // -> it's just the Jeans length. I **think** it's defined as
      //    l_Jeans = c_sound * sqrt(pi / (G * rho))
      // -> if we ever want to compute analytic partial derivative, the
      //    book-keeping would probably be simpler to look at partial
      //    derivative with respect c_sound (rather than tgas & mmw)
      double shield_length =
          std::sqrt((my_chemistry->Gamma * constants::pi_fortran_val *
                     constants::kboltz_grflt * tgas[i]) /
                    (constants::GravConst_grflt * mmw[i] * mh_local_var *
                     d(i, idx_range.j, idx_range.k) * dom * mh_local_var));
      tau_con[i] = alpha_continuum[i] * shield_length;
    }
  }

  for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
    if (itmask[i] != MASK_FALSE) {
      if (tau_con[i] > 1.e0) {
        if (tau_con[i] < 1.e2) {
          edot[i] = edot[i] * std::pow(tau_con[i], (-2.e0));
        } else {
          edot[i] = 0.e0;
        }
      }
    }
  }

  return;
}

}  // namespace GRIMPL_NAMESPACE_DECL
