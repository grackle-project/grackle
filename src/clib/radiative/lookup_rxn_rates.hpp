//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// declares/defines logic pertaining to calculation of photo rates
///
//===----------------------------------------------------------------------===//

#ifndef RADIATIVE_LOOKUP_RXN_RATES_HPP
#define RADIATIVE_LOOKUP_RXN_RATES_HPP

#include "full_rxn_rate_buf.hpp"
#include "internal_units.hpp"
#include "math/misc.hpp"
#include "radiative/photo_rate_storage.hpp"
#include "support/config.hpp"
#include "support/index_helper.hpp"
#include "support/View.hpp"

namespace GRIMPL_NAMESPACE_DECL {
namespace radiative {

/// This function tries to account for secondary electron ionization in
/// high-energy radiation fields (Shull & Steenberg 1985)
///
/// For context, when a photon ionizes a given atom, the resulting photoelectron
/// (that was previously bound) has a kinetic energy given by the difference
/// between the photon's energy and the ionization energy. The photoelectron
/// subsequently undergoes collisions that transfers excess kinetic energy:
/// - collisions with free electrons eventually convert it to heat
/// - collisions can also excite energy states bound electrons and molecular
///   energy states
/// If they have energy, photoelectrons and secondary electrons may produce
/// collisional ionization, which are called secondary ionization.
///
/// Secondary ionization is most relevant in high-energy radiation fields.
///
/// @note
/// The impetus for factoring out this logic is that it existed behind an ifdef
/// statement that was not being used. By placing the logic in a function, we
/// can confirm that the logic is valid C++ even if the logic isn't used.
inline void secondary_ionization_adjustments(
    IndexRange idx_range, const gr_mask_type* itmask,
    grackle_field_data* my_fields, const PhotoRateStorage& my_uvb_rates,
    InternalGrUnits internalu, double* const* kph_buf) {
  // construct views of HI_density & HII_density fields
  FortranView<gr_float***> HI(
      my_fields->HI_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<gr_float***> HII(
      my_fields->HII_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

  const double everg = constants::ev2erg_grflt;
  const double e24 = 13.6;
  const double e26 = 24.6;

  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask[i] != MASK_FALSE) {
      double x = std::fmax(
          HII(i, idx_range.j, idx_range.k) / (HI(i, idx_range.j, idx_range.k) +
                                              HII(i, idx_range.j, idx_range.k)),
          1.0e-4);
      double factor = 0.3908 * std::pow((1. - std::pow(x, 0.4092)), 1.7592);
      kph_buf[PhotoRxnLUT::k24][i] =
          kph_buf[PhotoRxnLUT::k24][i] +
          factor * (my_uvb_rates.piHI + 0.08 * my_uvb_rates.piHeI) /
              (e24 * everg) * internalu.coolunit * internalu.tbase1;
      factor = 0.0554 * std::pow((1. - std::pow(x, 0.4614)), 1.6660);
      kph_buf[PhotoRxnLUT::k26][i] =
          kph_buf[PhotoRxnLUT::k26][i] +
          factor * (my_uvb_rates.piHI / 0.08 + my_uvb_rates.piHeI) /
              (e26 * everg) * internalu.coolunit * internalu.tbase1;
    }
  }
}

/// This routine computes photo reaction rates for each location in the
/// specified index range.
///
/// The value of the associated parameter (e.g., "use_HI_ionization")
/// controls the behavior in the following way:
/// 0: rate is set to 0
/// 1: rate is set to value from uvb table
/// 2: rate is taken from a field pointer
/// 3: rate is the sum of table and field pointer values
///
/// @param[in] idx_range Specifies the current index-range
/// @param[in] itmask Specifies the general iteration-mask of the @p idx_range
///     for this calculation.
/// @param[in] my_fields Specifies the field data.
/// @param[in] rate_parameter is the associated runtime parameter controlling
/// behavior
/// @param[in] uvb_rate is the associated rate value from the uvb table
/// @param[in] field_ptr is a pointer to field array holding photo rates
/// @param[out] ph_rate_buf is the rate buffer to be filled
inline void calculate_photo_rate_buffer(
    IndexRange idx_range, const gr_mask_type* itmask,
    grackle_field_data* my_fields, const int rate_parameter,
    const double uvb_rate, const double* field_ptr, double* ph_rate_buf) {
  FortranView<const gr_float***> my_kph(field_ptr, my_fields->grid_dimension[0],
                                        my_fields->grid_dimension[1],
                                        my_fields->grid_dimension[2]);

  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask[i] != MASK_FALSE) {
      ph_rate_buf[i] = 0.;
    }
  }

  if (rate_parameter == 0) return;

  // add rate from uvb table for parameter values 1, 3
  if (rate_parameter % 2 == 1) {
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask[i] != MASK_FALSE) {
        ph_rate_buf[i] += uvb_rate;
      }
    }
  }

  if (rate_parameter < 2) return;

  // add field value for rate_parameter = 2, 3
  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask[i] != MASK_FALSE) {
      ph_rate_buf[i] += my_kph(i, idx_range.j, idx_range.k);
    }
  }
}

/// This routine fills buffers of rates for all photo reactions in the
/// specified index range.
///
/// @param[in] idx_range Specifies the current index-range
/// @param[in] itmask Specifies the general iteration-mask of the @p idx_range
///     for this calculation.
/// @param[in] itmask_metal Specifies the metal_chemistry iteration-mask of the
/// @p idx_range
///     for this calculation.
/// @param[in] my_chemistry holds a number of configuration parameters.
/// @param[in] my_uvb_rates holds photo rates interpolated from uvb tables
/// @param[in] my_fields Specifies the field data.
/// @param[out] kph_buf points to all of the photo rate buffers
inline void setup_photo_rate_buffers(IndexRange idx_range,
                                     const gr_mask_type* itmask,
                                     const gr_mask_type* itmask_metal,
                                     const chemistry_data* my_chemistry,
                                     const PhotoRateStorage& my_uvb_rates,
                                     grackle_field_data* my_fields,
                                     double* const* kph_buf) {
  const double* bkg_rates = my_uvb_rates.photo_rxn_rates;
  calculate_photo_rate_buffer(
      idx_range, itmask, my_fields, my_chemistry->use_HI_ionization,
      bkg_rates[PhotoRxnLUT::k24], my_fields->HI_ionization_rate,
      kph_buf[PhotoRxnLUT::k24]);
  calculate_photo_rate_buffer(
      idx_range, itmask, my_fields, my_chemistry->use_HeII_ionization,
      bkg_rates[PhotoRxnLUT::k25], my_fields->HeII_ionization_rate,
      kph_buf[PhotoRxnLUT::k25]);
  calculate_photo_rate_buffer(
      idx_range, itmask, my_fields, my_chemistry->use_HeI_ionization,
      bkg_rates[PhotoRxnLUT::k26], my_fields->HeI_ionization_rate,
      kph_buf[PhotoRxnLUT::k26]);
  calculate_photo_rate_buffer(
      idx_range, itmask, my_fields, my_chemistry->use_HM_detachment,
      bkg_rates[PhotoRxnLUT::k27], my_fields->HM_detachment_rate,
      kph_buf[PhotoRxnLUT::k27]);
  calculate_photo_rate_buffer(
      idx_range, itmask, my_fields, my_chemistry->use_H2II_dissociation,
      bkg_rates[PhotoRxnLUT::k28], my_fields->H2II_dissociation_rate,
      kph_buf[PhotoRxnLUT::k28]);
  calculate_photo_rate_buffer(
      idx_range, itmask, my_fields, my_chemistry->use_H2I_ionization,
      bkg_rates[PhotoRxnLUT::k29], my_fields->H2I_ionization_rate,
      kph_buf[PhotoRxnLUT::k29]);
  calculate_photo_rate_buffer(idx_range, itmask, my_fields,
                              my_chemistry->use_H2II_dissociative_ionization,
                              bkg_rates[PhotoRxnLUT::k30],
                              my_fields->H2II_dissociative_ionization_rate,
                              kph_buf[PhotoRxnLUT::k30]);
  calculate_photo_rate_buffer(
      idx_range, itmask, my_fields, my_chemistry->use_H2I_dissociation,
      bkg_rates[PhotoRxnLUT::k31], my_fields->H2I_dissociation_rate,
      kph_buf[PhotoRxnLUT::k31]);
  // metal photo-ionization/photo-dissociation rates. Each buffer holds
  // the total rate: the UV background part set here plus the
  // radiative-transfer part folded in further below. Only the O I
  // background rate is self-shielded (in apply_misc_shield_factors):
  // O I ionization (13.62 eV) uses the same photons as H I, while C I
  // ionization (11.26 eV) and the CO (11.2-13.6 eV), OH (4.44 eV) and
  // H2O (5.12 eV) dissociations sit below the Lyman limit, where the
  // gas is transparent.
  calculate_photo_rate_buffer(
      idx_range, itmask_metal, my_fields, my_chemistry->use_CI_ionization,
      bkg_rates[PhotoRxnLUT::kphCI], my_fields->CI_ionization_rate,
      kph_buf[PhotoRxnLUT::kphCI]);
  calculate_photo_rate_buffer(
      idx_range, itmask_metal, my_fields, my_chemistry->use_OI_ionization,
      bkg_rates[PhotoRxnLUT::kphOI], my_fields->OI_ionization_rate,
      kph_buf[PhotoRxnLUT::kphOI]);
  calculate_photo_rate_buffer(
      idx_range, itmask_metal, my_fields, my_chemistry->use_COI_dissociation,
      bkg_rates[PhotoRxnLUT::kdissCO], my_fields->COI_dissociation_rate,
      kph_buf[PhotoRxnLUT::kdissCO]);
  calculate_photo_rate_buffer(
      idx_range, itmask_metal, my_fields, my_chemistry->use_OHI_dissociation,
      bkg_rates[PhotoRxnLUT::kdissOH], my_fields->OHI_dissociation_rate,
      kph_buf[PhotoRxnLUT::kdissOH]);
  // TODO: the Leiden H2O cross section has two dissociation branches
  // (H2O -> OH + H and H2O -> O + H2/2H). The table stores the total
  // and grackle only implements the OH + H channel; revisit this.
  calculate_photo_rate_buffer(
      idx_range, itmask_metal, my_fields, my_chemistry->use_H2OI_dissociation,
      bkg_rates[PhotoRxnLUT::kdissH2O], my_fields->H2OI_dissociation_rate,
      kph_buf[PhotoRxnLUT::kdissH2O]);
}

/// adjust the rate of neutral H2 photodissociation by modeling self-shielding
inline void model_H2I_dissociation_shielding(
    double* const* kph_buf, IndexRange idx_range, const double* tgas1d,
    const double* mmw, double dom, double dx_cgs, double c_ljeans,
    const gr_mask_type* itmask, const chemistry_data* my_chemistry,
    grackle_field_data* my_fields, const PhotoRateStorage& my_uvb_rates,
    InternalGrUnits internalu) {
  if (my_chemistry->primordial_chemistry <= 1) {
    return;
  }

  // Construct views of fields referenced in several parts of this function.
  FortranView<const gr_float***> d(
      my_fields->density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<const gr_float***> HI(
      my_fields->HI_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<const gr_float***> H2I(
      my_fields->H2I_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  FortranView<const gr_float***> H2II(
      my_fields->H2II_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

  if (my_chemistry->H2_self_shielding > 0) {
    // conditionally construct a view
    FortranView<const gr_float***> xH2shield;
    if (my_chemistry->H2_self_shielding == 2) {
      xH2shield = FortranView<const gr_float***>(
          my_fields->H2_self_shielding_length, my_fields->grid_dimension[0],
          my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
    }

    // now compute the self-shielding
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask[i] != MASK_FALSE) {
        double l_H2shield;
        // Calculate a Sobolev-like length assuming a 3D grid.
        if (my_chemistry->H2_self_shielding == 1) {
          int j = idx_range.j;
          int k = idx_range.k;
          double divrhoa[6] = {
              d(i + 1, j, k) - d(i, j, k), d(i - 1, j, k) - d(i, j, k),
              d(i, j + 1, k) - d(i, j, k), d(i, j - 1, k) - d(i, j, k),
              d(i, j, k + 1) - d(i, j, k), d(i, j, k - 1) - d(i, j, k)};
          double divrho = tiny_fortran_val;
          // Exclude directions with (drho/ds > 0)
          for (int n1 = 0; n1 < 6; n1++) {
            if (divrhoa[n1] < 0.) {
              divrho = divrho + divrhoa[n1];
            }
          }
          // (rho / divrho) is the Sobolev-like length in cell widths
          l_H2shield = std::fmin(dx_cgs * d(i, idx_range.j, idx_range.k) /
                                     (2. * std::fabs(divrho)),
                                 internalu.xbase1);

          // User-supplied length-scale field.
        } else if (my_chemistry->H2_self_shielding == 2) {
          l_H2shield = xH2shield(i, idx_range.j, idx_range.k) * internalu.uxyz;

          // Jeans Length
        } else if (my_chemistry->H2_self_shielding == 3) {
          l_H2shield =
              c_ljeans *
              std::sqrt(tgas1d[i] / (d(i, idx_range.j, idx_range.k) * mmw[i]));

        } else {
          l_H2shield = (gr_float)(0.);
        }

        double N_H2 = dom * H2I(i, idx_range.j, idx_range.k) * l_H2shield;

        // update: self-shielding following Wolcott-Green & Haiman (2019)
        // range of validity: T=100-8000 K, n<=1e7 cm^-3

        double tgas_touse = fclamp(tgas1d[i], 1e2, 8e3);
        double ngas_touse =
            std::fmin(d(i, idx_range.j, idx_range.k) * dom / mmw[i], 1e7);

        double aWG2019 = (0.8711 * std::log10(tgas_touse) - 1.928) *
                             std::exp(-0.2856 * std::log10(ngas_touse)) +
                         (-0.9639 * std::log10(tgas_touse) + 3.892);

        double x = 2.0e-15 * N_H2;
        double b_doppler =
            1e-5 * std::sqrt(2. * constants::kboltz_grflt * tgas1d[i] /
                             (2. * constants::mH_grflt));
        double f_shield =
            0.965 / std::pow((1. + x / b_doppler), aWG2019) +
            0.035 * std::exp(-8.5e-4 * std::sqrt(1. + x)) / std::sqrt(1. + x);

        // avoid f>1
        f_shield = std::fmin(f_shield, 1.);

        kph_buf[PhotoRxnLUT::k31][i] = f_shield * kph_buf[PhotoRxnLUT::k31][i];
      }
    }
  }
}

// ShieldFactorCalculator should be treated like a "callable class." In
// idiomatic C++:
// - setup_shield_factor_calculator would be the constructor
// - calc_shield_factor would be `ShieldFactorCalculator::operator()` method
//   (which is like __call__ in python)

struct ShieldFactorCalculator {
  const double* tgas1d;
  double k24_div_tbase1;
  double k26_div_tbase1;
  double crsHI;
  double crsHeI;
  double dom;
  int primordial_chemistry;
  IndexRange idx_range;

  FortranView<const gr_float***> HI;
  FortranView<const gr_float***> HII;
  FortranView<const gr_float***> HeI;
  FortranView<const gr_float***> HeII;
  FortranView<const gr_float***> HeIII;
  FortranView<const gr_float***> HM;
  FortranView<const gr_float***> H2I;
  FortranView<const gr_float***> H2II;
  FortranView<const gr_float***> DI;
  FortranView<const gr_float***> DII;
  FortranView<const gr_float***> HDI;
};

/// construct a ShieldFactorCalculator instance
inline ShieldFactorCalculator setup_shield_factor_calculator(
    const double* tgas1d, IndexRange idx_range, double dom,
    const chemistry_data* my_chemistry, grackle_field_data* my_fields,
    const PhotoRateStorage& my_uvb_rates, InternalGrUnits internalu) {
  ShieldFactorCalculator calc;
  calc.tgas1d = tgas1d;
  calc.k24_div_tbase1 =
      my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k24] / internalu.tbase1;
  calc.k26_div_tbase1 =
      my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k26] / internalu.tbase1;
  calc.crsHI = my_uvb_rates.crsHI;
  calc.crsHeI = my_uvb_rates.crsHeI;
  calc.dom = dom;
  calc.primordial_chemistry = my_chemistry->primordial_chemistry;
  calc.idx_range = idx_range;

  calc.HI = FortranView<const gr_float***>(
      my_fields->HI_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  calc.HII = FortranView<const gr_float***>(
      my_fields->HII_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

  calc.HeI = FortranView<const gr_float***>(
      my_fields->HeI_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  calc.HeII = FortranView<const gr_float***>(
      my_fields->HeII_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
  calc.HeIII = FortranView<const gr_float***>(
      my_fields->HeIII_density, my_fields->grid_dimension[0],
      my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

  if (my_chemistry->primordial_chemistry > 1) {
    calc.HM = FortranView<const gr_float***>(
        my_fields->HM_density, my_fields->grid_dimension[0],
        my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
    calc.H2I = FortranView<const gr_float***>(
        my_fields->H2I_density, my_fields->grid_dimension[0],
        my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
    calc.H2II = FortranView<const gr_float***>(
        my_fields->H2II_density, my_fields->grid_dimension[0],
        my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

    if (my_chemistry->primordial_chemistry > 2) {
      calc.DI = FortranView<const gr_float***>(
          my_fields->DI_density, my_fields->grid_dimension[0],
          my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
      calc.DII = FortranView<const gr_float***>(
          my_fields->DII_density, my_fields->grid_dimension[0],
          my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
      calc.HDI = FortranView<const gr_float***>(
          my_fields->HDI_density, my_fields->grid_dimension[0],
          my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
    }
  }
  return calc;
}

struct ShieldFactor {
  double f_shield_H;
  double f_shield_He;
};

inline ShieldFactor calc_shield_factor(const ShieldFactorCalculator* calc,
                                       int i) {
  // Compute shielding factor for H
  double nSSh = 6.73e-3 * std::pow((calc->crsHI / 2.49e-18), (-2. / 3.)) *
                std::pow((calc->tgas1d[i] / 1.0e4), (0.17)) *
                std::pow((calc->k24_div_tbase1 / 1.0e-12), (2.0 / 3.0));

  // Compute the total Hydrogen number density
  double nratio = (calc->HI(i, calc->idx_range.j, calc->idx_range.k) +
                   calc->HII(i, calc->idx_range.j, calc->idx_range.k));
  if (calc->primordial_chemistry > 1) {
    nratio = nratio + calc->HM(i, calc->idx_range.j, calc->idx_range.k) +
             calc->H2I(i, calc->idx_range.j, calc->idx_range.k) +
             calc->H2II(i, calc->idx_range.j, calc->idx_range.k);

    if (calc->primordial_chemistry > 2) {
      nratio = nratio +
               0.5 * (calc->DI(i, calc->idx_range.j, calc->idx_range.k) +
                      calc->DII(i, calc->idx_range.j, calc->idx_range.k)) +
               2.0 * calc->HDI(i, calc->idx_range.j, calc->idx_range.k) / 3.0;
    }
  }

  nratio = nratio * calc->dom / nSSh;

  double f_shield_H = (0.98 * std::pow((1.0 + std::pow(nratio, 1.64)), -2.28) +
                       0.02 * std::pow(1.0 + nratio, -0.84));

  // Compute shielding factor for He

  nSSh = 6.73e-3 * std::pow((calc->crsHeI / 2.49e-18), (-2. / 3.)) *
         std::pow((calc->tgas1d[i] / 1.0e4), (0.17)) *
         std::pow((calc->k26_div_tbase1 / 1.0e-12), (2.0 / 3.0));

  nratio = 0.25 *
           (calc->HeI(i, calc->idx_range.j, calc->idx_range.k) +
            calc->HeII(i, calc->idx_range.j, calc->idx_range.k) +
            calc->HeIII(i, calc->idx_range.j, calc->idx_range.k)) *
           calc->dom / nSSh;

  double f_shield_He = (0.98 * std::pow(1.0 + std::pow(nratio, 1.64), -2.28) +
                        0.02 * std::pow(1.0 + nratio, -0.84));
  return ShieldFactor{f_shield_H, f_shield_He};
}

/// Use self-shielding factors to adjust miscellaneous photorates
///
/// @note
/// The caller should ensure that the value of `idx_range` passed to this
/// function matches the value that was used to construct `calculator`
inline void apply_misc_shield_factors(
    double* const* kph_buf, IndexRange idx_range, const gr_mask_type* itmask,
    int self_shielding_method, const PhotoRateStorage& my_uvb_rates,
    const ShieldFactorCalculator* calculator) {
  if (self_shielding_method == 1) {
    // approximate self shielding using Eq. 13 and 14 from
    // Rahmati et. al. 2013 (MNRAS, 430, 2427-2445)
    // to shield HI, while leaving HeI and HeII optically thin

    //   Attenuate radiation rates for direct H2 ionization (15.4 eV)
    //   using same scaling. (rate k29)
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask[i] != MASK_FALSE) {
        ShieldFactor tmp = calc_shield_factor(calculator, i);
        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k24] < tiny8) {
          kph_buf[PhotoRxnLUT::k24][i] = 0.;
        } else {
          kph_buf[PhotoRxnLUT::k24][i] =
              kph_buf[PhotoRxnLUT::k24][i] * tmp.f_shield_H;
        }

        // Scale H2 direct ionization radiation
        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k29] < tiny8) {
          kph_buf[PhotoRxnLUT::k29][i] = 0.;
        } else {
          kph_buf[PhotoRxnLUT::k29][i] =
              kph_buf[PhotoRxnLUT::k29][i] * tmp.f_shield_H;
        }

        // Scale O I photo-ionization (13.62 eV) using the same scaling as
        // HI. The C I ionization and CO dissociation rates are left
        // optically thin: they are driven by photons below the Lyman limit.
        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::kphOI] < tiny8) {
          kph_buf[PhotoRxnLUT::kphOI][i] = 0.;
        } else {
          kph_buf[PhotoRxnLUT::kphOI][i] =
              kph_buf[PhotoRxnLUT::kphOI][i] * tmp.f_shield_H;
        }

        kph_buf[PhotoRxnLUT::k25][i] =
            my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k25];
        kph_buf[PhotoRxnLUT::k26][i] =
            my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k26];
      }
    }

  } else if (self_shielding_method == 2) {
    // Better self-shielding in HI using Eq. 13 and 14 from
    // Rahmati et. al. 2013 (MNRAS, 430, 2427-2445)
    // approximate self shielding in HeI and HeII

    //   Attenuate radiation rates for direct H2 ionization (15.4 eV)
    //   using same scaling as HI. (rate k29)

    //   Attenuate radiation rates for H2+ dissociation (30 eV)
    //   using same scaling as HeII. (rate k28 and k30)

    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask[i] != MASK_FALSE) {
        ShieldFactor tmp = calc_shield_factor(calculator, i);
        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k24] < tiny8) {
          kph_buf[PhotoRxnLUT::k24][i] = 0.;
        } else {
          kph_buf[PhotoRxnLUT::k24][i] =
              kph_buf[PhotoRxnLUT::k24][i] * tmp.f_shield_H;
        }

        // Scale H2 direct ionization radiation
        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k29] < tiny8) {
          kph_buf[PhotoRxnLUT::k29][i] = 0.;
        } else {
          kph_buf[PhotoRxnLUT::k29][i] =
              kph_buf[PhotoRxnLUT::k29][i] * tmp.f_shield_H;
        }

        // Scale O I photo-ionization (13.62 eV) using the same scaling as
        // HI. The C I ionization and CO dissociation rates are left
        // optically thin: they are driven by photons below the Lyman limit.
        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::kphOI] < tiny8) {
          kph_buf[PhotoRxnLUT::kphOI][i] = 0.;
        } else {
          kph_buf[PhotoRxnLUT::kphOI][i] =
              kph_buf[PhotoRxnLUT::kphOI][i] * tmp.f_shield_H;
        }

        // Apply same equations to HeI (assumes HeI closely follows HI)

        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k26] < tiny8) {
          kph_buf[PhotoRxnLUT::k26][i] = 0.;
        } else {
          kph_buf[PhotoRxnLUT::k26][i] =
              kph_buf[PhotoRxnLUT::k26][i] * tmp.f_shield_He;
        }

        // Scale H2+ dissociation radiation
        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k28] < tiny8) {
          kph_buf[PhotoRxnLUT::k28][i] = 0.0;
        } else {
          kph_buf[PhotoRxnLUT::k28][i] =
              kph_buf[PhotoRxnLUT::k28][i] * tmp.f_shield_He;
        }

        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k30] < tiny8) {
          kph_buf[PhotoRxnLUT::k30][i] = 0.0;
        } else {
          kph_buf[PhotoRxnLUT::k30][i] =
              kph_buf[PhotoRxnLUT::k30][i] * tmp.f_shield_He;
        }

        kph_buf[PhotoRxnLUT::k25][i] =
            my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k25];
      }
    }

  } else if (self_shielding_method == 3) {
    // shielding using Eq. 13 and 14 from
    // Rahmati et. al. 2013 (MNRAS, 430, 2427-2445)
    // in HI and HeI, but ignoring HeII heating entirely
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask[i] != MASK_FALSE) {
        ShieldFactor tmp = calc_shield_factor(calculator, i);
        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k24] < tiny8) {
          kph_buf[PhotoRxnLUT::k24][i] = 0.;
        } else {
          kph_buf[PhotoRxnLUT::k24][i] =
              kph_buf[PhotoRxnLUT::k24][i] * tmp.f_shield_H;
        }

        // Scale H2 direct ionization radiation
        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k29] < tiny8) {
          kph_buf[PhotoRxnLUT::k29][i] = 0.;
        } else {
          kph_buf[PhotoRxnLUT::k29][i] =
              kph_buf[PhotoRxnLUT::k29][i] * tmp.f_shield_H;
        }

        // Scale O I photo-ionization (13.62 eV) using the same scaling as
        // HI. The C I ionization and CO dissociation rates are left
        // optically thin: they are driven by photons below the Lyman limit.
        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::kphOI] < tiny8) {
          kph_buf[PhotoRxnLUT::kphOI][i] = 0.;
        } else {
          kph_buf[PhotoRxnLUT::kphOI][i] =
              kph_buf[PhotoRxnLUT::kphOI][i] * tmp.f_shield_H;
        }

        // Apply same equations to HeI (assumes HeI closely follows HI)

        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k26] < tiny8) {
          kph_buf[PhotoRxnLUT::k26][i] = 0.;
        } else {
          kph_buf[PhotoRxnLUT::k26][i] =
              kph_buf[PhotoRxnLUT::k26][i] * tmp.f_shield_He;
        }

        // Scale H2+ dissociation radiation
        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k28] < tiny8) {
          kph_buf[PhotoRxnLUT::k28][i] = 0.0;
        } else {
          kph_buf[PhotoRxnLUT::k28][i] =
              kph_buf[PhotoRxnLUT::k28][i] * tmp.f_shield_He;
        }

        if (my_uvb_rates.photo_rxn_rates[PhotoRxnLUT::k30] < tiny8) {
          kph_buf[PhotoRxnLUT::k30][i] = 0.0;
        } else {
          kph_buf[PhotoRxnLUT::k30][i] =
              kph_buf[PhotoRxnLUT::k30][i] * tmp.f_shield_He;
        }

        kph_buf[PhotoRxnLUT::k25][i] = 0.0;
      }
    }
  }
}

/// @brief lookup shielding-adjusted photo-reaction rates
///
/// In the simplest configuration, these rates are same everywhere. Things get
/// messier when Grackle is configured to approximate self-shielding or use
/// custom external radiation fields.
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
/// @param[in] my_fields Specifies the field data.
/// @param[in] my_uvb_rates Holds precomputed photorates that depend on the UV
///     background. These rates do not include the effects of self-shielding.
/// @param[in] internalu Specifies Grackle's internal unit-system
/// @param[out] rxn_rate_buf output buffers to be filled with computed reaction
///    rates for @p idx_range
inline void lookup_rxn_rates(
    const IndexRange& idx_range, const double* tgas1d, const double* mmw,
    double dom, double dx_cgs, double c_ljeans, const gr_mask_type* itmask,
    const gr_mask_type* itmask_metal, const chemistry_data& my_chemistry,
    grackle_field_data* my_fields, const PhotoRateStorage& my_uvb_rates,
    const InternalGrUnits& internalu, FullRxnRateBuf& rxn_rate_buf) {
  double* const* kph_buf = FullRxnRateBuf_kph_bufs(&rxn_rate_buf);

  // Setup buffers for all photo reaction rates (except H2I photo-dissociation
  // for now)
  setup_photo_rate_buffers(idx_range, itmask, itmask_metal, &my_chemistry,
                           my_uvb_rates, my_fields, kph_buf);

  // model the effects of H2 self-shielding
  if (my_chemistry.primordial_chemistry > 1) {
    model_H2I_dissociation_shielding(kph_buf, idx_range, tgas1d, mmw, dom,
                                     dx_cgs, c_ljeans, itmask, &my_chemistry,
                                     my_fields, my_uvb_rates, internalu);
  }

  // apply some miscellaneous self-shielding adjustments
  if (my_chemistry.self_shielding_method > 0) {
    ShieldFactorCalculator calculator =
        setup_shield_factor_calculator(tgas1d, idx_range, dom, &my_chemistry,
                                       my_fields, my_uvb_rates, internalu);
    apply_misc_shield_factors(kph_buf, idx_range, itmask,
                              my_chemistry.self_shielding_method, my_uvb_rates,
                              &calculator);
  }

#ifdef SECONDARY_IONIZATION_NOT_YET_IMPLEMENTED
  // If using a high-energy radiation field, then account for
  //   effects of secondary electrons (Shull * Steenberg 1985)
  //   (see calc_rate.src)
  secondary_ionization_adjustments(idx_range, itmask, my_fields, my_uvb_rates,
                                   internalu, rxn_rate_buf.radiative);
#endif
}

}  // namespace radiative
}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // RADIATIVE_LOOKUP_RXN_RATES_HPP
