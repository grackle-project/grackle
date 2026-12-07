//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares logic for computing grain species properrties derived from the
/// species's grain size increment
///
//===----------------------------------------------------------------------===//

#ifndef CALC_GRAIN_SIZE_INCREMENT_1D_HPP
#define CALC_GRAIN_SIZE_INCREMENT_1D_HPP

// This file was initially generated automatically during conversion of the
// calc_grain_size_increment_1d function from FORTRAN to C++

#include <cstdio>
#include <limits>
#include <vector>

#include "grackle.h"
#include "dust/grain_species_info.hpp"
#include "dust/multi_grain_species/dust_props.hpp"
#include "field_adaptor.hpp"
#include "fortran_func_decls.h"
#include "support/index_helper.hpp"
#include "inject_model/grain_metal_inject_pathways.hpp"
#include "inject_model/misc.hpp"
#include "LUT.hpp"
#include "math/solve_eqn.hpp"
#include "support/config.hpp"  // GRIMPL_NAMESPACE_DECL
#include "utils-cpp.hpp"

namespace GRIMPL_NAMESPACE_DECL {

/// @brief calculates grain size increment & derived properties
struct SizeIncrementCalc {
  /// Calculates properties that are derived from the grain size increment
  /// for a single grain species.
  ///
  /// @todo
  /// The subroutine's name should be more descriptive
  ///
  /// @param[in] igrgr Flag to solve grain growth reactions
  /// @param[in] itmask Specifies the general iteration-mask of the @p idx_range
  ///     for this calculation.
  /// @param[in] n_inj_pathways Number of modelled injection pathways
  /// @param[in] grid_dimensions 3-element array containing the dimensions of
  ///     the computational grid
  /// @param[in] idx_range Specifies the current index-range
  /// @param[in] density_data Pointer to the density field data
  /// @param[in] n_selected_inj_paths Number of selected injection pathways
  /// @param[in] grain_species_density Pointer to the density field data for the
  ///     current grain species
  /// @param[in] selected_inj_path_metal_densities Pointer to repacked selected
  ///     injection pathway metal densities for the current @p idx_range. This
  ///     is a 2d array where the contiguous axis holds @p grid_dimensions[0]
  ///     elements and the other axis has space for @p n_inj_pathways entries
  ///     (in practice only the first @p n_selected_inj_paths indices along this
  ///     axis are used).
  /// @param[in] initial_species_yield Pointer to the array of values for the
  /// initial fraction of the injected mass density of a given grain species
  /// @param[in] initial_size_distribution_moments Pointer to the table of
  /// values for the initial size distribution of a given grain species (1st,
  /// 2nd, and 3rd order moments)
  /// @param[in] bulk_density The bulk density of the grain species (density of
  /// a single grain in units of g/cm^3)
  /// @param[out] sigma_per_gas_mass 1D buffer to hold the computed geometric
  ///     cross-section of the current grain species per unit gas mass
  /// @param[in,out] kappa_data Pointer to the table of values related to
  /// opacity for the current grain species
  /// @param[in] gr_N A 2-element array that helps describe the shape of
  ///     \p opac_coef_table_data. The first element specifies the number of
  ///     opacity polynomial coefficients provided at every dust Temperature and
  ///     the second element specifies the number of dust Temperatures.
  /// @param[in] opac_coef_table_data Tables of values for opacity calculations
  ///
  /// @par History
  /// modified: February, 2026 by Christopher Bignamini & Matthew Abruzzo; port
  /// to C++
  ///
  /// TODO:  replace gr_N with 2 arguments: the number of opacity coefficients
  /// and the number of grain temperatures. In fact, the number of opacity
  /// coefficients could probably be a non-type template parameter and add a
  /// static_assert to document that the function currently assumes that it is
  /// always 4.
  /// TODO: directly pass in the entire struct of size moment data rather than
  /// needing to repack it.
  void calc_props(int igrgr, const gr_mask_type* itmask, int n_inj_pathways,
                  const int* grid_dimensions, IndexRange idx_range,
                  const gr_float* density_data, int n_selected_inj_paths,
                  const gr_float* grain_species_density,
                  gr_float* selected_inj_path_metal_densities,
                  const double* initial_species_yield,
                  const double* initial_size_distribution_moments,
                  double bulk_density, double* sigma_per_gas_mass,
                  double* kappa_data, int* gr_N,
                  const double* opac_coef_table_data) const {
    // input
    int iSN;
    int gr_Size = gr_N[0] * gr_N[1];

    FortranView<const gr_float***> d(density_data, grid_dimensions[0],
                                     grid_dimensions[1], grid_dimensions[2]);
    FortranView<const gr_float***> dsp(grain_species_density,
                                       grid_dimensions[0], grid_dimensions[1],
                                       grid_dimensions[2]);
    FortranView<gr_float**> SN_metal(selected_inj_path_metal_densities,
                                     grid_dimensions[0], n_inj_pathways);

    // table
    FortranView<const double**> SN_r0sp(initial_size_distribution_moments, 3,
                                        n_inj_pathways);

    // opacity table
    FortranView<const double**> opac_coef_table(opac_coef_table_data, gr_Size,
                                                n_inj_pathways);

    // output
    FortranView<double**> kappa(kappa_data, gr_N[1], grid_dimensions[0]);

    // local
    int i;
    double coef0, coef1, coef2, coef3;
    double dsp_inject_sum;
    double SN_sigma_per_gas_mass, SN_kpsp;
    std::vector<double> SN_dsp0(n_inj_pathways);
    std::vector<double> SN_nsp0(n_inj_pathways);
    std::vector<double> drsp(grid_dimensions[0]);
    const double pi_local_var = constants::pi_fortran_val;
    int iTd, iTd0;

    for (i = idx_range.i_start; i <= idx_range.i_end; i++) {
      if (itmask[i] != MASK_FALSE) {
        // Step 1: compute the total mass density of the current grain species
        //         that was injected (by summing the amounts injected by each
        //         injection pathway)
        for (iSN = 0; iSN < n_selected_inj_paths; iSN++) {
          if (initial_species_yield[iSN] > 0.e0) {
            SN_dsp0[iSN] = initial_species_yield[iSN] * SN_metal(i, iSN);
          }
        }

        // Step 2: Compute the size increment for the grain species

        // Let's go into detail:
        // - todo: maybe we move most of this description into the docstring
        //   and possibly move some of it into the narrative documentation
        // - let's define some notation:
        //    - for some time t, let φ(r,t) denote the grain species's
        //      differential size distribution at time t, ρ(t) denote the grain
        //      species's mass density, and n(t) denote it number density.
        //    - we define <rᵖ>(t) as the `p`th order moment of `φ(r,t)`. In
        //      other words, <rᵖ>ⱼ = ∫ rᵖ φⱼ dr, where the integral is taken
        //      from 0 to infinity
        //    - for additional context:
        //      - φ(r,t) is normalized such that the p=0 moment is 1
        //      - n(t)*φ(r,t) specifies the number density of the grain with
        //        radii between r and r+dr
        //      - given the mass density of a single grain, ζ, the variables
        //        are related via ρ(t) = (4π/3) ζ n(t) <r³>(t).
        //    - we define Φⱼ(r) as the grain species's initial differential
        //      size distribution when distributed by injection pathway j.
        //    - for notational convenience, we define <rᵖ>ⱼ as the `p`th order
        //      moment of `Φⱼ(r)`
        //    - NOTE: we don't explicitly track φ(r,t) or Φⱼ(r), instead we
        //      track moments
        // - The underlying model assumes that all injection pathways inject
        //   the grain species at a single time t_inj.
        //   - In other words:  φ(r,t_inj) = (∑ⱼ nⱼ Φⱼ(r)) / (∑ⱼ nⱼ)
        //   - Consequently:
        //         <rᵖ>(t_inj) = (∑ⱼ nⱼ <rᵖ>ⱼ) / (∑ⱼ nⱼ)
        //         OR
        //         <rᵖ>(t_inj) = (∑ⱼ <rᵖ>ⱼ ρⱼ/<r³>ⱼ) / (∑ⱼ ρⱼ/<r³>ⱼ)
        // - Furthermore we assume that:
        //   - grains can only be created via injection (i.e. the number
        //     density of the grain species is frozen)
        //   - φ(r,t) can't be deformed. However it can be translated (which
        //     is exactly what happens when grains undergo growth).
        // - Thus, when we model growth, φ(r,t) = φ(r - δr(t), t_inj) where
        //   we call δr(t) the "size increment"

        // Anybody reading this might notice that several limitations to this
        // model. This is discussed in detail in GH Issue 444 (the description
        // should be made part of the narrative docs

        if (igrgr == 0) {
          // the model is constructed such that δr(t) = 0 if we aren't
          // modelling grain growth

          drsp[i] = 0.e0;

        } else {
          // here we calculate the current grain size increment, δr(t), using
          // conservation of grain number (i.e. grains are only created via
          // injection pathways)
          // - recall that to model growth we effectively assume that each
          //   occurrence of a grain species was injected at a single time,
          //   t_inj
          // - conservation of grain number tells us that
          //   <r³>(t) = <r³>(t_inj) * ρ(t) / ρ(t_inj),
          //   where ρ(t_inj) = ∑ⱼ ρⱼ
          // - Equation A3 of Chiaki & Wise 2019 indicates that the grain-size
          //   increment is the root of the following cubic equation
          //    [<r³>(t_inj) - <r³>(t)] + [3 * <r²>(t_inj)] * δr(t)
          //       + [3 * <r¹>(t_inj)] * δr²(t) + δr³(t) = 0
          // - Let's rewrite the expression (<r³>(t_inj) - <r³>(t)). First,
          //   let's plug in the equation from conservation of grain number:
          //     <r³>(t_inj) - <r³>(t) = <r³>(t_inj) * [ 1 - (ρ(t)/∑ⱼρⱼ)]
          //   Now, let's plug in <r³>(t_inj) = (∑ⱼρⱼ) / (∑ⱼ ρⱼ/<r³>ⱼ), which
          //   comes from the generic formula for <rᵖ>(t_inj) defined earlier:
          //     <r³>(t_inj) - <r³>(t) = [(∑ⱼρⱼ) - ρ(t)] / (∑ⱼ ρⱼ/<r³>ⱼ)
          // - If we plug this into the preceding cubic equation and multiply
          // the
          //   resulting equation by (∑ⱼ ρⱼ/<r³>ⱼ), we get:
          //       coef0 + coef1 * δr(t) + coef2 * δr²(t) + coef3 * δr³(t) = 0
          //   where:
          //       - coef0 = (∑ⱼ ρⱼ) - ρ(t)
          //       - coef1 = ∑ⱼ 3 <r²>ⱼ ρⱼ/<r³>ⱼ
          //       - coef2 = ∑ⱼ 3 <r¹>ⱼ ρⱼ/<r³>ⱼ
          //       - coef3 = ∑ⱼ ρⱼ/<r³>ⱼ

          // Let's compute these coefficients
          dsp_inject_sum = 0.e0;
          // We'll use dsp_inject_sum to compute coef0
          coef1 = 0.e0;
          coef2 = 0.e0;
          coef3 = 0.e0;

          // Loop over each injection pathway
          for (iSN = 0; iSN < n_selected_inj_paths; iSN++) {
            if (initial_species_yield[iSN] > 0.e0) {
              // Calculate 4πζnⱼ/3 = ρⱼ/<r³>ⱼ
              // -> recall: that ζ is the mass density of a single grain of the
              //    current grain species (i.e. it's a constant)
              // -> TODO: its very confusing that we store the result within
              // SN_nsp0
              //    since that variable is later reused to directly hold nⱼ
              SN_nsp0[iSN] = SN_dsp0[iSN] / SN_r0sp(2, iSN);

              dsp_inject_sum = dsp_inject_sum + SN_dsp0[iSN];
              coef1 = coef1 + 3.e0 * SN_nsp0[iSN] * SN_r0sp(1, iSN);
              coef2 = coef2 + 3.e0 * SN_nsp0[iSN] * SN_r0sp(0, iSN);
              coef3 = coef3 + SN_nsp0[iSN];
            }
          }

          coef0 = dsp_inject_sum - dsp(i, idx_range.j, idx_range.k);

          // Let's actually solve for the δr(t), the root of the cubic equation
          // - before we do that, we divide both sides of the equation by the
          //   value of coef3. This ensures that the rescaled value of coef3 is
          //   exactly 1 (a requirement of the solve_cubic_equation routine)
          // - todo: consider not modifying the variables in-place or performing
          //   this operation within the solve_cubic_equation
          coef0 = coef0 / coef3;
          coef1 = coef1 / coef3;
          coef2 = coef2 / coef3;

          if (solve_eqn::cubic_eqn_root(coef2, coef1, coef0, drsp[i])) {
            GRIMPL_ERROR(
                "Failed to solve cubic equation for grain size increment");
          }

          drsp[i] = std::fmax(drsp[i], 0.e0);
        }

        // Step 3: calculate number density (code_density / g)

        for (iSN = 0; iSN < n_selected_inj_paths; iSN++) {
          if (initial_species_yield[iSN] > 0.e0) {
            SN_nsp0[iSN] = SN_dsp0[iSN] / (4.e0 * pi_local_var / 3.e0 *
                                           bulk_density * SN_r0sp(2, iSN));
          } else {
            SN_nsp0[iSN] = 0.e0;
          }
        }

        // Step 4: calculate geometrical cross-section per unit gas mass
        // -> units of cm^2/g
        sigma_per_gas_mass[i] = 0.e0;
        for (iSN = 0; iSN < n_selected_inj_paths; iSN++) {
          if (initial_species_yield[iSN] > 0.e0) {
            SN_sigma_per_gas_mass =
                pi_local_var *
                (SN_r0sp(1, iSN) + 2.e0 * SN_r0sp(0, iSN) * drsp[i] +
                 std::pow(drsp[i], 2));
          } else {
            SN_sigma_per_gas_mass = 0.e0;
          }
          sigma_per_gas_mass[i] =
              sigma_per_gas_mass[i] + SN_nsp0[iSN] * SN_sigma_per_gas_mass;
        }
        sigma_per_gas_mass[i] =
            sigma_per_gas_mass[i] / d(i, idx_range.j, idx_range.k);

        // Step 5: calculate optical opacity related quantities
        // -> we are effectively constructing a 1d table of values, at various
        //    possible grain temperature for each injection pathway (in other
        //    words, its a 2D table)
        // -> I'm pretty sure that the values we are the opacity (per unit gas
        //    mass)
        // -> I'm pretty confident that the units are independent of code units
        //    (I think the units are cm^2/g)
        for (iTd = 0; iTd < (gr_N[1]); iTd++) {
          iTd0 = iTd * gr_N[0];
          kappa(iTd, i) = 0.e0;
          for (iSN = 0; iSN < n_selected_inj_paths; iSN++) {
            if (initial_species_yield[iSN] > 0.e0) {
              SN_kpsp = 4.e0 * pi_local_var / 3.e0 * bulk_density *
                        (opac_coef_table(iTd0 + 3, iSN) +
                         3.e0 * opac_coef_table(iTd0 + 2, iSN) * drsp[i] +
                         3.e0 * opac_coef_table(iTd0 + 1, iSN) *
                             std::pow(drsp[i], 2) +
                         opac_coef_table(iTd0 + 0, iSN) * std::pow(drsp[i], 3));
            } else {
              SN_kpsp = 0.e0;
            }
            kappa(iTd, i) = kappa(iTd, i) + SN_nsp0[iSN] * SN_kpsp;
          }
          kappa(iTd, i) = kappa(iTd, i) / d(i, idx_range.j, idx_range.k);
        }
      }
    }

    return;
  }
};

/// For each grain species, compute quantities pertaining to the size
/// distribution along the specified index range.
///
/// In slightly more detail, our model assumes that the a grain species's
/// current differential size distribution is the weighted sum of the
/// initial differential size distributions from each of the injection
/// pathways that is translated by a value known as the "size increment."
/// Internally, this function computes the size increment based on the amount
/// of amount of mass that has been transferred to the grain species (compared
/// to the initial injected amount) via grain growth. For context, if there
/// hasn't been growth, the size increment is zero.
///
/// This function computes the size increment as an intermediate quantity.
/// Then, it uses that information to compute
/// - the current cross-section
/// - a 1D table of opacity-related values (for various possible dust
///   Temperatures).
///
/// @todo
/// Consider writing some narrative documentation about the detailed model of
/// the multi-grain species dust model and revising this docstring so that its
/// less dense (and points the reader to the narrative docs for more details)
///
/// @param[in] dom a standard quantity used throughout the codebase
/// @param[in] idx_range Specifies the current index-range
/// @param[in] itmask_metal Specifies the `idx_range`'s iteration-mask
/// @param[in] my_chemistry holds a number of configuration parameters
/// @param[in] grain_species_info holds information about each grain species
/// @param[in] inject_pathway_props holds data about the modelled injection
///     pathways for all of the grain species.
/// @param[in] my_fields specifies the field data
/// @param[in] sp_densities Specifies the densities of the various species
///     that Grackle evolves (if any) in a format that allows the values to be
///     accessed with the index lookup table. Wherever possible, data should be
///     be accessed through this argument, rather than with @p my_fields
/// @param[in,out] internal_dust_prop_buf Holds dust-specific information that
///     gets updated by this function
inline void calc_grain_size_increment_1d(
    double dom, IndexRange idx_range, const gr_mask_type* itmask,
    const chemistry_data* my_chemistry,
    const GrainSpeciesInfo* grain_species_info,
    const GrainMetalInjectPathways* inject_pathway_props,
    grackle_field_data* my_fields,
    const SpeciesMultiView<const gr_float> sp_densities,
    InternalDustPropBuf internal_dust_prop_buf) {
  const int n_pathways = inject_pathway_props->n_pathways;
  const int n_log10Tdust_vals = static_cast<int>(
      inject_pathway_props->log10Tdust_interp_props.dimension[0]);
  const int n_opac_poly_coef = inject_pathway_props->n_opac_poly_coef;

  SizeIncrementCalc size_incr_calculator;

  // Step 1: Identify the set of pathways for which the max ratio b/t the
  // pathway's metal density and the total metal density exceeds a threshold.
  //
  // -> the max ratio is taken along idx_range
  // -> we repack the selected metal densities into a temporary buffer
  //
  // TODO: refactor calc_grain_size_increment_species_1d to directly accept the
  // list of selected injection pathway indices so that we can skip the process
  // of repacking.
  // -> repacking is mostly done for historical reasons (i.e. this logic was
  //    originally written in a Fortran dialect that didn't use pointers)
  //
  // TODO: for bitwise reproducibility, we should really be doing the same
  // threshold checking within calc_grain_size_increment_species_1d.
  // -> We want to ensure that a Grackle calculation **NEVER** gives
  //    different results whether it process a bunch of zones or one zone at
  //    a time.
  // -> yes, for a low enough threshold, there won't be a physically meaningful
  //    difference in the results, but we don't want Grackle to give slightly
  //    different numbers based on how its called for a few reasons:
  //    1. It can be EXTREMELY frustrating for someone trying to debug an error
  //       in a simulation code.
  //    2. It can be annoying for constructing automated Grackle tests
  //    3. Slight differences in a calculation can be a fantasitc heuristic for
  //       discovering memory errors and other bugs. But, that requires our
  //       logic to provide bitwise reproducible results.

  constexpr gr_float threshold = 0.01;
  constexpr int max_num_pathways = inj_model_input::N_Injection_Pathways;

  // to be filled with the indices of selected injection pathways
  int selected_inj_path_idx_l[max_num_pathways];

  // loop avoids false-positives from clang-analyzer-core.uninitialized.Assign
  // -> and if there is an error, it should trigger a segmentation fault (or
  //    at least trigger a memory sanitizer error)
  for (int i = 0; i < max_num_pathways; i++) {
    selected_inj_path_idx_l[i] = 32767;
  }

  // to be updated with the number of selected injection pathways
  int n_selected_inj_paths = 0;

  // to be filled with the metal densities for the selected injection paths
  std::vector<gr_float> repacked_inj_path_metal_densities(
      my_fields->grid_dimension[0] * n_pathways);

  // do the work
  {
    FortranView<gr_float**> SN_metal(repacked_inj_path_metal_densities.data(),
                                     my_fields->grid_dimension[0],
                                     inject_pathway_props->n_pathways);

    FortranView<const gr_float***> metal(
        const_cast<const gr_float*>(my_fields->metal_density),
        my_fields->grid_dimension[0], my_fields->grid_dimension[1],
        my_fields->grid_dimension[2]);

    const gr_float* const* inject_pathway_metal_densities =
        get_inject_pathway_metal_density(my_chemistry, my_fields);

    // make arrays
    for (int count = 0; count < n_pathways; count++) {
      // when my_chemistry->multi_metals == 0, inj_path_metal_dens wraps
      // the same pointer as `metal`

      FortranView<const gr_float***> inj_path_metal_dens(
          inject_pathway_metal_densities[count], my_fields->grid_dimension[0],
          my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

      // calculate the max ratio between inj_path_metal_dens and metal
      gr_float max_ratio = std::numeric_limits<gr_float>::lowest();
      for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
        gr_float cur_ratio = (inj_path_metal_dens(i, idx_range.j, idx_range.k) /
                              metal(i, idx_range.j, idx_range.k));
        max_ratio = std::fmax(cur_ratio, max_ratio);
      }

      if (max_ratio > threshold) {
        selected_inj_path_idx_l[n_selected_inj_paths] = count;
        for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
          SN_metal(i, n_selected_inj_paths) =
              inj_path_metal_dens(i, idx_range.j, idx_range.k);
        }
        n_selected_inj_paths++;
      }
    }
  }

  // Step 2: Compute the output quantities for each individual species

  // NOTE: gr_N and gr_Size are historical names
  // -> they are pretty uninformative and should be changed!
  int gr_N[2] = {n_opac_poly_coef, n_log10Tdust_vals};
  int gr_Size = gr_N[0] * gr_N[1];

  std::vector<double> repacked_yields(n_pathways);

  std::vector<double> repacked_size_moments_data_(n_pathways * 3);
  FortranView<double**> repacked_size_moments(
      repacked_size_moments_data_.data(), 3, n_pathways);

  std::vector<double> repacked_opac_table_data_(n_pathways * gr_Size);
  FortranView<double**> repacked_opac_table(repacked_opac_table_data_.data(),
                                            gr_Size, n_pathways);

  // loop over grain species
  for (int grsp_i = 0; grsp_i < grain_species_info->n_species(); grsp_i++) {
    // repack the selected injection pathways for the current grain species
    FortranView<double**> orig_size_moments(
        inject_pathway_props->size_moments.data[grsp_i], 3, n_pathways);
    FortranView<double**> orig_opac_table(
        inject_pathway_props->opacity_coef_table.data[grsp_i], gr_Size,
        n_pathways);

    for (int iSN = 0; iSN < n_selected_inj_paths; iSN++) {
      int iSN0 = selected_inj_path_idx_l[iSN];
      repacked_yields[iSN] =
          inject_pathway_props->grain_yields.data[grsp_i][iSN0];
      for (int idx = 0; idx < 3; idx++) {
        repacked_size_moments(idx, iSN) = orig_size_moments(idx, iSN0);
      }
      for (int idx = 0; idx < gr_Size; idx++) {
        repacked_opac_table(idx, iSN) = orig_opac_table(idx, iSN0);
      }
    }

    // now, actually calculate the size increment and subsequent quantities
    const GrainSpeciesInfoEntry& cur_grsp_info =
        grain_species_info->species_info()[grsp_i];
    double bulk_density = cur_grsp_info.bulk_density_cgs;
    const gr_float* grsp_density =
        sp_densities.contig1d_ptr(cur_grsp_info.species_idx);

    size_incr_calculator.calc_props(
        my_chemistry->grain_growth, itmask, inject_pathway_props->n_pathways,
        my_fields->grid_dimension, idx_range, my_fields->density,
        n_selected_inj_paths, grsp_density,
        repacked_inj_path_metal_densities.data(), repacked_yields.data(),
        repacked_size_moments.data(), bulk_density,
        internal_dust_prop_buf.grain_sigma_per_gas_mass.data[grsp_i],
        internal_dust_prop_buf.grain_dyntab_kappa.data[grsp_i], gr_N,
        repacked_opac_table.data());
  }
}

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // CALC_GRAIN_SIZE_INCREMENT_1D_HPP
