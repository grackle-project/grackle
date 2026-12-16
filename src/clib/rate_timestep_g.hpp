//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares signature of the rate_timestep_g function
///
//===----------------------------------------------------------------------===//

// This file was initially generated automatically during conversion of the
// rate_timestep_g function from FORTRAN to C++

#ifndef RATE_TIMESTEP_HPP
#define RATE_TIMESTEP_HPP

#include "grackle.h"             // gr_float
#include "fortran_func_decls.h"  // gr_mask_int
#include "field_adaptor.hpp"
#include "full_rxn_rate_buf.hpp"
#include "internal_units.hpp"
#include "lnT_prep.hpp"
#include "support/config.hpp"
#include "support/index_helper.hpp"

namespace GRIMPL_NAMESPACE_DECL {

/// Primarily computes the rate of change in the electron and HI mass densities
/// (so that they can be used to limit the max timestep)
///
/// @todo
/// At the time of writing, this also updates edot with contributions from
/// H2 formation heating (in the future, we should relocate this logic)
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
/// @param[in,out] edot Specifies the time derivative of internal energy
///    density for each location in `idx_range`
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
void rate_timestep_g(double* dedot, double* HIdot, gr_mask_type anydust,
                     const double* rhoH, const gr_mask_type* itmask,
                     const gr_mask_type* itmask_metal, double* edot,
                     const InternalGrUnits& internalu,
                     const chemistry_data* my_chemistry,
                     const chemistry_data_storage* my_rates,
                     const SpeciesMultiView<const gr_float>& sp_densities,
                     const IndexRange& idx_range,
                     const LnTLinInterpBuf& logTlininterp_buf,
                     const FullRxnRateBuf& rxn_rate_buf);

}  // namespace GRIMPL_NAMESPACE_DECL

#endif /* RATE_TIMESTEP_H */
