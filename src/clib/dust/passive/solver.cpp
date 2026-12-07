//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares/defines @ref dust::passive::Solver
///
//===----------------------------------------------------------------------===//

#include "dust/passive/solver.hpp"

namespace GRIMPL_NAMESPACE_DECL {
namespace dust::passive {

Solver::Solver() = default;

void Solver::lookup_dust_rxn_rates1d(
    IndexRange idx_range, View<const double**> tdust, const double* dust2gas,
    double dom, const gr_mask_type* itmask_metal, chemistry_data* my_chemistry,
    chemistry_data_storage* my_rates, grackle_field_data* my_fields,
    SpeciesMultiView<const gr_float> sp_densities,
    LnTLinInterpBuf logTlininterp_buf, FullRxnRateBuf rxn_rate_buf,
    GrainSpeciesCollection grain_sigma_per_gas_mass) const {
  const double dlogTdust =
      (std::log(my_chemistry->DustTemperatureEnd) -
       std::log(my_chemistry->DustTemperatureStart)) /
      (double)(my_chemistry->NumberOfDustTemperatureBins - 1);

  // h2dust is the buffer that gets filled with the rate for forming
  // molecular hydrogen on dust grains
  double* h2dust = FullRxnRateBuf_h2dust(&rxn_rate_buf);

  const double logTdust_start = std::log(my_chemistry->DustTemperatureStart);
  const double logTdust_end = std::log(my_chemistry->DustTemperatureEnd);
  // construct a view the h2dust interpolation table
  FortranView<double**> h2dusta(my_rates->h2dust,
                                my_chemistry->NumberOfTemperatureBins,
                                my_chemistry->NumberOfDustTemperatureBins);

  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask_metal[i] != MASK_FALSE) {
      // Assume dust melts at Tdust > DustTemperatureEnd, in the context of
      // computing the H2 formation rate
      //
      // important: at the time of writing, when using a generic dust
      // density field (i.e. my_chemistry->use_dust_density_field == 1),
      // we don't mutate that density field. This contrasts with Grackle's
      // behavior when tracking dust species fields.
      if (tdust(0, i) > my_chemistry->DustTemperatureEnd) {
        h2dust[i] = tiny8;
      } else {
        // Get log dust temperature

        double logTdust =
            fclamp(std::log(tdust(0, i)), logTdust_start, logTdust_end);

        // Find index into table and precompute interpolation values

        long long d_indixe = clamp(
            (long long)((logTdust - logTdust_start) / dlogTdust) + 1LL, 1LL,
            (long long)(my_chemistry->NumberOfDustTemperatureBins) - 1LL);
        double d_t1 = (logTdust_start + (d_indixe - 1) * dlogTdust);
        double d_t2 = (logTdust_start + d_indixe * dlogTdust);
        double d_tdef = (logTdust - d_t1) / (d_t2 - d_t1);

        // Get rate from 2D interpolation

        double dusti1 =
            h2dusta(logTlininterp_buf.indixe[i] - 1, d_indixe - 1) +
            (h2dusta(logTlininterp_buf.indixe[i], d_indixe - 1) -
             h2dusta(logTlininterp_buf.indixe[i] - 1, d_indixe - 1)) *
                logTlininterp_buf.tdef[i];
        double dusti2 = h2dusta(logTlininterp_buf.indixe[i] - 1, d_indixe) +
                        (h2dusta(logTlininterp_buf.indixe[i], d_indixe) -
                         h2dusta(logTlininterp_buf.indixe[i] - 1, d_indixe)) *
                            logTlininterp_buf.tdef[i];
        h2dust[i] = dusti1 + (dusti2 - dusti1) * d_tdef;

        // Multiply by dust to gas ratio

        h2dust[i] = h2dust[i] * dust2gas[i];
      }
    }
  }
}

}  // namespace dust::passive
}  // namespace GRIMPL_NAMESPACE_DECL