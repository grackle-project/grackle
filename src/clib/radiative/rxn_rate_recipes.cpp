//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// defines logic pertaining to calculation of photo reaction rates
///
//===----------------------------------------------------------------------===//

#include "grackle.h"
#include "./rxn_rate_recipes.hpp"
#include "support/error.hpp"
#include "support/expected.hpp"
#include "support/status_reporting.hpp"

namespace GRIMPL_NAMESPACE_DECL {
namespace radiative {

namespace {  // stuff inside an anonymous namespace is local to this file

struct Pack {
  int rate_id;
  bool usable_recipe;
  bool involves_metal;
  int external_field_id;
  const char* param_name;
};

}  // anonymous namespace

/// @brief This function mutates photo_rate_parameter, updates my_chemistry (if
///     necessary) and returns the value (after any mutations)
static Expected<int, Error> configure_photo_rate_parameter(
    chemistry_data* my_chemistry, Pack pack) {
  int* param_ptr =
      local_chemistry_data_access_int(my_chemistry, pack.param_name);
  if (param_ptr == nullptr) {
    GR_INTERNAL_ERROR(
        "programming error: hardcoded parameter name, \"%s\" can't be found",
        pack.param_name);
  }
  int& photo_parameter = *param_ptr;
  bool par_condition = pack.usable_recipe;

  // if unset, coerce the parameter to appropriate value
  if (photo_parameter == -1) {
    photo_parameter = 0;
    // only activate parameter if the specified condition is also met
    if (par_condition) {
      if (my_chemistry->UVbackground == 1) {
        photo_parameter += 1;
      }
      if (my_chemistry->use_photo_fields == 1) {
        photo_parameter += 2;
      }
    }
    if (grackle_verbose) {
      std::fprintf(stdout, "Setting %s to %d.\n", pack.param_name,
                   photo_parameter);
    }
  } else {
    if (photo_parameter > 0 && !par_condition) {
      return Unexpected(Error::msgf(
          "ERROR: other settings require \"%s\" param to be set to 0.\n",
          pack.param_name));
    }
  }

  if (photo_parameter < 0 || photo_parameter > 3) {
    return Unexpected(
        Error::msgf("ERROR: \"%s\" param must be set to 0, 1, 2, or 3.\n",
                    pack.param_name));
  }

  return photo_parameter;
}

Expected<RxnRateRecipes, Error> prepare_recipes(chemistry_data& my_chemistry) {
  const Pack packs[] = {
      Pack{
          .rate_id = PhotoRxnLUT::k24,
          .usable_recipe = (my_chemistry.primordial_chemistry > 0),
          .involves_metal = false,
          .external_field_id = ExternalRadiativeLUT::HI_ionization_rate,
          .param_name = "use_HI_ionization",
      },
      Pack{
          .rate_id = PhotoRxnLUT::k25,
          .usable_recipe = (my_chemistry.primordial_chemistry > 0),
          .involves_metal = false,
          .external_field_id = ExternalRadiativeLUT::HeII_ionization_rate,
          .param_name = "use_HeII_ionization",
      },
      Pack{
          .rate_id = PhotoRxnLUT::k26,
          .usable_recipe = (my_chemistry.primordial_chemistry > 0),
          .involves_metal = false,
          .external_field_id = ExternalRadiativeLUT::HeI_ionization_rate,
          .param_name = "use_HeI_ionization",
      },
      Pack{
          .rate_id = PhotoRxnLUT::k27,
          .usable_recipe = (my_chemistry.primordial_chemistry > 1),
          .involves_metal = false,
          .external_field_id = ExternalRadiativeLUT::HM_detachment_rate,
          .param_name = "use_HM_detachment",
      },
      Pack{
          .rate_id = PhotoRxnLUT::k28,
          .usable_recipe = (my_chemistry.primordial_chemistry > 1),
          .involves_metal = false,
          .external_field_id = ExternalRadiativeLUT::H2II_dissociation_rate,
          .param_name = "use_H2II_dissociation",
      },
      Pack{
          .rate_id = PhotoRxnLUT::k29,
          .usable_recipe = (my_chemistry.primordial_chemistry > 1),
          .involves_metal = false,
          .external_field_id = ExternalRadiativeLUT::H2I_ionization_rate,
          .param_name = "use_H2I_ionization",
      },
      Pack{
          .rate_id = PhotoRxnLUT::k30,
          .usable_recipe = (my_chemistry.primordial_chemistry > 1),
          .involves_metal = false,
          .external_field_id =
              ExternalRadiativeLUT::H2II_dissociative_ionization_rate,
          .param_name = "use_H2II_dissociative_ionization",
      },
      Pack{
          .rate_id = PhotoRxnLUT::k31,
          .usable_recipe = (my_chemistry.primordial_chemistry > 1),
          .involves_metal = false,
          .external_field_id = ExternalRadiativeLUT::H2I_dissociation_rate,
          .param_name = "use_H2I_dissociation",
      },
      // metal photo-ionization/photo-dissociation rates. Each buffer holds
      // the total rate: the UV background part set here plus the
      // radiative-transfer part folded in further below. Only the O I
      // background rate is self-shielded (in apply_misc_shield_factors):
      // O I ionization (13.62 eV) uses the same photons as H I, while C I
      // ionization (11.26 eV) and the CO (11.2-13.6 eV), OH (4.44 eV) and
      // H2O (5.12 eV) dissociations sit below the Lyman limit, where the
      // gas is transparent.
      Pack{
          .rate_id = PhotoRxnLUT::kphCI,
          .usable_recipe = (my_chemistry.metal_chemistry == 1),
          .involves_metal = true,
          .external_field_id = ExternalRadiativeLUT::CI_ionization_rate,
          .param_name = "use_CI_ionization",
      },
      Pack{
          .rate_id = PhotoRxnLUT::kphOI,
          .usable_recipe = (my_chemistry.metal_chemistry == 1),
          .involves_metal = true,
          .external_field_id = ExternalRadiativeLUT::OI_ionization_rate,
          .param_name = "use_OI_ionization",
      },
      Pack{
          .rate_id = PhotoRxnLUT::kdissCO,
          .usable_recipe = (my_chemistry.metal_chemistry == 1),
          .involves_metal = false,
          .external_field_id = ExternalRadiativeLUT::COI_dissociation_rate,
          .param_name = "use_COI_dissociation",
      },
      Pack{
          .rate_id = PhotoRxnLUT::kdissOH,
          .usable_recipe = (my_chemistry.metal_chemistry == 1),
          .involves_metal = true,
          .external_field_id = ExternalRadiativeLUT::OHI_dissociation_rate,
          .param_name = "use_OHI_dissociation",
      },
      // TODO: the Leiden H2O cross section has two dissociation branches
      // (H2O -> OH + H and H2O -> O + H2/2H). The table stores the total
      // and grackle only implements the OH + H channel; revisit this.
      Pack{
          .rate_id = PhotoRxnLUT::kdissH2O,
          .usable_recipe = (my_chemistry.metal_chemistry == 1),
          .involves_metal = true,
          .external_field_id = ExternalRadiativeLUT::H2OI_dissociation_rate,
          .param_name = "use_H2OI_dissociation",
      },
  };

  RxnRateRecipes out;
  for (const Pack& pack : packs) {
    // lookup the value of the parameter associated with the current reaction
    // (e.g. "use_HI_ionization")
    // -> this function call will overwrite the value in my_chemistry if it
    //    wasn't set externally
    Expected<int, Error> tmp =
        configure_photo_rate_parameter(&my_chemistry, pack);
    if (!tmp.has_value()) {
      return Unexpected(tmp.error());
    }
    int param_val = tmp.value();

    // The value of param_val controls the behavior in the following way:
    // 0: rate is set to 0
    // 1: rate is set to value from uvb table
    // 2: rate is taken from a field pointer
    // 3: rate is the sum of table and field pointer values
    bool use_bkg = (param_val == 1) || (param_val == 3);
    int external_field_id = (param_val < 2) ? -1 : pack.external_field_id;

    out.entries_.emplace_back(pack.rate_id, pack.involves_metal, use_bkg,
                              external_field_id);
  }

  return out;
}

}  // namespace radiative
}  // namespace GRIMPL_NAMESPACE_DECL
