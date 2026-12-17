//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Define the struct for holding the opaque storage
///
//===----------------------------------------------------------------------===//

#ifndef OPAQUE_STORAGE_HPP
#define OPAQUE_STORAGE_HPP

#include <cstddef>
#include "grackle.h"
#include "chem_model/species.hpp"
#include "cool/TabMDSpCooler.hpp"
#include "dust/grain_species_info.hpp"
#include "dust/solver.hpp"
#include "inject_model/grain_metal_inject_pathways.hpp"
#include "internal_types.hpp"
#include "interp_grid.hpp"
#include "radiative/rxn_rate_recipes.hpp"
#include "ratequery.hpp"
#include "support/FrozenKeyIdxBiMap.hpp"
#include "step_rate_gauss_seidel.hpp"
#include "support/config.hpp"
#include "support/PartMap.hpp"

/// @brief a struct-like class that is used to wrap some private storage details
///
/// The short-term goal is to have @ref chemistry_data_storage struct hold an
/// opaque pointer to an instance of this struct. In more detail:
/// - the public headers will have a forward declaration of this struct
///   (allowing us to declare pointers to `struct gr_opaque_storage`)
/// - the struct is **ONLY** fully defined in a private header
/// - an opaque pointer can only be allocated/destroyed/dereferenced by
///   routines defined by the library that defines the underlying struct
///
/// Opaque pointers are a common tool for defining C APIs. A famous example is
/// the `FILE*` pointer used in the standard C library. Opaque pointers are
/// primarily used as a mechanism for hiding internal implementation details.
/// This provides 2 relevant concrete benefits:
/// 1. It facilitates internal refactoring (and adding/removing features) while
///    maintaining a stable API and ABI
/// 2. It allows us to expose a C API, even if the internals of the struct are
///    implemented in a different language like C++, Fortran, Cython, Rust, ...
///
/// In an ideal world, the Grackle API would treat the
/// @ref chemistry_data_storage struct as an opaque pointer. However, that
/// change can only be made in a Major Release (as it would break any existing
/// code that allocates the struct on the stack). Furthermore, if we'll need to
/// "accessor functions" for every detail we want to expose about the internal
/// state. The gr_opaque_storage struct can be used to help us gradually
/// transition towards this case
struct gr_opaque_storage {
  /// categorizes the kinds of species evolved in the chemical network,
  /// see @ref GRIMPL_NS::SpKind for details (about the kinds and how this is
  /// used)
  ///
  /// @note
  /// At the time of writing, @ref SpLUT is a compound lookup table that
  /// describes species of all kinds. The goal is to replace all occurrences
  /// of `SpLUT::<name>`` with a combination of:
  /// - ``sp_kind_map.part_bounds(SpKind::PRIMORDIAL).start
  ///   + PrimordialSpLUT::<name>``
  /// - ``sp_kind_map.part_bounds(SpKind::METAL).start + MetalSpLUT::<name>``
  /// - ``sp_kind_map.part_bounds(SpKind::DUST).start + DustSpLUT::<name>``
  GRIMPL_NS::PartMap<GRIMPL_NS::SpKind> sp_kind_map;

  // in the future, we may want refactor the following set of members into
  // a separate datatype that takes full responsibility for "normal"
  // collisional rates

  /// @name rxn-rate-tables-group
  /// These members are all used to describe the tables of "ordinary"
  /// collisional reaction rates. In this context, "ordinary" means that the
  /// that are each interpolated with respect to the ln(T_gas) grid specified
  /// by the input parameters (here "ln" stands for natural log)
  ///@{
  /// holds the collision rate tables
  GRIMPL_NS::CollisionalRxnRateCollection* kcol_rate_tables = nullptr;
  /// a list of the indices that are actualy used from kcol_rate_tables in the
  /// current calculation
  int* used_kcol_rate_indices = nullptr;
  /// length of used_kcol_rate_indices
  int n_kcol_rate_indices = 0;
  ///@}

  /// holds recipes for computing radiative reaction rates
  GRIMPL_NS::radiative::RxnRateRecipes kph_recipes;

  /// tracks the grid of values used for interpolating grain-species specific
  /// coefficients for computing rates of H2 formation on dust grains. (At the
  /// time of writing, chemistry_data_storage::h2dustS &
  /// chemistry_data_storage::h2dustC hold the interpolated values)
  ///
  /// In more detail, this represents a 2D grid, where ln(Tdust) varies along
  /// axis 0 and ln(Tgas) varies along axis 1. Below we highlight a few notes
  /// about the properties of these grid:
  /// - Importantly, the set of ln(Tgas) values is very same grid of ln(Tgas)
  ///   values that is used for 1D interpolation of the majority of other rates
  /// - For context, all of other uses of this ln(Tgas) grid have historically
  ///   avoided the explicit construction of the ln(Tgas) grid
  /// - Furthermore, interpolation of the h2dust table (which holds
  ///   coefficients for computing H2 formation on dust grains) has been
  ///   interpolated on the same 2D [ln(Tdust), ln(Tgas)] grid. We have also
  ///   historically avoided the explicit construction of the grid while
  ///   interpolating h2dust).
  /// - In the future we should give some thought to whether we really want to
  ///   track this grid. An argument could be made for breaking this up and
  ///   explicitly tracking a grid of ln(Tgas) values and a grid of ln(Tdust)
  ///   values (for debugging purposes).
  GRIMPL_NS::InterpGridProps h2dust_grain_interp_props;

  /// holds multidimensional tables of species-specific cooling rates (the
  /// shapes of tables vary on a species-by-species basis)
  ///
  /// At the time that this member was created, the object may model cooling
  /// due to
  /// - H2 and HD molecular transitions from collision with HI
  /// - fine structure transitions of CI, CII, and OI from collision with HI
  /// - metal molecular transitions from transitions with H2I (and HI?)
  ///
  /// See the docstring of the docstring of @ref GRIMPL_NS::TabMDSpCooler for
  /// more information.
  GRIMPL_NS::TabMDSpCooler assorted_multidim_tabulated_sp_cool;

  /// primordial opacity table
  /// -> alphap.parameters[0] is log10(mass density)
  /// -> alphap.parameters[1] is log10(temperature)
  GRIMPL_NS::InterpGrid alphap;

  /// Tracks basic information about each relevant grain species
  ///
  /// > [!note]
  /// > In the near-ish future, we hope to stop tracking this data-member
  /// > inside of this struct. The basic idea is that we would briefly
  /// > temporarily create a @ref GRIMPL_NS::GrainSpeciesInfo object during
  /// > setup and then repack any relevant data to be stored within the
  /// > @ref dust_solver member
  GRIMPL_NS::GrainSpeciesInfo* grain_species_info = nullptr;

  /// Tracks metal and grain yields for each modeled injection pathway as well
  /// as other grain properties
  GRIMPL_NS::GrainMetalInjectPathways* inject_pathway_props = nullptr;

  /// represents the dust solver
  ///
  /// REMINDER: the default-constructed object operates in dustless-mode
  /// (i.e. it needs to be overwritten)
  GRIMPL_NS::DustSolver dust_solver;

  /// used to implement the experimental ratequery machinery
  GRIMPL_NS::ratequery::Registry* registry = nullptr;

  /// handles the density update for a Gauss-Seidel integration step
  ///
  /// @note
  /// It's generally considered bad practice to directly mess around with stuff
  /// in a submodule's `_detail` namespace. We should really replace this with
  /// a Gauss-Seidel interface class, but I'm not quite sure what that will
  /// look like yet
  const GRIMPL_NS::step_gs_detail::DensUpdater* step_gs_dens_updater = nullptr;

  // define bimaps for field-query machinery
  // ---------------------------------------
  // - developers should generally try to avoid accessing these routines during
  //   calculations (outside of setup and the query api)
  // - if we decide to make the primordial species names names queryable, we
  //   may want to combine that bimap with field_query_dyn_metalsp_densities
  //   and field_query_dyn_dustsp_densities (and access them in tandem with
  //   sp_kind_map)
  // - it may make sense to aggregate these members inside of a struct since
  //   the data will always live on CPUs (data for other members may exist on
  //   GPUs)

  /// Tracks the names of the dynamically evolved metal species densities
  GRIMPL_NS::FrozenKeyIdxBiMap field_query_dyn_metalsp_densities;

  /// Tracks the names of the dynamically evolved dust species densities
  GRIMPL_NS::FrozenKeyIdxBiMap field_query_dyn_dustsp_densities;

  /// Tracks the names of the expected fields to be provided within
  /// @ref grackle_field_data::inject_pathway_metal_density (in any)
  GRIMPL_NS::FrozenKeyIdxBiMap field_query_inject_pathway_names;

  /// Tracks the names of the expected external radiation fields
  GRIMPL_NS::FrozenKeyIdxBiMap field_query_external_rad_names;

  // define basic constructor/assignement/destructor methods
  // -------------------------------------------------------

  gr_opaque_storage() = default;

  // we delete the copy/move constructor and assignment the default
  // implementations introduce dangling pointers
  gr_opaque_storage(const gr_opaque_storage&) = delete;
  gr_opaque_storage& operator=(const gr_opaque_storage&) = delete;
  gr_opaque_storage(gr_opaque_storage&&) = delete;
  gr_opaque_storage& operator=(gr_opaque_storage&&) = delete;

  /// destroy an instance
  ~gr_opaque_storage();
};

#endif /* OPAQUE_STORAGE_HPP */
