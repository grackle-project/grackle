//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares/implements @ref DustSolver
///
//===----------------------------------------------------------------------===//

#ifndef DUST_SOLVER_HPP
#define DUST_SOLVER_HPP

#include <concepts>
#include <type_traits>  // std::invoke_result_t, std::is_same_v

#include "./dustless/solver.hpp"
#include "./multi_grain_species/solver.hpp"
#include "./passive/solver.hpp"

#include "../field_adaptor.hpp"
#include "../full_rxn_rate_buf.hpp"
#include "../internal_types.hpp"
#include "../internal_units.hpp"
#include "../lnT_prep.hpp"
#include "../support/config.hpp"
#include "../support/error.hpp"
#include "../support/expected.hpp"
#include "../support/index_helper.hpp"
#include "fortran_func_decls.h"
#include "support/status_reporting.hpp"

namespace GRIMPL_NAMESPACE_DECL {

class GrainSpeciesInfo;

/// @brief wrapper of a dust solver.
///
/// This is a polymorphic wrapper of an object of a `DustSolverType`. A
/// `DustSolverType` implements a common set of interface functions used for
/// computing dust chemistry contributions to the overall chemistry solve
/// (we'll provide more details shortly).
///
/// The public methods of this type, other than constructors/factory methods
/// are dispatched to the methods of the wrapped object. The types that the
/// wrapped object can have is a closed set, defined at compile-time.
///
/// This class and its documentation serve a secondary, expositionary: it
/// serves as the source of truth the definition of a `DustSolverType`. The
/// interface methods of a `DustSolverType` are defined and described by the
/// public methods of this type (other than constructors/factory methods) and
/// their associated docstrings.
///
/// More about `DustSolverType`s
/// ----------------------------
/// As we have already noted, a `DustSolverType` is a type used for
/// implementing a set of interface functions used for computing dust chemistry
/// contributions to the overall chemistry solve.
///
/// The basic premise is that: while performing the full chemistry calculation,
/// the rest of grackle doesn't need to know anything at all about the dust
/// model beyond this object (this statement is somewhat aspirational, right now
/// make_consistent and the step_rate_ functions still require some knowledge,
/// but we're moving away from that)
///
/// Requirments of a `DustSolverType`:
/// 1. it must implement each of the public methods of this type (other than
///    constructors/factory methods)
/// 2. the type CANNOT have any virtual methods
/// 3. an object of a `DustSolverType` is immutable. After creation, the object
///    has no mutable state (any scratch buffers will need to be passed in).
/// (requirements 2 & 3 are necessary for eventually supporting GPUs)
///
/// General Guidelines for making a new type:
/// - while different `DustSolverTypes` will be constructed out common
///   components, that's not a hard requirement
/// - the interfaces aren't exposed publicly -- they can be changed
///
/// Design Thoughts
/// ---------------
/// `DustSolver` represents a dust-free model by wrapping a distinct solver
/// because it was convenient. We can revisit this choice in the future.
///
/// Inheritance can't be used to implement the polymorphism modelled by this
/// class because it is incompatible with GPUs
class DustSolver {
  // this type is a kind of tagged union.
  // -> to be able to use this on GPUs, we can't use std::variant for this
  //    purpose
  // -> at the moment this is implemented by holding a pointer to each of the
  //    possible variant types (sometimes called a "core solver" in comments)
  // -> in the future, we're going to need start using a regular `union`. This
  //    is a little complex (it's easy to unintentionally introduce undefined
  //    behavior), but it will bear a lot of similarities to the strategy
  //    involving pointers (we'll be able to reuse a bunch of code)
  enum class CoreKind {
    DUSTLESS,
    PASSIVE,
    MULTI_GRAIN_SPECIES,
  };

  CoreKind kind_;
  dust::dustless::Solver* dustless_s_ = nullptr;
  dust::passive::Solver* passive_s_ = nullptr;
  dust::multi_grain_species::Solver* multi_grain_sp_s_ = nullptr;

  // as we add new kinds of solvers make sure to update each of following:
  // - the following constructor
  // - the visit_ method
  // - the destructor
  // - the move assignment function

  template <typename T>
    requires(!std::same_as<T, DustSolver>)
  explicit DustSolver(T&& s) {
    if constexpr (std::is_same_v<T, dust::dustless::Solver>) {
      kind_ = CoreKind::DUSTLESS;
      dustless_s_ = new T(std::forward<T>(s));
    } else if constexpr (std::is_same_v<T, dust::passive::Solver>) {
      kind_ = CoreKind::PASSIVE;
      passive_s_ = new T(std::forward<T>(s));
    } else if constexpr (std::is_same_v<T, dust::multi_grain_species::Solver>) {
      kind_ = CoreKind::MULTI_GRAIN_SPECIES;
      multi_grain_sp_s_ = new T(std::forward<T>(s));
    } else {
      GR_INTERNAL_UNREACHABLE_ERROR();
    }
  }

  // apply the function fn to the wrapped solver
  template <typename F>
  std::invoke_result_t<F, const dust::dustless::Solver&> visit_(F&& fn) const {
    switch (kind_) {
      case CoreKind::DUSTLESS:
        return fn(*dustless_s_);
      case CoreKind::PASSIVE:
        return fn(*passive_s_);
      case CoreKind::MULTI_GRAIN_SPECIES:
        return fn(*multi_grain_sp_s_);
      default:
        GR_INTERNAL_UNREACHABLE_ERROR();
    }
  }

public:
  /// @brief default constructor
  ///
  /// The constructed object operates in dustless-mode (i.e. it assumes no
  /// dust chemistry)
  DustSolver() : DustSolver(dust::dustless::Solver()) {}

  /// @brief destructor
  ~DustSolver() {
    // REMEMBER: keep this up to date with the list of data members
    delete dustless_s_;
    delete passive_s_;
    delete multi_grain_sp_s_;
  }

  /// @brief Move constructor
  DustSolver(DustSolver&& other) noexcept : DustSolver() {
    *this = std::move(other);  // <- delegate to move assignment
  }

  /// @brief Move assignment
  DustSolver& operator=(DustSolver&& other) noexcept {
    // REMEMBER: keep this up to date with the list of data members
    std::swap(kind_, other.kind_);
    std::swap(dustless_s_, other.dustless_s_);
    std::swap(passive_s_, other.passive_s_);
    std::swap(multi_grain_sp_s_, other.multi_grain_sp_s_);
    return *this;
  }

  // as the implementation evolves, we won't worry about mainint
  DustSolver(const DustSolver&) = delete;
  DustSolver& operator=(const DustSolver&) = delete;

  /// @brief factory method
  ///
  /// @param my_chemistry holds a number of configuration parameters
  /// @param grain_species_info Should only be provided if we're using the
  ///     Chiaki multi-grain-species dust model
  ///
  /// @note
  /// Passing a pre-built @p grain_species_info feels a little awkward. We
  /// probably want to rethink things in the future (it's not yet obvious what
  /// the best alternat)
  static Expected<DustSolver, Error> create(
      const chemistry_data& my_chemistry,
      const GrainSpeciesInfo* grain_species_info);

  // Methods of the DustSolverType Interface
  // ---------------------------------------
  // -> Each of the following methods is a part of the DustSolverType interface
  // -> in the future, it might be nice to stop passing my_chemistry to these
  //    methods (that will require copying configuration details into the dust
  //    DustSolverType during initialization)
  // -> rather than internally allocating scratch space in various methods, we
  //    should eventually plan to add a new interface method to query the
  //    amount of required scratch space and pass in a scratch-space buffer

  /// @brief indicates whether this solver computes any dust reaction rates
  bool any_dust_rxn_rates() const {
    return visit_([](const auto& s) -> bool { return s.any_dust_rxn_rates(); });
  }

  /// @brief specifies the number of dust temperatures computed per cell
  int n_dust_temps() const {
    return visit_([](const auto& s) -> int { return s.n_dust_temps(); });
  }

  /// @brief upper bound on the scratch space needed in the call to
  /// @ref calc_target_Tdust
  int num_scratch_buf_elem_Tdust(
      int nelem, const chemistry_data_storage& my_rates) const noexcept {
    return visit_([&](const auto& s) -> int {
      return s.num_scratch_buf_elem_Tdust(nelem, my_rates);
    });
  }

  /// @brief Calculate specified dust temperature
  ///
  /// This returns false if an invalid is specified (and no calculation is
  /// performed)
  ///
  /// **PURPOSE:** This interface primarily exists to help implement implement
  /// the @ref calculate_dust_temperature API function.
  ///
  /// @param[in]  Tdust_id The id of the dust temperature that is computed.
  ///     A valid id satisfies ``0 <= Tdust_id`` and
  /// @param[out] Tdust 1D array hold the computed dust temperatures.
  /// @param[in]  tgas 1D array to holding the gas temperatures
  /// @param[in]  metallicity 1D array holding the metallicity
  /// @param[in]  nH 1D array of hydrogen number densities
  /// @param[in]  itmask_metal Mask array indicating where to compute the
  ///     dust temperature
  /// @param[in]  internalu Specifies Grackle's internal unit-system
  /// @param[in]  my_chemistry References grackle's configuration parameters
  /// @param[in]  my_rates References Grackle's internal rate storage
  /// @param[in]  my_fields Specifies the field data.
  /// @param[in]  sp_densities Specifies the densities of the various species
  ///     that Grackle evolves (if any) in a format that allows the values to be
  ///     accessed with the index lookup table. Wherever possible, data should
  ///     be be accessed through this argument, rather than with @p my_fields
  /// @param[in]  idx_range Specifies the current index-range
  /// @param[in]  logTlininterp_buf hold values for each location in
  ///     @p idx_range that are used to linearly interpolate tables with respect
  ///     to the natural log of @p tgas.
  /// @param[in] scratch_ptr pre-allocated scratch-space used during the
  ///     calculation. The number of elements expected in this pointer is given
  ///     by a call to @ref num_scratch_buf_elem_Tdust
  bool calc_target_Tdust(int Tdust_id, double* Tdust, const double* tgas,
                         const double* metallicity, const double* nH,
                         const gr_mask_type* itmask,
                         const InternalGrUnits& internalu,
                         const chemistry_data& my_chemistry,
                         const chemistry_data_storage& my_rates,
                         const grackle_field_data& my_fields,
                         SpeciesMultiView<const gr_float> sp_densities,
                         const IndexRange& idx_range,
                         const LnTLinInterpBuf& logTlininterp_buf,
                         double* scratch_ptr) const {
    return visit_([&](const auto& s) -> bool {
      return s.calc_target_Tdust(Tdust_id, Tdust, tgas, metallicity, nH, itmask,
                                 internalu, my_chemistry, my_rates, my_fields,
                                 sp_densities, idx_range, logTlininterp_buf,
                                 scratch_ptr);
    });
  }

  /// @brief Look-up rate for H2 formation on dust & (in certain configurations)
  ///        the grain growth rates for each location in the index-range.
  ///
  /// Importantly, this function must be provided with dust temperature(s) and
  /// a dust2gas buffer that were computed by a prior call to
  /// @ref calc_Tdust_and_chem_contrib.
  ///
  /// This interface function **ONLY** exists to aid in the calculation of
  /// numerical derivatives of reaction rates, under the (potentially
  /// questionable) assumption of constant dust temperatures. In other words,
  /// this function can be eliminated if/when @ref calc_Tdust_and_chem_contrib
  /// becomes capable of computing analytic derivatives.
  ///
  /// @param[in] idx_range Specifies the current index-range
  /// @param[in] tdust 2D view holding precomputed dust temperatures at each
  ///     location in the index range. The value of `tdust.extent(0)` should
  ///     match the value returned by the @ref n_dust_temps method (currently,
  ///     there's no context where it makes sense to pass an empty view).
  /// @param[in] dust2gas Holds the dust-to-gas ratio at each location in the
  ///     index range. In other words, this holds the dust mass per unit gas
  ///     mass (only used in certain configuration). As a basic rule of thumb,
  ///     this should **always** be passed a buffer that was previously passed
  ///     the same buffer that was used in the call to
  ///     @ref calc_Tdust_and_chem_contrib that computed dust temperature(s).
  /// @param[in] dom a standard quantity used throughout the codebase
  /// @param[in] itmask_metal Specifies the iteration-mask for the @p idx_range
  ///     performing metal and dust calculations.
  /// @param[in] my_chemistry holds a number of configuration parameters.
  /// @param[in] my_rates Holds assorted rate data and other internal
  ///     configuration info.
  /// @param[in] my_fields Specifies the field data.
  /// @param[in] sp_densities Specifies the densities of the various species
  ///     that Grackle evolves (if any) in a format that allows the values to
  ///     be accessed with the index lookup table. Wherever possible, data
  ///     should be accessed through this argument, rather than through
  ///     @p my_fields
  /// @param[in] logTlininterp_buf Specifies precomputed arrays of values (for
  ///    each location in the index range) that are used to linearly interpolate
  ///    tables with respect to logT (the natural log of the gas temperature).
  /// @param[out] rxn_rate_buf output buffers to be filled with computed
  ///    reaction rates for @p idx_range
  /// @param[inout] sigma_per_gas_mass Scratch space used to temporarily hold
  ///     geometric cross-section per unit gas mass of dynamically evolved dust
  ///     species (only used in certain configurations)
  void lookup_dust_rxn_rates1d(
      IndexRange idx_range, View<const double**> tdust, const double* dust2gas,
      double dom, const gr_mask_type* itmask_metal,
      chemistry_data* my_chemistry, chemistry_data_storage* my_rates,
      grackle_field_data* my_fields,
      SpeciesMultiView<const gr_float> sp_densities,
      LnTLinInterpBuf logTlininterp_buf, FullRxnRateBuf rxn_rate_buf,
      GrainSpeciesCollection grain_sigma_per_gas_mass) const {
    visit_([&](const auto& s) -> void {
      s.lookup_dust_rxn_rates1d(idx_range, tdust, dust2gas, dom, itmask_metal,
                                my_chemistry, my_rates, my_fields, sp_densities,
                                logTlininterp_buf, rxn_rate_buf,
                                grain_sigma_per_gas_mass);
    });
  }

  /// Calculate all dust temperature(s) and the gas to grain heat
  /// transfer rate(s) (the latter is commonly called gasgr)
  ///
  /// **PURPOSE:** This interface primarily exists to help implement implement
  /// the @ref calculate_dust_temperature API function.
  ///
  /// Future Thoughts
  /// ---------------
  /// In the near future, the plan is to replace this with an interface method
  /// that just computes the ``i``th dust temperature (where ``0 <=i`` and
  /// ``i < n_dust_temps()``).
  ///
  /// @param[in]  tgas 1D array to hold the computed gas temperatures
  /// @param[out] tdust 2D view to hold the computed dust temperatures. In a
  ///     configuration where no dust temperatures are computed (i.e. the
  ///     @ref n_dust_temp() method returns `0`), this should be an empty view.
  ///     Otherwise, the value of `tdust.extent(0)` should match the value be
  ///     the value returned by @ref n_dust_temp()
  /// @param[in]  metallicity 1D array to hold the computed metallicity
  /// @param[in]  dust2gas Holds the pre-computed dust-to-gas ratio at each
  ///     location in the index range. In other words, this holds the dust mass
  ///     per unit gas mass (only used in certain configuration)
  /// @param[in]  nh 1D array of hydrogen number densities
  /// @param[in]  gasgr_tdust Array of gas-grain dust temperatures
  /// @param[in]  itmask_metal Mask array indicating presence of metals
  /// @param[in]  internalu Specifies Grackle's internal unit-system
  /// @param[out] gasgr Array of gas-grain heat transfer rates
  /// @param[in]  myisrf Array of interstellar radiation field strengths
  /// @param[out] kptot Array of total grain opacities
  /// @param[in]  my_chemistry Pointer to chemistry data structure
  /// @param[in]  my_rates Pointer to chemistry data storage structure
  /// @param[in] my_fields Specifies the field data.
  /// @param[in] sp_densities Specifies the densities of the various species
  ///     that Grackle evolves (if any) in a format that allows the values to be
  ///     accessed with the index lookup table. Wherever possible, data should
  ///     be be accessed through this argument, rather than with @p my_fields
  /// @param[in]  idx_range Specifies the current index-range
  /// @param[in]  gas_grainsp_heatrate Gas-grain species heat rate collection
  /// @param[in]  logTlininterp_buf Scratch space used to temporarily hold
  /// values
  ///     for each location in @p idx_range .
  /// @param[out]  grain_kappa Grain species opacity collection
  ///
  /// @par History
  /// modified: January, 2026 by Christopher Bignamini & Matthew Abruzzo; C++
  /// port
  void calc_all_tdust_gasgr_1d(
      const double* tgas, View<double**> tdust, const double* metallicity,
      const double* dust2gas, const double* nh, double* gasgr_tdust,
      const gr_mask_type* itmask_metal, InternalGrUnits internalu,
      double* gasgr, const double* myisrf, double* kptot,
      chemistry_data* my_chemistry, chemistry_data_storage* my_rates,
      const grackle_field_data* my_fields,
      SpeciesMultiView<const gr_float> sp_densities, IndexRange idx_range,
      GrainSpeciesCollection gas_grainsp_heatrate,
      LnTLinInterpBuf logTlininterp_buf,
      GrainSpeciesCollection grain_kappa) const {
    visit_([&](const auto& s) -> void {
      s.calc_all_tdust_gasgr_1d(
          tgas, tdust, metallicity, dust2gas, nh, gasgr_tdust, itmask_metal,
          internalu, gasgr, myisrf, kptot, my_chemistry, my_rates, my_fields,
          sp_densities, idx_range, gas_grainsp_heatrate, logTlininterp_buf,
          grain_kappa);
    });
  }

  /// @brief compute Tdust and other dust contributions to the chemistry network
  ///
  /// This is intended to be the main entry-point for the dust model.
  ///
  /// This function writes results that fall into 2 categories of values:
  /// 1. the primary outputs that directly affect chemistry
  ///    - these include the @p edot, @p alpha_continuum_buf, and
  ///      @p rxn_rate_buf buffers
  ///    - these buffers are allowed to be passed ``nullptr`` to indicate that
  ///      we want skip calculation of a given quantity.
  /// 2. the secondary outputs:
  ///    - these include @p dust2gas and the dust temperature buffers
  ///    - strictly speaking, a chemistry solver shouldn't need to know
  ///      anything about any of these quantities. These are primarily provided
  ///      for the purpose of using @ref lookup_dust_rxn_rates1d if you need
  ///      to numerically estimating partial derivatives for a fixed dust
  ///      temperature
  ///
  /// Thoughts For The Future
  /// -----------------------
  /// We should give some thought to:
  /// - handling scratch space. Currently, we use a LOT of scratch space.
  ///   Comments in the implementation discuss strategies for reducing usage.
  ///   But, we are still going to need some scratch space. I suspect the best
  ///   strategy (for gpu compatibility) is to provide a method that expresses
  ///   how much scratch space is needed, as a function of the idx_range length
  ///   and just pass a buffer with that much space to this function
  /// - whether we need to actually consider @p dust2gass to be an output
  ///   buffer. A fairly compelling case could be made that we should just
  ///   allocate as a local variable (from scratch space) and recompute it when
  ///   we need it. Technically speaking, this introduces additional operations,
  ///   but it's not very expensive (especially compared to the rest of the
  ///   dust-related calculations). Plus it would dramatically simplify
  ///   bookkeeping.
  /// - computing analytic partial derivatives (i.e. with respect to
  ///   temperature, chemical species, and any dust grain species). By doing
  ///   this:
  ///   - we can eliminate @ref lookup_dust_rxn_rates1d (this will simplify a
  ///     bunch of bookeeping)
  ///   - in places where we previously would have used
  ///     @ref lookup_dust_rxn_rates1d, we will stop requiring the implicit
  ///     assumption that dust temperature is constant
  ///   Computing the analytic derivatives should be pretty straight-forward
  ///   (and it will probably be faster than estimating them from finite
  ///   differences). The primary challenge is deciding on an appropriate format
  ///
  /// @param[out] edot 1D array to hold the computed the time derivative of the
  ///     internal energy in the @p idx_range. Contributions are accumulated in
  ///     this buffer. In other words, this function does **NOT** set elements
  ///     to 0 before adding contributions.
  /// @param[out] alpha_continuum_buf buffer to which linear absorption
  ///     coefficients from dust are added (each element is updated in place
  ///     with the sum of its existing value and the contribution from dust). In
  ///     certain configurations this is not actually updated.
  /// @param[out] rxn_rate_buf output buffers to be filled with computed
  ///    reaction rates for @p idx_range
  /// @param[out] dust2gas Holds the computed dust-to-gas ratio at each
  ///     location in the index range. In other words, this holds the dust mass
  ///     per unit gas mass (only used in certain configuration)
  /// @param[out] tdust 2D view to hold the computed dust temperatures. In a
  ///     configuration where no dust temperatures are computed (i.e. the
  ///     @ref n_dust_temp() method returns `0`), this should be an empty view.
  ///     Otherwise, the value of `tdust.extent(0)` should match the value be
  ///     the value returned by @ref n_dust_temp()
  /// @param[in] tgas 1d array of gas temperature
  /// @param[in] rhoH 1D array of Hydrogen mass densities for the @p idx_range
  /// @param[in] nelec_times_mH 1D array holding the number density of electrons
  ///     (multiplied by the Hydrogen mass) for the @p idx_range
  /// @param[in] metallicity 1d array of metallicities
  /// @param[in] itmask Specifies the general iteration-mask of the @p idx_range
  ///     for this calculation.
  /// @param[in] itmask_metal Specifies the metal/dust-specific iteration-mask
  ///     of the @p idx_range for this calculation.
  /// @param[in] my_chemistry holds a number of configuration parameters.
  /// @param[in] my_rates Holds assorted rate data and other internal
  ///     configuration info.
  /// @param[in] my_fields Specifies the field data.
  /// @param[in] sp_densities Specifies the densities of the various species
  ///     that Grackle evolves (if any) in a format that allows the values to
  ///     be accessed with the index lookup table. Wherever possible, data
  ///     should be accessed through this argument, rather than through
  ///     @p my_fields
  /// @param[in] internalu Specifies Grackle's internal unit-system
  /// @param[in] idx_range Specifies the current index-range
  /// @param[in] logTlininterp_buf hold values for each location in @p idx_range
  ///     that are used to linearly interpolate tables with respect to the
  ///     natural log of @p tgas.
  void calc_Tdust_and_chem_contrib(
      double* edot, double* alpha_continuum, FullRxnRateBuf* rxn_rate_buf,
      double* dust2gas, View<double**> tdust, const double* tgas,
      const double* rhoH, const double* nelec_times_mH,
      const double* metallicity, const gr_mask_type* itmask,
      const gr_mask_type* itmask_metal, chemistry_data* my_chemistry,
      chemistry_data_storage* my_rates, grackle_field_data* my_fields,
      const SpeciesMultiView<const gr_float> sp_densities,
      InternalGrUnits internalu, IndexRange idx_range,
      LnTLinInterpBuf logTlininterp_buf) const {
    visit_([&](const auto& s) -> void {
      s.calc_Tdust_and_chem_contrib(
          edot, alpha_continuum, rxn_rate_buf, dust2gas, tdust, tgas, rhoH,
          nelec_times_mH, metallicity, itmask, itmask_metal, my_chemistry,
          my_rates, my_fields, sp_densities, internalu, idx_range,
          logTlininterp_buf);
    });
  }
};

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // DUST_SOLVER_HPP