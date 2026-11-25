//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares logic fo solving equations
///
//===----------------------------------------------------------------------===//

#ifndef MATH_SOLVE_EQN_HPP
#define MATH_SOLVE_EQN_HPP

#include <cmath>

#include "./misc.hpp"
#include "support/config.hpp"  // GRIMPL_NAMESPACE_DECL

namespace GRIMPL_NAMESPACE_DECL {

/// @brief Holds the value of a scalar function and its derivative, both
///     evaluated at the same point
///
/// Callers are encouraged to give the members meaningful names with a
/// structured binding, e.g. ``auto [kgr, dkgr_dT] = calc_opac_with_deriv(...)``
struct ValueWithDeriv {
  /// the function value
  double value;
  /// the derivative of the function with respect to its argument
  double deriv;
};

namespace solve_eqn {

///  Find the real root of a cubic equation of the form
///   x^3 + a x^2 + b x + c = 0
///
/// @param[in]  a coefficient of the quadratic term
/// @param[in]  b coefficient of the linear term
/// @param[in]  c constant term
/// @param[out] root the real root of the cubic equation
/// @return     0 on success, 1 if there are three real roots
///
/// @par History
/// modified: March, 2026 by Christopher Bignamini & Matthew Abruzzo; C++ port
int cubic_eqn_root(double a, double b, double c, double& root);

inline bool matching_sign_(double a, double b) {
  return std::signbit(a) == std::signbit(b);
}

// numerical-solve logic
// ---------------------
// starting below, we define a bunch logic pertaining to numerically solving
// a scalar-valued function. This logic was factored out of calc_tdust_1d (in
// certain respects, it's still somewhat tailored to that use-case) and the
// longer-term goal is to make this functionality usable in other parts of the
// codebase
//
// A few items to reconsider for the future:
// -> the machinery is designed to let you run a pseudo-newton's method first
//    and then run a bisection method afterwards. It would be MUCH better to
//    adopt a hybrid method
//    - if we don't know derivatives, we could adopt a hybrid secant-bisection
//      method (for context, Brent's method also involves inverse quadratic
//      interpolation)
//    - if we do know derivatives, it's very common to modify newton's method
//      to work with bisection. This helps when derivatives are close to 0
// -> the machinery currently uses finite-differences to approximate derivatives
//    in newton's method. In calc_tdust_1d and other places where this logic
//    could be used (namely, calculating gas temperature in tabulated-mode),
//    the analytic function for computing the derivative is straight-forward.
//    The trick is that due to piecewise functions/linear interpolation, the
//    analytic derivative is not continuous. The trick to using the analytic
//    derivatives is to an initial phase of the calculation using
//    bisection/binary to find the interval containing bounding the solution
//    where the analytic derivative is continuous

/// Encodes a mask value specifying the status at a given index of a numerical
/// root-finding algorithm
enum struct SolveStatus {
  UNCONVERGED,  ///< the solver has not reached a converged solution
  CONVERGED,    ///< the solver has successfully converged
  SKIP_SOLVE    ///< the solver will skip the calculation
};

/// @brief aggregates the result of a solve
///
/// The name is a little more generic that just RootResult since we may want
/// to use it with fixed point iteration
struct EqnSolveRslt {
  /// Indicates if all indices initially assocated with a
  /// @ref SolveStatus::UNCONVERGED status have been solved
  bool all_solved;
  /// The number of completed iterations
  int iterations;
};

/// @brief describes generic parameters for root finding
struct RootParams {
  int max_iter;
  double rtol;
  double atol;
};

// this could definitely be better generalized
/// @brief Find root of a function within an interval at a number of locations
///
/// Uses the bisection method to find an array of roots for @p fn (a
/// scalar-valued function) for an array of bracktting intervals.
///
/// @param[in]    fn Function object representing the models the mathematical
///    function for which roots are computed. This should have a signature
///    of the form `double fn(double x, int i)` where `i` refers to an
///    associated array index
/// @param[inout] x_a, x_b Arrays of interval bounds bracketting the root.
///    Elements are updated in place as the bounds around the root are
///    narrowed. Historically, we have called the final value in x_a the
///    root. See the note below for additional requirements.
/// @param[inout] solvemask Array specifying a @ref SolveStatus value at each
///    index. The solver will only look for roots at indices that initially have
///    values of @ref SolveStatus::UNCONVERGED. Elements will be updated to hold
///    @ref SolveStatus::CONVERGED, as convergence is achieved.
/// @param[in]    i_start, i_stop The range of indices for which root finding
///    is performed.
/// @param[in]    rtol Convergence is achieved when at an index `i`, when
///    `fabs((x_b[i] - x_a[i]) / x_a[i]) <= rtol`.
/// @param[in]    max_iter The maximum number of iterations
/// @param[in]    max_initial_guess The maximum value of the very first
///     midpoint.
///
/// @returns An object that describes the solution. You can identify
///     unconverged locations by checking the values of @p solvemask
///
/// @todo
/// We should get rid of the @p max_initial_guess argument. It primarily exists
/// for historical consistency. We could get rid of it by providing better
/// initial x_a and x_b arguments.
///
/// @note
/// For an index `i`, the current implementation requires (but does not
/// explicitly enforce) that `fn(x_a[i], i).f_val > 0` and
/// `fn(x_b[i], i).f_val < 0`. If this condition is not satisfied, then the
/// results are undefined. The fact that these conditons aren't checked is
/// reflected by the name of this function template.
///
/// @warning
/// The current implementation for comparing to `rtol` introduces an implicit
/// assumption that `x_a` and `x_b` both initially hold positive values.
template <typename Fn>
static EqnSolveRslt unchecked_bisect(
    const Fn& fn, double* x_a, double* x_b, SolveStatus* solvemask, int i_start,
    int i_stop, const RootParams& params,
    double max_initial_guess = std::numeric_limits<double>::max()) {
  int n_unconverged = 0;
  for (int i = i_start; i < i_stop; i++) {
    n_unconverged += (solvemask[i] == SolveStatus::UNCONVERGED);
  }

  // implicitly assumption that
  //   - fn(x_a[i], i) > 0
  //   - fn(x_b[i], i) < 0
  // TODO: we should probably check this assumption (especially for
  //       multi-species dust grains)

  int iter;
  for (iter = 0; n_unconverged > 0 && iter < params.max_iter; iter++) {
    for (int i = i_start; i < i_stop; i++) {
      if (solvemask[i] == SolveStatus::UNCONVERGED) {
        double x_mid = 0.5 * (x_a[i] + x_b[i]);
        if (iter == 0) {
          x_mid = std::fmin(x_mid, max_initial_guess);
        }

        double f_val = fn(x_mid, i);

        // TODO: consider implementing common bisection strategy that tracks
        //       x_a and current bracket width. This is advantageous because
        //       we can eliminate the conditional update of x_b (we know that
        //       bracket width is always cut in half each iteration)
        //
        // if x_a, x_b, or x_mid isn't finite, branchless choice will act
        // weird (but we will be pretty doomed in that scenario, anyway)
        bool update_a = f_val > 0.0;
        x_a[i] = update_a ? x_mid : x_a[i];
        x_b[i] = update_a ? x_b[i] : x_mid;

        double abs_diff = std::fabs(x_b[i] - x_a[i]);
        if (abs_diff <= std::fabs(x_a[i]) * params.rtol + params.atol) {
          solvemask[i] = SolveStatus::CONVERGED;
          n_unconverged--;
        }
      }
    }
  }
  return EqnSolveRslt{n_unconverged == 0, iter + 1};
}

/// @brief Uses Chandrupatla's method to perform root finding
///
/// [Chandrupatla](https://scixplorer.org/abs/1998CMAME.152..211C/abstract)'s
/// method is a hybrid approach that uses bisection and inverse quadratic
/// interpolation (and makes no use of derivatives).
///
/// Since the description in the original paper is a little hard to follow, the
/// implementation is based upon the description provided by
/// [Scherer 2013](https://scixplorer.org/abs/2013cpsc.book.....S/abstract).
/// You find a snippet of the description at
/// >
/// https://www.google.com/books/edition/Computational_Physics/cC-8BAAAQBAJ?hl=en&gbpv=1&pg=PA95&printsec=frontcover
///
/// This method is generally considered a simpler alternative to Brent's method
/// (i.e. it ditches the use of the secant method and makes more aggressive use
/// of inverse quadratic interpolation). People typically claim that it has
/// comparable or better performance.
template <typename Fn>
EqnSolveRslt chandrupatla(const Fn& fn, double* b, double* a,
                          SolveStatus* solvemask, int i_start, int i_stop,
                          const RootParams& param, double* scratch) {
  double* fb = scratch;
  double* fa = scratch + i_stop;
  // t tracks the relative position of the next guess between b & a
  double* t = scratch + 2 * i_stop;

  // Part 1: Intialization
  // ---------------------
  // - set up n_to_solve, initialize values in scratch bufs, and possibly
  //   exchange values between a and b
  int n_to_solve = 0;
  bool any_problems = false;
  for (int i = i_start; i < i_stop; i++) {
    if (solvemask[i] != SolveStatus::UNCONVERGED) {
      continue;
    }
    fb[i] = fn(b[i], i);
    fa[i] = fn(a[i], i);
    t[i] = 0.5;
    if (fb[i] == 0.) {
      solvemask[i] = SolveStatus::CONVERGED;
    } else if (fa[i] == 0.) {
      std::swap(a[i], b[i]);
      solvemask[i] = SolveStatus::CONVERGED;
    } else if (matching_sign_(fa[i], fb[i])) {
      // in this case, we have an invalid bracket
      // -> we'll report a failure
      // -> we'll also report the value closer to the root
      solvemask[i] = SolveStatus::SKIP_SOLVE;
      if (std::fabs(fa[i]) < std::fabs(fb[i])) {
        std::swap(a[i], b[i]);
      }
      any_problems = true;
    } else {
      n_to_solve++;
    }
  }

  // part 2 iterate to convergence
  // -----------------------------
  int iter;
  for (iter = 0; (iter < param.max_iter) && (n_to_solve > 0); iter++) {
    for (int i = i_start; i < i_stop; i++) {
      if (solvemask[i] != SolveStatus::UNCONVERGED) {
        continue;
      }

      // calculate the newest guess, and update a, b, & c accordingly
      // -> `a` & `b` always bracket the root
      //    -> `b` always holds one edge of the old bracket
      //    -> `a` always holds the newest guess
      // -> `c` always hold the bracket that was replaced
      //
      // REMINDER: just because `a` always holds the newest guess, that does NOT
      //  necessarily mean that it holds a "better" guess for the root than `b`
      //  (where "better" means that `fn` is closer to zero)
      //  -> for example: it's very possible for the new guess to be a better
      //     refinement for the bracket edge that was further away
      //  -> if `fn` isn't monotonic within the old bracket, it's also possible
      //     that evaluating `fn` at the new guess will produce a larger
      //     magnitude than the magnitude of `fn` at either of the previous
      //     bracket values
      double c, fc;
      {
        double xguess = a[i] + t[i] * (b[i] - a[i]);
        double f_at_xguess = fn(xguess, i);

        if (matching_sign_(f_at_xguess, fa[i])) {
          c = a[i];
          fc = fa[i];
        } else {
          c = b[i];
          fc = fb[i];

          b[i] = a[i];
          fb[i] = fa[i];
        }
        a[i] = xguess;
        fa[i] = f_at_xguess;
      }

      bool fb_closer_to_0 = std::fabs(fb[i]) < std::fabs(fa[i]);
      double xm = (fb_closer_to_0) ? b[i] : a[i];
      double fm = (fb_closer_to_0) ? fb[i] : fa[i];

      double inv_cbdiff = 1.0 / (c - b[i]);

      double tol = 2 * param.rtol * std::fabs(xm) + param.atol;

      // compute the minimum value of t for the next guess such that the next
      // guess won't lie won't lie within the tolerance for accepting a guess
      // as a solution
      // - recall that t is a number between 0 & 1 that specifies the relative
      //   position of the next guess on the interval between `b` and `a`.
      // - if the minimum next t value exceeds 0.5, we consider that a sign
      //   that the solution has converged
      double min_next_t = tol * std::fabs(inv_cbdiff);

      if ((min_next_t > 0.5) || (fm == 0.0)) {
        if (!fb_closer_to_0) {  // make sure that b[i] stores the best guess
          a[i] = b[i];
          b[i] = xm;
        }
        solvemask[i] = SolveStatus::CONVERGED;
        n_to_solve--;
        continue;
      }

      // now, we'll compute the condition for inverse quadratic extrapolation
      double xi_var = (a[i] - b[i]) * inv_cbdiff;
      double Phi = (fa[i] - fb[i]) / (fc - fb[i]);

      // perform inverse quadratic interpolation if
      //    1 - sqrt(1 - ξ) < Φ AND Φ < sqrt(ξ)
      // let's rewrite 1 - sqrt(1 - ξ) < Φ:
      //     -1 * sqrt(1 - ξ) < Φ - 1
      //     1 - ξ            < (Φ - 1)²
      //     1 - (Φ - 1)²     < ξ
      double Phi_minus_1 = Phi - 1.0;
      bool cond1 = (1.0 - Phi_minus_1 * Phi_minus_1) < xi_var;
      bool cond2 = Phi < (xi_var * xi_var);

      if (cond1 && cond2) {
        double term1 = ((fa[i] / (fb[i] - fa[i])) * (fc / (fb[i] - fc)));
        double term2 = (((c - a[i]) / (b[i] - a[i])) * (fa[i] / (fc - fa[i])) *
                        (fb[i] / (fc - fb[i])));
        t[i] = term1 + term2;
      } else {
        t[i] = 0.5;
      }

      // make sure that the next new guess
      t[i] = fclamp(t[i], min_next_t, 1.0 - min_next_t);
    }
  }
  return EqnSolveRslt{(n_to_solve == 0) && !any_problems, iter + 1};
}

/// @brief Parameters for the positive-domain, finite difference newton method
struct FDiffNewtonParams {
  /// maximum number of iterations
  int maxiter;

  /// @brief the initial perturbation for computing finite differences
  ///
  /// A finite difference involves evaluating a function at a value ``x`` and
  /// a value ``(1+perturb)*x``. This is the initial perturbation. The size of
  /// the perturbation gets smaller with subsequent iterations.
  double perturb_init;

  /// @brief the minimum perturbation for computing finite differences
  ///
  /// @note
  /// If the relative difference between 2 successive guesses exceeds this
  /// value, we should probably consider the result converged
  double perturb_min;

  /// @brief convergence tolerance
  ///
  /// This is a somewhat atypical definition for tolerance. A guess ``x`` is
  /// considered converged if ``|f(x)| < |tol*f(x*(1+perturb))|``
  double tol;
};

/// @brief Find root of a function within an interval at a number of locations
///
/// Use a variant of newton's method to find an array of roots for @p fn (a
/// scalar-valued function that does NOT directly compute the derivative).
/// Derivatives are estimated via finite differences.
///
/// This function assumes that the root of @p fn occurs for a positive x value.
/// It is also designed to help the caller fall back to an alternative method
/// (e.g. bisection) upon failure.
///
/// @param[in]    fn Function object representing the models the mathematical
///    function for which roots are computed. This should have a signature
///    of the form `double fn(double x, int i)` where `i` refers to an
///    associated array index
/// @param[inout] x Array of initial guesses for the root. Elements are updated
///    in place as the root is searched for.
///    narrowed. Historically, we have called the final value in x_a the
///    root. See the note below for additional requirements.
/// @param[inout] solvemask Array specifying a @ref SolveStatus value at each
///    index. The solver will only look for roots at indices that initially have
///    values of @ref SolveStatus::UNCONVERGED. Elements will be updated to hold
///    @ref SolveStatus::CONVERGED, as convergence is achieved or to hold
///    @ref SolveStatus::SKIP_SOLVE at locations where the guess drops below
///    @p giveup_small_x_threshold
/// @param[inout] f_vals, pert Scratch arrays employed by the function.
/// @param[in]    i_start, i_stop The range of indices for which root finding
///    is performed.
/// @param[in]    param Carries a number of assorted configuration options
/// @param[in]    giveup_small_x_threshold A positive value. Below this
///    threshold, the solver gives up
/// @param[in]    max_x The maximum x value in the domain that can be guessed
///    as a root. Be mindful that for a guessed root of ``max_x``, a derivative
///    will be estimated by evaluating the function with an x value that may be
///    as large as ``max_x * (1.0 + perturb_init)``, where ``perturb_init`` is
///    specified in the @p param argument
///
/// @note
/// For an index `i`, the current implementation requires (but does not
/// explicitly enforce) that ``giveup_small_x_threshold <= x[i]`` and
/// ``x[i] <= max_x``. If this condition is not satisfied, then the
/// results are undefined. The fact that these conditons aren't checked is
/// reflected by the name of this function template.
template <typename Fn>
static EqnSolveRslt unchecked_posdomain_fdiff_newton(
    const Fn& fn, double* x, SolveStatus* solvemask, double* f_vals,
    double* pert, int i_start, int i_stop, const FDiffNewtonParams& param,
    double giveup_small_x_threshold, double max_x) {
  int n_to_solve = 0;

  for (int i = i_start; i < i_stop; i++) {
    n_to_solve += solvemask[i] == SolveStatus::UNCONVERGED;
    pert[i] = param.perturb_init;
  }
  // Iterate to convergence with Newton's method
  bool any_giveups = false;
  int iter;
  for (iter = 0; (iter < param.maxiter) && (n_to_solve > 0); iter++) {
    for (int i = i_start; i < i_stop; i++) {
      if (solvemask[i] == SolveStatus::UNCONVERGED) {
        f_vals[i] = fn(x[i], i);
      }
    }
    for (int i = i_start; i < i_stop; i++) {
      if (solvemask[i] == SolveStatus::UNCONVERGED) {
        // (outside of the very first iteration), the combination of using
        // giveup_small_x_threshold and applying fmax to xplus doesn't make a
        // lot of sense. Given that pert is guaranteed to be positive:
        // - when giveup_small_x_threshold > 1.0e-3, this operation is totally
        //   unnecessary
        // - 1.0e-3 > when giveup_small_x_threshold > 0, then the value of
        //   (x_plus-x[i])/x[i] may get huge!
        // thus, instead of applying fmax to x_plus, it would be more robust
        // to apply fmax to giveup_small_x_threshold and add an initial check
        // to comparing x and giveup_small_x_threshold
        double x_plus = std::fmax(1.e-3, (1. + pert[i]) * x[i]);
        double fplus_val = fn(x_plus, i);
        // it would be slightly faster to compute 1.0/slope
        double slope = (fplus_val - f_vals[i]) / (pert[i] * x[i]);

        double x_old = x[i];
        // note: next line is erroneous if fplus_val - f_vals is exactly 0
        x[i] = std::fmin(x[i] - (f_vals[i] / slope), max_x);

        // try to ensure next x_plus is closer to x than x_old
        pert[i] = fclamp(0.5 * std::fabs(x[i] - x_old) / x[i],
                         param.perturb_min, pert[i]);

        if (x[i] < giveup_small_x_threshold) {
          solvemask[i] = SolveStatus::SKIP_SOLVE;
          n_to_solve--;
          any_giveups = true;
        } else if (std::fabs(f_vals[i]) < std::fabs(fplus_val * param.tol)) {
          solvemask[i] = SolveStatus::CONVERGED;
          n_to_solve--;
        }
      }
    }
  }
  return {(n_to_solve == 0) && !any_giveups, iter + 1};
}

/// @brief A hybrid newton/bisection root finding method
///
/// This implements logic equivalent to the ``rtsafe`` routine from Numerical
/// Recipes.
///
/// @note
/// To avoid copying the code verbatim, I implemented this function based on
/// the description in https://arxiv.org/html/2609.18482#S3.E8
/// (at face value, this description may seem a little lacking, but it makes
/// a lot more sense if you read about Brent's method)
///
/// This method is generally considered a simpler alternative to Brent's method
/// (i.e. it ditches the use of the secant method and makes more aggressive use
/// of inverse quadratic interpolation). People typically claim that it has
/// comparable or better performance.
template <typename Fn>
static EqnSolveRslt bracketted_newton(const Fn& fn, double* a, double* b,
                                      SolveStatus* solvemask, int i_start,
                                      int i_stop, const RootParams& param,
                                      double* scratch) {
  constexpr double F64_MAX = std::numeric_limits<double>::max();

  double* guess = scratch;
  double* step = scratch + i_stop;
  double* step_mag_last = scratch + 2 * i_stop;

  bool any_skipped = false;
  int n_to_solve = 0;
  for (int i = i_start; i < i_stop; i++) {
    guess[i] = 0.0;
    step[i] = F64_MAX;
    step_mag_last[i] = F64_MAX;
    if (solvemask[i] != SolveStatus::UNCONVERGED) {
      continue;
    }
    double f_a = fn(a[i], i).value;
    double f_b = fn(b[i], i).value;
    if (f_a == 0.0) {
      b[i] = a[i];
      solvemask[i] = SolveStatus::CONVERGED;
    } else if (f_b == 0.0) {
      a[i] = b[i];
      solvemask[i] = SolveStatus::CONVERGED;
    } else if (matching_sign_(f_a, f_b)) {
      solvemask[i] = SolveStatus::SKIP_SOLVE;
      any_skipped = true;
    } else {
      if (f_a < 0.0 && f_b > 0.0) {
        std::swap(a[i], b[i]);
      }
      guess[i] = 0.5 * (a[i] + b[i]);
      step[i] = guess[i] - a[i];
      n_to_solve++;
    }
  }

  // Iterate to convergence with Newton's method
  int iter;
  for (iter = 0; (iter < param.max_iter) && (n_to_solve > 0); iter++) {
    for (int i = i_start; i < i_stop; i++) {
      if (solvemask[i] != SolveStatus::UNCONVERGED) {
        continue;
      }

      auto [f, df_dx] = fn(guess[i], i);
      bool update_a = f > 0.0;
      a[i] = update_a ? guess[i] : a[i];
      b[i] = update_a ? b[i] : guess[i];

      double step_mag = std::fabs(step[i]);

      if (f == 0.0) {
        a[i] = guess[i];
        b[i] = guess[i];
        solvemask[i] = SolveStatus::CONVERGED;
        n_to_solve--;
        continue;
      } else if (step_mag <
                 std::fabs(guess[i] - step[i]) * param.rtol + param.atol) {
        solvemask[i] = SolveStatus::CONVERGED;
        n_to_solve--;
        continue;
      }

      // prepare the guess for the next iteration
      // ----------------------------------------
      bool zero_deriv = df_dx == 0.;
      double next_newton_step = -f / (static_cast<double>(zero_deriv) + df_dx);
      double next_newton_guess = guess[i] + next_newton_step;
      bool out_of_bounds =
          (next_newton_guess < a[i]) == (next_newton_guess < b[i]);

      // fall back to bisection unless newton-step is less than half the
      // step-size from before the last step
      // -> I think this is inspired by brent's method
      bool extra_check =
          std::fabs(next_newton_step) >= (0.5 * step_mag_last[i]);

      bool use_bisect = zero_deriv || out_of_bounds || extra_check;

      step_mag_last[i] = step_mag;
      if (use_bisect) {
        double new_guess = 0.5 * (a[i] + b[i]);
        step[i] = new_guess - guess[i];
        guess[i] = new_guess;
      } else {
        step[i] = next_newton_step;
        guess[i] = next_newton_guess;
      }
    }
  }
  return {(n_to_solve == 0) && !any_skipped, iter};
}

}  // namespace solve_eqn
}  // namespace GRIMPL_NAMESPACE_DECL

#endif /* MATH_SOLVE_EQN_HPP */
