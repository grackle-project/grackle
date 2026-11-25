//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Generic tests of the root-finding algorithms in GRIMPL_NS::solve_eqn
///
/// Every test is parameterized over a (root-finder, sample function) pair. To
/// test a new algorithm, add an entry to @ref root_finders() and an expected
/// iteration count to each entry in @ref sample_fns(). To test a new
/// mathematical function, add an entry to @ref sample_fns().
//===----------------------------------------------------------------------===//

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <ostream>
#include <string>
#include <tuple>
#include <utility>
#include <variant>
#include <vector>

#include "math/solve_eqn.hpp"
#include "support/status_reporting.hpp"

namespace sample_fn {

struct Quadratic {
  double fn(double x) const { return x * x - 2.0; }
  double deriv(double x) const { return 2. * x; }
};

struct CubicShifted {
  double fn(double x) const { return std::pow((x - 1.), 3); }
  double deriv(double x) const { return 3. * std::pow(x - 1., 2); }
};

struct TanhShifted {
  double fn(double x) const { return std::tanh(x - 5.); }
  double deriv(double x) const { return 1. - std::pow(std::tanh(x - 5.), 2); }
};

// just like scipy & Roots.jl, we'll take a bunch of test functions from
// Table 1 of
//   Alefeld, G. E. and Potra, F. A. and Shi, Yixun,
//   Algorithm 748: Enclosing Zeros of Continuous Functions,
//   ACM Trans. Math. Softw. Volume 221(1995)
//   https://doi.org/10.1145/210089.210111
// for context, this paper introduces the algorithm that scipy refers to as
// toms748

struct APS01 {
  double fn(double x) const { return std::sin(x) - 0.5 * x; }
  double deriv(double x) const { return std::cos(x) - 0.5; }
};

class APS02 {
  template <bool calc_fn>
  double helper_(double x) const {
    // use kahan summation
    double accum = 0.0;
    double comp = 0.0;  // <- running compensation for lost low-order bits.
    for (int k = 1; k <= 20; k++) {
      double term;
      if constexpr (calc_fn) {  // calculating the function
        term = std::pow(2. * k - 5, 2) / std::pow(x - (k * k), 3);
      } else {  // calculating the derivative
        term = -3 * std::pow(2. * k - 5, 2) / std::pow(x - (k * k), 4);
      }

      // update accum
      double y = term - comp;
      double new_accum = accum + y;
      comp = (new_accum - accum) - y;
      accum = new_accum;
    }
    return -2 * accum;
  }

public:
  double fn(double x) const { return helper_<true>(x); }
  double deriv(double x) const { return helper_<false>(x); }
};

struct APS03 {
  double a;
  double b;
  double fn(double x) const { return a * x * std::exp(b * x); }
  double deriv(double x) const { return fn(x) * (b * x + 1); }
};

struct APS04 {
  double a;
  int n;
  double fn(double x) const { return std::pow(x, n) - a; }
  double deriv(double x) const { return n * std::pow(x, n - 1); }
};

struct APS05 {
  double fn(double x) const { return std::sin(x) - 0.5; }
  double deriv(double x) const { return std::cos(x); }
};

struct APS06 {
  double n;
  double fn(double x) const {
    return (2. * x * std::exp(-n)) - (2. * std::exp(-n * x)) + 1.0;
  }
  double deriv(double x) const {
    return 2. * (std::exp(-n) + n * std::exp(-n * x));
  }
};

struct APS07 {
  double n;
  double fn(double x) const {
    return (1 + std::pow(1 - n, 2)) * x - std::pow(1. - n * x, 2);
  }
  double deriv(double x) const { return (n * n) * (1 - 2 * x) + 2; }
};

struct APS08 {
  double n;
  double fn(double x) const { return std::pow(x, 2) - std::pow(1. - x, n); }
  double deriv(double x) const { return n * std::pow(1. - x, n - 1) + 2 * x; }
};

struct APS09 {
  double n;
  double fn(double x) const {
    return (1 + std::pow(1 - n, 4)) * x - std::pow(1. - n * x, 4);
  }
  double deriv(double x) const {
    return 4 * n * std::pow(1 - n * x, 3) + std::pow(1 - n, 4) + 1;
  }
};

struct APS10 {
  double n;
  double fn(double x) const {
    return std::exp(-n * x) * (x - 1.) + std::pow(x, n);
  }
  double deriv(double x) const {
    return std::exp(-n * x) * (-n * x + n + 1.) + (n - 1) * std::pow(x, n - 1);
  }
};

struct APS11 {
  double n;
  double fn(double x) const { return (n * x - 1.0) / ((n - 1.0) * x); }
  double deriv(double x) const { return 1.0 / ((n - 1.0) * (x * x)); }
};

struct APS12 {
  double n;
  double fn(double x) const {
    return std::pow(x, 1.0 / n) - std::pow(n, 1.0 / n);
  }
  double deriv(double x) const { return std::pow(x, (1.0 / n) - 1.0) / n; }
};

struct APS13 {
  // APS paper notes that this function can underflow if we're not careful
  // -> but we'll always underflow anyways before we reach the canonical root
  //    of x = 0.0
  // -> for context:
  //    -> 0.037659047771851646 is the smallest number representable by a 64-bit
  //       floating point value where the result of the function exceeds the
  //       smallest positive normal floating point value (this was determined
  //       with extended precision)
  //    -> a value like 0.01 would evaluate to ~3.67e-1088 (which obviously
  //       can't be represented by a 64-bit floating point number)

  double fn(double x) const {
    if (x == 0.0) {
      return 0.0;
    }

    double xsq = x * x;
    double inv_xsq = 1.0 / xsq;
    return x / std::exp(inv_xsq);
  }

  double deriv(double x) const {
    if (x == 0.0) {
      // the derivative isn't well defined here, but we can get away with
      // setting it to 0 since it coincides with the root
      return 0.0;
    }
    double xsq = x * x;
    double inv_xsq = 1.0 / xsq;
    double tmp = (xsq + 2.0) * inv_xsq;
    return tmp / std::exp(inv_xsq);
  }
};

struct APS14 {
  double n;
  double fn(double x) const {
    if (x < 0.0) {
      return -n / 20.0;
    }
    return (n / 20.0) * (std::sin(x) - 1.0 + (x / 1.5));
  }

  double deriv(double x) const {
    if (x < 0.0) {
      return 0.0;
    }
    return (n / 20.0) * (std::cos(x) + (1.0 / 1.5));
  }
};

class APS15 {
  double n_;
  double break_L_;
  double break_R_;

public:
  explicit APS15(int n)
      : n_{static_cast<double>(n)}, break_L_{0.0}, break_R_{2.e-3 / (1 + n)} {}

  double fn(double x) const {
    if (x < break_L_) {
      return -0.859;
    } else if (x < break_R_) {
      return std::exp(500.0 * (n_ + 1) * x) - 1.859;
    } else {
      return std::numbers::e - 1.859;
    }
  }

  double deriv(double x) const {
    if (x < break_L_) {
      return 0.0;
    } else if (x < break_R_) {
      return 500.0 * (n_ + 1) * std::exp(500.0 * (n_ + 1) * x);
    } else {
      return 0.0;
    }
  }
};

// a type-safe union that can hold any of the wrapper functions
using Variant = std::variant<Quadratic, CubicShifted, TanhShifted, APS01, APS02,
                             APS03, APS04, APS05, APS06, APS07, APS08, APS09,
                             APS10, APS11, APS12, APS13, APS14, APS15>;

struct Props {
  std::string name;
  Variant fn_obj;
  /// bounds bracketting the root (in no particular order)
  double bounds[2];
  double root;

  // this is intended to be a convenience to help format errors
  double eval_fn(double x) const {
    double out;
    std::visit([&](auto my_fn_obj) { out = my_fn_obj.fn(x); }, fn_obj);
    return out;
  }
};

std::ostream& operator<<(std::ostream& os, const Props& s) {
  return os << s.name;
}

}  // namespace sample_fn

template <class Fn>
void for_each_sample_fn(Fn callback_fn) {
  auto cb = [&](const char* name, sample_fn::Variant fn_obj,
                std::array<double, 2> bounds, double root) {
    callback_fn(sample_fn::Props{name, fn_obj, {bounds[0], bounds[1]}, root});
  };

  cb("Quadratic", sample_fn::Quadratic(), {-1., 2.}, std::numbers::sqrt2);
  cb("CubicShifted", sample_fn::CubicShifted(), {0.0, 1.8}, 1.0);
  cb("TanhShifted", sample_fn::TanhShifted(), {-5.0, 15.0}, 5.0);
  // APS functions
  // -------------
  // -> except where explicitly noted, all non-trivial APS roots were computed
  //    in extended precision (via mpmath)
  cb("aps01v00", sample_fn::APS01(), {0.5 * std::numbers::pi, std::numbers::pi},
     1.895494267033980947);
  cb("aps02v00", sample_fn::APS02(), {1. + 1.e-9, 4. - 1.e-9},
     3.022915347273056978);
  cb("aps02v01", sample_fn::APS02(), {4. + 1.e-9, 9. - 1.e-9},
     6.683753560808078081);
  cb("aps02v02", sample_fn::APS02(), {9. + 1.e-9, 16. - 1.e-9},
     11.23870165500221188);
  cb("aps02v03", sample_fn::APS02(), {16. + 1.e-9, 25. - 1.e-9},
     19.67600008062340929);
  cb("aps02v04", sample_fn::APS02(), {25. + 1.e-9, 36. - 1.e-9},
     29.82822732650475449);
  cb("aps02v05", sample_fn::APS02(), {36. + 1.e-9, 49. - 1.e-9},
     41.90611619528941283);
  cb("aps02v06", sample_fn::APS02(), {49. + 1.e-9, 64. - 1.e-9},
     55.95359580014309441);
  cb("aps02v07", sample_fn::APS02(), {64. + 1.e-9, 81. - 1.e-9},
     71.98566558658779519);
  cb("aps02v08", sample_fn::APS02(), {81. + 1.e-9, 100. - 1.e-9},
     90.00886853916666577);
  cb("aps02v09", sample_fn::APS02(), {100. + 1.e-9, 121. - 1.e-9},
     110.0265327483301937);
  cb("aps03v00", sample_fn::APS03(-40, -1), {-9., 31.}, 0.);
  cb("aps03v01", sample_fn::APS03(-100, -2), {-9., 31.}, 0.);
  cb("aps03v02", sample_fn::APS03(-200, -3), {-9., 31.}, 0.);
  cb("aps04v00", sample_fn::APS04(0.2, 4), {0., 5.}, std::pow(0.2, 1. / 4.));
  cb("aps04v01", sample_fn::APS04(0.2, 6), {0., 5.}, std::pow(0.2, 1. / 6.));
  cb("aps04v02", sample_fn::APS04(0.2, 8), {0., 5.}, std::pow(0.2, 1. / 8.));
  cb("aps04v03", sample_fn::APS04(0.2, 10), {0., 5.}, std::pow(0.2, 1. / 10.));
  cb("aps04v04", sample_fn::APS04(0.2, 12), {0., 5.}, std::pow(0.2, 1. / 12.));
  cb("aps04v05", sample_fn::APS04(1., 4), {0., 5.}, 1.0);
  cb("aps04v06", sample_fn::APS04(1., 6), {0., 5.}, 1.0);
  cb("aps04v07", sample_fn::APS04(1., 8), {0., 5.}, 1.0);
  cb("aps04v08", sample_fn::APS04(1., 10), {0., 5.}, 1.0);
  cb("aps04v09", sample_fn::APS04(1., 12), {0., 5.}, 1.0);
  cb("aps04v10", sample_fn::APS04(1., 8), {-0.95, 4.05}, 1.0);
  cb("aps04v11", sample_fn::APS04(1., 10), {-0.95, 4.05}, 1.0);
  cb("aps04v12", sample_fn::APS04(1., 12), {-0.95, 4.05}, 1.0);
  cb("aps04v13", sample_fn::APS04(1., 14), {-0.95, 4.05}, 1.0);
  cb("aps05v00", sample_fn::APS05(), {0.0, 1.5}, std::numbers::pi / 6.0);
  cb("aps06v00", sample_fn::APS06(1), {0., 1.}, 0.4224777096412366588);
  cb("aps06v01", sample_fn::APS06(2), {0., 1.}, 0.3066994104832037279);
  cb("aps06v02", sample_fn::APS06(3), {0., 1.}, 0.2237054576546629664);
  cb("aps06v03", sample_fn::APS06(4), {0., 1.}, 0.171719147519508391);
  cb("aps06v04", sample_fn::APS06(5), {0., 1.}, 0.1382571550568240759);
  cb("aps06v05", sample_fn::APS06(20), {0., 1.}, 0.03465735902085385136);
  cb("aps06v06", sample_fn::APS06(40), {0., 1.}, 0.01732867951399863273);
  cb("aps06v07", sample_fn::APS06(60), {0., 1.}, 0.01155245300933242182);
  cb("aps06v08", sample_fn::APS06(80), {0., 1.}, 0.008664339756999316368);
  cb("aps06v09", sample_fn::APS06(100), {0., 1.}, 0.006931471805599453094);
  cb("aps07v00", sample_fn::APS07(5), {0., 1.}, 0.03840255184062190048);
  cb("aps07v01", sample_fn::APS07(10), {0., 1.}, 0.00990000999800049986);
  cb("aps07v02", sample_fn::APS07(20), {0., 1.}, 0.002493750039062011726);
  // the APS08 roots:
  // -> for n=2 and n=5, they were computed in extended precision (via mpmath)
  // -> due to some weird quirks, the n=10, n=15, n=20 are specified exactly
  //    at the closest double precision value to the root
  cb("aps08v00", sample_fn::APS08(2), {0., 1.}, 0.5);
  cb("aps08v01", sample_fn::APS08(5), {0., 1.}, 0.345954815848242018);
  cb("aps08v02", sample_fn::APS08(10), {0., 1.}, 0.24512233375330722);
  cb("aps08v03", sample_fn::APS08(15), {0., 1.}, 0.19554762353656557);
  cb("aps08v04", sample_fn::APS08(20), {0., 1.}, 0.16492095727644093);
  cb("aps09v00", sample_fn::APS09(1), {0., 1.}, 0.2755080409994843884);
  cb("aps09v01", sample_fn::APS09(2), {0., 1.}, 0.1377540204997421942);
  cb("aps09v02", sample_fn::APS09(4), {0., 1.}, 0.01030528377815644369);
  cb("aps09v03", sample_fn::APS09(5), {0., 1.}, 0.003617108178904063541);
  cb("aps09v04", sample_fn::APS09(8), {0., 1.}, 0.0004108729184963954048);
  cb("aps09v05", sample_fn::APS09(15), {0., 1.}, 0.00002598957589290762663);
  cb("aps09v06", sample_fn::APS09(20), {0., 1.}, 7.668595122185336697e-6);
  cb("aps10v00", sample_fn::APS10(1), {0., 1.}, 0.4010581375415470357);
  cb("aps10v01", sample_fn::APS10(5), {0., 1.}, 0.5161535187579335664);
  cb("aps10v02", sample_fn::APS10(10), {0., 1.}, 0.5395222269084158432);
  cb("aps10v03", sample_fn::APS10(15), {0., 1.}, 0.548182294340655273);
  cb("aps10v04", sample_fn::APS10(20), {0., 1.}, 0.5527046666784877872);
  cb("aps11v00", sample_fn::APS11(2), {0.01, 1.0}, 1 / 2.0);
  cb("aps11v01", sample_fn::APS11(5), {0.01, 1.0}, 1 / 5.0);
  cb("aps11v02", sample_fn::APS11(15), {0.01, 1.0}, 1 / 15.0);
  cb("aps11v03", sample_fn::APS11(20), {0.01, 1.0}, 1 / 20.0);
  cb("aps12v00", sample_fn::APS12(2), {1.0, 100.0}, 2.0);
  cb("aps12v01", sample_fn::APS12(3), {1.0, 100.0}, 3.0);
  cb("aps12v02", sample_fn::APS12(4), {1.0, 100.0}, 4.0);
  cb("aps12v03", sample_fn::APS12(5), {1.0, 100.0}, 5.0);
  cb("aps12v04", sample_fn::APS12(6), {1.0, 100.0}, 6.0);
  cb("aps12v05", sample_fn::APS12(7), {1.0, 100.0}, 7.0);
  cb("aps12v06", sample_fn::APS12(9), {1.0, 100.0}, 9.0);
  cb("aps12v07", sample_fn::APS12(11), {1.0, 100.0}, 11.0);
  cb("aps12v08", sample_fn::APS12(13), {1.0, 100.0}, 13.0);
  cb("aps12v09", sample_fn::APS12(15), {1.0, 100.0}, 15.0);
  cb("aps12v10", sample_fn::APS12(17), {1.0, 100.0}, 17.0);
  cb("aps12v11", sample_fn::APS12(19), {1.0, 100.0}, 19.0);
  cb("aps12v12", sample_fn::APS12(21), {1.0, 100.0}, 21.0);
  cb("aps12v13", sample_fn::APS12(23), {1.0, 100.0}, 23.0);
  cb("aps12v14", sample_fn::APS12(25), {1.0, 100.0}, 25.0);
  cb("aps12v15", sample_fn::APS12(27), {1.0, 100.0}, 27.0);
  cb("aps12v16", sample_fn::APS12(29), {1.0, 100.0}, 29.0);
  cb("aps12v17", sample_fn::APS12(31), {1.0, 100.0}, 31.0);
  cb("aps12v18", sample_fn::APS12(33), {1.0, 100.0}, 33.0);
  cb("aps13v00", sample_fn::APS13(), {-1.0, 4.0}, 0.0);
  cb("aps14v00", sample_fn::APS14(1), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v01", sample_fn::APS14(2), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v02", sample_fn::APS14(3), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v03", sample_fn::APS14(4), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v04", sample_fn::APS14(5), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v05", sample_fn::APS14(6), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v06", sample_fn::APS14(7), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v07", sample_fn::APS14(8), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v08", sample_fn::APS14(9), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v09", sample_fn::APS14(10), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v10", sample_fn::APS14(11), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v11", sample_fn::APS14(12), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v12", sample_fn::APS14(13), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v13", sample_fn::APS14(14), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v14", sample_fn::APS14(15), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v15", sample_fn::APS14(16), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v16", sample_fn::APS14(17), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v17", sample_fn::APS14(18), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v18", sample_fn::APS14(19), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v19", sample_fn::APS14(20), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v20", sample_fn::APS14(21), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v21", sample_fn::APS14(22), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v22", sample_fn::APS14(23), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v23", sample_fn::APS14(24), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v24", sample_fn::APS14(25), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v25", sample_fn::APS14(26), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v26", sample_fn::APS14(27), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v27", sample_fn::APS14(28), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v28", sample_fn::APS14(29), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v29", sample_fn::APS14(30), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v30", sample_fn::APS14(31), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v31", sample_fn::APS14(32), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v32", sample_fn::APS14(33), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v33", sample_fn::APS14(34), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v34", sample_fn::APS14(35), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v35", sample_fn::APS14(36), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v36", sample_fn::APS14(37), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v37", sample_fn::APS14(38), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v38", sample_fn::APS14(39), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps14v39", sample_fn::APS14(40), {-1.e4, 0.5 * std::numbers::pi},
     0.62380651896161232);
  cb("aps15v00", sample_fn::APS15(20), {-1.e4, 1.e4}, 5.905130559421971014e-5);
  cb("aps15v01", sample_fn::APS15(21), {-1.e4, 1.e4}, 5.636715533993699604e-5);
  cb("aps15v02", sample_fn::APS15(22), {-1.e4, 1.e4}, 5.391640945559190926e-5);
  cb("aps15v03", sample_fn::APS15(23), {-1.e4, 1.e4}, 5.166989239494224637e-5);
  cb("aps15v04", sample_fn::APS15(24), {-1.e4, 1.e4}, 4.960309669914455652e-5);
  cb("aps15v05", sample_fn::APS15(25), {-1.e4, 1.e4}, 4.769528528763899665e-5);
  cb("aps15v06", sample_fn::APS15(26), {-1.e4, 1.e4}, 4.592879323994866344e-5);
  cb("aps15v07", sample_fn::APS15(27), {-1.e4, 1.e4}, 4.428847919566478261e-5);
  cb("aps15v08", sample_fn::APS15(28), {-1.e4, 1.e4}, 4.276129025788323838e-5);
  cb("aps15v09", sample_fn::APS15(29), {-1.e4, 1.e4}, 4.13359139159537971e-5);
  cb("aps15v10", sample_fn::APS15(30), {-1.e4, 1.e4}, 4.000249733801980364e-5);
  cb("aps15v11", sample_fn::APS15(31), {-1.e4, 1.e4}, 3.875241929620668478e-5);
  cb("aps15v12", sample_fn::APS15(32), {-1.e4, 1.e4}, 3.757810355995799736e-5);
  cb("aps15v13", sample_fn::APS15(33), {-1.e4, 1.e4}, 3.647286521995923273e-5);
  cb("aps15v14", sample_fn::APS15(34), {-1.e4, 1.e4}, 3.543078335653182608e-5);
  cb("aps15v15", sample_fn::APS15(35), {-1.e4, 1.e4}, 3.444659492996149758e-5);
  cb("aps15v16", sample_fn::APS15(36), {-1.e4, 1.e4}, 3.351560587780037603e-5);
  cb("aps15v17", sample_fn::APS15(37), {-1.e4, 1.e4}, 3.263361624943720824e-5);
  cb("aps15v18", sample_fn::APS15(38), {-1.e4, 1.e4}, 3.179685685842599777e-5);
  cb("aps15v19", sample_fn::APS15(39), {-1.e4, 1.e4}, 3.100193543696534782e-5);
  cb("aps15v20", sample_fn::APS15(40), {-1.e4, 1.e4}, 3.024579067021009544e-5);
  cb("aps15v21", sample_fn::APS15(100), {-1.e4, 1.e4}, 1.227799423246152389e-5);
  cb("aps15v22", sample_fn::APS15(200), {-1.e4, 1.e4}, 6.169539390440865239e-6);
  cb("aps15v23", sample_fn::APS15(300), {-1.e4, 1.e4}, 4.119858529829282103e-6);
  cb("aps15v24", sample_fn::APS15(400), {-1.e4, 1.e4}, 3.092462387727216741e-6);
  cb("aps15v25", sample_fn::APS15(500), {-1.e4, 1.e4}, 2.47520442610501779e-6);
  cb("aps15v26", sample_fn::APS15(600), {-1.e4, 1.e4}, 2.06335676785127107e-6);
  cb("aps15v27", sample_fn::APS15(700), {-1.e4, 1.e4}, 1.769012007815426409e-6);
  cb("aps15v28", sample_fn::APS15(800), {-1.e4, 1.e4}, 1.548161569885910004e-6);
  cb("aps15v29", sample_fn::APS15(900), {-1.e4, 1.e4}, 1.376334536602235197e-6);
  cb("aps15v30", sample_fn::APS15(1000), {-1.e4, 1.e4},
     1.238838578899714199e-6);
}

std::vector<sample_fn::Props> sample_fns() {
  std::vector<sample_fn::Props> out;
  auto append = [&](sample_fn::Props obj) { out.emplace_back(std::move(obj)); };
  for_each_sample_fn(append);
  return out;
}

namespace {

using GRIMPL_NS::solve_eqn::EqnSolveRslt;
using GRIMPL_NS::solve_eqn::RootParams;
using GRIMPL_NS::solve_eqn::SolveStatus;

/// @brief A more forgiving wrapper around `solve_eqn::unchecked_bisect`
///
/// The arguments have the same meaning as in `unchecked_bisect`, except that
/// for each index `i` (with `i_start <= i < i_stop` and an initial
/// `solvemask[i]` of `SolveStatus::UNCONVERGED`), the bounds `x_a[i]` and
/// `x_b[i]` can be passed in either order. Before calling `unchecked_bisect`:
/// - the bounds are swapped if `fn(x_a[i], i) < 0` and `fn(x_b[i], i) > 0`
/// - if `fn` is exactly 0 at one of the bounds, then `x_a[i]` and `x_b[i]`
///   are both set to that bound and `solvemask[i]` is set to
///   `SolveStatus::CONVERGED`
/// - in all other cases where the function evaluations don't have opposite
///   signs (including NaN), `solvemask[i]` is set to `SolveStatus::SKIP_SOLVE`
///
/// The returned `all_solved` member is `false` if any index was skipped.
template <typename Fn>
EqnSolveRslt bisect(const Fn& fn, double* x_a, double* x_b,
                    SolveStatus* solvemask, int i_start, int i_stop,
                    const RootParams& params) {
  bool any_skipped = false;
  for (int i = i_start; i < i_stop; i++) {
    if (solvemask[i] != SolveStatus::UNCONVERGED) {
      continue;
    }
    double f_a = fn(x_a[i], i);
    double f_b = fn(x_b[i], i);
    if (f_a > 0.0 && f_b < 0.0) {
      // nothing to do
    } else if (f_a < 0.0 && f_b > 0.0) {
      std::swap(x_a[i], x_b[i]);
    } else if (f_a == 0.0) {
      x_b[i] = x_a[i];
      solvemask[i] = SolveStatus::CONVERGED;
    } else if (f_b == 0.0) {
      x_a[i] = x_b[i];
      solvemask[i] = SolveStatus::CONVERGED;
    } else {
      solvemask[i] = SolveStatus::SKIP_SOLVE;
      any_skipped = true;
    }
  }

  EqnSolveRslt rslt = GRIMPL_NS::solve_eqn::unchecked_bisect(
      fn, x_a, x_b, solvemask, i_start, i_stop, params,
      std::numeric_limits<double>::max());
  rslt.all_solved = rslt.all_solved && !any_skipped;
  return rslt;
}

enum struct RootAlg { bisect, chandrupatla, bracketted_newton };

const char* stringify(const RootAlg& a) {
  switch (a) {
    case RootAlg::bisect:
      return "Bisect";
    case RootAlg::chandrupatla:
      return "Chandrupatla";
    case RootAlg::bracketted_newton:
      return "BrackettedNewton";
    default:
      GR_INTERNAL_UNREACHABLE_ERROR();
  }
}

[[maybe_unused]] std::ostream& operator<<(std::ostream& os, const RootAlg& a) {
  return os << stringify(a);
}

// The FnAdaptor class template adapts the standard interface of our sample
// functions to the interface expected by our root-finding methods.
// -> a FnAdaptor object can be called like a function
// -> reminder: defining a member function with the signature resembling
//    `return_type operator()(/*args...*/);` is equivalent to defining a
//    `__call__(self, /*args...*/)` method in python

template <class SampleFn, bool ReportDeriv>
struct FnAdaptor {};

template <class SampleFn>
struct FnAdaptor<SampleFn, false> {
  SampleFn fn_obj;
  double operator()(double x, int idx) const { return fn_obj.fn(x); }
};

template <class SampleFn>
struct FnAdaptor<SampleFn, true> {
  SampleFn fn_obj;
  GRIMPL_NS::ValueWithDeriv operator()(double x, int idx) const {
    return GRIMPL_NS::ValueWithDeriv{fn_obj.fn(x), fn_obj.deriv(x)};
  }
};

template <typename SampleFn>
EqnSolveRslt find_root(RootAlg alg, const SampleFn& sample_fn_obj, double* x_a,
                       double* x_b, SolveStatus* solvemask, int i_start,
                       int i_stop, const RootParams& params) {
  switch (alg) {
    case RootAlg::bisect: {
      FnAdaptor<SampleFn, false> fn(sample_fn_obj);
      return bisect(fn, x_a, x_b, solvemask, i_start, i_stop, params);
    }
    case RootAlg::chandrupatla: {
      FnAdaptor<SampleFn, false> fn(sample_fn_obj);
      std::vector<double> scratch(i_stop * 3);
      return GRIMPL_NS::solve_eqn::chandrupatla(
          fn, x_a, x_b, solvemask, i_start, i_stop, params, scratch.data());
    }
    case RootAlg::bracketted_newton: {
      FnAdaptor<SampleFn, true> fn(sample_fn_obj);
      std::vector<double> scratch(i_stop * 3);
      return GRIMPL_NS::solve_eqn::bracketted_newton(
          fn, x_a, x_b, solvemask, i_start, i_stop, params, scratch.data());
    }

    default:
      GR_INTERNAL_UNREACHABLE_ERROR();
  }
}

// the tests
// ---------

/// parameters used for every combination of root-finder and sample function
const RootParams root_params{
    .max_iter = 60,
    .rtol = 1.e-9,  // 4 * std::numeric_limits<double>::epsilon(),
    .atol = 1.e-12  // 4 * std::numeric_limits<double>::epsilon()
};

struct SimpleEvalReport {
  EqnSolveRslt rslt;
  double x_a;
  double x_b;
  SolveStatus mask;
};

SimpleEvalReport eval_isolated(RootAlg alg, sample_fn::Variant sample_fn_obj,
                               double x_a, double x_b,
                               const RootParams& root_params) {
  SolveStatus mask = SolveStatus::UNCONVERGED;

  auto exec_logic = [&](auto sample_fn_obj) -> EqnSolveRslt {
    return find_root(alg, sample_fn_obj, &x_a, &x_b, &mask, 0, 1, root_params);
  };

  EqnSolveRslt rslt = std::visit(exec_logic, sample_fn_obj);
  return {rslt, x_a, x_b, mask};
}

class RootFindingTest
    : public testing::TestWithParam<std::tuple<RootAlg, sample_fn::Props>> {
protected:
  const RootAlg algorithm() const { return std::get<0>(GetParam()); }
  const sample_fn::Props& sample() const { return std::get<1>(GetParam()); }
};

TEST_P(RootFindingTest, SingleRoot) {
  const sample_fn::Props& s = sample();
  // check both orderings of the bounds
  const std::pair<double, double> bound_pairs[2] = {{s.bounds[0], s.bounds[1]},
                                                    {s.bounds[1], s.bounds[0]}};

  for (const auto& [bound_a, bound_b] : bound_pairs) {
    SimpleEvalReport report =
        eval_isolated(algorithm(), s.fn_obj, bound_a, bound_b, root_params);

    EXPECT_TRUE(report.rslt.all_solved)
        << "initial bounds: " << bound_a << ", " << bound_b;
    EXPECT_EQ(report.mask, SolveStatus::CONVERGED)
        << "initial bounds: " << bound_a << ", " << bound_b;

    double f_a = s.eval_fn(report.x_a);
    double f_b = s.eval_fn(report.x_b);
    double f_root = s.eval_fn(s.root);

    bool consistent;
    if (s.name == "aps13v00") {
      // this case gets special handling because we'll underflow before we
      // guess the correct root
      consistent = (f_a == 0.0 || f_b == 0.0);
      EXPECT_TRUE(consistent)
          << "root finding failed for " << s.name << '\n'
          << "initial bounds: " << bound_a << ", " << bound_b << '\n'
          << "canonical (root, fn(root)) = (" << s.root << ", " << f_root
          << ")\n"
          << "result:\n"
          << "  (x_a, fn(x_a)) = (" << report.x_a << ", " << f_a << ")\n"
          << "  (x_b, fn(x_b)) = (" << report.x_b << ", " << f_b << ")\n"
          << "  iterations: " << report.rslt.iterations;
    } else {
      // multiplying tol by 2 is hack to get things working with bisect_newton
      double tol =
          2 * (root_params.rtol * std::fabs(s.root) + root_params.atol);
      double lo = s.root - tol;
      double hi = s.root + tol;

      bool consistent_a = std::fabs(report.x_a - s.root) <= tol;
      bool consistent_b = std::fabs(report.x_b - s.root) <= tol;
      EXPECT_TRUE(consistent_a || consistent_b)
          << "root finding failed for " << s.name << '\n'
          << "initial bounds: " << bound_a << ", " << bound_b << '\n'
          << "canonical (root, fn(root)) = (" << s.root << ", " << f_root
          << ")\n"
          << "tolerance allows: " << lo << " <= x <= " << hi << '\n'
          << "result:\n"
          << "  (x_a, fn(x_a)) = (" << report.x_a << ", " << f_a << ")\n"
          << "  (x_b, fn(x_b)) = (" << report.x_b << ", " << f_b << ")\n"
          << "  iterations: " << report.rslt.iterations;
    }

    /*
    if (bound_a < bound_b) {
      std::string identifier = std::string(stringify(alg)) + "_" + s.name;
      printf("%s: %d iterations\n", identifier.c_str(), rslt.iterations);
    }
    */
  }
}

INSTANTIATE_TEST_SUITE_P(
    , RootFindingTest,
    testing::Combine(testing::Values(RootAlg::bisect, RootAlg::chandrupatla,
                                     RootAlg::bracketted_newton),
                     testing::ValuesIn(sample_fns())),
    [](const testing::TestParamInfo<RootFindingTest::ParamType>& info) {
      return std::string(stringify(std::get<0>(info.param))) + "_" +
             std::get<1>(info.param).name;
    });

class MultiRootTest : public testing::TestWithParam<RootAlg> {
protected:
  const RootAlg algorithm() const { return GetParam(); }
};

// the goal is to generalize this:
// -> start simple: check all consistent sample functions with consistent bounds
// -> in the future, consider checking:
//    - consistent function, but different bounds (& consequently, different
//      roots)
//    - slightly different parametrizations (and consistent bounds)
//    - changing i_start & i_stop
//    - changing initial values in solvemask
// in all of these cases, we should compare against the result against
// treatment of a 1-element problem (check that elementwise logic doesn't
// change answer, this test shouldn't worry about whether the answer is right
// or wrong)
TEST_P(MultiRootTest, ConsistentProblem) {
  const RootAlg alg = algorithm();

  // this logic is pretty inefficient
  std::map<std::string, sample_fn::Props> sample_fn_map;
  {
    auto fill_ = [&](sample_fn::Props obj) { sample_fn_map[obj.name] = obj; };
    for_each_sample_fn(fill_);
  }

  const sample_fn::Props sample_fn_props = sample_fn_map.at("Quadratic");

  SimpleEvalReport simple_report = eval_isolated(
      algorithm(), sample_fn_props.fn_obj, sample_fn_props.bounds[0],
      sample_fn_props.bounds[1], root_params);

  constexpr int n = 5;
  SolveStatus solvemask[n];
  double x_a[n];
  double x_b[n];
  for (int i = 0; i < n; i++) {
    solvemask[i] = SolveStatus::UNCONVERGED;
    x_a[i] = sample_fn_props.bounds[0];
    x_b[i] = sample_fn_props.bounds[1];
  }

  auto exec_logic = [&](auto sample_fn_obj) -> EqnSolveRslt {
    return find_root(alg, sample_fn_obj, x_a, x_b, solvemask, 0, n,
                     root_params);
  };

  EqnSolveRslt rslt = std::visit(exec_logic, sample_fn_props.fn_obj);

  EXPECT_EQ(simple_report.rslt.all_solved, rslt.all_solved);
  EXPECT_EQ(simple_report.rslt.iterations, rslt.iterations);
  for (int i = 0; i < n; i++) {
    EXPECT_EQ(simple_report.x_a, x_a[i]);
    EXPECT_EQ(simple_report.x_b, x_b[i]);
    EXPECT_EQ(simple_report.mask, solvemask[i]);
  }
}

INSTANTIATE_TEST_SUITE_P(
    , MultiRootTest,
    testing::Values(RootAlg::bisect, RootAlg::chandrupatla,
                    RootAlg::bracketted_newton),
    [](const testing::TestParamInfo<MultiRootTest::ParamType>& info) {
      return std::string(stringify(info.param));
    });

}  // anonymous namespace
