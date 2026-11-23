#include "FixedSpan.h"

#include <cassert>
#include <cmath>

int main()
{
  const auto fluid = [](int) { return true; };
  const std::array<float, 3> expected{2, -3, .5};
  for (double spacing : {1., 1.5, 2., 4.}) {
    const auto linear = [=](int offset) {
      const double x = offset * spacing;
      return std::array<double, 3>{2*x + 7, -3*x - 9, .5*x};
    };
    std::array<float, 3> gradient{};
    assert(fixed_span::derivative(spacing, 4, fluid, linear, gradient));
    assert(gradient == expected);
    const auto jump = [](int offset) {
      return std::array<double, 3>{offset > 0 ? 8. : 0., 0., 0.};
    };
    assert(fixed_span::derivative(spacing, 4, fluid, jump, gradient));
    assert(gradient[0] == 1.f);
  }
  // A blocked or incomplete span must leave the caller's native gradient intact.
  const auto unreachable = [](int) {
    assert(false);
    return std::array<double, 3>{};
  };
  auto gradient = expected;
  for (int blocked : {-3, -1, 1, 3}) {
    const auto valid = [=](int offset) { return offset != blocked; };
    assert(!fixed_span::derivative(1.5, 3, valid, unreachable, gradient));
    assert(gradient == expected);
  }
  assert(!fixed_span::derivative(1., 3, fluid, unreachable, gradient));
  assert(!fixed_span::derivative(5., 10, fluid, unreachable, gradient));
  assert(gradient == expected);
}
