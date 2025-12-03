#pragma once
#ifndef LO_MYMATH_HPP
#define LO_MYMATH_HPP

#include "constants.hpp"
#include "gauss_legendre/gauss_legendre.hpp"

namespace util
{

inline double delta(int m, int n) { return (m == n) ? 1.0 : 0.0; }

inline double sign_function(int m) { return (m % 2 == 0) ? 1.0 : -1.0; }

} // namespace util

#endif // LO_MYMATH_HPP