#pragma once
#ifndef LIB_DEFINE_HPP
#define LIB_DEFINE_HPP

#include "Eigen/Dense"
#include "Moshinsky/Moshinsky.hpp"
#include "Wigner_signs/Wigner_signs.hpp"
#include "configs.hpp"
#include "constants.hpp"
#include "gauss_laguerre/gauss_laguerre.hpp"
#include "gauss_legendre/gauss_legendre.hpp"
#include "mymath.hpp"
#include "orbit.hpp"
#include "util/stringfunction.hpp"
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <unordered_map>
#include <vector>

#endif // LIB_DEFINE_HPP