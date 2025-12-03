#pragma once
#ifndef CONSTANTS_HPP
#define CONSTANTS_HPP

#include <array>

namespace constants
{

constexpr double pi = 3.14159265358979323846;
constexpr double sqrt_2 = 1.41421356237309504880;
constexpr double h_si = 6.62607004e-34;                   // m^2 kg / s
constexpr double e_si = 1.602176634e-19;                  // C
constexpr double c_si = 299792458.0;                      // m / s
constexpr double hbar_si = h_si / (2 * pi);               // J s
constexpr double hbarc_si = hbar_si * c_si;               // J m
constexpr double hbar = hbar_si / (e_si * 1e6 * 1e-21);   // MeV zs
constexpr double hbarc = hbarc_si / (e_si * 1e6 * 1e-15); // MeV fm
constexpr double fine_struct_const = 0.00729735253;       // fine structure constant
constexpr double C_C = 0.0917012;
// several mathematical precisions
constexpr double precision = 1E-10;
constexpr double INFINITE_NUMBER = 1E300;
// dummy variable
constexpr int NADA = 666;

// gauss-legendre quadrature used in integrating over cos(theta),
// in which case degree 16 would be enough.
constexpr std::array<double, 16> gauss_legendre_zeros = {
    -0.989400934991650, -0.944575023073233, -0.865631202387832, -0.755404408355003,
    -0.617876244402644, -0.458016777657227, -0.281603550779259, -0.095012509837637,
    0.095012509837637,  0.281603550779259,  0.458016777657227,  0.617876244402644,
    0.755404408355003,  0.865631202387832,  0.944575023073233,  0.989400934991650};

constexpr std::array<double, 16> gauss_legendre_weights = {0.02715245941, 0.06225352394, 0.09515851168, 0.1246289713,
                                                           0.1495959888,  0.1691565194,  0.182603415,   0.1894506105,
                                                           0.1894506105,  0.182603415,   0.1691565194,  0.1495959888,
                                                           0.1246289713,  0.09515851168, 0.06225352394, 0.02715245941};

// 1 zs = 10^-21 s

} // end namespace constants

#endif // CONSTANTS_HPP