#pragma once
#ifndef NUMERICAL_INTEGRATION_HPP
#define NUMERICAL_INTEGRATION_HPP

#include "gauss_hermite/gauss_hermite.hpp"
#include "gauss_laguerre/gauss_laguerre.hpp"
#include "gauss_legendre/gauss_legendre.hpp"
#include <cmath>
#include <iostream>
#include <vector>

//! some gauss-quadrature method packaged with easy-to-use functions, include
//! gauss-legendre, gauss-laguerre, gauss-hermite.
namespace numerical_integration
{

//@ numerical integration of function f(x), in the interval [-1,+1],
//@ by gauss-legendre method.
double gauss_legendre_integration(double (*f)(double x), int degree)
{
    double temp = 0;
    std::vector<double> xlist = gauss_legendre::get_gauss_legendre_xlist(degree);
    std::vector<double> wlist = gauss_legendre::get_gauss_legendre_wlist(degree);
    for (int i = 0; i < degree; i = i + 1)
    {
        temp = temp + wlist[i] * f(xlist[i]);
    }
    return temp;
}

//@ numerical integration of function f(x), in the interval [0,+infty],
//@ by gauss-legendre method.
//@ map_coeffi should be positive.
double gauss_legendre_integration_maptoinfty(double (*f)(double x), double map_coeffi, int degree)
{
    double temp = 0;
    std::vector<double> klist = gauss_legendre::make_klist(degree, map_coeffi);
    std::vector<double> slist = gauss_legendre::make_slist(degree, map_coeffi);
    for (int i = 0; i < degree; i = i + 1)
    {
        temp = temp + slist[i] * f(klist[i]);
    }
    return temp;
}

//@ numerical integration of exp(-x)*f(x), in the interval [0,+infty],
//@ by gauss-laguerre method.
double gauss_laguerre_integration(double (*f)(double x), int degree)
{
    double temp = 0;
    std::vector<double> xlist = gauss_laguerre::get_gauss_laguerre_xlist(degree);
    std::vector<double> wlist = gauss_laguerre::get_gauss_laguerre_wlist(degree);
    for (int i = 0; i < degree; i = i + 1)
    {
        temp = temp + wlist[i] * f(xlist[i]);
    }
    return temp;
}

//@ numerical integration of exp(-x*x)*f(x), in the interval [-infty,+infty],
//@ by gauss-hermite method.
//@ degree 64 is accurate for most cases.
double gauss_hermite_integration(double (*f)(double x))
{
    double temp = 0;
    std::vector<double> xlist = gauss_hermite::gauss_hermite_points_64;
    std::vector<double> wlist = gauss_hermite::gauss_hermite_weights_64;
    const int length = xlist.size();
    for (int i = 0; i < length; i = i + 1)
    {
        temp = temp + wlist[i] * f(xlist[i]);
    }
    return temp;
}

// a simple benchmark.
double function_benchmark_1(double x) { return std::pow(x, 10); }

void benchmark_gauss_integration()
{
    double result = gauss_hermite_integration(function_benchmark_1);
    std::cout << result << std::endl;
}

} // namespace numerical_integration

#endif // NUMERICAL_INTEGRATION_HPP