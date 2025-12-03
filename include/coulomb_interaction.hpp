#pragma once
#ifndef COULOMB_INTERACTION_HPP
#define COULOMB_INTERACTION_HPP

#include "interaction_aPWD.hpp"
#include "lib_define.hpp"
#include "mymath.hpp"
#include "state.hpp"

namespace coulomb_interaction
{

// function W(t) in Coulomb interaction in momentum space.
double Coulomb_wt(double p1, double p2, double tt, double rr)
{
    double temp;
    double tem = p1 * p1 + p2 * p2 - 2.0 * p1 * p2 * tt;
    temp = (1.0 - cos(sqrt(tem) * rr)) / tem;
    return temp;
}

// cut-off colomb interaction in momentum space,
// partial-wave matrix elements in LSJ basis.
double V_Coulomb(double charge_factor, states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double temp = 0.0;

    double parameter_colomb = charge_factor * constants::C_C;

    double pmag = s1.momentum;
    double ppmag = s2.momentum;

    int number = configs.mesh_points_gausslegendre;
    std::vector<double> xlist = gauss_legendre::get_gauss_legendre_xlist(number);
    std::vector<double> wlist = gauss_legendre::get_gauss_legendre_wlist(number);
    for (int i = 0; i < number; i = i + 1)
    {
        double x = xlist[i];
        double w = wlist[i];
        double f1_colomb = parameter_colomb * coulomb_interaction::Coulomb_wt(pmag, ppmag, x, configs.R_Coulomb);

        double fa = interaction_aPWD::V_kernal(s1, s2, f1_colomb, 0, 0, 0, 0, 0, 0, 0, x);
        temp = temp + fa * w;
    }
    return temp;
}

} // end namespace coulomb_interaction

#endif // COULOMB_INTERACTION_HPP
