#pragma once
#ifndef LO_INTERACTION_HPP
#define LO_INTERACTION_HPP

#include "coulomb_interaction.hpp"
#include "interaction_aPWD.hpp"
#include "lib_define.hpp"
#include "state.hpp"

namespace interaction
{

constexpr double ppi = 3.14159265358979323846;
constexpr double twopicubic = 248.0502134423985614038105;

// regulator function.
double regulator_function(double p1, double p2, double lambda)
{
    double temp;
    temp = exp(-(pow(p1, 4) + pow(p2, 4)) / pow(lambda, 4));
    return temp;
}

double regulator_function_order(double p1, double p2, int n, double lambda)
{
    double temp;
    temp = exp(-(pow(p1, n) + pow(p2, n)) / pow(lambda, n));
    return temp;
}

//------------------------------------------------------------------------------------------------------------------
// Leading order interaction in the Q = +2 particle channel:
// Sigma+ p -> Sigma+ p ,
// which is an uncoupled particle channel.
//------------------------------------------------------------------------------------------------------------------
double V_LO(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);

    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + interaction_aPWD::V_isospin(4, s1, s2, configs);
    }
    if (configs.is_add_coulomb)
    {
        interaction_all = interaction_all + coulomb_interaction::V_Coulomb(1, s1, s2, configs);
    }
    return regulator4 * interaction_all / twopicubic;
}
//------------------------------------------------------------------------------------------------------------------

//------------------------------------------------------------------------------------------------------------------
// interaction in Q=0 coupled particle channel.
// with subscripts meaning:
// 1 : Lambda n
// 2 : Sigma0 n
// 3 : Sigma- p
//------------------------------------------------------------------------------------------------------------------

double V_LO_11(const states::LSJ_State &s1, const states::LSJ_State &s2, const YN::YN_configs &configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + interaction_aPWD::V_isospin(1, s1, s2, configs);
    }
    if (configs.is_add_coulomb)
    {
        interaction_all = interaction_all + 0;
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_12(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + (sqrt(1.0 / 3.0) * interaction_aPWD::V_isospin(2, s1, s2, configs));
    }
    if (configs.is_add_coulomb)
    {
        interaction_all = interaction_all + 0;
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_13(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + (-sqrt(2.0 / 3.0) * interaction_aPWD::V_isospin(2, s1, s2, configs));
    }
    if (configs.is_add_coulomb)
    {
        interaction_all = interaction_all + 0;
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_21(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + sqrt(1.0 / 3.0) * interaction_aPWD::V_isospin(2, s1, s2, configs);
    }
    if (configs.is_add_coulomb)
    {
        interaction_all = interaction_all + 0;
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_22(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + (1.0 / 3.0) * (interaction_aPWD::V_isospin(3, s1, s2, configs) +
                                                           2.0 * interaction_aPWD::V_isospin(4, s1, s2, configs));
    }
    if (configs.is_add_coulomb)
    {
        interaction_all = interaction_all + 0;
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_23(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + (sqrt(2.0) / 3.0) * (-interaction_aPWD::V_isospin(3, s1, s2, configs) +
                                                                 interaction_aPWD::V_isospin(4, s1, s2, configs));
    }
    if (configs.is_add_coulomb)
    {
        interaction_all = interaction_all + 0;
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_31(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + (-sqrt(2.0 / 3.0) * interaction_aPWD::V_isospin(2, s1, s2, configs));
    }
    if (configs.is_add_coulomb)
    {
        interaction_all = interaction_all + 0;
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_32(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + (sqrt(2.0) / 3.0) * (-interaction_aPWD::V_isospin(3, s1, s2, configs) +
                                                                 interaction_aPWD::V_isospin(4, s1, s2, configs));
    }
    if (configs.is_add_coulomb)
    {
        interaction_all = interaction_all + 0;
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_33(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + (1.0 / 3.0) * (2.0 * interaction_aPWD::V_isospin(3, s1, s2, configs) +
                                                           interaction_aPWD::V_isospin(4, s1, s2, configs));
    }
    if (configs.is_add_coulomb)
    {
        interaction_all = interaction_all + coulomb_interaction::V_Coulomb(-1, s1, s2, configs);
    }

    return regulator4 * interaction_all / twopicubic;
}
//------------------------------------------------------------------------------------------------------------------

double V_LO_np(const states::LSJ_State &s1, const states::LSJ_State &s2)
{
    constexpr double muu = 0.9389183;
    double p1, p2;
    p1 = s1.momentum;
    p2 = s2.momentum;
    double e1 = sqrt(muu * muu + p1 * p1);
    double e2 = sqrt(muu * muu + p2 * p2);
    double fac = sqrt(muu / e1) * sqrt((muu / e2));
    double regulator4 = regulator_function_order(p1, p2, 4, 0.5);
    return fac * regulator4 * (interaction_aPWD::V_contact_np(s1, s2) + interaction_aPWD::V_ome_np(s1, s2)) /
           twopicubic;
}

//------------------------------------------------------------------------------------------------------------------
// interaction in Q=+1 coupled particle channel.
// with subscripts meaning:
// 4 : Lambda p
// 5 : Sigma+ n
// 6 : Sigma0 p
//------------------------------------------------------------------------------------------------------------------

double V_LO_44(const states::LSJ_State &s1, const states::LSJ_State &s2, const YN::YN_configs &configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + interaction_aPWD::V_isospin(1, s1, s2, configs);
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_45(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + (sqrt(2.0 / 3.0) * interaction_aPWD::V_isospin(2, s1, s2, configs));
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_46(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + (-sqrt(1.0 / 3.0) * interaction_aPWD::V_isospin(2, s1, s2, configs));
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_54(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + sqrt(2.0 / 3.0) * interaction_aPWD::V_isospin(2, s1, s2, configs);
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_55(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + (1.0 / 3.0) * (2.0 * interaction_aPWD::V_isospin(3, s1, s2, configs) +
                                                           interaction_aPWD::V_isospin(4, s1, s2, configs));
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_56(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + (sqrt(2.0) / 3.0) * (-interaction_aPWD::V_isospin(3, s1, s2, configs) +
                                                                 interaction_aPWD::V_isospin(4, s1, s2, configs));
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_64(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + (-sqrt(1.0 / 3.0) * interaction_aPWD::V_isospin(2, s1, s2, configs));
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_65(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + (sqrt(2.0) / 3.0) * (-interaction_aPWD::V_isospin(3, s1, s2, configs) +
                                                                 interaction_aPWD::V_isospin(4, s1, s2, configs));
    }

    return regulator4 * interaction_all / twopicubic;
}

double V_LO_66(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + (1.0 / 3.0) * (interaction_aPWD::V_isospin(3, s1, s2, configs) +
                                                           2.0 * interaction_aPWD::V_isospin(4, s1, s2, configs));
    }

    return regulator4 * interaction_all / twopicubic;
}
//------------------------------------------------------------------------------------------------------------------

// q=+2 channel.
double V_LO_7(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + interaction_aPWD::V_isospin(4, s1, s2, configs);
    }
    if (configs.is_add_coulomb)
    {
        interaction_all = interaction_all + coulomb_interaction::V_Coulomb(1, s1, s2, configs);
    }

    return regulator4 * interaction_all / twopicubic;
}

// q=-1 channel.
double V_LO_8(states::LSJ_State s1, states::LSJ_State s2, YN::YN_configs configs)
{
    double p1 = s1.momentum;
    double p2 = s2.momentum;
    double regulator4 = regulator_function_order(p1, p2, 4, configs.Lambda);
    double interaction_all = 0.0;
    if (configs.is_add_strong)
    {
        interaction_all = interaction_all + interaction_aPWD::V_isospin(4, s1, s2, configs);
    }
    if (configs.is_add_coulomb)
    {
        interaction_all = interaction_all + coulomb_interaction::V_Coulomb(-1, s1, s2, configs);
    }

    return regulator4 * interaction_all / twopicubic;
}

} // end namespace interaction

#endif // LO_INTERACTION_HPP
