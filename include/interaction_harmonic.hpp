#pragma once
#ifndef INTERACTION_HARMONIC_HPP
#define INTERACTION_HARMONIC_HPP

#include "HO_wave_function/HO_wave_function.hpp"
#include "interaction.hpp"
#include "lib_define.hpp"
#include "precalculate.hpp"

namespace interaction_harmonic
{
using basic_math::hat;
using basic_math::iphase;
using std::abs;
using std::max;
using std::min;

// two-body matrix elements in lab frame under harmonic oscillator basis:
// <a'b',JM|V|ab,JM>
double V_pn_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_pn_harmonic_CM_Container &container_V_pn_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb,
    //* due to small mass difference of proton and neutron, take d=1.
    constexpr double d = 1.0;
    constexpr double reduced_mass = 0.469459;                       //* reduced mass in cm frame.
    const double length = 1.0 / sqrt(reduced_mass * configs.Omega); //* oscillator length.
    //* all spin one-half particles.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, d);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_pn_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, length, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2.0 * j + 1.0) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 +
                        temp2 * ninej_factor1 * ninej_factor2 * (2.0 * S + 1.0) * (2.0 * L + 1.0) * (2.0 * Lp + 1.0);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_11_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_11_harmonic_CM_Container &container_V_11_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d1 = configs.mass_lambda / configs.mass_neutron;
    const double d2 = configs.mass_sigma_neutral / configs.mass_neutron;
    const double d3 = configs.mass_sigma_negative / configs.mass_proton;
    const double dp = d1;
    const double d = d1;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_11_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_12_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_12_harmonic_CM_Container &container_V_12_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d1 = configs.mass_lambda / configs.mass_neutron;
    const double d2 = configs.mass_sigma_neutral / configs.mass_neutron;
    const double d3 = configs.mass_sigma_negative / configs.mass_proton;
    const double dp = d1;
    const double d = d2;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_12_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_13_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_13_harmonic_CM_Container &container_V_13_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d1 = configs.mass_lambda / configs.mass_neutron;
    const double d2 = configs.mass_sigma_neutral / configs.mass_neutron;
    const double d3 = configs.mass_sigma_negative / configs.mass_proton;
    const double dp = d1;
    const double d = d3;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_13_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_21_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_21_harmonic_CM_Container &container_V_21_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d1 = configs.mass_lambda / configs.mass_neutron;
    const double d2 = configs.mass_sigma_neutral / configs.mass_neutron;
    const double d3 = configs.mass_sigma_negative / configs.mass_proton;
    const double dp = d2;
    const double d = d1;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_21_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_22_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_22_harmonic_CM_Container &container_V_22_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d1 = configs.mass_lambda / configs.mass_neutron;
    const double d2 = configs.mass_sigma_neutral / configs.mass_neutron;
    const double d3 = configs.mass_sigma_negative / configs.mass_proton;
    const double dp = d2;
    const double d = d2;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_22_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_23_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_23_harmonic_CM_Container &container_V_23_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d1 = configs.mass_lambda / configs.mass_neutron;
    const double d2 = configs.mass_sigma_neutral / configs.mass_neutron;
    const double d3 = configs.mass_sigma_negative / configs.mass_proton;
    const double dp = d2;
    const double d = d3;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_23_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_31_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_31_harmonic_CM_Container &container_V_31_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d1 = configs.mass_lambda / configs.mass_neutron;
    const double d2 = configs.mass_sigma_neutral / configs.mass_neutron;
    const double d3 = configs.mass_sigma_negative / configs.mass_proton;
    const double dp = d3;
    const double d = d1;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_31_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_32_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_32_harmonic_CM_Container &container_V_32_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d1 = configs.mass_lambda / configs.mass_neutron;
    const double d2 = configs.mass_sigma_neutral / configs.mass_neutron;
    const double d3 = configs.mass_sigma_negative / configs.mass_proton;
    const double dp = d3;
    const double d = d2;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_32_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_33_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_33_harmonic_CM_Container &container_V_33_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d1 = configs.mass_lambda / configs.mass_neutron;
    const double d2 = configs.mass_sigma_neutral / configs.mass_neutron;
    const double d3 = configs.mass_sigma_negative / configs.mass_proton;
    const double dp = d3;
    const double d = d3;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_33_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_44_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_44_harmonic_CM_Container &container_V_44_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d4 = configs.mass_lambda / configs.mass_proton;
    const double d5 = configs.mass_sigma_positive / configs.mass_neutron;
    const double d6 = configs.mass_sigma_neutral / configs.mass_proton;
    const double dp = d4;
    const double d = d4;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_44_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_45_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_45_harmonic_CM_Container &container_V_45_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d4 = configs.mass_lambda / configs.mass_proton;
    const double d5 = configs.mass_sigma_positive / configs.mass_neutron;
    const double d6 = configs.mass_sigma_neutral / configs.mass_proton;
    const double dp = d4;
    const double d = d5;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_45_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_46_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_46_harmonic_CM_Container &container_V_46_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d4 = configs.mass_lambda / configs.mass_proton;
    const double d5 = configs.mass_sigma_positive / configs.mass_neutron;
    const double d6 = configs.mass_sigma_neutral / configs.mass_proton;
    const double dp = d4;
    const double d = d6;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_46_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_54_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_54_harmonic_CM_Container &container_V_54_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d4 = configs.mass_lambda / configs.mass_proton;
    const double d5 = configs.mass_sigma_positive / configs.mass_neutron;
    const double d6 = configs.mass_sigma_neutral / configs.mass_proton;
    const double dp = d5;
    const double d = d4;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_54_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_55_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_55_harmonic_CM_Container &container_V_55_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d4 = configs.mass_lambda / configs.mass_proton;
    const double d5 = configs.mass_sigma_positive / configs.mass_neutron;
    const double d6 = configs.mass_sigma_neutral / configs.mass_proton;
    const double dp = d5;
    const double d = d5;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_55_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_56_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_56_harmonic_CM_Container &container_V_56_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d4 = configs.mass_lambda / configs.mass_proton;
    const double d5 = configs.mass_sigma_positive / configs.mass_neutron;
    const double d6 = configs.mass_sigma_neutral / configs.mass_proton;
    const double dp = d5;
    const double d = d6;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_56_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_64_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_64_harmonic_CM_Container &container_V_64_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d4 = configs.mass_lambda / configs.mass_proton;
    const double d5 = configs.mass_sigma_positive / configs.mass_neutron;
    const double d6 = configs.mass_sigma_neutral / configs.mass_proton;
    const double dp = d6;
    const double d = d4;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_64_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_65_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_65_harmonic_CM_Container &container_V_65_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d4 = configs.mass_lambda / configs.mass_proton;
    const double d5 = configs.mass_sigma_positive / configs.mass_neutron;
    const double d6 = configs.mass_sigma_neutral / configs.mass_proton;
    const double dp = d6;
    const double d = d5;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_65_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_66_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_66_harmonic_CM_Container &container_V_66_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d4 = configs.mass_lambda / configs.mass_proton;
    const double d5 = configs.mass_sigma_positive / configs.mass_neutron;
    const double d6 = configs.mass_sigma_neutral / configs.mass_proton;
    const double dp = d6;
    const double d = d6;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_66_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_77_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_77_harmonic_CM_Container &container_V_77_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d7 = configs.mass_sigma_positive / configs.mass_proton;
    const double dp = d7;
    const double d = d7;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_77_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

double V_88_harmonic_lab(const int nap, const int lap, const double jap, const int nbp, const int lbp, const double jbp,
                         const int na, const int la, const double ja, const int nb, const int lb, const double jb,
                         const int J, const YN::YN_configs &configs, precalculate::SixJ_Symbols_Container &container_6j,
                         precalculate::NineJ_Symbols_Container &container_9j,
                         precalculate::Morsh_Container &container_morsh,
                         precalculate::V_88_harmonic_CM_Container &container_V_88_harmonic_CM)
{
    const int number = configs.mesh_points_gausslegendre;
    const std::vector<double> klist = gauss_legendre::make_klist(number, configs.C_Gaussian);
    const std::vector<double> slist = gauss_legendre::make_slist(number, configs.C_Gaussian);
    //* check parity conservation first.
    if ((lap + lbp + la + lb) % 2)
    {
        return 0;
    }
    //* mass ratio of a and b: d = ma/mb.
    const double d8 = configs.mass_sigma_negative / configs.mass_neutron;
    const double dp = d8;
    const double d = d8;
    //* all particles are spin one-half.
    constexpr double sa = 0.5;
    constexpr double sb = 0.5;
    constexpr double sap = 0.5;
    constexpr double sbp = 0.5;
    //* considering only non-identical particles,
    //* normalization factor would be 1.
    constexpr double normalize_faci = 1.0;
    constexpr double normalize_facf = 1.0;
    constexpr double factor_1 = normalize_faci * normalize_facf;
    const double factor_2 = hat(ja) * hat(jb) * hat(jap) * hat(jbp);
    //* due to i^(2n+l) in oscillator wave funtion in momentum space,
    //* we collect corresponding phase in following factor.
    const double phase_fac = iphase(abs(la + lb - lap - lbp) / 2) * iphase(na + nb + nap + nbp);
    const int E_max = 2 * na + la + 2 * nb + lb;
    const int Ep_max = 2 * nap + lap + 2 * nbp + lbp;

    double temp = 0.0;
    double temp3 = 0;
    for (int S : {0, 1})
    {
        const int L_min = abs(la - lb);
        const int L_max = la + lb;
        const int Lp_min = abs(lap - lbp);
        const int Lp_max = lap + lbp;
        for (int L = L_min; L <= L_max; L = L + 1)
        {
            double ninej_factor1 = container_9j.get_value(la, sa, ja, lb, sb, jb, L, S, J);
            if (abs(ninej_factor1) < 1e-8)
            {
                continue;
            }
            if (!Wigner_signs::is_it_triangle_integer(L, S, J))
            {
                continue;
            }
            for (int Lp = Lp_min; Lp <= Lp_max; Lp = Lp + 1)
            {
                double ninej_factor2 = container_9j.get_value(lap, sap, jap, lbp, sbp, jbp, Lp, S, J);
                if (abs(ninej_factor2) < 1e-8)
                {
                    continue;
                }
                if (!Wigner_signs::is_it_triangle_integer(Lp, S, J))
                {
                    continue;
                }
                double temp2 = 0;
                for (int Lambda = 0; Lambda <= min(E_max, Ep_max); Lambda = Lambda + 1)
                {
                    const int twoN_max = min(abs(E_max - Lambda), abs(Ep_max - Lambda));
                    for (int twoN = 0; twoN <= twoN_max; twoN = twoN + 2)
                    {
                        const int N = twoN / 2;
                        const int lambda_max = E_max - 2 * N - Lambda;
                        if (lambda_max < 0)
                        {
                            continue;
                        }
                        for (int lambda = 0; lambda <= lambda_max; lambda = lambda + 1)
                        {
                            const int twon = E_max - 2 * N - Lambda - lambda;
                            if ((twon & 0x01) || (twon < 0)) //* 2n must be even and positive
                            {
                                continue;
                            }
                            const int n = twon / 2;
                            const int lambdap_max = Ep_max - 2 * N - Lambda;
                            if (lambdap_max < 0)
                            {
                                continue;
                            }
                            for (int lambdap = 0; lambdap <= lambdap_max; lambdap = lambdap + 1)
                            {
                                const int twonp = Ep_max - 2 * N - Lambda - lambdap;
                                if ((twonp & 0x01) || (twonp < 0))
                                {
                                    continue;
                                }
                                const int np = twonp / 2;
                                double temp1 = 0;
                                const int j_min = max(abs(lambda - S), abs(lambdap - S));
                                const int j_max = min(lambda + S, lambdap + S);
                                if (j_min > j_max)
                                {
                                    continue;
                                }
                                const double morsh1 =
                                    container_morsh.get_value(N, Lambda, n, lambda, na, la, nb, lb, L, d);
                                const double morsh2 =
                                    container_morsh.get_value(N, Lambda, np, lambdap, nap, lap, nbp, lbp, Lp, dp);
                                if (abs(morsh1) < 1e-8 || abs(morsh2) < 1e-8)
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambda, L))
                                {
                                    continue;
                                }
                                if (!Wigner_signs::is_it_triangle_integer(Lambda, lambdap, Lp))
                                {
                                    continue;
                                }
                                for (int j = j_min; j <= j_max; j = j + 1)
                                {
                                    if (!Wigner_signs::is_it_triangle_integer(j, Lambda, J))
                                    {
                                        continue;
                                    }
                                    if (j > 10) //* truncated by j_max in PWD, 10 would be enough.
                                    {
                                        continue;
                                    }
                                    double sixj_factor1 = container_6j.get_value(Lambda, lambda, L, S, J, j);
                                    double sixj_factor2 = container_6j.get_value(Lambda, lambdap, Lp, S, J, j);
                                    if (abs(sixj_factor1) < 1e-8 || abs(sixj_factor2) < 1e-8)
                                    {
                                        continue;
                                    }
                                    double temp_harmonic = container_V_88_harmonic_CM.get_value(
                                        np, lambdap, S, j, n, lambda, S, j, configs.Omega, configs, klist, slist);
                                    temp1 = temp1 + sixj_factor1 * sixj_factor2 * (2 * j + 1.) * temp_harmonic;
                                }
                                temp2 = temp2 + temp1 * morsh1 * morsh2;
                            }
                        }
                    }
                }
                temp3 = temp3 + temp2 * ninej_factor1 * ninej_factor2 * (2 * S + 1.) * (2 * L + 1.) * (2 * Lp + 1.);
            }
        }
    }
    temp = temp3 * factor_1 * factor_2 * phase_fac;
    return temp;
}

} // end namespace interaction_harmonic

#endif // INTERACTION_HARMONIC_HPP