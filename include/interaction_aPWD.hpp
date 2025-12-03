#pragma once
#ifndef INTERACTION_aPWD_HPP
#define INTERACTION_aPWD_HPP

#include "lib_define.hpp"
#include "mymath.hpp"
#include "state.hpp"

namespace interaction_aPWD
{

constexpr double ppi = 3.14159265358979323846;

using array_vector::error_message_print_abort;
using basic_math::quick_pow;

std::vector<double> mass_correction(const int &isospin_channel, const YN::YN_configs &configs)
{
    std::vector<double> temp;
    bool corr = configs.is_loop_correction;
    double m_pi = configs.mass_pion;
    double m_k = configs.mass_kaon;
    double m_eta = configs.mass_eta;
    double m_nucleon = configs.mass_nucleon;
    double m_sigma = configs.mass_sigma_averaged;
    double m_lambda = configs.mass_lambda;
    double mp, mk, me;
    if (corr)
    {
        if (isospin_channel == 1)
        {
            mp = m_pi;
            double dm2 = (m_lambda - m_nucleon) * (m_lambda - m_nucleon);
            mk = sqrt(m_k * m_k - dm2);
            me = m_eta;
        }
        else if (isospin_channel == 2)
        {
            double dmp2 = (m_lambda - m_sigma) * (m_lambda - m_sigma) / 4.0;
            mp = sqrt(m_pi * m_pi - dmp2);
            double dmk2 = ((m_lambda + m_sigma) / 2.0 - m_nucleon) * ((m_lambda + m_sigma) / 2.0 - m_nucleon);
            mk = sqrt(m_k * m_k - dmk2);
            me = m_eta;
        }
        else if (isospin_channel == 3)
        {
            mp = m_pi;
            double dm2 = (m_sigma - m_nucleon) * (m_sigma - m_nucleon);
            mk = sqrt(m_k * m_k - dm2);
            me = m_eta;
        }
        else if (isospin_channel == 4)
        {
            mp = m_pi;
            double dm2 = (m_sigma - m_nucleon) * (m_sigma - m_nucleon);
            mk = sqrt(m_k * m_k - dm2);
            me = m_eta;
        }
        else
        {
            std::cerr << "Isospin not in the table!" << std::endl;
            std::exit(-1);
        }
    }
    else
    {
        mp = m_pi;
        mk = m_k;
        me = m_eta;
    }
    temp.push_back(mp);
    temp.push_back(mk);
    temp.push_back(me);
    return temp;
}

double V_kernal(const states::LSJ_State &s1, const states::LSJ_State &s2, const double &f1, const double &f2,
                const double &f3, const double &f4, const double &f5, const double &f6, const double &f7,
                const double &f8, const double &x)
{
    const double pmag = s1.momentum;
    const double ppmag = s2.momentum;

    if (!(s1.j == s2.j && s1.s == s2.s && s1.j >= 0 && s2.j >= 0 && s1.l >= 0 && s2.l >= 0 && s1.s >= 0 && s2.s >= 0 &&
          std::abs(s1.l - s2.l) <= 2))
    {
        return 0;
    }
    else if (s2.l == 0 && s1.l == 0 && s1.s == 0 && s1.j == 0)
    {
        return -2 * ppi *
               (-f1 + 3 * f2 + quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 + quick_pow(pmag, 2) * f5 +
                quick_pow(ppmag, 2) * f5 + 2 * pmag * ppmag * x * f5 + quick_pow(pmag, 2) * f6 +
                quick_pow(ppmag, 2) * f6 - 2 * pmag * ppmag * x * f6 - 2 * quick_pow(pmag, 2) * f7 +
                2 * quick_pow(ppmag, 2) * f7);
    }
    else if (s2.l == 1 && s1.l == 1 && s1.s == 1 && s1.j == 0)
    {
        return -2 * ppi *
               (-2 * pmag * ppmag * quick_pow(x, 2) * f3 +
                quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 3) * f4 + 2 * pmag * ppmag * (f3 + f5 - f6) +
                x * (-f1 - f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 + quick_pow(pmag, 2) * f5 +
                     quick_pow(ppmag, 2) * f5 + quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 -
                     2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7));
    }
    else if (s2.l == 1 && s1.l == 1 && s1.s == 0 && s1.j == 1)
    {
        return 2 * ppi * x *
               (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                2 * quick_pow(ppmag, 2) * f7);
    }
    else if (s2.l == 1 && s1.l == 1 && s1.s == 1 && s1.j == 1)
    {
        return 2 * ppi *
               (pmag * ppmag * quick_pow(x, 2) * (f3 + f5 - f6) - pmag * ppmag * (f3 - f5 + f6) +
                x * (f1 + f2 + quick_pow(pmag, 2) * f5 + quick_pow(ppmag, 2) * f5 + quick_pow(pmag, 2) * f6 +
                     quick_pow(ppmag, 2) * f6 - 2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7));
    }
    else if (s2.l == 0 && s1.l == 0 && s1.s == 1 && s1.j == 1)
    {
        return (2 * ppi *
                (3 * f1 + 3 * f2 + quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 + quick_pow(pmag, 2) * f5 +
                 quick_pow(ppmag, 2) * f5 + 2 * pmag * ppmag * x * f5 + quick_pow(pmag, 2) * f6 +
                 quick_pow(ppmag, 2) * f6 - 2 * pmag * ppmag * x * f6 - 2 * quick_pow(pmag, 2) * f7 +
                 2 * quick_pow(ppmag, 2) * f7)) /
               3.;
    }
    else if (s2.l == 0 && s1.l == 2 && s1.s == 1 && s1.j == 1)
    {
        return (2 * sqrt(2) * ppi *
                (4 * pmag * ppmag * x * (f5 - f6) +
                 quick_pow(pmag, 2) * (quick_pow(ppmag, 2) * (-1 + quick_pow(x, 2)) * f4 + 2 * (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * (-1 + 3 * quick_pow(x, 2)) * (f5 + f6 + 2 * f7))) /
               3.;
    }
    else if (s2.l == 2 && s1.l == 0 && s1.s == 1 && s1.j == 1)
    {
        return (2 * sqrt(2) * ppi *
                (4 * pmag * ppmag * x * (f5 - f6) +
                 quick_pow(pmag, 2) * (quick_pow(ppmag, 2) * (-1 + quick_pow(x, 2)) * f4 +
                                       (-1 + 3 * quick_pow(x, 2)) * (f5 + f6 - 2 * f7)) +
                 2 * quick_pow(ppmag, 2) * (f5 + f6 + 2 * f7))) /
               3.;
    }
    else if (s2.l == 2 && s1.l == 2 && s1.s == 1 && s1.j == 1)
    {
        return (ppi *
                ((-3 + 9 * quick_pow(x, 2)) * f1 + (-3 + 9 * quick_pow(x, 2)) * f2 - 18 * pmag * ppmag * x * f3 +
                 18 * pmag * ppmag * quick_pow(x, 3) * f3 - 5 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 14 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 -
                 9 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 + quick_pow(pmag, 2) * f5 +
                 quick_pow(ppmag, 2) * f5 - 4 * pmag * ppmag * x * f5 - 3 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 -
                 3 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 + quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 +
                 4 * pmag * ppmag * x * f6 - 3 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 -
                 3 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 - 2 * quick_pow(pmag, 2) * f7 +
                 2 * quick_pow(ppmag, 2) * f7 + 6 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 -
                 6 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7)) /
               3.;
    }
    else if (s2.l == 2 && s1.l == 2 && s1.s == 0 && s1.j == 2)
    {
        return ppi * (-1 + 3 * quick_pow(x, 2)) *
               (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                2 * quick_pow(ppmag, 2) * f7);
    }
    else if (s2.l == 2 && s1.l == 2 && s1.s == 1 && s1.j == 2)
    {
        return ppi *
               ((-1 + 3 * quick_pow(x, 2)) * f1 + (-1 + 3 * quick_pow(x, 2)) * f2 - 2 * pmag * ppmag * x * f3 +
                2 * pmag * ppmag * quick_pow(x, 3) * f3 + quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                2 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 - quick_pow(pmag, 2) * f5 -
                quick_pow(ppmag, 2) * f5 + 3 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 +
                3 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 + 4 * pmag * ppmag * quick_pow(x, 3) * f5 -
                quick_pow(pmag, 2) * f6 - quick_pow(ppmag, 2) * f6 + 3 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 +
                3 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 - 4 * pmag * ppmag * quick_pow(x, 3) * f6 +
                2 * quick_pow(pmag, 2) * f7 - 2 * quick_pow(ppmag, 2) * f7 -
                6 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 + 6 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7);
    }
    else if (s2.l == 1 && s1.l == 1 && s1.s == 1 && s1.j == 2)
    {
        return (-2 * ppi *
                (2 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 3) * f4 +
                 pmag * ppmag * (-5 * f3 + f5 - f6) + pmag * ppmag * quick_pow(x, 2) * (5 * f3 - 3 * f5 + 3 * f6) -
                 x * (5 * f1 + 5 * f2 + 2 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 + quick_pow(pmag, 2) * f5 +
                      quick_pow(ppmag, 2) * f5 + quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 -
                      2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7))) /
               5.;
    }
    else if (s2.l == 1 && s1.l == 3 && s1.s == 1 && s1.j == 2)
    {
        return (2 * sqrt(6) * ppi *
                (2 * pmag * ppmag * (-1 + 3 * quick_pow(x, 2)) * (f5 - f6) +
                 quick_pow(pmag, 2) * x * (quick_pow(ppmag, 2) * (-1 + quick_pow(x, 2)) * f4 + 2 * (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * x * (-3 + 5 * quick_pow(x, 2)) * (f5 + f6 + 2 * f7))) /
               5.;
    }
    else if (s2.l == 3 && s1.l == 1 && s1.s == 1 && s1.j == 2)
    {
        return (2 * sqrt(6) * ppi *
                (2 * pmag * ppmag * (-1 + 3 * quick_pow(x, 2)) * (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) * (-1 + quick_pow(x, 2)) * f4 +
                      (-3 + 5 * quick_pow(x, 2)) * (f5 + f6 - 2 * f7)) +
                 2 * quick_pow(ppmag, 2) * x * (f5 + f6 + 2 * f7))) /
               5.;
    }
    else if (s2.l == 3 && s1.l == 3 && s1.s == 1 && s1.j == 2)
    {
        return -0.2 *
               (ppi *
                (-50 * pmag * ppmag * quick_pow(x, 4) * f3 +
                 25 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) * f4 -
                 2 * pmag * ppmag * (5 * f3 + f5 - f6) + 6 * pmag * ppmag * quick_pow(x, 2) * (10 * f3 + f5 - f6) +
                 x * (15 * f1 + 15 * f2 + 19 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      3 * quick_pow(pmag, 2) * f5 - 3 * quick_pow(ppmag, 2) * f5 - 3 * quick_pow(pmag, 2) * f6 -
                      3 * quick_pow(ppmag, 2) * f6 + 6 * quick_pow(pmag, 2) * f7 - 6 * quick_pow(ppmag, 2) * f7) +
                 quick_pow(x, 3) *
                     (-25 * f1 - 25 * f2 - 44 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      5 * quick_pow(pmag, 2) * f5 + 5 * quick_pow(ppmag, 2) * f5 + 5 * quick_pow(pmag, 2) * f6 +
                      5 * quick_pow(ppmag, 2) * f6 - 10 * quick_pow(pmag, 2) * f7 + 10 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 3 && s1.l == 3 && s1.s == 0 && s1.j == 3)
    {
        return ppi * x * (-3 + 5 * quick_pow(x, 2)) *
               (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                2 * quick_pow(ppmag, 2) * f7);
    }
    else if (s2.l == 3 && s1.l == 3 && s1.s == 1 && s1.j == 3)
    {
        return (ppi *
                (5 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) * f4 +
                 5 * pmag * ppmag * quick_pow(x, 4) * (f3 + 3 * f5 - 3 * f6) -
                 6 * pmag * ppmag * quick_pow(x, 2) * (f3 + f5 - f6) + pmag * ppmag * (f3 - f5 + f6) +
                 10 * quick_pow(x, 3) *
                     (f1 + f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 + quick_pow(pmag, 2) * f5 +
                      quick_pow(ppmag, 2) * f5 + quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 -
                      2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7) -
                 x * (6 * f1 + 6 * f2 - 5 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      6 * quick_pow(pmag, 2) * f5 + 6 * quick_pow(ppmag, 2) * f5 + 6 * quick_pow(pmag, 2) * f6 +
                      6 * quick_pow(ppmag, 2) * f6 - 12 * quick_pow(pmag, 2) * f7 + 12 * quick_pow(ppmag, 2) * f7))) /
               2.;
    }
    else if (s2.l == 2 && s1.l == 2 && s1.s == 1 && s1.j == 3)
    {
        return -0.14285714285714285 *
               (ppi *
                ((7 - 21 * quick_pow(x, 2)) * f1 + (7 - 21 * quick_pow(x, 2)) * f2 - 28 * pmag * ppmag * x * f3 +
                 28 * pmag * ppmag * quick_pow(x, 3) * f3 + 5 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 16 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                 11 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 + quick_pow(pmag, 2) * f5 +
                 quick_pow(ppmag, 2) * f5 + 6 * pmag * ppmag * x * f5 - 3 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 -
                 3 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 - 10 * pmag * ppmag * quick_pow(x, 3) * f5 +
                 quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 - 6 * pmag * ppmag * x * f6 -
                 3 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 - 3 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 +
                 10 * pmag * ppmag * quick_pow(x, 3) * f6 - 2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7 +
                 6 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 - 6 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7));
    }
    else if (s2.l == 2 && s1.l == 4 && s1.s == 1 && s1.j == 3)
    {
        return (sqrt(3) * ppi *
                (8 * pmag * ppmag * x * (-3 + 5 * quick_pow(x, 2)) * (f5 - f6) +
                 quick_pow(pmag, 2) * (quick_pow(ppmag, 2) * (1 - 6 * quick_pow(x, 2) + 5 * quick_pow(x, 4)) * f4 +
                                       4 * (-1 + 3 * quick_pow(x, 2)) * (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * (f5 + f6 + 2 * f7))) /
               7.;
    }
    else if (s2.l == 4 && s1.l == 2 && s1.s == 1 && s1.j == 3)
    {
        return (sqrt(3) * ppi *
                (8 * pmag * ppmag * x * (-3 + 5 * quick_pow(x, 2)) * (f5 - f6) +
                 quick_pow(pmag, 2) * (quick_pow(ppmag, 2) * (1 - 6 * quick_pow(x, 2) + 5 * quick_pow(x, 4)) * f4 +
                                       (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * (f5 + f6 - 2 * f7)) +
                 4 * quick_pow(ppmag, 2) * (-1 + 3 * quick_pow(x, 2)) * (f5 + f6 + 2 * f7))) /
               7.;
    }
    else if (s2.l == 4 && s1.l == 4 && s1.s == 1 && s1.j == 3)
    {
        return (ppi *
                (7 * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * f1 +
                 7 * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * f2 + 210 * pmag * ppmag * x * f3 -
                 700 * pmag * ppmag * quick_pow(x, 3) * f3 + 490 * pmag * ppmag * quick_pow(x, 5) * f3 +
                 27 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 267 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                 485 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 -
                 245 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 - 3 * quick_pow(pmag, 2) * f5 -
                 3 * quick_pow(ppmag, 2) * f5 + 24 * pmag * ppmag * x * f5 +
                 30 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 + 30 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 -
                 40 * pmag * ppmag * quick_pow(x, 3) * f5 - 35 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 -
                 35 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 - 3 * quick_pow(pmag, 2) * f6 -
                 3 * quick_pow(ppmag, 2) * f6 - 24 * pmag * ppmag * x * f6 +
                 30 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 + 30 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 +
                 40 * pmag * ppmag * quick_pow(x, 3) * f6 - 35 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 -
                 35 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 + 6 * quick_pow(pmag, 2) * f7 -
                 6 * quick_pow(ppmag, 2) * f7 - 60 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 +
                 60 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 + 70 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 -
                 70 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7)) /
               28.;
    }
    else if (s2.l == 4 && s1.l == 4 && s1.s == 0 && s1.j == 4)
    {
        return (ppi * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) *
                (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                 quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                 quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                 2 * quick_pow(ppmag, 2) * f7)) /
               4.;
    }
    else if (s2.l == 4 && s1.l == 4 && s1.s == 1 && s1.j == 4)
    {
        return (ppi *
                ((3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * f1 +
                 (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * f2 + 6 * pmag * ppmag * x * f3 -
                 20 * pmag * ppmag * quick_pow(x, 3) * f3 + 14 * pmag * ppmag * quick_pow(x, 5) * f3 -
                 3 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 27 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 -
                 45 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 +
                 21 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 + 3 * quick_pow(pmag, 2) * f5 +
                 3 * quick_pow(ppmag, 2) * f5 - 30 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 -
                 30 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 - 40 * pmag * ppmag * quick_pow(x, 3) * f5 +
                 35 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 + 35 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 +
                 56 * pmag * ppmag * quick_pow(x, 5) * f5 + 3 * quick_pow(pmag, 2) * f6 + 3 * quick_pow(ppmag, 2) * f6 -
                 30 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 - 30 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 +
                 40 * pmag * ppmag * quick_pow(x, 3) * f6 + 35 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 +
                 35 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 - 56 * pmag * ppmag * quick_pow(x, 5) * f6 -
                 6 * quick_pow(pmag, 2) * f7 + 6 * quick_pow(ppmag, 2) * f7 +
                 60 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 - 60 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 -
                 70 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 + 70 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7)) /
               4.;
    }
    else if (s2.l == 3 && s1.l == 3 && s1.s == 1 && s1.j == 4)
    {
        return -0.05555555555555555 *
               (ppi *
                (55 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) * f4 +
                 3 * pmag * ppmag * (9 * f3 - f5 + f6) -
                 6 * pmag * ppmag * quick_pow(x, 2) * (27 * f3 - 5 * f5 + 5 * f6) +
                 5 * pmag * ppmag * quick_pow(x, 4) * (27 * f3 - 7 * f5 + 7 * f6) +
                 3 * x *
                     (18 * f1 + 18 * f2 + 13 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      2 * quick_pow(pmag, 2) * f5 + 2 * quick_pow(ppmag, 2) * f5 + 2 * quick_pow(pmag, 2) * f6 +
                      2 * quick_pow(ppmag, 2) * f6 - 4 * quick_pow(pmag, 2) * f7 + 4 * quick_pow(ppmag, 2) * f7) -
                 2 * quick_pow(x, 3) *
                     (45 * f1 + 45 * f2 + 47 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      5 * quick_pow(pmag, 2) * f5 + 5 * quick_pow(ppmag, 2) * f5 + 5 * quick_pow(pmag, 2) * f6 +
                      5 * quick_pow(ppmag, 2) * f6 - 10 * quick_pow(pmag, 2) * f7 + 10 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 3 && s1.l == 5 && s1.s == 1 && s1.j == 4)
    {
        return (sqrt(5) * ppi *
                (2 * pmag * ppmag * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) * (3 - 10 * quick_pow(x, 2) + 7 * quick_pow(x, 4)) * f4 +
                      4 * (-3 + 5 * quick_pow(x, 2)) * (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * x * (15 - 70 * quick_pow(x, 2) + 63 * quick_pow(x, 4)) * (f5 + f6 + 2 * f7))) /
               9.;
    }
    else if (s2.l == 5 && s1.l == 3 && s1.s == 1 && s1.j == 4)
    {
        return (sqrt(5) * ppi *
                (2 * pmag * ppmag * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) * (3 - 10 * quick_pow(x, 2) + 7 * quick_pow(x, 4)) * f4 +
                      (15 - 70 * quick_pow(x, 2) + 63 * quick_pow(x, 4)) * (f5 + f6 - 2 * f7)) +
                 4 * quick_pow(ppmag, 2) * x * (-3 + 5 * quick_pow(x, 2)) * (f5 + f6 + 2 * f7))) /
               9.;
    }
    else if (s2.l == 5 && s1.l == 5 && s1.s == 1 && s1.j == 4)
    {
        return -0.027777777777777776 *
               (ppi *
                (-1134 * pmag * ppmag * quick_pow(x, 6) * f3 +
                 567 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) * f4 -
                 30 * pmag * ppmag * quick_pow(x, 2) * (27 * f3 + 2 * f5 - 2 * f6) +
                 6 * pmag * ppmag * (9 * f3 + f5 - f6) + 70 * pmag * ppmag * quick_pow(x, 4) * (27 * f3 + f5 - f6) +
                 5 * quick_pow(x, 3) *
                     (126 * f1 + 126 * f2 + 169 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      14 * quick_pow(pmag, 2) * f5 - 14 * quick_pow(ppmag, 2) * f5 - 14 * quick_pow(pmag, 2) * f6 -
                      14 * quick_pow(ppmag, 2) * f6 + 28 * quick_pow(pmag, 2) * f7 - 28 * quick_pow(ppmag, 2) * f7) -
                 7 * quick_pow(x, 5) *
                     (81 * f1 + 81 * f2 + 179 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      9 * quick_pow(pmag, 2) * f5 - 9 * quick_pow(ppmag, 2) * f5 - 9 * quick_pow(pmag, 2) * f6 -
                      9 * quick_pow(ppmag, 2) * f6 + 18 * quick_pow(pmag, 2) * f7 - 18 * quick_pow(ppmag, 2) * f7) -
                 3 * x *
                     (45 * f1 + 45 * f2 + 53 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      5 * quick_pow(pmag, 2) * f5 - 5 * quick_pow(ppmag, 2) * f5 - 5 * quick_pow(pmag, 2) * f6 -
                      5 * quick_pow(ppmag, 2) * f6 + 10 * quick_pow(pmag, 2) * f7 - 10 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 5 && s1.l == 5 && s1.s == 0 && s1.j == 5)
    {
        return (ppi * x * (15 - 70 * quick_pow(x, 2) + 63 * quick_pow(x, 4)) *
                (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                 quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                 quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                 2 * quick_pow(ppmag, 2) * f7)) /
               4.;
    }
    else if (s2.l == 5 && s1.l == 5 && s1.s == 1 && s1.j == 5)
    {
        return (ppi *
                (42 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) * f4 +
                 21 * pmag * ppmag * quick_pow(x, 6) * (f3 + 5 * f5 - 5 * f6) -
                 35 * pmag * ppmag * quick_pow(x, 4) * (f3 + 3 * f5 - 3 * f6) +
                 15 * pmag * ppmag * quick_pow(x, 2) * (f3 + f5 - f6) - pmag * ppmag * (f3 - f5 + f6) -
                 70 * quick_pow(x, 3) *
                     (f1 + f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 + quick_pow(pmag, 2) * f5 +
                      quick_pow(ppmag, 2) * f5 + quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 -
                      2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7) +
                 7 * quick_pow(x, 5) *
                     (9 * f1 + 9 * f2 - 14 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      9 * quick_pow(pmag, 2) * f5 + 9 * quick_pow(ppmag, 2) * f5 + 9 * quick_pow(pmag, 2) * f6 +
                      9 * quick_pow(ppmag, 2) * f6 - 18 * quick_pow(pmag, 2) * f7 + 18 * quick_pow(ppmag, 2) * f7) +
                 x * (15 * f1 + 15 * f2 - 14 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      15 * quick_pow(pmag, 2) * f5 + 15 * quick_pow(ppmag, 2) * f5 + 15 * quick_pow(pmag, 2) * f6 +
                      15 * quick_pow(ppmag, 2) * f6 - 30 * quick_pow(pmag, 2) * f7 + 30 * quick_pow(ppmag, 2) * f7))) /
               4.;
    }
    else if (s2.l == 4 && s1.l == 4 && s1.s == 1 && s1.j == 5)
    {
        return (ppi *
                (11 * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * f1 +
                 11 * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * f2 - 264 * pmag * ppmag * x * f3 +
                 880 * pmag * ppmag * quick_pow(x, 3) * f3 - 616 * pmag * ppmag * quick_pow(x, 5) * f3 +
                 27 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 273 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                 505 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 -
                 259 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 + 3 * quick_pow(pmag, 2) * f5 +
                 3 * quick_pow(ppmag, 2) * f5 + 30 * pmag * ppmag * x * f5 -
                 30 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 - 30 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 -
                 140 * pmag * ppmag * quick_pow(x, 3) * f5 + 35 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 +
                 35 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 + 126 * pmag * ppmag * quick_pow(x, 5) * f5 +
                 3 * quick_pow(pmag, 2) * f6 + 3 * quick_pow(ppmag, 2) * f6 - 30 * pmag * ppmag * x * f6 -
                 30 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 - 30 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 +
                 140 * pmag * ppmag * quick_pow(x, 3) * f6 + 35 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 +
                 35 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 - 126 * pmag * ppmag * quick_pow(x, 5) * f6 -
                 6 * quick_pow(pmag, 2) * f7 + 6 * quick_pow(ppmag, 2) * f7 +
                 60 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 - 60 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 -
                 70 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 + 70 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7)) /
               44.;
    }
    else if (s2.l == 4 && s1.l == 6 && s1.s == 1 && s1.j == 5)
    {
        return (sqrt(7.5) * ppi *
                (4 * pmag * ppmag * x * (15 - 70 * quick_pow(x, 2) + 63 * quick_pow(x, 4)) * (f5 - f6) +
                 quick_pow(pmag, 2) *
                     (quick_pow(ppmag, 2) * (-1 + 15 * quick_pow(x, 2) - 35 * quick_pow(x, 4) + 21 * quick_pow(x, 6)) *
                          f4 +
                      2 * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) *
                     (f5 + f6 + 2 * f7))) /
               22.;
    }
    else if (s2.l == 6 && s1.l == 4 && s1.s == 1 && s1.j == 5)
    {
        return (sqrt(7.5) * ppi *
                (4 * pmag * ppmag * x * (15 - 70 * quick_pow(x, 2) + 63 * quick_pow(x, 4)) * (f5 - f6) +
                 quick_pow(pmag, 2) *
                     (quick_pow(ppmag, 2) * (-1 + 15 * quick_pow(x, 2) - 35 * quick_pow(x, 4) + 21 * quick_pow(x, 6)) *
                          f4 +
                      (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) *
                          (f5 + f6 - 2 * f7)) +
                 2 * quick_pow(ppmag, 2) * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * (f5 + f6 + 2 * f7))) /
               22.;
    }
    else if (s2.l == 6 && s1.l == 6 && s1.s == 1 && s1.j == 5)
    {
        return (ppi *
                (11 * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) * f1 +
                 11 * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) * f2 -
                 770 * pmag * ppmag * x * f3 + 5390 * pmag * ppmag * quick_pow(x, 3) * f3 -
                 9702 * pmag * ppmag * quick_pow(x, 5) * f3 + 5082 * pmag * ppmag * quick_pow(x, 7) * f3 -
                 65 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 1360 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 -
                 4970 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 +
                 6216 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 -
                 2541 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 + 5 * quick_pow(pmag, 2) * f5 +
                 5 * quick_pow(ppmag, 2) * f5 - 60 * pmag * ppmag * x * f5 -
                 105 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 - 105 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 +
                 280 * pmag * ppmag * quick_pow(x, 3) * f5 + 315 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 +
                 315 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 - 252 * pmag * ppmag * quick_pow(x, 5) * f5 -
                 231 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 - 231 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 +
                 5 * quick_pow(pmag, 2) * f6 + 5 * quick_pow(ppmag, 2) * f6 + 60 * pmag * ppmag * x * f6 -
                 105 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 - 105 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 -
                 280 * pmag * ppmag * quick_pow(x, 3) * f6 + 315 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 +
                 315 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 + 252 * pmag * ppmag * quick_pow(x, 5) * f6 -
                 231 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 - 231 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 -
                 10 * quick_pow(pmag, 2) * f7 + 10 * quick_pow(ppmag, 2) * f7 +
                 210 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 - 210 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 -
                 630 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 + 630 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 +
                 462 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 - 462 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7)) /
               88.;
    }
    else if (s2.l == 6 && s1.l == 6 && s1.s == 0 && s1.j == 6)
    {
        return (ppi * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) *
                (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                 quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                 quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                 2 * quick_pow(ppmag, 2) * f7)) /
               8.;
    }
    else if (s2.l == 6 && s1.l == 6 && s1.s == 1 && s1.j == 6)
    {
        return (ppi *
                ((-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) * f1 +
                 (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) * f2 -
                 10 * pmag * ppmag * x * f3 + 70 * pmag * ppmag * quick_pow(x, 3) * f3 -
                 126 * pmag * ppmag * quick_pow(x, 5) * f3 + 66 * pmag * ppmag * quick_pow(x, 7) * f3 +
                 5 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 100 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                 350 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 -
                 420 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 +
                 165 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 - 5 * quick_pow(pmag, 2) * f5 -
                 5 * quick_pow(ppmag, 2) * f5 + 105 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 +
                 105 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 + 140 * pmag * ppmag * quick_pow(x, 3) * f5 -
                 315 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 - 315 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 -
                 504 * pmag * ppmag * quick_pow(x, 5) * f5 + 231 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 +
                 231 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 + 396 * pmag * ppmag * quick_pow(x, 7) * f5 -
                 5 * quick_pow(pmag, 2) * f6 - 5 * quick_pow(ppmag, 2) * f6 +
                 105 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 + 105 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 -
                 140 * pmag * ppmag * quick_pow(x, 3) * f6 - 315 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 -
                 315 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 + 504 * pmag * ppmag * quick_pow(x, 5) * f6 +
                 231 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 + 231 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 -
                 396 * pmag * ppmag * quick_pow(x, 7) * f6 + 10 * quick_pow(pmag, 2) * f7 -
                 10 * quick_pow(ppmag, 2) * f7 - 210 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 +
                 210 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 + 630 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 -
                 630 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 - 462 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 +
                 462 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7)) /
               8.;
    }
    else if (s2.l == 5 && s1.l == 5 && s1.s == 1 && s1.j == 6)
    {
        return -0.019230769230769232 *
               (ppi *
                (588 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) * f4 -
                 5 * pmag * ppmag * (13 * f3 - f5 + f6) +
                 15 * pmag * ppmag * quick_pow(x, 2) * (65 * f3 - 7 * f5 + 7 * f6) -
                 35 * pmag * ppmag * quick_pow(x, 4) * (65 * f3 - 9 * f5 + 9 * f6) +
                 21 * pmag * ppmag * quick_pow(x, 6) * (65 * f3 + 11 * (-f5 + f6)) -
                 5 * x *
                     (39 * f1 + 39 * f2 + 32 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      3 * quick_pow(pmag, 2) * f5 + 3 * quick_pow(ppmag, 2) * f5 + 3 * quick_pow(pmag, 2) * f6 +
                      3 * quick_pow(ppmag, 2) * f6 - 6 * quick_pow(pmag, 2) * f7 + 6 * quick_pow(ppmag, 2) * f7) +
                 10 * quick_pow(x, 3) *
                     (91 * f1 + 91 * f2 + 86 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      7 * quick_pow(pmag, 2) * f5 + 7 * quick_pow(ppmag, 2) * f5 + 7 * quick_pow(pmag, 2) * f6 +
                      7 * quick_pow(ppmag, 2) * f6 - 14 * quick_pow(pmag, 2) * f7 + 14 * quick_pow(ppmag, 2) * f7) -
                 7 * quick_pow(x, 5) *
                     (117 * f1 + 117 * f2 + 184 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      9 * quick_pow(pmag, 2) * f5 + 9 * quick_pow(ppmag, 2) * f5 + 9 * quick_pow(pmag, 2) * f6 +
                      9 * quick_pow(ppmag, 2) * f6 - 18 * quick_pow(pmag, 2) * f7 + 18 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 5 && s1.l == 7 && s1.s == 1 && s1.j == 6)
    {
        return (sqrt(10.5) * ppi *
                (2 * pmag * ppmag * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) * (-5 + 35 * quick_pow(x, 2) - 63 * quick_pow(x, 4) + 33 * quick_pow(x, 6)) *
                          f4 +
                      2 * (15 - 70 * quick_pow(x, 2) + 63 * quick_pow(x, 4)) * (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * x *
                     (-35 + 315 * quick_pow(x, 2) - 693 * quick_pow(x, 4) + 429 * quick_pow(x, 6)) *
                     (f5 + f6 + 2 * f7))) /
               26.;
    }
    else if (s2.l == 7 && s1.l == 5 && s1.s == 1 && s1.j == 6)
    {
        return (sqrt(10.5) * ppi *
                (2 * pmag * ppmag * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) * (-5 + 35 * quick_pow(x, 2) - 63 * quick_pow(x, 4) + 33 * quick_pow(x, 6)) *
                          f4 +
                      (-35 + 315 * quick_pow(x, 2) - 693 * quick_pow(x, 4) + 429 * quick_pow(x, 6)) *
                          (f5 + f6 - 2 * f7)) +
                 2 * quick_pow(ppmag, 2) * x * (15 - 70 * quick_pow(x, 2) + 63 * quick_pow(x, 4)) *
                     (f5 + f6 + 2 * f7))) /
               26.;
    }
    else if (s2.l == 7 && s1.l == 7 && s1.s == 1 && s1.j == 6)
    {
        return -0.009615384615384616 *
               (ppi *
                (-11154 * pmag * ppmag * quick_pow(x, 8) * f3 +
                 5577 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) * f4 +
                 70 * pmag * ppmag * quick_pow(x, 2) * (52 * f3 + 3 * f5 - 3 * f6) -
                 10 * pmag * ppmag * (13 * f3 + f5 - f6) - 630 * pmag * ppmag * quick_pow(x, 4) * (26 * f3 + f5 - f6) +
                 462 * pmag * ppmag * quick_pow(x, 6) * (52 * f3 + f5 - f6) -
                 33 * quick_pow(x, 7) *
                     (169 * f1 + 169 * f2 + 454 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      13 * quick_pow(pmag, 2) * f5 - 13 * quick_pow(ppmag, 2) * f5 - 13 * quick_pow(pmag, 2) * f6 -
                      13 * quick_pow(ppmag, 2) * f6 + 26 * quick_pow(pmag, 2) * f7 - 26 * quick_pow(ppmag, 2) * f7) -
                 35 * quick_pow(x, 3) *
                     (117 * f1 + 117 * f2 + 142 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      9 * quick_pow(pmag, 2) * f5 - 9 * quick_pow(ppmag, 2) * f5 - 9 * quick_pow(pmag, 2) * f6 -
                      9 * quick_pow(ppmag, 2) * f6 + 18 * quick_pow(pmag, 2) * f7 - 18 * quick_pow(ppmag, 2) * f7) +
                 5 * x *
                     (91 * f1 + 91 * f2 + 103 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      7 * quick_pow(pmag, 2) * f5 - 7 * quick_pow(ppmag, 2) * f5 - 7 * quick_pow(pmag, 2) * f6 -
                      7 * quick_pow(ppmag, 2) * f6 + 14 * quick_pow(pmag, 2) * f7 - 14 * quick_pow(ppmag, 2) * f7) +
                 693 * quick_pow(x, 5) *
                     (13 * f1 + 13 * f2 + 20 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 - quick_pow(pmag, 2) * f5 -
                      quick_pow(ppmag, 2) * f5 - quick_pow(pmag, 2) * f6 - quick_pow(ppmag, 2) * f6 +
                      2 * quick_pow(pmag, 2) * f7 - 2 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 7 && s1.l == 7 && s1.s == 0 && s1.j == 7)
    {
        return (ppi * x * (-35 + 315 * quick_pow(x, 2) - 693 * quick_pow(x, 4) + 429 * quick_pow(x, 6)) *
                (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                 quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                 quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                 2 * quick_pow(ppmag, 2) * f7)) /
               8.;
    }
    else if (s2.l == 7 && s1.l == 7 && s1.s == 1 && s1.j == 7)
    {
        return (ppi *
                (1287 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) * f4 +
                 429 * pmag * ppmag * quick_pow(x, 8) * (f3 + 7 * f5 - 7 * f6) -
                 924 * pmag * ppmag * quick_pow(x, 6) * (f3 + 5 * f5 - 5 * f6) +
                 630 * pmag * ppmag * quick_pow(x, 4) * (f3 + 3 * f5 - 3 * f6) -
                 140 * pmag * ppmag * quick_pow(x, 2) * (f3 + f5 - f6) + 5 * pmag * ppmag * (f3 - f5 + f6) +
                 1260 * quick_pow(x, 3) *
                     (f1 + f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 + quick_pow(pmag, 2) * f5 +
                      quick_pow(ppmag, 2) * f5 + quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 -
                      2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7) +
                 132 * quick_pow(x, 7) *
                     (13 * f1 + 13 * f2 - 27 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      13 * quick_pow(pmag, 2) * f5 + 13 * quick_pow(ppmag, 2) * f5 + 13 * quick_pow(pmag, 2) * f6 +
                      13 * quick_pow(ppmag, 2) * f6 - 26 * quick_pow(pmag, 2) * f7 + 26 * quick_pow(ppmag, 2) * f7) -
                 126 * quick_pow(x, 5) *
                     (22 * f1 + 22 * f2 - 27 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      22 * quick_pow(pmag, 2) * f5 + 22 * quick_pow(ppmag, 2) * f5 + 22 * quick_pow(pmag, 2) * f6 +
                      22 * quick_pow(ppmag, 2) * f6 - 44 * quick_pow(pmag, 2) * f7 + 44 * quick_pow(ppmag, 2) * f7) -
                 5 * x *
                     (28 * f1 + 28 * f2 - 27 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      28 * quick_pow(pmag, 2) * f5 + 28 * quick_pow(ppmag, 2) * f5 + 28 * quick_pow(pmag, 2) * f6 +
                      28 * quick_pow(ppmag, 2) * f6 - 56 * quick_pow(pmag, 2) * f7 + 56 * quick_pow(ppmag, 2) * f7))) /
               32.;
    }
    else if (s2.l == 6 && s1.l == 6 && s1.s == 1 && s1.j == 7)
    {
        return (ppi *
                (15 * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) * f1 +
                 15 * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) * f2 +
                 900 * pmag * ppmag * x * f3 - 6300 * pmag * ppmag * quick_pow(x, 3) * f3 +
                 11340 * pmag * ppmag * quick_pow(x, 5) * f3 - 5940 * pmag * ppmag * quick_pow(x, 7) * f3 -
                 65 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 1370 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 -
                 5040 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 +
                 6342 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 -
                 2607 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 - 5 * quick_pow(pmag, 2) * f5 -
                 5 * quick_pow(ppmag, 2) * f5 - 70 * pmag * ppmag * x * f5 +
                 105 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 + 105 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 +
                 630 * pmag * ppmag * quick_pow(x, 3) * f5 - 315 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 -
                 315 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 - 1386 * pmag * ppmag * quick_pow(x, 5) * f5 +
                 231 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 + 231 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 +
                 858 * pmag * ppmag * quick_pow(x, 7) * f5 - 5 * quick_pow(pmag, 2) * f6 -
                 5 * quick_pow(ppmag, 2) * f6 + 70 * pmag * ppmag * x * f6 +
                 105 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 + 105 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 -
                 630 * pmag * ppmag * quick_pow(x, 3) * f6 - 315 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 -
                 315 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 + 1386 * pmag * ppmag * quick_pow(x, 5) * f6 +
                 231 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 + 231 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 -
                 858 * pmag * ppmag * quick_pow(x, 7) * f6 + 10 * quick_pow(pmag, 2) * f7 -
                 10 * quick_pow(ppmag, 2) * f7 - 210 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 +
                 210 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 + 630 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 -
                 630 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 - 462 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 +
                 462 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7)) /
               120.;
    }
    else if (s2.l == 6 && s1.l == 8 && s1.s == 1 && s1.j == 7)
    {
        return (sqrt(3.5) * ppi *
                (16 * pmag * ppmag * x * (-35 + 315 * quick_pow(x, 2) - 693 * quick_pow(x, 4) + 429 * quick_pow(x, 6)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) *
                     (quick_pow(ppmag, 2) *
                          (5 - 140 * quick_pow(x, 2) + 630 * quick_pow(x, 4) - 924 * quick_pow(x, 6) +
                           429 * quick_pow(x, 8)) *
                          f4 +
                      8 * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) *
                          (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     (f5 + f6 + 2 * f7))) /
               120.;
    }
    else if (s2.l == 8 && s1.l == 6 && s1.s == 1 && s1.j == 7)
    {
        return (sqrt(3.5) * ppi *
                (16 * pmag * ppmag * x * (-35 + 315 * quick_pow(x, 2) - 693 * quick_pow(x, 4) + 429 * quick_pow(x, 6)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * (quick_pow(ppmag, 2) *
                                           (5 - 140 * quick_pow(x, 2) + 630 * quick_pow(x, 4) - 924 * quick_pow(x, 6) +
                                            429 * quick_pow(x, 8)) *
                                           f4 +
                                       (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                                        6435 * quick_pow(x, 8)) *
                                           (f5 + f6 - 2 * f7)) +
                 8 * quick_pow(ppmag, 2) *
                     (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) *
                     (f5 + f6 + 2 * f7))) /
               120.;
    }
    else if (s2.l == 8 && s1.l == 8 && s1.s == 1 && s1.j == 7)
    {
        return (ppi *
                (15 *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     f1 +
                 15 *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     f2 +
                 9450 * pmag * ppmag * x * f3 - 113400 * pmag * ppmag * quick_pow(x, 3) * f3 +
                 374220 * pmag * ppmag * quick_pow(x, 5) * f3 - 463320 * pmag * ppmag * quick_pow(x, 7) * f3 +
                 193050 * pmag * ppmag * quick_pow(x, 9) * f3 + 595 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 21385 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                 131670 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 -
                 297066 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 +
                 282711 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 -
                 96525 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) * f4 -
                 35 * quick_pow(pmag, 2) * f5 - 35 * quick_pow(ppmag, 2) * f5 + 560 * pmag * ppmag * x * f5 +
                 1260 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 + 1260 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 -
                 5040 * pmag * ppmag * quick_pow(x, 3) * f5 - 6930 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 -
                 6930 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 + 11088 * pmag * ppmag * quick_pow(x, 5) * f5 +
                 12012 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 +
                 12012 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 - 6864 * pmag * ppmag * quick_pow(x, 7) * f5 -
                 6435 * quick_pow(pmag, 2) * quick_pow(x, 8) * f5 - 6435 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f5 -
                 35 * quick_pow(pmag, 2) * f6 - 35 * quick_pow(ppmag, 2) * f6 - 560 * pmag * ppmag * x * f6 +
                 1260 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 + 1260 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 +
                 5040 * pmag * ppmag * quick_pow(x, 3) * f6 - 6930 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 -
                 6930 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 - 11088 * pmag * ppmag * quick_pow(x, 5) * f6 +
                 12012 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 +
                 12012 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 + 6864 * pmag * ppmag * quick_pow(x, 7) * f6 -
                 6435 * quick_pow(pmag, 2) * quick_pow(x, 8) * f6 - 6435 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f6 +
                 70 * quick_pow(pmag, 2) * f7 - 70 * quick_pow(ppmag, 2) * f7 -
                 2520 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 + 2520 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 +
                 13860 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 -
                 13860 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 -
                 24024 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 +
                 24024 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7 +
                 12870 * quick_pow(pmag, 2) * quick_pow(x, 8) * f7 -
                 12870 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f7)) /
               960.;
    }
    else if (s2.l == 8 && s1.l == 8 && s1.s == 0 && s1.j == 8)
    {
        return (ppi *
                (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                 6435 * quick_pow(x, 8)) *
                (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                 quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                 quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                 2 * quick_pow(ppmag, 2) * f7)) /
               64.;
    }
    else if (s2.l == 8 && s1.l == 8 && s1.s == 1 && s1.j == 8)
    {
        return (ppi *
                ((35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                  6435 * quick_pow(x, 8)) *
                     f1 +
                 (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                  6435 * quick_pow(x, 8)) *
                     f2 +
                 70 * pmag * ppmag * x * f3 - 840 * pmag * ppmag * quick_pow(x, 3) * f3 +
                 2772 * pmag * ppmag * quick_pow(x, 5) * f3 - 3432 * pmag * ppmag * quick_pow(x, 7) * f3 +
                 1430 * pmag * ppmag * quick_pow(x, 9) * f3 - 35 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 1225 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 -
                 7350 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 +
                 16170 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 -
                 15015 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 +
                 5005 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) * f4 +
                 35 * quick_pow(pmag, 2) * f5 + 35 * quick_pow(ppmag, 2) * f5 -
                 1260 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 - 1260 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 -
                 1680 * pmag * ppmag * quick_pow(x, 3) * f5 + 6930 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 +
                 6930 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 + 11088 * pmag * ppmag * quick_pow(x, 5) * f5 -
                 12012 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 -
                 12012 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 - 20592 * pmag * ppmag * quick_pow(x, 7) * f5 +
                 6435 * quick_pow(pmag, 2) * quick_pow(x, 8) * f5 + 6435 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f5 +
                 11440 * pmag * ppmag * quick_pow(x, 9) * f5 + 35 * quick_pow(pmag, 2) * f6 +
                 35 * quick_pow(ppmag, 2) * f6 - 1260 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 -
                 1260 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 + 1680 * pmag * ppmag * quick_pow(x, 3) * f6 +
                 6930 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 + 6930 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 -
                 11088 * pmag * ppmag * quick_pow(x, 5) * f6 - 12012 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 -
                 12012 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 + 20592 * pmag * ppmag * quick_pow(x, 7) * f6 +
                 6435 * quick_pow(pmag, 2) * quick_pow(x, 8) * f6 + 6435 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f6 -
                 11440 * pmag * ppmag * quick_pow(x, 9) * f6 - 70 * quick_pow(pmag, 2) * f7 +
                 70 * quick_pow(ppmag, 2) * f7 + 2520 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 -
                 2520 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 - 13860 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 +
                 13860 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 +
                 24024 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 -
                 24024 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7 -
                 12870 * quick_pow(pmag, 2) * quick_pow(x, 8) * f7 +
                 12870 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f7)) /
               64.;
    }
    else if (s2.l == 7 && s1.l == 7 && s1.s == 1 && s1.j == 8)
    {
        return -0.001838235294117647 *
               (ppi *
                (22737 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) * f4 +
                 35 * pmag * ppmag * (17 * f3 - f5 + f6) -
                 140 * pmag * ppmag * quick_pow(x, 2) * (119 * f3 - 9 * f5 + 9 * f6) +
                 630 * pmag * ppmag * quick_pow(x, 4) * (119 * f3 + 11 * (-f5 + f6)) -
                 924 * pmag * ppmag * quick_pow(x, 6) * (119 * f3 + 13 * (-f5 + f6)) +
                 429 * pmag * ppmag * quick_pow(x, 8) * (119 * f3 + 15 * (-f5 + f6)) +
                 35 * x *
                     (68 * f1 + 68 * f2 + 59 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      4 * quick_pow(pmag, 2) * f5 + 4 * quick_pow(ppmag, 2) * f5 + 4 * quick_pow(pmag, 2) * f6 +
                      4 * quick_pow(ppmag, 2) * f6 - 8 * quick_pow(pmag, 2) * f7 + 8 * quick_pow(ppmag, 2) * f7) -
                 140 * quick_pow(x, 3) *
                     (153 * f1 + 153 * f2 + 143 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      9 * quick_pow(pmag, 2) * f5 + 9 * quick_pow(ppmag, 2) * f5 + 9 * quick_pow(pmag, 2) * f6 +
                      9 * quick_pow(ppmag, 2) * f6 - 18 * quick_pow(pmag, 2) * f7 + 18 * quick_pow(ppmag, 2) * f7) -
                 132 * quick_pow(x, 7) *
                     (221 * f1 + 221 * f2 + 461 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      13 * quick_pow(pmag, 2) * f5 + 13 * quick_pow(ppmag, 2) * f5 + 13 * quick_pow(pmag, 2) * f6 +
                      13 * quick_pow(ppmag, 2) * f6 - 26 * quick_pow(pmag, 2) * f7 + 26 * quick_pow(ppmag, 2) * f7) +
                 126 * quick_pow(x, 5) *
                     (374 * f1 + 374 * f2 + 445 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      22 * quick_pow(pmag, 2) * f5 + 22 * quick_pow(ppmag, 2) * f5 + 22 * quick_pow(pmag, 2) * f6 +
                      22 * quick_pow(ppmag, 2) * f6 - 44 * quick_pow(pmag, 2) * f7 + 44 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 7 && s1.l == 9 && s1.s == 1 && s1.j == 8)
    {
        return (3 * ppi *
                (2 * pmag * ppmag *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) *
                          (35 - 420 * quick_pow(x, 2) + 1386 * quick_pow(x, 4) - 1716 * quick_pow(x, 6) +
                           715 * quick_pow(x, 8)) *
                          f4 +
                      8 * (-35 + 315 * quick_pow(x, 2) - 693 * quick_pow(x, 4) + 429 * quick_pow(x, 6)) *
                          (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * x *
                     (315 - 4620 * quick_pow(x, 2) + 18018 * quick_pow(x, 4) - 25740 * quick_pow(x, 6) +
                      12155 * quick_pow(x, 8)) *
                     (f5 + f6 + 2 * f7))) /
               (136. * sqrt(2));
    }
    else if (s2.l == 9 && s1.l == 7 && s1.s == 1 && s1.j == 8)
    {
        return (3 * ppi *
                (2 * pmag * ppmag *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) *
                          (35 - 420 * quick_pow(x, 2) + 1386 * quick_pow(x, 4) - 1716 * quick_pow(x, 6) +
                           715 * quick_pow(x, 8)) *
                          f4 +
                      (315 - 4620 * quick_pow(x, 2) + 18018 * quick_pow(x, 4) - 25740 * quick_pow(x, 6) +
                       12155 * quick_pow(x, 8)) *
                          (f5 + f6 - 2 * f7)) +
                 8 * quick_pow(ppmag, 2) * x *
                     (-35 + 315 * quick_pow(x, 2) - 693 * quick_pow(x, 4) + 429 * quick_pow(x, 6)) *
                     (f5 + f6 + 2 * f7))) /
               (136. * sqrt(2));
    }
    else if (s2.l == 9 && s1.l == 9 && s1.s == 1 && s1.j == 8)
    {
        return -0.0009191176470588235 *
               (ppi *
                (-413270 * pmag * ppmag * quick_pow(x, 10) * f3 +
                 206635 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) * f4 -
                 630 * pmag * ppmag * quick_pow(x, 2) * (85 * f3 + 4 * f5 - 4 * f6) +
                 4620 * pmag * ppmag * quick_pow(x, 4) * (85 * f3 + 3 * f5 - 3 * f6) -
                 12012 * pmag * ppmag * quick_pow(x, 6) * (85 * f3 + 2 * f5 - 2 * f6) +
                 70 * pmag * ppmag * (17 * f3 + f5 - f6) +
                 12870 * pmag * ppmag * quick_pow(x, 8) * (85 * f3 + f5 - f6) +
                 105 * quick_pow(x, 3) *
                     (748 * f1 + 748 * f2 + 863 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      44 * quick_pow(pmag, 2) * f5 - 44 * quick_pow(ppmag, 2) * f5 - 44 * quick_pow(pmag, 2) * f6 -
                      44 * quick_pow(ppmag, 2) * f6 + 88 * quick_pow(pmag, 2) * f7 - 88 * quick_pow(ppmag, 2) * f7) -
                 462 * quick_pow(x, 5) *
                     (663 * f1 + 663 * f2 + 881 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      39 * quick_pow(pmag, 2) * f5 - 39 * quick_pow(ppmag, 2) * f5 - 39 * quick_pow(pmag, 2) * f6 -
                      39 * quick_pow(ppmag, 2) * f6 + 78 * quick_pow(pmag, 2) * f7 - 78 * quick_pow(ppmag, 2) * f7) +
                 858 * quick_pow(x, 7) *
                     (510 * f1 + 510 * f2 + 899 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      30 * quick_pow(pmag, 2) * f5 - 30 * quick_pow(ppmag, 2) * f5 - 30 * quick_pow(pmag, 2) * f6 -
                      30 * quick_pow(ppmag, 2) * f6 + 60 * quick_pow(pmag, 2) * f7 - 60 * quick_pow(ppmag, 2) * f7) -
                 715 * quick_pow(x, 9) *
                     (289 * f1 + 289 * f2 + 917 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      17 * quick_pow(pmag, 2) * f5 - 17 * quick_pow(ppmag, 2) * f5 - 17 * quick_pow(pmag, 2) * f6 -
                      17 * quick_pow(ppmag, 2) * f6 + 34 * quick_pow(pmag, 2) * f7 - 34 * quick_pow(ppmag, 2) * f7) -
                 35 * x *
                     (153 * f1 + 153 * f2 + 169 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      9 * quick_pow(pmag, 2) * f5 - 9 * quick_pow(ppmag, 2) * f5 - 9 * quick_pow(pmag, 2) * f6 -
                      9 * quick_pow(ppmag, 2) * f6 + 18 * quick_pow(pmag, 2) * f7 - 18 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 9 && s1.l == 9 && s1.s == 0 && s1.j == 9)
    {
        return (ppi * x *
                (315 - 4620 * quick_pow(x, 2) + 18018 * quick_pow(x, 4) - 25740 * quick_pow(x, 6) +
                 12155 * quick_pow(x, 8)) *
                (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                 quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                 quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                 2 * quick_pow(ppmag, 2) * f7)) /
               64.;
    }
    else if (s2.l == 9 && s1.l == 9 && s1.s == 1 && s1.j == 9)
    {
        return (ppi *
                (9724 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) * f4 +
                 2431 * pmag * ppmag * quick_pow(x, 10) * (f3 + 9 * f5 - 9 * f6) -
                 6435 * pmag * ppmag * quick_pow(x, 8) * (f3 + 7 * f5 - 7 * f6) +
                 6006 * pmag * ppmag * quick_pow(x, 6) * (f3 + 5 * f5 - 5 * f6) -
                 2310 * pmag * ppmag * quick_pow(x, 4) * (f3 + 3 * f5 - 3 * f6) +
                 315 * pmag * ppmag * quick_pow(x, 2) * (f3 + f5 - f6) - 7 * pmag * ppmag * (f3 - f5 + f6) -
                 4620 * quick_pow(x, 3) *
                     (f1 + f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 + quick_pow(pmag, 2) * f5 +
                      quick_pow(ppmag, 2) * f5 + quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 -
                      2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7) -
                 1716 * quick_pow(x, 7) *
                     (15 * f1 + 15 * f2 - 22 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      15 * quick_pow(pmag, 2) * f5 + 15 * quick_pow(ppmag, 2) * f5 + 15 * quick_pow(pmag, 2) * f6 +
                      15 * quick_pow(ppmag, 2) * f6 - 30 * quick_pow(pmag, 2) * f7 + 30 * quick_pow(ppmag, 2) * f7) +
                 715 * quick_pow(x, 9) *
                     (17 * f1 + 17 * f2 - 44 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      17 * quick_pow(pmag, 2) * f5 + 17 * quick_pow(ppmag, 2) * f5 + 17 * quick_pow(pmag, 2) * f6 +
                      17 * quick_pow(ppmag, 2) * f6 - 34 * quick_pow(pmag, 2) * f7 + 34 * quick_pow(ppmag, 2) * f7) +
                 462 * quick_pow(x, 5) *
                     (39 * f1 + 39 * f2 - 44 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      39 * quick_pow(pmag, 2) * f5 + 39 * quick_pow(ppmag, 2) * f5 + 39 * quick_pow(pmag, 2) * f6 +
                      39 * quick_pow(ppmag, 2) * f6 - 78 * quick_pow(pmag, 2) * f7 + 78 * quick_pow(ppmag, 2) * f7) +
                 7 * x *
                     (45 * f1 + 45 * f2 - 44 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      45 * quick_pow(pmag, 2) * f5 + 45 * quick_pow(ppmag, 2) * f5 + 45 * quick_pow(pmag, 2) * f6 +
                      45 * quick_pow(ppmag, 2) * f6 - 90 * quick_pow(pmag, 2) * f7 + 90 * quick_pow(ppmag, 2) * f7))) /
               64.;
    }
    else if (s2.l == 8 && s1.l == 8 && s1.s == 1 && s1.j == 9)
    {
        return (ppi *
                (19 *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     f1 +
                 19 *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     f2 -
                 10640 * pmag * ppmag * x * f3 + 127680 * pmag * ppmag * quick_pow(x, 3) * f3 -
                 421344 * pmag * ppmag * quick_pow(x, 5) * f3 + 521664 * pmag * ppmag * quick_pow(x, 7) * f3 -
                 217360 * pmag * ppmag * quick_pow(x, 9) * f3 + 595 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 21455 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                 132510 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 -
                 299838 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 +
                 286143 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 -
                 97955 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) * f4 +
                 35 * quick_pow(pmag, 2) * f5 + 35 * quick_pow(ppmag, 2) * f5 + 630 * pmag * ppmag * x * f5 -
                 1260 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 - 1260 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 -
                 9240 * pmag * ppmag * quick_pow(x, 3) * f5 + 6930 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 +
                 6930 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 + 36036 * pmag * ppmag * quick_pow(x, 5) * f5 -
                 12012 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 -
                 12012 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 - 51480 * pmag * ppmag * quick_pow(x, 7) * f5 +
                 6435 * quick_pow(pmag, 2) * quick_pow(x, 8) * f5 + 6435 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f5 +
                 24310 * pmag * ppmag * quick_pow(x, 9) * f5 + 35 * quick_pow(pmag, 2) * f6 +
                 35 * quick_pow(ppmag, 2) * f6 - 630 * pmag * ppmag * x * f6 -
                 1260 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 - 1260 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 +
                 9240 * pmag * ppmag * quick_pow(x, 3) * f6 + 6930 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 +
                 6930 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 - 36036 * pmag * ppmag * quick_pow(x, 5) * f6 -
                 12012 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 -
                 12012 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 + 51480 * pmag * ppmag * quick_pow(x, 7) * f6 +
                 6435 * quick_pow(pmag, 2) * quick_pow(x, 8) * f6 + 6435 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f6 -
                 24310 * pmag * ppmag * quick_pow(x, 9) * f6 - 70 * quick_pow(pmag, 2) * f7 +
                 70 * quick_pow(ppmag, 2) * f7 + 2520 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 -
                 2520 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 - 13860 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 +
                 13860 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 +
                 24024 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 -
                 24024 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7 -
                 12870 * quick_pow(pmag, 2) * quick_pow(x, 8) * f7 +
                 12870 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f7)) /
               1216.;
    }
    else if (s2.l == 8 && s1.l == 10 && s1.s == 1 && s1.j == 9)
    {
        return (3 * sqrt(2.5) * ppi *
                (4 * pmag * ppmag * x *
                     (315 - 4620 * quick_pow(x, 2) + 18018 * quick_pow(x, 4) - 25740 * quick_pow(x, 6) +
                      12155 * quick_pow(x, 8)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * (quick_pow(ppmag, 2) *
                                           (-7 + 315 * quick_pow(x, 2) - 2310 * quick_pow(x, 4) +
                                            6006 * quick_pow(x, 6) - 6435 * quick_pow(x, 8) + 2431 * quick_pow(x, 10)) *
                                           f4 +
                                       2 *
                                           (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) -
                                            12012 * quick_pow(x, 6) + 6435 * quick_pow(x, 8)) *
                                           (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) *
                     (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                      109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                     (f5 + f6 + 2 * f7))) /
               608.;
    }
    else if (s2.l == 10 && s1.l == 8 && s1.s == 1 && s1.j == 9)
    {
        return (3 * sqrt(2.5) * ppi *
                (4 * pmag * ppmag * x *
                     (315 - 4620 * quick_pow(x, 2) + 18018 * quick_pow(x, 4) - 25740 * quick_pow(x, 6) +
                      12155 * quick_pow(x, 8)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * (quick_pow(ppmag, 2) *
                                           (-7 + 315 * quick_pow(x, 2) - 2310 * quick_pow(x, 4) +
                                            6006 * quick_pow(x, 6) - 6435 * quick_pow(x, 8) + 2431 * quick_pow(x, 10)) *
                                           f4 +
                                       (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) +
                                        90090 * quick_pow(x, 6) - 109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                                           (f5 + f6 - 2 * f7)) +
                 2 * quick_pow(ppmag, 2) *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     (f5 + f6 + 2 * f7))) /
               608.;
    }
    else if (s2.l == 10 && s1.l == 10 && s1.s == 1 && s1.j == 9)
    {
        return (ppi *
                (19 *
                     (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                      109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                     f1 +
                 19 *
                     (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                      109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                     f2 -
                 26334 * pmag * ppmag * x * f3 + 482790 * pmag * ppmag * quick_pow(x, 3) * f3 -
                 2510508 * pmag * ppmag * quick_pow(x, 5) * f3 + 5379660 * pmag * ppmag * quick_pow(x, 7) * f3 -
                 5080790 * pmag * ppmag * quick_pow(x, 9) * f3 + 1755182 * pmag * ppmag * quick_pow(x, 11) * f3 -
                 1323 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 72702 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 -
                 677985 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 +
                 2390388 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 -
                 3906045 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 +
                 2999854 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) * f4 -
                 877591 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) * f4 +
                 63 * quick_pow(pmag, 2) * f5 + 63 * quick_pow(ppmag, 2) * f5 - 1260 * pmag * ppmag * x * f5 -
                 3465 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 - 3465 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 +
                 18480 * pmag * ppmag * quick_pow(x, 3) * f5 + 30030 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 +
                 30030 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 - 72072 * pmag * ppmag * quick_pow(x, 5) * f5 -
                 90090 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 -
                 90090 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 + 102960 * pmag * ppmag * quick_pow(x, 7) * f5 +
                 109395 * quick_pow(pmag, 2) * quick_pow(x, 8) * f5 +
                 109395 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f5 - 48620 * pmag * ppmag * quick_pow(x, 9) * f5 -
                 46189 * quick_pow(pmag, 2) * quick_pow(x, 10) * f5 -
                 46189 * quick_pow(ppmag, 2) * quick_pow(x, 10) * f5 + 63 * quick_pow(pmag, 2) * f6 +
                 63 * quick_pow(ppmag, 2) * f6 + 1260 * pmag * ppmag * x * f6 -
                 3465 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 - 3465 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 -
                 18480 * pmag * ppmag * quick_pow(x, 3) * f6 + 30030 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 +
                 30030 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 + 72072 * pmag * ppmag * quick_pow(x, 5) * f6 -
                 90090 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 -
                 90090 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 - 102960 * pmag * ppmag * quick_pow(x, 7) * f6 +
                 109395 * quick_pow(pmag, 2) * quick_pow(x, 8) * f6 +
                 109395 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f6 + 48620 * pmag * ppmag * quick_pow(x, 9) * f6 -
                 46189 * quick_pow(pmag, 2) * quick_pow(x, 10) * f6 -
                 46189 * quick_pow(ppmag, 2) * quick_pow(x, 10) * f6 - 126 * quick_pow(pmag, 2) * f7 +
                 126 * quick_pow(ppmag, 2) * f7 + 6930 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 -
                 6930 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 - 60060 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 +
                 60060 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 +
                 180180 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 -
                 180180 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7 -
                 218790 * quick_pow(pmag, 2) * quick_pow(x, 8) * f7 +
                 218790 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f7 +
                 92378 * quick_pow(pmag, 2) * quick_pow(x, 10) * f7 -
                 92378 * quick_pow(ppmag, 2) * quick_pow(x, 10) * f7)) /
               2432.;
    }
    else if (s2.l == 10 && s1.l == 10 && s1.s == 0 && s1.j == 10)
    {
        return (ppi *
                (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                 109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                 quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                 quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                 2 * quick_pow(ppmag, 2) * f7)) /
               128.;
    }
    else if (s2.l == 10 && s1.l == 10 && s1.s == 1 && s1.j == 10)
    {
        return (ppi *
                ((-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                  109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                     f1 +
                 (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                  109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                     f2 -
                 126 * pmag * ppmag * x * f3 + 2310 * pmag * ppmag * quick_pow(x, 3) * f3 -
                 12012 * pmag * ppmag * quick_pow(x, 5) * f3 + 25740 * pmag * ppmag * quick_pow(x, 7) * f3 -
                 24310 * pmag * ppmag * quick_pow(x, 9) * f3 + 8398 * pmag * ppmag * quick_pow(x, 11) * f3 +
                 63 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 3402 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                 31185 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 -
                 108108 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 +
                 173745 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 -
                 131274 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) * f4 +
                 37791 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) * f4 -
                 63 * quick_pow(pmag, 2) * f5 - 63 * quick_pow(ppmag, 2) * f5 +
                 3465 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 + 3465 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 +
                 4620 * pmag * ppmag * quick_pow(x, 3) * f5 - 30030 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 -
                 30030 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 - 48048 * pmag * ppmag * quick_pow(x, 5) * f5 +
                 90090 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 +
                 90090 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 + 154440 * pmag * ppmag * quick_pow(x, 7) * f5 -
                 109395 * quick_pow(pmag, 2) * quick_pow(x, 8) * f5 -
                 109395 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f5 - 194480 * pmag * ppmag * quick_pow(x, 9) * f5 +
                 46189 * quick_pow(pmag, 2) * quick_pow(x, 10) * f5 +
                 46189 * quick_pow(ppmag, 2) * quick_pow(x, 10) * f5 + 83980 * pmag * ppmag * quick_pow(x, 11) * f5 -
                 63 * quick_pow(pmag, 2) * f6 - 63 * quick_pow(ppmag, 2) * f6 +
                 3465 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 + 3465 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 -
                 4620 * pmag * ppmag * quick_pow(x, 3) * f6 - 30030 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 -
                 30030 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 + 48048 * pmag * ppmag * quick_pow(x, 5) * f6 +
                 90090 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 +
                 90090 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 - 154440 * pmag * ppmag * quick_pow(x, 7) * f6 -
                 109395 * quick_pow(pmag, 2) * quick_pow(x, 8) * f6 -
                 109395 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f6 + 194480 * pmag * ppmag * quick_pow(x, 9) * f6 +
                 46189 * quick_pow(pmag, 2) * quick_pow(x, 10) * f6 +
                 46189 * quick_pow(ppmag, 2) * quick_pow(x, 10) * f6 - 83980 * pmag * ppmag * quick_pow(x, 11) * f6 +
                 126 * quick_pow(pmag, 2) * f7 - 126 * quick_pow(ppmag, 2) * f7 -
                 6930 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 + 6930 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 +
                 60060 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 -
                 60060 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 -
                 180180 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 +
                 180180 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7 +
                 218790 * quick_pow(pmag, 2) * quick_pow(x, 8) * f7 -
                 218790 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f7 -
                 92378 * quick_pow(pmag, 2) * quick_pow(x, 10) * f7 +
                 92378 * quick_pow(ppmag, 2) * quick_pow(x, 10) * f7)) /
               128.;
    }
    else if (s2.l == 9 && s1.l == 9 && s1.s == 1 && s1.j == 10)
    {
        return -0.000744047619047619 *
               (ppi *
                (209066 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) * f4 -
                 63 * pmag * ppmag * (21 * f3 - f5 + f6) +
                 18018 * pmag * ppmag * quick_pow(x, 6) * (63 * f3 - 5 * f5 + 5 * f6) +
                 315 * pmag * ppmag * quick_pow(x, 2) * (189 * f3 + 11 * (-f5 + f6)) -
                 2310 * pmag * ppmag * quick_pow(x, 4) * (189 * f3 + 13 * (-f5 + f6)) -
                 6435 * pmag * ppmag * quick_pow(x, 8) * (189 * f3 + 17 * (-f5 + f6)) +
                 2431 * pmag * ppmag * quick_pow(x, 10) * (189 * f3 + 19 * (-f5 + f6)) -
                 63 * x *
                     (105 * f1 + 105 * f2 + 94 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      5 * quick_pow(pmag, 2) * f5 + 5 * quick_pow(ppmag, 2) * f5 + 5 * quick_pow(pmag, 2) * f6 +
                      5 * quick_pow(ppmag, 2) * f6 - 10 * quick_pow(pmag, 2) * f7 + 10 * quick_pow(ppmag, 2) * f7) +
                 5148 * quick_pow(x, 7) *
                     (105 * f1 + 105 * f2 + 151 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      5 * quick_pow(pmag, 2) * f5 + 5 * quick_pow(ppmag, 2) * f5 + 5 * quick_pow(pmag, 2) * f6 +
                      5 * quick_pow(ppmag, 2) * f6 - 10 * quick_pow(pmag, 2) * f7 + 10 * quick_pow(ppmag, 2) * f7) -
                 715 * quick_pow(x, 9) *
                     (357 * f1 + 357 * f2 + 926 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      17 * quick_pow(pmag, 2) * f5 + 17 * quick_pow(ppmag, 2) * f5 + 17 * quick_pow(pmag, 2) * f6 +
                      17 * quick_pow(ppmag, 2) * f6 - 34 * quick_pow(pmag, 2) * f7 + 34 * quick_pow(ppmag, 2) * f7) +
                 210 * quick_pow(x, 3) *
                     (462 * f1 + 462 * f2 + 433 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      22 * quick_pow(pmag, 2) * f5 + 22 * quick_pow(ppmag, 2) * f5 + 22 * quick_pow(pmag, 2) * f6 +
                      22 * quick_pow(ppmag, 2) * f6 - 44 * quick_pow(pmag, 2) * f7 + 44 * quick_pow(ppmag, 2) * f7) -
                 462 * quick_pow(x, 5) *
                     (819 * f1 + 819 * f2 + 886 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      39 * quick_pow(pmag, 2) * f5 + 39 * quick_pow(ppmag, 2) * f5 + 39 * quick_pow(pmag, 2) * f6 +
                      39 * quick_pow(ppmag, 2) * f6 - 78 * quick_pow(pmag, 2) * f7 + 78 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 9 && s1.l == 11 && s1.s == 1 && s1.j == 10)
    {
        return (sqrt(27.5) * ppi *
                (2 * pmag * ppmag *
                     (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                      109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) *
                          (-63 + 1155 * quick_pow(x, 2) - 6006 * quick_pow(x, 4) + 12870 * quick_pow(x, 6) -
                           12155 * quick_pow(x, 8) + 4199 * quick_pow(x, 10)) *
                          f4 +
                      2 *
                          (315 - 4620 * quick_pow(x, 2) + 18018 * quick_pow(x, 4) - 25740 * quick_pow(x, 6) +
                           12155 * quick_pow(x, 8)) *
                          (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * x *
                     (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                      230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) *
                     (f5 + f6 + 2 * f7))) /
               672.;
    }
    else if (s2.l == 11 && s1.l == 9 && s1.s == 1 && s1.j == 10)
    {
        return (sqrt(27.5) * ppi *
                (2 * pmag * ppmag *
                     (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                      109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) *
                          (-63 + 1155 * quick_pow(x, 2) - 6006 * quick_pow(x, 4) + 12870 * quick_pow(x, 6) -
                           12155 * quick_pow(x, 8) + 4199 * quick_pow(x, 10)) *
                          f4 +
                      (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                       230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) *
                          (f5 + f6 - 2 * f7)) +
                 2 * quick_pow(ppmag, 2) * x *
                     (315 - 4620 * quick_pow(x, 2) + 18018 * quick_pow(x, 4) - 25740 * quick_pow(x, 6) +
                      12155 * quick_pow(x, 8)) *
                     (f5 + f6 + 2 * f7))) /
               672.;
    }
    else if (s2.l == 11 && s1.l == 11 && s1.s == 1 && s1.j == 10)
    {
        return -0.0003720238095238095 *
               (ppi *
                (-3703518 * pmag * ppmag * quick_pow(x, 12) * f3 +
                 1851759 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 13) * f4 +
                 1386 * pmag * ppmag * quick_pow(x, 2) * (126 * f3 + 5 * f5 - 5 * f6) -
                 30030 * pmag * ppmag * quick_pow(x, 4) * (63 * f3 + 2 * f5 - 2 * f6) -
                 126 * pmag * ppmag * (21 * f3 + f5 - f6) +
                 180180 * pmag * ppmag * quick_pow(x, 6) * (42 * f3 + f5 - f6) -
                 218790 * pmag * ppmag * quick_pow(x, 8) * (63 * f3 + f5 - f6) +
                 92378 * pmag * ppmag * quick_pow(x, 10) * (126 * f3 + f5 - f6) -
                 231 * quick_pow(x, 3) *
                     (1365 * f1 + 1365 * f2 + 1528 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      65 * quick_pow(pmag, 2) * f5 - 65 * quick_pow(ppmag, 2) * f5 - 65 * quick_pow(pmag, 2) * f6 -
                      65 * quick_pow(ppmag, 2) * f6 + 130 * quick_pow(pmag, 2) * f7 - 130 * quick_pow(ppmag, 2) * f7) -
                 4199 * quick_pow(x, 11) *
                     (441 * f1 + 441 * f2 + 1616 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      21 * quick_pow(pmag, 2) * f5 - 21 * quick_pow(ppmag, 2) * f5 - 21 * quick_pow(pmag, 2) * f6 -
                      21 * quick_pow(ppmag, 2) * f6 + 42 * quick_pow(pmag, 2) * f7 - 42 * quick_pow(ppmag, 2) * f7) +
                 12155 * quick_pow(x, 9) *
                     (399 * f1 + 399 * f2 + 797 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      19 * quick_pow(pmag, 2) * f5 - 19 * quick_pow(ppmag, 2) * f5 - 19 * quick_pow(pmag, 2) * f6 -
                      19 * quick_pow(ppmag, 2) * f6 + 38 * quick_pow(pmag, 2) * f7 - 38 * quick_pow(ppmag, 2) * f7) -
                 12870 * quick_pow(x, 7) *
                     (357 * f1 + 357 * f2 + 524 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      17 * quick_pow(pmag, 2) * f5 - 17 * quick_pow(ppmag, 2) * f5 - 17 * quick_pow(pmag, 2) * f6 -
                      17 * quick_pow(ppmag, 2) * f6 + 34 * quick_pow(pmag, 2) * f7 - 34 * quick_pow(ppmag, 2) * f7) +
                 63 * x *
                     (231 * f1 + 231 * f2 + 251 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      11 * quick_pow(pmag, 2) * f5 - 11 * quick_pow(ppmag, 2) * f5 - 11 * quick_pow(pmag, 2) * f6 -
                      11 * quick_pow(ppmag, 2) * f6 + 22 * quick_pow(pmag, 2) * f7 - 22 * quick_pow(ppmag, 2) * f7) +
                 15015 * quick_pow(x, 5) *
                     (126 * f1 + 126 * f2 + 155 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      6 * quick_pow(pmag, 2) * f5 - 6 * quick_pow(ppmag, 2) * f5 - 6 * quick_pow(pmag, 2) * f6 -
                      6 * quick_pow(ppmag, 2) * f6 + 12 * quick_pow(pmag, 2) * f7 - 12 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 11 && s1.l == 11 && s1.s == 0 && s1.j == 11)
    {
        return (ppi * x *
                (f1 - 3 * f2 - f5 * quick_pow(pmag, 2) - f6 * quick_pow(pmag, 2) + 2 * f7 * quick_pow(pmag, 2) -
                 f5 * quick_pow(ppmag, 2) - f6 * quick_pow(ppmag, 2) - 2 * f7 * quick_pow(ppmag, 2) -
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) - 2 * f5 * pmag * ppmag * x + 2 * f6 * pmag * ppmag * x +
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2)) *
                (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                 230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10))) /
               128.;
    }
    else if (s2.l == 11 && s1.l == 11 && s1.s == 1 && s1.j == 11)
    {
        return (ppi * (21 * f6 * pmag * ppmag - 1386 * f1 * x - 1386 * f2 * x - 1386 * f6 * quick_pow(pmag, 2) * x +
                       2772 * f7 * quick_pow(pmag, 2) * x - 1386 * f6 * quick_pow(ppmag, 2) * x -
                       2772 * f7 * quick_pow(ppmag, 2) * x + 1365 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * x +
                       1386 * f6 * pmag * ppmag * quick_pow(x, 2) + 30030 * f1 * quick_pow(x, 3) +
                       30030 * f2 * quick_pow(x, 3) + 30030 * f6 * quick_pow(pmag, 2) * quick_pow(x, 3) -
                       60060 * f7 * quick_pow(pmag, 2) * quick_pow(x, 3) +
                       30030 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 3) +
                       60060 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                       30030 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                       45045 * f6 * pmag * ppmag * quick_pow(x, 4) - 180180 * f1 * quick_pow(x, 5) -
                       180180 * f2 * quick_pow(x, 5) - 180180 * f6 * quick_pow(pmag, 2) * quick_pow(x, 5) +
                       360360 * f7 * quick_pow(pmag, 2) * quick_pow(x, 5) -
                       180180 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 5) -
                       360360 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                       195195 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                       300300 * f6 * pmag * ppmag * quick_pow(x, 6) + 437580 * f1 * quick_pow(x, 7) +
                       437580 * f2 * quick_pow(x, 7) + 437580 * f6 * quick_pow(pmag, 2) * quick_pow(x, 7) -
                       875160 * f7 * quick_pow(pmag, 2) * quick_pow(x, 7) +
                       437580 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 7) +
                       875160 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                       557700 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                       765765 * f6 * pmag * ppmag * quick_pow(x, 8) - 461890 * f1 * quick_pow(x, 9) -
                       461890 * f2 * quick_pow(x, 9) - 461890 * f6 * quick_pow(pmag, 2) * quick_pow(x, 9) +
                       923780 * f7 * quick_pow(pmag, 2) * quick_pow(x, 9) -
                       461890 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 9) -
                       923780 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                       790075 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                       831402 * f6 * pmag * ppmag * quick_pow(x, 10) + 176358 * f1 * quick_pow(x, 11) +
                       176358 * f2 * quick_pow(x, 11) + 176358 * f6 * quick_pow(pmag, 2) * quick_pow(x, 11) -
                       352716 * f7 * quick_pow(pmag, 2) * quick_pow(x, 11) +
                       176358 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 11) +
                       352716 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                       545870 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                       323323 * f6 * pmag * ppmag * quick_pow(x, 12) +
                       146965 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 13) +
                       f3 * pmag * ppmag *
                           (21 - 1386 * quick_pow(x, 2) + 15015 * quick_pow(x, 4) - 60060 * quick_pow(x, 6) +
                            109395 * quick_pow(x, 8) - 92378 * quick_pow(x, 10) + 29393 * quick_pow(x, 12)) +
                       f5 * (2 * quick_pow(pmag, 2) * x *
                                 (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                                  230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                             2 * quick_pow(ppmag, 2) * x *
                                 (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                                  230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                             pmag * ppmag *
                                 (-21 - 1386 * quick_pow(x, 2) + 45045 * quick_pow(x, 4) - 300300 * quick_pow(x, 6) +
                                  765765 * quick_pow(x, 8) - 831402 * quick_pow(x, 10) + 323323 * quick_pow(x, 12))))) /
               256.;
    }
    else if (s2.l == 10 && s1.l == 10 && s1.s == 1 && s1.j == 11)
    {
        return (ppi *
                (-63 * f5 * quick_pow(pmag, 2) - 63 * f6 * quick_pow(pmag, 2) + 126 * f7 * quick_pow(pmag, 2) -
                 63 * f5 * quick_pow(ppmag, 2) - 63 * f6 * quick_pow(ppmag, 2) - 126 * f7 * quick_pow(ppmag, 2) -
                 1323 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) + 28980 * f3 * pmag * ppmag * x -
                 1386 * f5 * pmag * ppmag * x + 1386 * f6 * pmag * ppmag * x +
                 3465 * f5 * quick_pow(pmag, 2) * quick_pow(x, 2) + 3465 * f6 * quick_pow(pmag, 2) * quick_pow(x, 2) -
                 6930 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) + 3465 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 3465 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 2) + 6930 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 72828 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 531300 * f3 * pmag * ppmag * quick_pow(x, 3) + 30030 * f5 * pmag * ppmag * quick_pow(x, 3) -
                 30030 * f6 * pmag * ppmag * quick_pow(x, 3) - 30030 * f5 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 30030 * f6 * quick_pow(pmag, 2) * quick_pow(x, 4) + 60060 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 30030 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 30030 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 60060 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 680295 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 2762760 * f3 * pmag * ppmag * quick_pow(x, 5) - 180180 * f5 * pmag * ppmag * quick_pow(x, 5) +
                 180180 * f6 * pmag * ppmag * quick_pow(x, 5) + 90090 * f5 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 90090 * f6 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 180180 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 90090 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 90090 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 180180 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 2402400 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 5920200 * f3 * pmag * ppmag * quick_pow(x, 7) + 437580 * f5 * pmag * ppmag * quick_pow(x, 7) -
                 437580 * f6 * pmag * ppmag * quick_pow(x, 7) - 109395 * f5 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 109395 * f6 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 218790 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 109395 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 109395 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 218790 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 3931785 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 5591300 * f3 * pmag * ppmag * quick_pow(x, 9) - 461890 * f5 * pmag * ppmag * quick_pow(x, 9) +
                 461890 * f6 * pmag * ppmag * quick_pow(x, 9) + 46189 * f5 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 46189 * f6 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 92378 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 46189 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 46189 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 92378 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 3024164 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 1931540 * f3 * pmag * ppmag * quick_pow(x, 11) + 176358 * f5 * pmag * ppmag * quick_pow(x, 11) -
                 176358 * f6 * pmag * ppmag * quick_pow(x, 11) -
                 885989 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 23 * f1 *
                     (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                      109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) +
                 23 * f2 *
                     (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                      109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)))) /
               2944.;
    }
    else if (s2.l == 10 && s1.l == 12 && s1.s == 1 && s1.j == 11)
    {
        return (sqrt(33) * ppi *
                (504 * f7 * quick_pow(pmag, 2) + 462 * f7 * quick_pow(ppmag, 2) +
                 21 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) -
                 27720 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) -
                 36036 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 1386 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 240240 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 450450 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 15015 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 720720 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 2042040 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 60060 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 875160 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 4157010 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 109395 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 369512 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 3879876 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 92378 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 1352078 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 29393 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 f6 * (4 * quick_pow(pmag, 2) *
                           (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                            109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) -
                       8 * pmag * ppmag * x *
                           (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                            230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                       quick_pow(ppmag, 2) *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12))) +
                 f5 * (4 * quick_pow(pmag, 2) *
                           (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                            109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) +
                       8 * pmag * ppmag * x *
                           (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                            230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                       quick_pow(ppmag, 2) *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12))))) /
               2944.;
    }
    else if (s2.l == 12 && s1.l == 10 && s1.s == 1 && s1.j == 11)
    {
        return (sqrt(33) * ppi *
                (-462 * f7 * quick_pow(pmag, 2) - 504 * f7 * quick_pow(ppmag, 2) +
                 21 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) +
                 36036 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) +
                 27720 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 1386 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 450450 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 240240 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 15015 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 2042040 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 720720 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 60060 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 4157010 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 875160 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 109395 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 3879876 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 369512 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 92378 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 1352078 * f7 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 29393 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 f6 * (4 * quick_pow(ppmag, 2) *
                           (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                            109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) -
                       8 * pmag * ppmag * x *
                           (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                            230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                       quick_pow(pmag, 2) *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12))) +
                 f5 * (4 * quick_pow(ppmag, 2) *
                           (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                            109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) +
                       8 * pmag * ppmag * x *
                           (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                            230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                       quick_pow(pmag, 2) *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12))))) /
               2944.;
    }
    else if (s2.l == 12 && s1.l == 12 && s1.s == 1 && s1.j == 11)
    {
        return (ppi *
                (-231 * f5 * quick_pow(pmag, 2) - 231 * f6 * quick_pow(pmag, 2) + 462 * f7 * quick_pow(pmag, 2) -
                 231 * f5 * quick_pow(ppmag, 2) - 231 * f6 * quick_pow(ppmag, 2) - 462 * f7 * quick_pow(ppmag, 2) +
                 5775 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) + 138138 * f3 * pmag * ppmag * x +
                 5544 * f5 * pmag * ppmag * x - 5544 * f6 * pmag * ppmag * x +
                 18018 * f5 * quick_pow(pmag, 2) * quick_pow(x, 2) + 18018 * f6 * quick_pow(pmag, 2) * quick_pow(x, 2) -
                 36036 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) +
                 18018 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 18018 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 36036 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 450219 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 3591588 * f3 * pmag * ppmag * quick_pow(x, 3) - 120120 * f5 * pmag * ppmag * quick_pow(x, 3) +
                 120120 * f6 * pmag * ppmag * quick_pow(x, 3) - 225225 * f5 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 225225 * f6 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 450450 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 225225 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 225225 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 450450 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 5924919 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 26936910 * f3 * pmag * ppmag * quick_pow(x, 5) + 720720 * f5 * pmag * ppmag * quick_pow(x, 5) -
                 720720 * f6 * pmag * ppmag * quick_pow(x, 5) + 1021020 * f5 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 1021020 * f6 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 2042040 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 1021020 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 1021020 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 2042040 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 29984955 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 87224280 * f3 * pmag * ppmag * quick_pow(x, 7) - 1750320 * f5 * pmag * ppmag * quick_pow(x, 7) +
                 1750320 * f6 * pmag * ppmag * quick_pow(x, 7) - 2078505 * f5 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 2078505 * f6 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 4157010 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 2078505 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 2078505 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 4157010 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 73695765 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 138105110 * f3 * pmag * ppmag * quick_pow(x, 9) + 1847560 * f5 * pmag * ppmag * quick_pow(x, 9) -
                 1847560 * f6 * pmag * ppmag * quick_pow(x, 9) + 1939938 * f5 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 1939938 * f6 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 3879876 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 1939938 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 1939938 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 3879876 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 94456505 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 105462084 * f3 * pmag * ppmag * quick_pow(x, 11) - 705432 * f5 * pmag * ppmag * quick_pow(x, 11) +
                 705432 * f6 * pmag * ppmag * quick_pow(x, 11) - 676039 * f5 * quick_pow(pmag, 2) * quick_pow(x, 12) -
                 676039 * f6 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 1352078 * f7 * quick_pow(pmag, 2) * quick_pow(x, 12) -
                 676039 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 676039 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 1352078 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 60814117 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 31097794 * f3 * pmag * ppmag * quick_pow(x, 13) -
                 15548897 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 23 * f1 *
                     (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                      2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                 23 * f2 *
                     (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                      2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)))) /
               11776.;
    }
    else if (s2.l == 12 && s1.l == 12 && s1.s == 0 && s1.j == 12)
    {
        return (ppi *
                (f1 - 3 * f2 - f5 * quick_pow(pmag, 2) - f6 * quick_pow(pmag, 2) + 2 * f7 * quick_pow(pmag, 2) -
                 f5 * quick_pow(ppmag, 2) - f6 * quick_pow(ppmag, 2) - 2 * f7 * quick_pow(ppmag, 2) -
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) - 2 * f5 * pmag * ppmag * x + 2 * f6 * pmag * ppmag * x +
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2)) *
                (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                 2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12))) /
               512.;
    }
    else if (s2.l == 12 && s1.l == 12 && s1.s == 1 && s1.j == 12)
    {
        return (ppi *
                (231 * f5 * quick_pow(pmag, 2) + 231 * f6 * quick_pow(pmag, 2) - 462 * f7 * quick_pow(pmag, 2) +
                 231 * f5 * quick_pow(ppmag, 2) + 231 * f6 * quick_pow(ppmag, 2) + 462 * f7 * quick_pow(ppmag, 2) -
                 231 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) + 462 * f3 * pmag * ppmag * x -
                 18018 * f5 * quick_pow(pmag, 2) * quick_pow(x, 2) - 18018 * f6 * quick_pow(pmag, 2) * quick_pow(x, 2) +
                 36036 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) -
                 18018 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 18018 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 36036 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 17787 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 12012 * f3 * pmag * ppmag * quick_pow(x, 3) - 24024 * f5 * pmag * ppmag * quick_pow(x, 3) +
                 24024 * f6 * pmag * ppmag * quick_pow(x, 3) + 225225 * f5 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 225225 * f6 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 450450 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 225225 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 225225 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 450450 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 231231 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 90090 * f3 * pmag * ppmag * quick_pow(x, 5) + 360360 * f5 * pmag * ppmag * quick_pow(x, 5) -
                 360360 * f6 * pmag * ppmag * quick_pow(x, 5) - 1021020 * f5 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 1021020 * f6 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 2042040 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 1021020 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 1021020 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 2042040 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 1156155 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 291720 * f3 * pmag * ppmag * quick_pow(x, 7) - 1750320 * f5 * pmag * ppmag * quick_pow(x, 7) +
                 1750320 * f6 * pmag * ppmag * quick_pow(x, 7) + 2078505 * f5 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 2078505 * f6 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 4157010 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 2078505 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 2078505 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 4157010 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 2807805 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 461890 * f3 * pmag * ppmag * quick_pow(x, 9) + 3695120 * f5 * pmag * ppmag * quick_pow(x, 9) -
                 3695120 * f6 * pmag * ppmag * quick_pow(x, 9) - 1939938 * f5 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 1939938 * f6 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 3879876 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 1939938 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 1939938 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 3879876 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 3556553 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 352716 * f3 * pmag * ppmag * quick_pow(x, 11) - 3527160 * f5 * pmag * ppmag * quick_pow(x, 11) +
                 3527160 * f6 * pmag * ppmag * quick_pow(x, 11) + 676039 * f5 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 676039 * f6 * quick_pow(pmag, 2) * quick_pow(x, 12) -
                 1352078 * f7 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 676039 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 676039 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 1352078 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 2263261 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 104006 * f3 * pmag * ppmag * quick_pow(x, 13) + 1248072 * f5 * pmag * ppmag * quick_pow(x, 13) -
                 1248072 * f6 * pmag * ppmag * quick_pow(x, 13) +
                 572033 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 f1 * (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                       2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                 f2 * (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                       2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)))) /
               512.;
    }
    else if (s2.l == 11 && s1.l == 11 && s1.s == 1 && s1.j == 12)
    {
        return -0.00015625 *
               (ppi *
                (231 * f6 * pmag * ppmag + 34650 * f1 * x + 34650 * f2 * x + 1386 * f6 * quick_pow(pmag, 2) * x -
                 2772 * f7 * quick_pow(pmag, 2) * x + 1386 * f6 * quick_pow(ppmag, 2) * x +
                 2772 * f7 * quick_pow(ppmag, 2) * x + 31647 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * x -
                 18018 * f6 * pmag * ppmag * quick_pow(x, 2) - 750750 * f1 * quick_pow(x, 3) -
                 750750 * f2 * quick_pow(x, 3) - 30030 * f6 * quick_pow(pmag, 2) * quick_pow(x, 3) +
                 60060 * f7 * quick_pow(pmag, 2) * quick_pow(x, 3) -
                 30030 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                 60060 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                 707322 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 3) +
                 225225 * f6 * pmag * ppmag * quick_pow(x, 4) + 4504500 * f1 * quick_pow(x, 5) +
                 4504500 * f2 * quick_pow(x, 5) + 180180 * f6 * quick_pow(pmag, 2) * quick_pow(x, 5) -
                 360360 * f7 * quick_pow(pmag, 2) * quick_pow(x, 5) +
                 180180 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                 360360 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                 4669665 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) -
                 1021020 * f6 * pmag * ppmag * quick_pow(x, 6) - 10939500 * f1 * quick_pow(x, 7) -
                 10939500 * f2 * quick_pow(x, 7) - 437580 * f6 * quick_pow(pmag, 2) * quick_pow(x, 7) +
                 875160 * f7 * quick_pow(pmag, 2) * quick_pow(x, 7) -
                 437580 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                 875160 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                 13547820 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) +
                 2078505 * f6 * pmag * ppmag * quick_pow(x, 8) + 11547250 * f1 * quick_pow(x, 9) +
                 11547250 * f2 * quick_pow(x, 9) + 461890 * f6 * quick_pow(pmag, 2) * quick_pow(x, 9) -
                 923780 * f7 * quick_pow(pmag, 2) * quick_pow(x, 9) +
                 461890 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                 923780 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                 19484465 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) -
                 1939938 * f6 * pmag * ppmag * quick_pow(x, 10) - 4408950 * f1 * quick_pow(x, 11) -
                 4408950 * f2 * quick_pow(x, 11) - 176358 * f6 * quick_pow(pmag, 2) * quick_pow(x, 11) +
                 352716 * f7 * quick_pow(pmag, 2) * quick_pow(x, 11) -
                 176358 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                 352716 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                 13663546 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) +
                 676039 * f6 * pmag * ppmag * quick_pow(x, 12) +
                 3732911 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 13) +
                 275 * f3 * pmag * ppmag *
                     (21 - 1386 * quick_pow(x, 2) + 15015 * quick_pow(x, 4) - 60060 * quick_pow(x, 6) +
                      109395 * quick_pow(x, 8) - 92378 * quick_pow(x, 10) + 29393 * quick_pow(x, 12)) +
                 f5 * (2 * quick_pow(ppmag, 2) * x *
                           (693 - 15015 * quick_pow(x, 2) + 90090 * quick_pow(x, 4) - 218790 * quick_pow(x, 6) +
                            230945 * quick_pow(x, 8) - 88179 * quick_pow(x, 10)) -
                       2 * quick_pow(pmag, 2) * x *
                           (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                            230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                       pmag * ppmag *
                           (-231 + 18018 * quick_pow(x, 2) - 225225 * quick_pow(x, 4) + 1021020 * quick_pow(x, 6) -
                            2078505 * quick_pow(x, 8) + 1939938 * quick_pow(x, 10) - 676039 * quick_pow(x, 12)))));
    }
    else if (s2.l == 11 && s1.l == 13 && s1.s == 1 && s1.j == 12)
    {
        return (sqrt(39) * ppi *
                (4 * f6 * quick_pow(pmag, 2) * x *
                     (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                      230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * x *
                     (231 - 6006 * quick_pow(x, 2) + 45045 * quick_pow(x, 4) - 145860 * quick_pow(x, 6) +
                      230945 * quick_pow(x, 8) - 176358 * quick_pow(x, 10) + 52003 * quick_pow(x, 12)) -
                 2 * f6 * pmag * ppmag *
                     (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                      2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                 f6 * quick_pow(ppmag, 2) * x *
                     (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                      4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) -
                 2 * f7 * x *
                     (4 * quick_pow(pmag, 2) *
                          (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                           230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                      quick_pow(ppmag, 2) *
                          (-3003 + 90090 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 2771340 * quick_pow(x, 6) -
                           4849845 * quick_pow(x, 8) + 4056234 * quick_pow(x, 10) - 1300075 * quick_pow(x, 12))) +
                 f5 * (4 * quick_pow(pmag, 2) * x *
                           (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                            230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                       2 * pmag * ppmag *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                       quick_pow(ppmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12))))) /
               3200.;
    }
    else if (s2.l == 13 && s1.l == 11 && s1.s == 1 && s1.j == 12)
    {
        return (sqrt(39) * ppi *
                (4 * f6 * quick_pow(ppmag, 2) * x *
                     (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                      230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * x *
                     (231 - 6006 * quick_pow(x, 2) + 45045 * quick_pow(x, 4) - 145860 * quick_pow(x, 6) +
                      230945 * quick_pow(x, 8) - 176358 * quick_pow(x, 10) + 52003 * quick_pow(x, 12)) -
                 2 * f6 * pmag * ppmag *
                     (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                      2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                 f6 * quick_pow(pmag, 2) * x *
                     (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                      4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) -
                 2 * f7 * x *
                     (4 * quick_pow(ppmag, 2) *
                          (693 - 15015 * quick_pow(x, 2) + 90090 * quick_pow(x, 4) - 218790 * quick_pow(x, 6) +
                           230945 * quick_pow(x, 8) - 88179 * quick_pow(x, 10)) +
                      quick_pow(pmag, 2) *
                          (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                           4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12))) +
                 f5 * (4 * quick_pow(ppmag, 2) * x *
                           (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                            230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                       2 * pmag * ppmag *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                       quick_pow(pmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12))))) /
               3200.;
    }
    else if (s2.l == 13 && s1.l == 13 && s1.s == 1 && s1.j == 12)
    {
        return (ppi *
                (462 * f6 * pmag * ppmag + 75075 * f1 * x + 75075 * f2 * x - 3003 * f6 * quick_pow(pmag, 2) * x +
                 6006 * f7 * quick_pow(pmag, 2) * x - 3003 * f6 * quick_pow(ppmag, 2) * x -
                 6006 * f7 * quick_pow(ppmag, 2) * x + 80619 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * x -
                 36036 * f6 * pmag * ppmag * quick_pow(x, 2) - 2252250 * f1 * quick_pow(x, 3) -
                 2252250 * f2 * quick_pow(x, 3) + 90090 * f6 * quick_pow(pmag, 2) * quick_pow(x, 3) -
                 180180 * f7 * quick_pow(pmag, 2) * quick_pow(x, 3) +
                 90090 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 3) +
                 180180 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                 2471469 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 3) +
                 450450 * f6 * pmag * ppmag * quick_pow(x, 4) + 19144125 * f1 * quick_pow(x, 5) +
                 19144125 * f2 * quick_pow(x, 5) - 765765 * f6 * quick_pow(pmag, 2) * quick_pow(x, 5) +
                 1531530 * f7 * quick_pow(pmag, 2) * quick_pow(x, 5) -
                 765765 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 5) -
                 1531530 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                 22477455 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) -
                 2042040 * f6 * pmag * ppmag * quick_pow(x, 6) - 69283500 * f1 * quick_pow(x, 7) -
                 69283500 * f2 * quick_pow(x, 7) + 2771340 * f6 * quick_pow(pmag, 2) * quick_pow(x, 7) -
                 5542680 * f7 * quick_pow(pmag, 2) * quick_pow(x, 7) +
                 2771340 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 7) +
                 5542680 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                 91928265 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) +
                 4157010 * f6 * pmag * ppmag * quick_pow(x, 8) + 121246125 * f1 * quick_pow(x, 9) +
                 121246125 * f2 * quick_pow(x, 9) - 4849845 * f6 * quick_pow(pmag, 2) * quick_pow(x, 9) +
                 9699690 * f7 * quick_pow(pmag, 2) * quick_pow(x, 9) -
                 4849845 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 9) -
                 9699690 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                 196072305 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) -
                 3879876 * f6 * pmag * ppmag * quick_pow(x, 10) - 101405850 * f1 * quick_pow(x, 11) -
                 101405850 * f2 * quick_pow(x, 11) + 4056234 * f6 * quick_pow(pmag, 2) * quick_pow(x, 11) -
                 8112468 * f7 * quick_pow(pmag, 2) * quick_pow(x, 11) +
                 4056234 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 11) +
                 8112468 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                 226884567 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) +
                 1352078 * f6 * pmag * ppmag * quick_pow(x, 12) + 32501875 * f1 * quick_pow(x, 13) +
                 32501875 * f2 * quick_pow(x, 13) - 1300075 * f6 * quick_pow(pmag, 2) * quick_pow(x, 13) +
                 2600150 * f7 * quick_pow(pmag, 2) * quick_pow(x, 13) -
                 1300075 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 13) -
                 2600150 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 13) +
                 135155797 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 13) -
                 32501875 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 15) +
                 350 * f3 * pmag * ppmag *
                     (-33 + 3003 * quick_pow(x, 2) - 45045 * quick_pow(x, 4) + 255255 * quick_pow(x, 6) -
                      692835 * quick_pow(x, 8) + 969969 * quick_pow(x, 10) - 676039 * quick_pow(x, 12) +
                      185725 * quick_pow(x, 14)) -
                 f5 * (2 * pmag * ppmag *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                       quick_pow(pmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                       quick_pow(ppmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12))))) /
               12800.;
    }
    else if (s2.l == 13 && s1.l == 13 && s1.s == 0 && s1.j == 13)
    {
        return (ppi * x *
                (f1 - 3 * f2 - f5 * quick_pow(pmag, 2) - f6 * quick_pow(pmag, 2) + 2 * f7 * quick_pow(pmag, 2) -
                 f5 * quick_pow(ppmag, 2) - f6 * quick_pow(ppmag, 2) - 2 * f7 * quick_pow(ppmag, 2) -
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) - 2 * f5 * pmag * ppmag * x + 2 * f6 * pmag * ppmag * x +
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2)) *
                (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                 4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12))) /
               512.;
    }
    else if (s2.l == 13 && s1.l == 13 && s1.s == 1 && s1.j == 13)
    {
        return (ppi *
                (-33 * f6 * pmag * ppmag + 3003 * f1 * x + 3003 * f2 * x + 3003 * f6 * quick_pow(pmag, 2) * x -
                 6006 * f7 * quick_pow(pmag, 2) * x + 3003 * f6 * quick_pow(ppmag, 2) * x +
                 6006 * f7 * quick_pow(ppmag, 2) * x - 2970 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * x -
                 3003 * f6 * pmag * ppmag * quick_pow(x, 2) - 90090 * f1 * quick_pow(x, 3) -
                 90090 * f2 * quick_pow(x, 3) - 90090 * f6 * quick_pow(pmag, 2) * quick_pow(x, 3) +
                 180180 * f7 * quick_pow(pmag, 2) * quick_pow(x, 3) -
                 90090 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                 180180 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 3) +
                 90090 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 3) +
                 135135 * f6 * pmag * ppmag * quick_pow(x, 4) + 765765 * f1 * quick_pow(x, 5) +
                 765765 * f2 * quick_pow(x, 5) + 765765 * f6 * quick_pow(pmag, 2) * quick_pow(x, 5) -
                 1531530 * f7 * quick_pow(pmag, 2) * quick_pow(x, 5) +
                 765765 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                 1531530 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 5) -
                 810810 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) -
                 1276275 * f6 * pmag * ppmag * quick_pow(x, 6) - 2771340 * f1 * quick_pow(x, 7) -
                 2771340 * f2 * quick_pow(x, 7) - 2771340 * f6 * quick_pow(pmag, 2) * quick_pow(x, 7) +
                 5542680 * f7 * quick_pow(pmag, 2) * quick_pow(x, 7) -
                 2771340 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                 5542680 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 7) +
                 3281850 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) +
                 4849845 * f6 * pmag * ppmag * quick_pow(x, 8) + 4849845 * f1 * quick_pow(x, 9) +
                 4849845 * f2 * quick_pow(x, 9) + 4849845 * f6 * quick_pow(pmag, 2) * quick_pow(x, 9) -
                 9699690 * f7 * quick_pow(pmag, 2) * quick_pow(x, 9) +
                 4849845 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                 9699690 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 9) -
                 6928350 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) -
                 8729721 * f6 * pmag * ppmag * quick_pow(x, 10) - 4056234 * f1 * quick_pow(x, 11) -
                 4056234 * f2 * quick_pow(x, 11) - 4056234 * f6 * quick_pow(pmag, 2) * quick_pow(x, 11) +
                 8112468 * f7 * quick_pow(pmag, 2) * quick_pow(x, 11) -
                 4056234 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                 8112468 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 11) +
                 7936110 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) +
                 7436429 * f6 * pmag * ppmag * quick_pow(x, 12) + 1300075 * f1 * quick_pow(x, 13) +
                 1300075 * f2 * quick_pow(x, 13) + 1300075 * f6 * quick_pow(pmag, 2) * quick_pow(x, 13) -
                 2600150 * f7 * quick_pow(pmag, 2) * quick_pow(x, 13) +
                 1300075 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 13) +
                 2600150 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 13) -
                 4680270 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 13) -
                 2414425 * f6 * pmag * ppmag * quick_pow(x, 14) +
                 1114350 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 15) +
                 f3 * pmag * ppmag *
                     (-33 + 3003 * quick_pow(x, 2) - 45045 * quick_pow(x, 4) + 255255 * quick_pow(x, 6) -
                      692835 * quick_pow(x, 8) + 969969 * quick_pow(x, 10) - 676039 * quick_pow(x, 12) +
                      185725 * quick_pow(x, 14)) +
                 f5 * (quick_pow(pmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                       quick_pow(ppmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                       pmag * ppmag *
                           (33 + 3003 * quick_pow(x, 2) - 135135 * quick_pow(x, 4) + 1276275 * quick_pow(x, 6) -
                            4849845 * quick_pow(x, 8) + 8729721 * quick_pow(x, 10) - 7436429 * quick_pow(x, 12) +
                            2414425 * quick_pow(x, 14))))) /
               512.;
    }
    else if (s2.l == 12 && s1.l == 12 && s1.s == 1 && s1.j == 13)
    {
        return (ppi *
                (231 * f5 * quick_pow(pmag, 2) + 231 * f6 * quick_pow(pmag, 2) - 462 * f7 * quick_pow(pmag, 2) +
                 231 * f5 * quick_pow(ppmag, 2) + 231 * f6 * quick_pow(ppmag, 2) + 462 * f7 * quick_pow(ppmag, 2) +
                 5775 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) - 149688 * f3 * pmag * ppmag * x +
                 6006 * f5 * pmag * ppmag * x - 6006 * f6 * pmag * ppmag * x -
                 18018 * f5 * quick_pow(pmag, 2) * quick_pow(x, 2) - 18018 * f6 * quick_pow(pmag, 2) * quick_pow(x, 2) +
                 36036 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) -
                 18018 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 18018 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 36036 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 450681 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 3891888 * f3 * pmag * ppmag * quick_pow(x, 3) - 180180 * f5 * pmag * ppmag * quick_pow(x, 3) +
                 180180 * f6 * pmag * ppmag * quick_pow(x, 3) + 225225 * f5 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 225225 * f6 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 450450 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 225225 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 225225 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 450450 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 5936931 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 29189160 * f3 * pmag * ppmag * quick_pow(x, 5) + 1531530 * f5 * pmag * ppmag * quick_pow(x, 5) -
                 1531530 * f6 * pmag * ppmag * quick_pow(x, 5) - 1021020 * f5 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 1021020 * f6 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 2042040 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 1021020 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 1021020 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 2042040 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 30075045 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 94517280 * f3 * pmag * ppmag * quick_pow(x, 7) - 5542680 * f5 * pmag * ppmag * quick_pow(x, 7) +
                 5542680 * f6 * pmag * ppmag * quick_pow(x, 7) + 2078505 * f5 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 2078505 * f6 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 4157010 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 2078505 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 2078505 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 4157010 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 73987485 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 149652360 * f3 * pmag * ppmag * quick_pow(x, 9) + 9699690 * f5 * pmag * ppmag * quick_pow(x, 9) -
                 9699690 * f6 * pmag * ppmag * quick_pow(x, 9) - 1939938 * f5 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 1939938 * f6 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 3879876 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 1939938 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 1939938 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 3879876 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 94918395 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 114279984 * f3 * pmag * ppmag * quick_pow(x, 11) - 8112468 * f5 * pmag * ppmag * quick_pow(x, 11) +
                 8112468 * f6 * pmag * ppmag * quick_pow(x, 11) + 676039 * f5 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 676039 * f6 * quick_pow(pmag, 2) * quick_pow(x, 12) -
                 1352078 * f7 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 676039 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 676039 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 1352078 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 61166833 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 33697944 * f3 * pmag * ppmag * quick_pow(x, 13) + 2600150 * f5 * pmag * ppmag * quick_pow(x, 13) -
                 2600150 * f6 * pmag * ppmag * quick_pow(x, 13) -
                 15652903 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 27 * f1 *
                     (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                      2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                 27 * f2 *
                     (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                      2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)))) /
               13824.;
    }
    else if (s2.l == 12 && s1.l == 14 && s1.s == 1 && s1.j == 13)
    {
        return (sqrt(45.5) * ppi *
                (-924 * f7 * quick_pow(pmag, 2) - 858 * f7 * quick_pow(ppmag, 2) -
                 33 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) +
                 72072 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) +
                 90090 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 3003 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 900900 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 1531530 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 45045 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 4084080 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 9699690 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 255255 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 8314020 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 29099070 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 692835 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 7759752 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 44618574 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 969969 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 2704156 * f7 * quick_pow(pmag, 2) * quick_pow(x, 12) -
                 33801950 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 676039 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 10029150 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 185725 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 f6 * (2 * quick_pow(pmag, 2) *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) -
                       4 * pmag * ppmag * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                       quick_pow(ppmag, 2) *
                           (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                            14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                            5014575 * quick_pow(x, 14))) +
                 f5 * (2 * quick_pow(pmag, 2) *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                       4 * pmag * ppmag * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                       quick_pow(ppmag, 2) *
                           (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                            14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                            5014575 * quick_pow(x, 14))))) /
               6912.;
    }
    else if (s2.l == 14 && s1.l == 12 && s1.s == 1 && s1.j == 13)
    {
        return (sqrt(45.5) * ppi *
                (858 * f7 * quick_pow(pmag, 2) + 924 * f7 * quick_pow(ppmag, 2) -
                 33 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) -
                 90090 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) -
                 72072 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 3003 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 1531530 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 900900 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 45045 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 9699690 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 4084080 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 255255 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 29099070 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 8314020 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 692835 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 44618574 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 7759752 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 969969 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 33801950 * f7 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 2704156 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 676039 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 10029150 * f7 * quick_pow(pmag, 2) * quick_pow(x, 14) +
                 185725 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 f6 * (2 * quick_pow(ppmag, 2) *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) -
                       4 * pmag * ppmag * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                       quick_pow(pmag, 2) *
                           (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                            14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                            5014575 * quick_pow(x, 14))) +
                 f5 * (2 * quick_pow(ppmag, 2) *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                       4 * pmag * ppmag * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                       quick_pow(pmag, 2) *
                           (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                            14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                            5014575 * quick_pow(x, 14))))) /
               6912.;
    }
    else if (s2.l == 14 && s1.l == 14 && s1.s == 1 && s1.j == 13)
    {
        return (ppi *
                (429 * f5 * quick_pow(pmag, 2) + 429 * f6 * quick_pow(pmag, 2) - 858 * f7 * quick_pow(pmag, 2) +
                 429 * f5 * quick_pow(ppmag, 2) + 429 * f6 * quick_pow(ppmag, 2) + 858 * f7 * quick_pow(ppmag, 2) -
                 12441 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) - 347490 * f3 * pmag * ppmag * x -
                 12012 * f5 * pmag * ppmag * x + 12012 * f6 * pmag * ppmag * x -
                 45045 * f5 * quick_pow(pmag, 2) * quick_pow(x, 2) - 45045 * f6 * quick_pow(pmag, 2) * quick_pow(x, 2) +
                 90090 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) -
                 45045 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 45045 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 90090 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 1305876 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 12162150 * f3 * pmag * ppmag * quick_pow(x, 3) + 360360 * f5 * pmag * ppmag * quick_pow(x, 3) -
                 360360 * f6 * pmag * ppmag * quick_pow(x, 3) + 765765 * f5 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 765765 * f6 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 1531530 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 765765 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 765765 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 1531530 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 23063040 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 124053930 * f3 * pmag * ppmag * quick_pow(x, 5) - 3063060 * f5 * pmag * ppmag * quick_pow(x, 5) +
                 3063060 * f6 * pmag * ppmag * quick_pow(x, 5) - 4849845 * f5 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 4849845 * f6 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 9699690 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 4849845 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 4849845 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 9699690 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 158258100 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 561196350 * f3 * pmag * ppmag * quick_pow(x, 7) + 11085360 * f5 * pmag * ppmag * quick_pow(x, 7) -
                 11085360 * f6 * pmag * ppmag * quick_pow(x, 7) + 14549535 * f5 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 14549535 * f6 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 29099070 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 14549535 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 14549535 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 29099070 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 541796970 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 1309458150 * f3 * pmag * ppmag * quick_pow(x, 9) - 19399380 * f5 * pmag * ppmag * quick_pow(x, 9) +
                 19399380 * f6 * pmag * ppmag * quick_pow(x, 9) -
                 22309287 * f5 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 22309287 * f6 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 44618574 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 22309287 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 22309287 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 44618574 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 1020407388 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 1642774770 * f3 * pmag * ppmag * quick_pow(x, 11) + 16224936 * f5 * pmag * ppmag * quick_pow(x, 11) -
                 16224936 * f6 * pmag * ppmag * quick_pow(x, 11) +
                 16900975 * f5 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 16900975 * f6 * quick_pow(pmag, 2) * quick_pow(x, 12) -
                 33801950 * f7 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 16900975 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 16900975 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 33801950 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 1076254088 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 1053060750 * f3 * pmag * ppmag * quick_pow(x, 13) - 5200300 * f5 * pmag * ppmag * quick_pow(x, 13) +
                 5200300 * f6 * pmag * ppmag * quick_pow(x, 13) - 5014575 * f5 * quick_pow(pmag, 2) * quick_pow(x, 14) -
                 5014575 * f6 * quick_pow(pmag, 2) * quick_pow(x, 14) +
                 10029150 * f7 * quick_pow(pmag, 2) * quick_pow(x, 14) -
                 5014575 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 14) -
                 5014575 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 14) -
                 10029150 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 596548700 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 270787050 * f3 * pmag * ppmag * quick_pow(x, 15) -
                 135393525 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 16) +
                 27 * f1 *
                     (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                      14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                      5014575 * quick_pow(x, 14)) +
                 27 * f2 *
                     (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                      14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                      5014575 * quick_pow(x, 14)))) /
               27648.;
    }
    else if (s2.l == 14 && s1.l == 14 && s1.s == 0 && s1.j == 14)
    {
        return (ppi *
                (f1 - 3 * f2 - f5 * quick_pow(pmag, 2) - f6 * quick_pow(pmag, 2) + 2 * f7 * quick_pow(pmag, 2) -
                 f5 * quick_pow(ppmag, 2) - f6 * quick_pow(ppmag, 2) - 2 * f7 * quick_pow(ppmag, 2) -
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) - 2 * f5 * pmag * ppmag * x + 2 * f6 * pmag * ppmag * x +
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2)) *
                (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                 14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                 5014575 * quick_pow(x, 14))) /
               1024.;
    }
    else if (s2.l == 14 && s1.l == 14 && s1.s == 1 && s1.j == 14)
    {
        return (ppi * (-26 * (f5 + f6 + 2 * f7 - f4 * quick_pow(pmag, 2)) * quick_pow(ppmag, 2) *
                           quick_pow(-1 + quick_pow(x, 2), 2) *
                           (33 - 3366 * quick_pow(x, 2) + 53295 * quick_pow(x, 4) - 298452 * quick_pow(x, 6) +
                            735471 * quick_pow(x, 8) - 817190 * quick_pow(x, 10) + 334305 * quick_pow(x, 12)) -
                       4 * ppmag * x * (-1 + quick_pow(x, 2)) *
                           (429 - 14586 * quick_pow(x, 2) + 138567 * quick_pow(x, 4) - 554268 * quick_pow(x, 6) +
                            1062347 * quick_pow(x, 8) - 965770 * quick_pow(x, 10) + 334305 * quick_pow(x, 12)) *
                           (-(f3 * pmag) - f6 * pmag + f6 * ppmag * x + 2 * f7 * ppmag * x + f5 * (pmag + ppmag * x)) +
                       2 *
                           (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                            14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                            5014575 * quick_pow(x, 14)) *
                           (f1 + f2 + f6 * quick_pow(pmag - ppmag * x, 2) -
                            2 * f7 * (pmag - ppmag * x) * (pmag + ppmag * x) + f5 * quick_pow(pmag + ppmag * x, 2)))) /
               2048.;
    }
    else if (s2.l == 13 && s1.l == 13 && s1.s == 1 && s1.j == 14)
    {
        return (ppi *
                (429 * f6 * pmag * ppmag + 87087 * f1 * x + 87087 * f2 * x + 3003 * f6 * quick_pow(pmag, 2) * x -
                 6006 * f7 * quick_pow(pmag, 2) * x + 3003 * f6 * quick_pow(ppmag, 2) * x +
                 6006 * f7 * quick_pow(ppmag, 2) * x + 80652 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * x -
                 45045 * f6 * pmag * ppmag * quick_pow(x, 2) - 2612610 * f1 * quick_pow(x, 3) -
                 2612610 * f2 * quick_pow(x, 3) - 90090 * f6 * quick_pow(pmag, 2) * quick_pow(x, 3) +
                 180180 * f7 * quick_pow(pmag, 2) * quick_pow(x, 3) -
                 90090 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                 180180 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                 2474472 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 3) +
                 765765 * f6 * pmag * ppmag * quick_pow(x, 4) + 22207185 * f1 * quick_pow(x, 5) +
                 22207185 * f2 * quick_pow(x, 5) + 765765 * f6 * quick_pow(pmag, 2) * quick_pow(x, 5) -
                 1531530 * f7 * quick_pow(pmag, 2) * quick_pow(x, 5) +
                 765765 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                 1531530 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                 22522500 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) -
                 4849845 * f6 * pmag * ppmag * quick_pow(x, 6) - 80368860 * f1 * quick_pow(x, 7) -
                 80368860 * f2 * quick_pow(x, 7) - 2771340 * f6 * quick_pow(pmag, 2) * quick_pow(x, 7) +
                 5542680 * f7 * quick_pow(pmag, 2) * quick_pow(x, 7) -
                 2771340 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                 5542680 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                 92183520 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) +
                 14549535 * f6 * pmag * ppmag * quick_pow(x, 8) + 140645505 * f1 * quick_pow(x, 9) +
                 140645505 * f2 * quick_pow(x, 9) + 4849845 * f6 * quick_pow(pmag, 2) * quick_pow(x, 9) -
                 9699690 * f7 * quick_pow(pmag, 2) * quick_pow(x, 9) +
                 4849845 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                 9699690 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                 196765140 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) -
                 22309287 * f6 * pmag * ppmag * quick_pow(x, 10) - 117630786 * f1 * quick_pow(x, 11) -
                 117630786 * f2 * quick_pow(x, 11) - 4056234 * f6 * quick_pow(pmag, 2) * quick_pow(x, 11) +
                 8112468 * f7 * quick_pow(pmag, 2) * quick_pow(x, 11) -
                 4056234 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                 8112468 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                 227854536 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) +
                 16900975 * f6 * pmag * ppmag * quick_pow(x, 12) + 37702175 * f1 * quick_pow(x, 13) +
                 37702175 * f2 * quick_pow(x, 13) + 1300075 * f6 * quick_pow(pmag, 2) * quick_pow(x, 13) -
                 2600150 * f7 * quick_pow(pmag, 2) * quick_pow(x, 13) +
                 1300075 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 13) +
                 2600150 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 13) +
                 135831836 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 13) -
                 5014575 * f6 * pmag * ppmag * quick_pow(x, 14) -
                 32687600 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 15) -
                 377 * f3 * pmag * ppmag *
                     (-33 + 3003 * quick_pow(x, 2) - 45045 * quick_pow(x, 4) + 255255 * quick_pow(x, 6) -
                      692835 * quick_pow(x, 8) + 969969 * quick_pow(x, 10) - 676039 * quick_pow(x, 12) +
                      185725 * quick_pow(x, 14)) +
                 f5 * (quick_pow(pmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                       quick_pow(ppmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                       pmag * ppmag *
                           (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                            14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                            5014575 * quick_pow(x, 14))))) /
               14848.;
    }
    else if (s2.l == 13 && s1.l == 15 && s1.s == 1 && s1.j == 14)
    {
        return (sqrt(52.5) * ppi *
                (2 * f6 * quick_pow(pmag, 2) * x *
                     (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                      4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * x *
                     (-429 + 15015 * quick_pow(x, 2) - 153153 * quick_pow(x, 4) + 692835 * quick_pow(x, 6) -
                      1616615 * quick_pow(x, 8) + 2028117 * quick_pow(x, 10) - 1300075 * quick_pow(x, 12) +
                      334305 * quick_pow(x, 14)) -
                 2 * f6 * pmag * ppmag *
                     (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                      14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                      5014575 * quick_pow(x, 14)) +
                 f6 * quick_pow(ppmag, 2) * x *
                     (-6435 + 255255 * quick_pow(x, 2) - 2909907 * quick_pow(x, 4) + 14549535 * quick_pow(x, 6) -
                      37182145 * quick_pow(x, 8) + 50702925 * quick_pow(x, 10) - 35102025 * quick_pow(x, 12) +
                      9694845 * quick_pow(x, 14)) -
                 2 * f7 * x *
                     (2 * quick_pow(pmag, 2) *
                          (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                           4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                      quick_pow(ppmag, 2) *
                          (6435 - 255255 * quick_pow(x, 2) + 2909907 * quick_pow(x, 4) - 14549535 * quick_pow(x, 6) +
                           37182145 * quick_pow(x, 8) - 50702925 * quick_pow(x, 10) + 35102025 * quick_pow(x, 12) -
                           9694845 * quick_pow(x, 14))) +
                 f5 * (2 * quick_pow(pmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                       2 * pmag * ppmag *
                           (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                            14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                            5014575 * quick_pow(x, 14)) +
                       quick_pow(ppmag, 2) * x *
                           (-6435 + 255255 * quick_pow(x, 2) - 2909907 * quick_pow(x, 4) + 14549535 * quick_pow(x, 6) -
                            37182145 * quick_pow(x, 8) + 50702925 * quick_pow(x, 10) - 35102025 * quick_pow(x, 12) +
                            9694845 * quick_pow(x, 14))))) /
               7424.;
    }
    else if (s2.l == 15 && s1.l == 13 && s1.s == 1 && s1.j == 14)
    {
        return (sqrt(52.5) * ppi *
                (x * (4 * f7 * quick_pow(ppmag, 2) *
                          (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                           4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                      f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) *
                          (-429 + 15015 * quick_pow(x, 2) - 153153 * quick_pow(x, 4) + 692835 * quick_pow(x, 6) -
                           1616615 * quick_pow(x, 8) + 2028117 * quick_pow(x, 10) - 1300075 * quick_pow(x, 12) +
                           334305 * quick_pow(x, 14)) -
                      2 * f7 * quick_pow(pmag, 2) *
                          (-6435 + 255255 * quick_pow(x, 2) - 2909907 * quick_pow(x, 4) + 14549535 * quick_pow(x, 6) -
                           37182145 * quick_pow(x, 8) + 50702925 * quick_pow(x, 10) - 35102025 * quick_pow(x, 12) +
                           9694845 * quick_pow(x, 14))) +
                 f6 * (2 * quick_pow(ppmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) -
                       2 * pmag * ppmag *
                           (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                            14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                            5014575 * quick_pow(x, 14)) +
                       quick_pow(pmag, 2) * x *
                           (-6435 + 255255 * quick_pow(x, 2) - 2909907 * quick_pow(x, 4) + 14549535 * quick_pow(x, 6) -
                            37182145 * quick_pow(x, 8) + 50702925 * quick_pow(x, 10) - 35102025 * quick_pow(x, 12) +
                            9694845 * quick_pow(x, 14))) +
                 f5 * (2 * quick_pow(ppmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                       2 * pmag * ppmag *
                           (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                            14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                            5014575 * quick_pow(x, 14)) +
                       quick_pow(pmag, 2) * x *
                           (-6435 + 255255 * quick_pow(x, 2) - 2909907 * quick_pow(x, 4) + 14549535 * quick_pow(x, 6) -
                            37182145 * quick_pow(x, 8) + 50702925 * quick_pow(x, 10) - 35102025 * quick_pow(x, 12) +
                            9694845 * quick_pow(x, 14))))) /
               7424.;
    }
    else if (s2.l == 15 && s1.l == 15 && s1.s == 1 && s1.j == 14)
    {
        return (ppi *
                (-858 * f6 * pmag * ppmag - 186615 * f1 * x - 186615 * f2 * x + 6435 * f6 * quick_pow(pmag, 2) * x -
                 12870 * f7 * quick_pow(pmag, 2) * x + 6435 * f6 * quick_pow(ppmag, 2) * x +
                 12870 * f7 * quick_pow(ppmag, 2) * x - 198627 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * x +
                 90090 * f6 * pmag * ppmag * quick_pow(x, 2) + 7402395 * f1 * quick_pow(x, 3) +
                 7402395 * f2 * quick_pow(x, 3) - 255255 * f6 * quick_pow(pmag, 2) * quick_pow(x, 3) +
                 510510 * f7 * quick_pow(pmag, 2) * quick_pow(x, 3) -
                 255255 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                 510510 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 3) +
                 8009430 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                 1531530 * f6 * pmag * ppmag * quick_pow(x, 4) - 84387303 * f1 * quick_pow(x, 5) -
                 84387303 * f2 * quick_pow(x, 5) + 2909907 * f6 * quick_pow(pmag, 2) * quick_pow(x, 5) -
                 5819814 * f7 * quick_pow(pmag, 2) * quick_pow(x, 5) +
                 2909907 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                 5819814 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 5) -
                 96077982 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                 9699690 * f6 * pmag * ppmag * quick_pow(x, 6) + 421936515 * f1 * quick_pow(x, 7) +
                 421936515 * f2 * quick_pow(x, 7) - 14549535 * f6 * quick_pow(pmag, 2) * quick_pow(x, 7) +
                 29099070 * f7 * quick_pow(pmag, 2) * quick_pow(x, 7) -
                 14549535 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                 29099070 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 7) +
                 525723198 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                 29099070 * f6 * pmag * ppmag * quick_pow(x, 8) - 1078282205 * f1 * quick_pow(x, 9) -
                 1078282205 * f2 * quick_pow(x, 9) + 37182145 * f6 * quick_pow(pmag, 2) * quick_pow(x, 9) -
                 74364290 * f7 * quick_pow(pmag, 2) * quick_pow(x, 9) +
                 37182145 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                 74364290 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 9) -
                 1545483940 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                 44618574 * f6 * pmag * ppmag * quick_pow(x, 10) + 1470384825 * f1 * quick_pow(x, 11) +
                 1470384825 * f2 * quick_pow(x, 11) - 50702925 * f6 * quick_pow(pmag, 2) * quick_pow(x, 11) +
                 101405850 * f7 * quick_pow(pmag, 2) * quick_pow(x, 11) -
                 50702925 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                 101405850 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 11) +
                 2605454306 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                 33801950 * f6 * pmag * ppmag * quick_pow(x, 12) - 1017958725 * f1 * quick_pow(x, 13) -
                 1017958725 * f2 * quick_pow(x, 13) + 35102025 * f6 * quick_pow(pmag, 2) * quick_pow(x, 13) -
                 70204050 * f7 * quick_pow(pmag, 2) * quick_pow(x, 13) +
                 35102025 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 13) +
                 70204050 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 13) -
                 2524745650 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 13) +
                 10029150 * f6 * pmag * ppmag * quick_pow(x, 14) + 281150505 * f1 * quick_pow(x, 15) +
                 281150505 * f2 * quick_pow(x, 15) - 9694845 * f6 * quick_pow(pmag, 2) * quick_pow(x, 15) +
                 19389690 * f7 * quick_pow(pmag, 2) * quick_pow(x, 15) -
                 9694845 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 15) -
                 19389690 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 15) +
                 1308469770 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 15) -
                 281150505 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 17) +
                 58 * f3 * pmag * ppmag *
                     (429 - 51480 * quick_pow(x, 2) + 1021020 * quick_pow(x, 4) - 7759752 * quick_pow(x, 6) +
                      29099070 * quick_pow(x, 8) - 59491432 * quick_pow(x, 10) + 67603900 * quick_pow(x, 12) -
                      40116600 * quick_pow(x, 14) + 9694845 * quick_pow(x, 16)) +
                 f5 * (quick_pow(ppmag, 2) * x *
                           (6435 - 255255 * quick_pow(x, 2) + 2909907 * quick_pow(x, 4) - 14549535 * quick_pow(x, 6) +
                            37182145 * quick_pow(x, 8) - 50702925 * quick_pow(x, 10) + 35102025 * quick_pow(x, 12) -
                            9694845 * quick_pow(x, 14)) -
                       2 * pmag * ppmag *
                           (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                            14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                            5014575 * quick_pow(x, 14)) +
                       quick_pow(pmag, 2) *
                           (6435 * x - 255255 * quick_pow(x, 3) + 2909907 * quick_pow(x, 5) -
                            14549535 * quick_pow(x, 7) + 37182145 * quick_pow(x, 9) - 50702925 * quick_pow(x, 11) +
                            35102025 * quick_pow(x, 13) - 9694845 * quick_pow(x, 15))))) /
               29696.;
    }
    else if (s2.l == 15 && s1.l == 15 && s1.s == 0 && s1.j == 15)
    {
        return (ppi * x *
                (f1 - 3 * f2 - f5 * quick_pow(pmag, 2) - f6 * quick_pow(pmag, 2) + 2 * f7 * quick_pow(pmag, 2) -
                 f5 * quick_pow(ppmag, 2) - f6 * quick_pow(ppmag, 2) - 2 * f7 * quick_pow(ppmag, 2) -
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) - 2 * f5 * pmag * ppmag * x + 2 * f6 * pmag * ppmag * x +
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2)) *
                (-6435 + 255255 * quick_pow(x, 2) - 2909907 * quick_pow(x, 4) + 14549535 * quick_pow(x, 6) -
                 37182145 * quick_pow(x, 8) + 50702925 * quick_pow(x, 10) - 35102025 * quick_pow(x, 12) +
                 9694845 * quick_pow(x, 14))) /
               1024.;
    }
    else if (s2.l == 15 && s1.l == 15 && s1.s == 1 && s1.j == 15)
    {
        return (ppi * (-476 * (f5 + f6 + 2 * f7 - f4 * quick_pow(pmag, 2)) * quick_pow(ppmag, 2) * x *
                           quick_pow(-1 + quick_pow(x, 2), 2) *
                           (429 - 16302 * quick_pow(x, 2) + 171171 * quick_pow(x, 4) - 749892 * quick_pow(x, 6) +
                            1562275 * quick_pow(x, 8) - 1533870 * quick_pow(x, 10) + 570285 * quick_pow(x, 12)) -
                       4 * ppmag * (-1 + quick_pow(x, 2)) *
                           (-429 + 51051 * quick_pow(x, 2) - 969969 * quick_pow(x, 4) + 6789783 * quick_pow(x, 6) -
                            22309287 * quick_pow(x, 8) + 37182145 * quick_pow(x, 10) - 30421755 * quick_pow(x, 12) +
                            9694845 * quick_pow(x, 14)) *
                           (-(f3 * pmag) - f6 * pmag + f6 * ppmag * x + 2 * f7 * ppmag * x + f5 * (pmag + ppmag * x)) +
                       32 * x *
                           (-6435 + 255255 * quick_pow(x, 2) - 2909907 * quick_pow(x, 4) + 14549535 * quick_pow(x, 6) -
                            37182145 * quick_pow(x, 8) + 50702925 * quick_pow(x, 10) - 35102025 * quick_pow(x, 12) +
                            9694845 * quick_pow(x, 14)) *
                           (f1 + f2 + f6 * quick_pow(pmag - ppmag * x, 2) -
                            2 * f7 * (pmag - ppmag * x) * (pmag + ppmag * x) + f5 * quick_pow(pmag + ppmag * x, 2)))) /
               32768.;
    }
    else if (s2.l == 14 && s1.l == 14 && s1.s == 1 && s1.j == 15)
    {
        return (ppi *
                (-429 * f5 * quick_pow(pmag, 2) - 429 * f6 * quick_pow(pmag, 2) + 858 * f7 * quick_pow(pmag, 2) -
                 429 * f5 * quick_pow(ppmag, 2) - 429 * f6 * quick_pow(ppmag, 2) - 858 * f7 * quick_pow(ppmag, 2) -
                 12441 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) + 372372 * f3 * pmag * ppmag * x -
                 12870 * f5 * pmag * ppmag * x + 12870 * f6 * pmag * ppmag * x +
                 45045 * f5 * quick_pow(pmag, 2) * quick_pow(x, 2) + 45045 * f6 * quick_pow(pmag, 2) * quick_pow(x, 2) -
                 90090 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) +
                 45045 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 45045 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 90090 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 1306734 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 13033020 * f3 * pmag * ppmag * quick_pow(x, 3) + 510510 * f5 * pmag * ppmag * quick_pow(x, 3) -
                 510510 * f6 * pmag * ppmag * quick_pow(x, 3) - 765765 * f5 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 765765 * f6 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 1531530 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 765765 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 765765 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 1531530 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 23093070 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 132936804 * f3 * pmag * ppmag * quick_pow(x, 5) - 5819814 * f5 * pmag * ppmag * quick_pow(x, 5) +
                 5819814 * f6 * pmag * ppmag * quick_pow(x, 5) + 4849845 * f5 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 4849845 * f6 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 9699690 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 4849845 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 4849845 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 9699690 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 158564406 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 601380780 * f3 * pmag * ppmag * quick_pow(x, 7) + 29099070 * f5 * pmag * ppmag * quick_pow(x, 7) -
                 29099070 * f6 * pmag * ppmag * quick_pow(x, 7) - 14549535 * f5 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 14549535 * f6 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 29099070 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 14549535 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 14549535 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 29099070 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 543182640 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 1403221820 * f3 * pmag * ppmag * quick_pow(x, 9) - 74364290 * f5 * pmag * ppmag * quick_pow(x, 9) +
                 74364290 * f6 * pmag * ppmag * quick_pow(x, 9) +
                 22309287 * f5 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 22309287 * f6 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 44618574 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 22309287 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 22309287 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 44618574 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 1023640618 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 1760405556 * f3 * pmag * ppmag * quick_pow(x, 11) + 101405850 * f5 * pmag * ppmag * quick_pow(x, 11) -
                 101405850 * f6 * pmag * ppmag * quick_pow(x, 11) -
                 16900975 * f5 * quick_pow(pmag, 2) * quick_pow(x, 12) -
                 16900975 * f6 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 33801950 * f7 * quick_pow(pmag, 2) * quick_pow(x, 12) -
                 16900975 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 16900975 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 33801950 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 1080310322 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 1128465100 * f3 * pmag * ppmag * quick_pow(x, 13) - 70204050 * f5 * pmag * ppmag * quick_pow(x, 13) +
                 70204050 * f6 * pmag * ppmag * quick_pow(x, 13) +
                 5014575 * f5 * quick_pow(pmag, 2) * quick_pow(x, 14) +
                 5014575 * f6 * quick_pow(pmag, 2) * quick_pow(x, 14) -
                 10029150 * f7 * quick_pow(pmag, 2) * quick_pow(x, 14) +
                 5014575 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 5014575 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 10029150 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 599148850 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 14) -
                 290176740 * f3 * pmag * ppmag * quick_pow(x, 15) + 19389690 * f5 * pmag * ppmag * quick_pow(x, 15) -
                 19389690 * f6 * pmag * ppmag * quick_pow(x, 15) -
                 136062135 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 16) +
                 31 * f1 *
                     (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                      14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                      5014575 * quick_pow(x, 14)) +
                 31 * f2 *
                     (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                      14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                      5014575 * quick_pow(x, 14)))) /
               31744.;
    }
    else if (s2.l == 14 && s1.l == 16 && s1.s == 1 && s1.j == 15)
    {
        return (sqrt(15) * ppi *
                (13728 * f7 * quick_pow(pmag, 2) + 12870 * f7 * quick_pow(ppmag, 2) +
                 429 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) -
                 1441440 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) -
                 1750320 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 51480 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 24504480 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 38798760 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 1021020 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 155195040 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 325909584 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 7759752 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 465585120 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 1338557220 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 29099070 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 713897184 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 2974571600 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 59491432 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 540831200 * f7 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 3650610600 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 67603900 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 160466400 * f7 * quick_pow(pmag, 2) * quick_pow(x, 14) -
                 2326762800 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 14) -
                 40116600 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 601080390 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 16) +
                 9694845 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 16) +
                 f6 * (16 * quick_pow(pmag, 2) *
                           (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                            14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                            5014575 * quick_pow(x, 14)) -
                       32 * pmag * ppmag * x *
                           (-6435 + 255255 * quick_pow(x, 2) - 2909907 * quick_pow(x, 4) + 14549535 * quick_pow(x, 6) -
                            37182145 * quick_pow(x, 8) + 50702925 * quick_pow(x, 10) - 35102025 * quick_pow(x, 12) +
                            9694845 * quick_pow(x, 14)) +
                       quick_pow(ppmag, 2) * (6435 - 875160 * quick_pow(x, 2) + 19399380 * quick_pow(x, 4) -
                                              162954792 * quick_pow(x, 6) + 669278610 * quick_pow(x, 8) -
                                              1487285800 * quick_pow(x, 10) + 1825305300 * quick_pow(x, 12) -
                                              1163381400 * quick_pow(x, 14) + 300540195 * quick_pow(x, 16))) +
                 f5 * (16 * quick_pow(pmag, 2) *
                           (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                            14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                            5014575 * quick_pow(x, 14)) +
                       32 * pmag * ppmag * x *
                           (-6435 + 255255 * quick_pow(x, 2) - 2909907 * quick_pow(x, 4) + 14549535 * quick_pow(x, 6) -
                            37182145 * quick_pow(x, 8) + 50702925 * quick_pow(x, 10) - 35102025 * quick_pow(x, 12) +
                            9694845 * quick_pow(x, 14)) +
                       quick_pow(ppmag, 2) * (6435 - 875160 * quick_pow(x, 2) + 19399380 * quick_pow(x, 4) -
                                              162954792 * quick_pow(x, 6) + 669278610 * quick_pow(x, 8) -
                                              1487285800 * quick_pow(x, 10) + 1825305300 * quick_pow(x, 12) -
                                              1163381400 * quick_pow(x, 14) + 300540195 * quick_pow(x, 16))))) /
               63488.;
    }
    else if (s2.l == 16 && s1.l == 14 && s1.s == 1 && s1.j == 15)
    {
        return (sqrt(15) * ppi *
                (-12870 * f7 * quick_pow(pmag, 2) - 13728 * f7 * quick_pow(ppmag, 2) +
                 429 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) +
                 1750320 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) +
                 1441440 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 51480 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 38798760 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 24504480 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 1021020 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 325909584 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 155195040 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 7759752 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 1338557220 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 465585120 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 29099070 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 2974571600 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 713897184 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 59491432 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 3650610600 * f7 * quick_pow(pmag, 2) * quick_pow(x, 12) -
                 540831200 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 67603900 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 2326762800 * f7 * quick_pow(pmag, 2) * quick_pow(x, 14) +
                 160466400 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 14) -
                 40116600 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 14) -
                 601080390 * f7 * quick_pow(pmag, 2) * quick_pow(x, 16) +
                 9694845 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 16) +
                 f6 * (16 * quick_pow(ppmag, 2) *
                           (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                            14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                            5014575 * quick_pow(x, 14)) -
                       32 * pmag * ppmag * x *
                           (-6435 + 255255 * quick_pow(x, 2) - 2909907 * quick_pow(x, 4) + 14549535 * quick_pow(x, 6) -
                            37182145 * quick_pow(x, 8) + 50702925 * quick_pow(x, 10) - 35102025 * quick_pow(x, 12) +
                            9694845 * quick_pow(x, 14)) +
                       quick_pow(pmag, 2) * (6435 - 875160 * quick_pow(x, 2) + 19399380 * quick_pow(x, 4) -
                                             162954792 * quick_pow(x, 6) + 669278610 * quick_pow(x, 8) -
                                             1487285800 * quick_pow(x, 10) + 1825305300 * quick_pow(x, 12) -
                                             1163381400 * quick_pow(x, 14) + 300540195 * quick_pow(x, 16))) +
                 f5 * (16 * quick_pow(ppmag, 2) *
                           (-429 + 45045 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 4849845 * quick_pow(x, 6) -
                            14549535 * quick_pow(x, 8) + 22309287 * quick_pow(x, 10) - 16900975 * quick_pow(x, 12) +
                            5014575 * quick_pow(x, 14)) +
                       32 * pmag * ppmag * x *
                           (-6435 + 255255 * quick_pow(x, 2) - 2909907 * quick_pow(x, 4) + 14549535 * quick_pow(x, 6) -
                            37182145 * quick_pow(x, 8) + 50702925 * quick_pow(x, 10) - 35102025 * quick_pow(x, 12) +
                            9694845 * quick_pow(x, 14)) +
                       quick_pow(pmag, 2) * (6435 - 875160 * quick_pow(x, 2) + 19399380 * quick_pow(x, 4) -
                                             162954792 * quick_pow(x, 6) + 669278610 * quick_pow(x, 8) -
                                             1487285800 * quick_pow(x, 10) + 1825305300 * quick_pow(x, 12) -
                                             1163381400 * quick_pow(x, 14) + 300540195 * quick_pow(x, 16))))) /
               63488.;
    }
    else if (s2.l == 16 && s1.l == 16 && s1.s == 1 && s1.j == 15)
    {
        return (ppi *
                (-6435 * f5 * quick_pow(pmag, 2) - 6435 * f6 * quick_pow(pmag, 2) + 12870 * f7 * quick_pow(pmag, 2) -
                 6435 * f5 * quick_pow(ppmag, 2) - 6435 * f6 * quick_pow(ppmag, 2) - 12870 * f7 * quick_pow(ppmag, 2) +
                 212355 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) + 6782490 * f3 * pmag * ppmag * x +
                 205920 * f5 * pmag * ppmag * x - 205920 * f6 * pmag * ppmag * x +
                 875160 * f5 * quick_pow(pmag, 2) * quick_pow(x, 2) +
                 875160 * f6 * quick_pow(pmag, 2) * quick_pow(x, 2) -
                 1750320 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) +
                 875160 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 875160 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 1750320 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 28873845 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 307472880 * f3 * pmag * ppmag * quick_pow(x, 3) - 8168160 * f5 * pmag * ppmag * quick_pow(x, 3) +
                 8168160 * f6 * pmag * ppmag * quick_pow(x, 3) - 19399380 * f5 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 19399380 * f6 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 38798760 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 19399380 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 19399380 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 38798760 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 659141340 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 4089389304 * f3 * pmag * ppmag * quick_pow(x, 5) + 93117024 * f5 * pmag * ppmag * quick_pow(x, 5) -
                 93117024 * f6 * pmag * ppmag * quick_pow(x, 5) +
                 162954792 * f5 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 162954792 * f6 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 325909584 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 162954792 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 162954792 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 325909584 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 5885771892 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 24536335824 * f3 * pmag * ppmag * quick_pow(x, 7) - 465585120 * f5 * pmag * ppmag * quick_pow(x, 7) +
                 465585120 * f6 * pmag * ppmag * quick_pow(x, 7) -
                 669278610 * f5 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 669278610 * f6 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 1338557220 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 669278610 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 669278610 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 1338557220 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 26672207562 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 78379961660 * f3 * pmag * ppmag * quick_pow(x, 9) + 1189828640 * f5 * pmag * ppmag * quick_pow(x, 9) -
                 1189828640 * f6 * pmag * ppmag * quick_pow(x, 9) +
                 1487285800 * f5 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 1487285800 * f6 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 2974571600 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 1487285800 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 1487285800 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 2974571600 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 68638239670 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 142509021200 * f3 * pmag * ppmag * quick_pow(x, 11) -
                 1622493600 * f5 * pmag * ppmag * quick_pow(x, 11) + 1622493600 * f6 * pmag * ppmag * quick_pow(x, 11) -
                 1825305300 * f5 * quick_pow(pmag, 2) * quick_pow(x, 12) -
                 1825305300 * f6 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 3650610600 * f7 * quick_pow(pmag, 2) * quick_pow(x, 12) -
                 1825305300 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 1825305300 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 3650610600 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 104718441100 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 147990137400 * f3 * pmag * ppmag * quick_pow(x, 13) +
                 1123264800 * f5 * pmag * ppmag * quick_pow(x, 13) - 1123264800 * f6 * pmag * ppmag * quick_pow(x, 13) +
                 1163381400 * f5 * quick_pow(pmag, 2) * quick_pow(x, 14) +
                 1163381400 * f6 * quick_pow(pmag, 2) * quick_pow(x, 14) -
                 2326762800 * f7 * quick_pow(pmag, 2) * quick_pow(x, 14) +
                 1163381400 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 1163381400 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 2326762800 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 14) -
                 93852785700 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 14) -
                 81746933040 * f3 * pmag * ppmag * quick_pow(x, 15) - 310235040 * f5 * pmag * ppmag * quick_pow(x, 15) +
                 310235040 * f6 * pmag * ppmag * quick_pow(x, 15) -
                 300540195 * f5 * quick_pow(pmag, 2) * quick_pow(x, 16) -
                 300540195 * f6 * quick_pow(pmag, 2) * quick_pow(x, 16) +
                 601080390 * f7 * quick_pow(pmag, 2) * quick_pow(x, 16) -
                 300540195 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 16) -
                 300540195 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 16) -
                 601080390 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 16) +
                 45672414795 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 16) +
                 18633492090 * f3 * pmag * ppmag * quick_pow(x, 17) -
                 9316746045 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 18) +
                 31 * f1 *
                     (6435 - 875160 * quick_pow(x, 2) + 19399380 * quick_pow(x, 4) - 162954792 * quick_pow(x, 6) +
                      669278610 * quick_pow(x, 8) - 1487285800 * quick_pow(x, 10) + 1825305300 * quick_pow(x, 12) -
                      1163381400 * quick_pow(x, 14) + 300540195 * quick_pow(x, 16)) +
                 31 * f2 *
                     (6435 - 875160 * quick_pow(x, 2) + 19399380 * quick_pow(x, 4) - 162954792 * quick_pow(x, 6) +
                      669278610 * quick_pow(x, 8) - 1487285800 * quick_pow(x, 10) + 1825305300 * quick_pow(x, 12) -
                      1163381400 * quick_pow(x, 14) + 300540195 * quick_pow(x, 16)))) /
               507904.;
    }
    else
    {
        error_message_print_abort("J out of aPWD method!");
    }
    return 0;
}

/**/
double V_kernal_SYM(states::LSJ_State s1, states::LSJ_State s2, double f1, double f2, double f3, double f4, double f5,
                    double f6, double f7, double f8, double x)
{
    double pmag = s1.momentum;
    double ppmag = s2.momentum;

    if (s1.j != s2.j || s1.j < 0 || s1.l < 0 || s1.s < 0 || s1.s != s2.s)
    {
        return 0;
    }
    else if (s2.l == 0 && s1.l == 0 && s1.s == 0 && s1.j == 0)
    {
        return -2 * ppi *
               (-f1 + 3 * f2 + quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 + quick_pow(pmag, 2) * f5 +
                quick_pow(ppmag, 2) * f5 + 2 * pmag * ppmag * x * f5 + quick_pow(pmag, 2) * f6 +
                quick_pow(ppmag, 2) * f6 - 2 * pmag * ppmag * x * f6 - 2 * quick_pow(pmag, 2) * f7 +
                2 * quick_pow(ppmag, 2) * f7);
    }
    else if (s2.l == 1 && s1.l == 1 && s1.s == 1 && s1.j == 0)
    {
        return -2 * ppi *
               (-2 * pmag * ppmag * quick_pow(x, 2) * f3 +
                quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 3) * f4 + 2 * pmag * ppmag * (f3 + f5 - f6) +
                x * (-f1 - f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 + quick_pow(pmag, 2) * f5 +
                     quick_pow(ppmag, 2) * f5 + quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 -
                     2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7));
    }
    else if (s2.l == 1 && s1.l == 1 && s1.s == 0 && s1.j == 1)
    {
        return 2 * ppi * x *
               (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                2 * quick_pow(ppmag, 2) * f7);
    }
    else if (s2.l == 1 && s1.l == 1 && s1.s == 1 && s1.j == 1)
    {
        return 2 * ppi *
               (pmag * ppmag * quick_pow(x, 2) * (f3 + f5 - f6) - pmag * ppmag * (f3 - f5 + f6) +
                x * (f1 + f2 + quick_pow(pmag, 2) * f5 + quick_pow(ppmag, 2) * f5 + quick_pow(pmag, 2) * f6 +
                     quick_pow(ppmag, 2) * f6 - 2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7));
    }
    else if (s2.l == 0 && s1.l == 0 && s1.s == 1 && s1.j == 1)
    {
        return (2 * ppi *
                (3 * f1 + 3 * f2 + quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 + quick_pow(pmag, 2) * f5 +
                 quick_pow(ppmag, 2) * f5 + 2 * pmag * ppmag * x * f5 + quick_pow(pmag, 2) * f6 +
                 quick_pow(ppmag, 2) * f6 - 2 * pmag * ppmag * x * f6 - 2 * quick_pow(pmag, 2) * f7 +
                 2 * quick_pow(ppmag, 2) * f7)) /
               3.;
    }
    else if (s2.l == 0 && s1.l == 2 && s1.s == 1 && s1.j == 1)
    {
        return (-2 * sqrt(2) * ppi *
                (4 * pmag * ppmag * x * (f5 - f6) +
                 quick_pow(pmag, 2) * (quick_pow(ppmag, 2) * (-1 + quick_pow(x, 2)) * f4 + 2 * (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * (-1 + 3 * quick_pow(x, 2)) * (f5 + f6 + 2 * f7))) /
               3.;
    }
    else if (s2.l == 2 && s1.l == 0 && s1.s == 1 && s1.j == 1)
    {
        return (-2 * sqrt(2) * ppi *
                (4 * pmag * ppmag * x * (f5 - f6) +
                 quick_pow(pmag, 2) * (quick_pow(ppmag, 2) * (-1 + quick_pow(x, 2)) * f4 +
                                       (-1 + 3 * quick_pow(x, 2)) * (f5 + f6 - 2 * f7)) +
                 2 * quick_pow(ppmag, 2) * (f5 + f6 + 2 * f7))) /
               3.;
    }
    else if (s2.l == 2 && s1.l == 2 && s1.s == 1 && s1.j == 1)
    {
        return (ppi *
                ((-3 + 9 * quick_pow(x, 2)) * f1 + (-3 + 9 * quick_pow(x, 2)) * f2 - 18 * pmag * ppmag * x * f3 +
                 18 * pmag * ppmag * quick_pow(x, 3) * f3 - 5 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 14 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 -
                 9 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 + quick_pow(pmag, 2) * f5 +
                 quick_pow(ppmag, 2) * f5 - 4 * pmag * ppmag * x * f5 - 3 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 -
                 3 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 + quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 +
                 4 * pmag * ppmag * x * f6 - 3 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 -
                 3 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 - 2 * quick_pow(pmag, 2) * f7 +
                 2 * quick_pow(ppmag, 2) * f7 + 6 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 -
                 6 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7)) /
               3.;
    }
    else if (s2.l == 2 && s1.l == 2 && s1.s == 0 && s1.j == 2)
    {
        return ppi * (-1 + 3 * quick_pow(x, 2)) *
               (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                2 * quick_pow(ppmag, 2) * f7);
    }
    else if (s2.l == 2 && s1.l == 2 && s1.s == 1 && s1.j == 2)
    {
        return ppi *
               ((-1 + 3 * quick_pow(x, 2)) * f1 + (-1 + 3 * quick_pow(x, 2)) * f2 - 2 * pmag * ppmag * x * f3 +
                2 * pmag * ppmag * quick_pow(x, 3) * f3 + quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                2 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 - quick_pow(pmag, 2) * f5 -
                quick_pow(ppmag, 2) * f5 + 3 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 +
                3 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 + 4 * pmag * ppmag * quick_pow(x, 3) * f5 -
                quick_pow(pmag, 2) * f6 - quick_pow(ppmag, 2) * f6 + 3 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 +
                3 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 - 4 * pmag * ppmag * quick_pow(x, 3) * f6 +
                2 * quick_pow(pmag, 2) * f7 - 2 * quick_pow(ppmag, 2) * f7 -
                6 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 + 6 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7);
    }
    else if (s2.l == 1 && s1.l == 1 && s1.s == 1 && s1.j == 2)
    {
        return (-2 * ppi *
                (2 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 3) * f4 +
                 pmag * ppmag * (-5 * f3 + f5 - f6) + pmag * ppmag * quick_pow(x, 2) * (5 * f3 - 3 * f5 + 3 * f6) -
                 x * (5 * f1 + 5 * f2 + 2 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 + quick_pow(pmag, 2) * f5 +
                      quick_pow(ppmag, 2) * f5 + quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 -
                      2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7))) /
               5.;
    }
    else if (s2.l == 1 && s1.l == 3 && s1.s == 1 && s1.j == 2)
    {
        return (-2 * sqrt(6) * ppi *
                (2 * pmag * ppmag * (-1 + 3 * quick_pow(x, 2)) * (f5 - f6) +
                 quick_pow(pmag, 2) * x * (quick_pow(ppmag, 2) * (-1 + quick_pow(x, 2)) * f4 + 2 * (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * x * (-3 + 5 * quick_pow(x, 2)) * (f5 + f6 + 2 * f7))) /
               5.;
    }
    else if (s2.l == 3 && s1.l == 1 && s1.s == 1 && s1.j == 2)
    {
        return (-2 * sqrt(6) * ppi *
                (2 * pmag * ppmag * (-1 + 3 * quick_pow(x, 2)) * (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) * (-1 + quick_pow(x, 2)) * f4 +
                      (-3 + 5 * quick_pow(x, 2)) * (f5 + f6 - 2 * f7)) +
                 2 * quick_pow(ppmag, 2) * x * (f5 + f6 + 2 * f7))) /
               5.;
    }
    else if (s2.l == 3 && s1.l == 3 && s1.s == 1 && s1.j == 2)
    {
        return -0.2 *
               (ppi *
                (-50 * pmag * ppmag * quick_pow(x, 4) * f3 +
                 25 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) * f4 -
                 2 * pmag * ppmag * (5 * f3 + f5 - f6) + 6 * pmag * ppmag * quick_pow(x, 2) * (10 * f3 + f5 - f6) +
                 x * (15 * f1 + 15 * f2 + 19 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      3 * quick_pow(pmag, 2) * f5 - 3 * quick_pow(ppmag, 2) * f5 - 3 * quick_pow(pmag, 2) * f6 -
                      3 * quick_pow(ppmag, 2) * f6 + 6 * quick_pow(pmag, 2) * f7 - 6 * quick_pow(ppmag, 2) * f7) +
                 quick_pow(x, 3) *
                     (-25 * f1 - 25 * f2 - 44 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      5 * quick_pow(pmag, 2) * f5 + 5 * quick_pow(ppmag, 2) * f5 + 5 * quick_pow(pmag, 2) * f6 +
                      5 * quick_pow(ppmag, 2) * f6 - 10 * quick_pow(pmag, 2) * f7 + 10 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 3 && s1.l == 3 && s1.s == 0 && s1.j == 3)
    {
        return ppi * x * (-3 + 5 * quick_pow(x, 2)) *
               (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                2 * quick_pow(ppmag, 2) * f7);
    }
    else if (s2.l == 3 && s1.l == 3 && s1.s == 1 && s1.j == 3)
    {
        return (ppi *
                (5 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) * f4 +
                 5 * pmag * ppmag * quick_pow(x, 4) * (f3 + 3 * f5 - 3 * f6) -
                 6 * pmag * ppmag * quick_pow(x, 2) * (f3 + f5 - f6) + pmag * ppmag * (f3 - f5 + f6) +
                 10 * quick_pow(x, 3) *
                     (f1 + f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 + quick_pow(pmag, 2) * f5 +
                      quick_pow(ppmag, 2) * f5 + quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 -
                      2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7) -
                 x * (6 * f1 + 6 * f2 - 5 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      6 * quick_pow(pmag, 2) * f5 + 6 * quick_pow(ppmag, 2) * f5 + 6 * quick_pow(pmag, 2) * f6 +
                      6 * quick_pow(ppmag, 2) * f6 - 12 * quick_pow(pmag, 2) * f7 + 12 * quick_pow(ppmag, 2) * f7))) /
               2.;
    }
    else if (s2.l == 2 && s1.l == 2 && s1.s == 1 && s1.j == 3)
    {
        return -0.14285714285714285 *
               (ppi *
                ((7 - 21 * quick_pow(x, 2)) * f1 + (7 - 21 * quick_pow(x, 2)) * f2 - 28 * pmag * ppmag * x * f3 +
                 28 * pmag * ppmag * quick_pow(x, 3) * f3 + 5 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 16 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                 11 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 + quick_pow(pmag, 2) * f5 +
                 quick_pow(ppmag, 2) * f5 + 6 * pmag * ppmag * x * f5 - 3 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 -
                 3 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 - 10 * pmag * ppmag * quick_pow(x, 3) * f5 +
                 quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 - 6 * pmag * ppmag * x * f6 -
                 3 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 - 3 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 +
                 10 * pmag * ppmag * quick_pow(x, 3) * f6 - 2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7 +
                 6 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 - 6 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7));
    }
    else if (s2.l == 2 && s1.l == 4 && s1.s == 1 && s1.j == 3)
    {
        return -0.14285714285714285 *
               (sqrt(3) * ppi *
                (8 * pmag * ppmag * x * (-3 + 5 * quick_pow(x, 2)) * (f5 - f6) +
                 quick_pow(pmag, 2) * (quick_pow(ppmag, 2) * (1 - 6 * quick_pow(x, 2) + 5 * quick_pow(x, 4)) * f4 +
                                       4 * (-1 + 3 * quick_pow(x, 2)) * (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * (f5 + f6 + 2 * f7)));
    }
    else if (s2.l == 4 && s1.l == 2 && s1.s == 1 && s1.j == 3)
    {
        return -0.14285714285714285 *
               (sqrt(3) * ppi *
                (8 * pmag * ppmag * x * (-3 + 5 * quick_pow(x, 2)) * (f5 - f6) +
                 quick_pow(pmag, 2) * (quick_pow(ppmag, 2) * (1 - 6 * quick_pow(x, 2) + 5 * quick_pow(x, 4)) * f4 +
                                       (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * (f5 + f6 - 2 * f7)) +
                 4 * quick_pow(ppmag, 2) * (-1 + 3 * quick_pow(x, 2)) * (f5 + f6 + 2 * f7)));
    }
    else if (s2.l == 4 && s1.l == 4 && s1.s == 1 && s1.j == 3)
    {
        return (ppi *
                (7 * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * f1 +
                 7 * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * f2 + 210 * pmag * ppmag * x * f3 -
                 700 * pmag * ppmag * quick_pow(x, 3) * f3 + 490 * pmag * ppmag * quick_pow(x, 5) * f3 +
                 27 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 267 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                 485 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 -
                 245 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 - 3 * quick_pow(pmag, 2) * f5 -
                 3 * quick_pow(ppmag, 2) * f5 + 24 * pmag * ppmag * x * f5 +
                 30 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 + 30 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 -
                 40 * pmag * ppmag * quick_pow(x, 3) * f5 - 35 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 -
                 35 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 - 3 * quick_pow(pmag, 2) * f6 -
                 3 * quick_pow(ppmag, 2) * f6 - 24 * pmag * ppmag * x * f6 +
                 30 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 + 30 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 +
                 40 * pmag * ppmag * quick_pow(x, 3) * f6 - 35 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 -
                 35 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 + 6 * quick_pow(pmag, 2) * f7 -
                 6 * quick_pow(ppmag, 2) * f7 - 60 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 +
                 60 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 + 70 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 -
                 70 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7)) /
               28.;
    }
    else if (s2.l == 4 && s1.l == 4 && s1.s == 0 && s1.j == 4)
    {
        return (ppi * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) *
                (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                 quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                 quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                 2 * quick_pow(ppmag, 2) * f7)) /
               4.;
    }
    else if (s2.l == 4 && s1.l == 4 && s1.s == 1 && s1.j == 4)
    {
        return (ppi *
                ((3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * f1 +
                 (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * f2 + 6 * pmag * ppmag * x * f3 -
                 20 * pmag * ppmag * quick_pow(x, 3) * f3 + 14 * pmag * ppmag * quick_pow(x, 5) * f3 -
                 3 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 27 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 -
                 45 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 +
                 21 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 + 3 * quick_pow(pmag, 2) * f5 +
                 3 * quick_pow(ppmag, 2) * f5 - 30 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 -
                 30 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 - 40 * pmag * ppmag * quick_pow(x, 3) * f5 +
                 35 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 + 35 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 +
                 56 * pmag * ppmag * quick_pow(x, 5) * f5 + 3 * quick_pow(pmag, 2) * f6 + 3 * quick_pow(ppmag, 2) * f6 -
                 30 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 - 30 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 +
                 40 * pmag * ppmag * quick_pow(x, 3) * f6 + 35 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 +
                 35 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 - 56 * pmag * ppmag * quick_pow(x, 5) * f6 -
                 6 * quick_pow(pmag, 2) * f7 + 6 * quick_pow(ppmag, 2) * f7 +
                 60 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 - 60 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 -
                 70 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 + 70 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7)) /
               4.;
    }
    else if (s2.l == 3 && s1.l == 3 && s1.s == 1 && s1.j == 4)
    {
        return -0.05555555555555555 *
               (ppi *
                (55 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) * f4 +
                 3 * pmag * ppmag * (9 * f3 - f5 + f6) -
                 6 * pmag * ppmag * quick_pow(x, 2) * (27 * f3 - 5 * f5 + 5 * f6) +
                 5 * pmag * ppmag * quick_pow(x, 4) * (27 * f3 - 7 * f5 + 7 * f6) +
                 3 * x *
                     (18 * f1 + 18 * f2 + 13 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      2 * quick_pow(pmag, 2) * f5 + 2 * quick_pow(ppmag, 2) * f5 + 2 * quick_pow(pmag, 2) * f6 +
                      2 * quick_pow(ppmag, 2) * f6 - 4 * quick_pow(pmag, 2) * f7 + 4 * quick_pow(ppmag, 2) * f7) -
                 2 * quick_pow(x, 3) *
                     (45 * f1 + 45 * f2 + 47 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      5 * quick_pow(pmag, 2) * f5 + 5 * quick_pow(ppmag, 2) * f5 + 5 * quick_pow(pmag, 2) * f6 +
                      5 * quick_pow(ppmag, 2) * f6 - 10 * quick_pow(pmag, 2) * f7 + 10 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 3 && s1.l == 5 && s1.s == 1 && s1.j == 4)
    {
        return -0.1111111111111111 *
               (sqrt(5) * ppi *
                (2 * pmag * ppmag * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) * (3 - 10 * quick_pow(x, 2) + 7 * quick_pow(x, 4)) * f4 +
                      4 * (-3 + 5 * quick_pow(x, 2)) * (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * x * (15 - 70 * quick_pow(x, 2) + 63 * quick_pow(x, 4)) * (f5 + f6 + 2 * f7)));
    }
    else if (s2.l == 5 && s1.l == 3 && s1.s == 1 && s1.j == 4)
    {
        return -0.1111111111111111 *
               (sqrt(5) * ppi *
                (2 * pmag * ppmag * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) * (3 - 10 * quick_pow(x, 2) + 7 * quick_pow(x, 4)) * f4 +
                      (15 - 70 * quick_pow(x, 2) + 63 * quick_pow(x, 4)) * (f5 + f6 - 2 * f7)) +
                 4 * quick_pow(ppmag, 2) * x * (-3 + 5 * quick_pow(x, 2)) * (f5 + f6 + 2 * f7)));
    }
    else if (s2.l == 5 && s1.l == 5 && s1.s == 1 && s1.j == 4)
    {
        return -0.027777777777777776 *
               (ppi *
                (-1134 * pmag * ppmag * quick_pow(x, 6) * f3 +
                 567 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) * f4 -
                 30 * pmag * ppmag * quick_pow(x, 2) * (27 * f3 + 2 * f5 - 2 * f6) +
                 6 * pmag * ppmag * (9 * f3 + f5 - f6) + 70 * pmag * ppmag * quick_pow(x, 4) * (27 * f3 + f5 - f6) +
                 5 * quick_pow(x, 3) *
                     (126 * f1 + 126 * f2 + 169 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      14 * quick_pow(pmag, 2) * f5 - 14 * quick_pow(ppmag, 2) * f5 - 14 * quick_pow(pmag, 2) * f6 -
                      14 * quick_pow(ppmag, 2) * f6 + 28 * quick_pow(pmag, 2) * f7 - 28 * quick_pow(ppmag, 2) * f7) -
                 7 * quick_pow(x, 5) *
                     (81 * f1 + 81 * f2 + 179 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      9 * quick_pow(pmag, 2) * f5 - 9 * quick_pow(ppmag, 2) * f5 - 9 * quick_pow(pmag, 2) * f6 -
                      9 * quick_pow(ppmag, 2) * f6 + 18 * quick_pow(pmag, 2) * f7 - 18 * quick_pow(ppmag, 2) * f7) -
                 3 * x *
                     (45 * f1 + 45 * f2 + 53 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      5 * quick_pow(pmag, 2) * f5 - 5 * quick_pow(ppmag, 2) * f5 - 5 * quick_pow(pmag, 2) * f6 -
                      5 * quick_pow(ppmag, 2) * f6 + 10 * quick_pow(pmag, 2) * f7 - 10 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 5 && s1.l == 5 && s1.s == 0 && s1.j == 5)
    {
        return (ppi * x * (15 - 70 * quick_pow(x, 2) + 63 * quick_pow(x, 4)) *
                (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                 quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                 quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                 2 * quick_pow(ppmag, 2) * f7)) /
               4.;
    }
    else if (s2.l == 5 && s1.l == 5 && s1.s == 1 && s1.j == 5)
    {
        return (ppi *
                (42 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) * f4 +
                 21 * pmag * ppmag * quick_pow(x, 6) * (f3 + 5 * f5 - 5 * f6) -
                 35 * pmag * ppmag * quick_pow(x, 4) * (f3 + 3 * f5 - 3 * f6) +
                 15 * pmag * ppmag * quick_pow(x, 2) * (f3 + f5 - f6) - pmag * ppmag * (f3 - f5 + f6) -
                 70 * quick_pow(x, 3) *
                     (f1 + f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 + quick_pow(pmag, 2) * f5 +
                      quick_pow(ppmag, 2) * f5 + quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 -
                      2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7) +
                 7 * quick_pow(x, 5) *
                     (9 * f1 + 9 * f2 - 14 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      9 * quick_pow(pmag, 2) * f5 + 9 * quick_pow(ppmag, 2) * f5 + 9 * quick_pow(pmag, 2) * f6 +
                      9 * quick_pow(ppmag, 2) * f6 - 18 * quick_pow(pmag, 2) * f7 + 18 * quick_pow(ppmag, 2) * f7) +
                 x * (15 * f1 + 15 * f2 - 14 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      15 * quick_pow(pmag, 2) * f5 + 15 * quick_pow(ppmag, 2) * f5 + 15 * quick_pow(pmag, 2) * f6 +
                      15 * quick_pow(ppmag, 2) * f6 - 30 * quick_pow(pmag, 2) * f7 + 30 * quick_pow(ppmag, 2) * f7))) /
               4.;
    }
    else if (s2.l == 4 && s1.l == 4 && s1.s == 1 && s1.j == 5)
    {
        return (ppi *
                (11 * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * f1 +
                 11 * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * f2 - 264 * pmag * ppmag * x * f3 +
                 880 * pmag * ppmag * quick_pow(x, 3) * f3 - 616 * pmag * ppmag * quick_pow(x, 5) * f3 +
                 27 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 273 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                 505 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 -
                 259 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 + 3 * quick_pow(pmag, 2) * f5 +
                 3 * quick_pow(ppmag, 2) * f5 + 30 * pmag * ppmag * x * f5 -
                 30 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 - 30 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 -
                 140 * pmag * ppmag * quick_pow(x, 3) * f5 + 35 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 +
                 35 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 + 126 * pmag * ppmag * quick_pow(x, 5) * f5 +
                 3 * quick_pow(pmag, 2) * f6 + 3 * quick_pow(ppmag, 2) * f6 - 30 * pmag * ppmag * x * f6 -
                 30 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 - 30 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 +
                 140 * pmag * ppmag * quick_pow(x, 3) * f6 + 35 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 +
                 35 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 - 126 * pmag * ppmag * quick_pow(x, 5) * f6 -
                 6 * quick_pow(pmag, 2) * f7 + 6 * quick_pow(ppmag, 2) * f7 +
                 60 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 - 60 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 -
                 70 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 + 70 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7)) /
               44.;
    }
    else if (s2.l == 4 && s1.l == 6 && s1.s == 1 && s1.j == 5)
    {
        return -0.045454545454545456 *
               (sqrt(7.5) * ppi *
                (4 * pmag * ppmag * x * (15 - 70 * quick_pow(x, 2) + 63 * quick_pow(x, 4)) * (f5 - f6) +
                 quick_pow(pmag, 2) *
                     (quick_pow(ppmag, 2) * (-1 + 15 * quick_pow(x, 2) - 35 * quick_pow(x, 4) + 21 * quick_pow(x, 6)) *
                          f4 +
                      2 * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) *
                     (f5 + f6 + 2 * f7)));
    }
    else if (s2.l == 6 && s1.l == 4 && s1.s == 1 && s1.j == 5)
    {
        return -0.045454545454545456 *
               (sqrt(7.5) * ppi *
                (4 * pmag * ppmag * x * (15 - 70 * quick_pow(x, 2) + 63 * quick_pow(x, 4)) * (f5 - f6) +
                 quick_pow(pmag, 2) *
                     (quick_pow(ppmag, 2) * (-1 + 15 * quick_pow(x, 2) - 35 * quick_pow(x, 4) + 21 * quick_pow(x, 6)) *
                          f4 +
                      (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) *
                          (f5 + f6 - 2 * f7)) +
                 2 * quick_pow(ppmag, 2) * (3 - 30 * quick_pow(x, 2) + 35 * quick_pow(x, 4)) * (f5 + f6 + 2 * f7)));
    }
    else if (s2.l == 6 && s1.l == 6 && s1.s == 1 && s1.j == 5)
    {
        return (ppi *
                (11 * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) * f1 +
                 11 * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) * f2 -
                 770 * pmag * ppmag * x * f3 + 5390 * pmag * ppmag * quick_pow(x, 3) * f3 -
                 9702 * pmag * ppmag * quick_pow(x, 5) * f3 + 5082 * pmag * ppmag * quick_pow(x, 7) * f3 -
                 65 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 1360 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 -
                 4970 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 +
                 6216 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 -
                 2541 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 + 5 * quick_pow(pmag, 2) * f5 +
                 5 * quick_pow(ppmag, 2) * f5 - 60 * pmag * ppmag * x * f5 -
                 105 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 - 105 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 +
                 280 * pmag * ppmag * quick_pow(x, 3) * f5 + 315 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 +
                 315 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 - 252 * pmag * ppmag * quick_pow(x, 5) * f5 -
                 231 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 - 231 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 +
                 5 * quick_pow(pmag, 2) * f6 + 5 * quick_pow(ppmag, 2) * f6 + 60 * pmag * ppmag * x * f6 -
                 105 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 - 105 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 -
                 280 * pmag * ppmag * quick_pow(x, 3) * f6 + 315 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 +
                 315 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 + 252 * pmag * ppmag * quick_pow(x, 5) * f6 -
                 231 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 - 231 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 -
                 10 * quick_pow(pmag, 2) * f7 + 10 * quick_pow(ppmag, 2) * f7 +
                 210 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 - 210 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 -
                 630 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 + 630 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 +
                 462 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 - 462 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7)) /
               88.;
    }
    else if (s2.l == 6 && s1.l == 6 && s1.s == 0 && s1.j == 6)
    {
        return (ppi * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) *
                (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                 quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                 quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                 2 * quick_pow(ppmag, 2) * f7)) /
               8.;
    }
    else if (s2.l == 6 && s1.l == 6 && s1.s == 1 && s1.j == 6)
    {
        return (ppi *
                ((-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) * f1 +
                 (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) * f2 -
                 10 * pmag * ppmag * x * f3 + 70 * pmag * ppmag * quick_pow(x, 3) * f3 -
                 126 * pmag * ppmag * quick_pow(x, 5) * f3 + 66 * pmag * ppmag * quick_pow(x, 7) * f3 +
                 5 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 100 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                 350 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 -
                 420 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 +
                 165 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 - 5 * quick_pow(pmag, 2) * f5 -
                 5 * quick_pow(ppmag, 2) * f5 + 105 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 +
                 105 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 + 140 * pmag * ppmag * quick_pow(x, 3) * f5 -
                 315 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 - 315 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 -
                 504 * pmag * ppmag * quick_pow(x, 5) * f5 + 231 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 +
                 231 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 + 396 * pmag * ppmag * quick_pow(x, 7) * f5 -
                 5 * quick_pow(pmag, 2) * f6 - 5 * quick_pow(ppmag, 2) * f6 +
                 105 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 + 105 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 -
                 140 * pmag * ppmag * quick_pow(x, 3) * f6 - 315 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 -
                 315 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 + 504 * pmag * ppmag * quick_pow(x, 5) * f6 +
                 231 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 + 231 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 -
                 396 * pmag * ppmag * quick_pow(x, 7) * f6 + 10 * quick_pow(pmag, 2) * f7 -
                 10 * quick_pow(ppmag, 2) * f7 - 210 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 +
                 210 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 + 630 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 -
                 630 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 - 462 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 +
                 462 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7)) /
               8.;
    }
    else if (s2.l == 5 && s1.l == 5 && s1.s == 1 && s1.j == 6)
    {
        return -0.019230769230769232 *
               (ppi *
                (588 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) * f4 -
                 5 * pmag * ppmag * (13 * f3 - f5 + f6) +
                 15 * pmag * ppmag * quick_pow(x, 2) * (65 * f3 - 7 * f5 + 7 * f6) -
                 35 * pmag * ppmag * quick_pow(x, 4) * (65 * f3 - 9 * f5 + 9 * f6) +
                 21 * pmag * ppmag * quick_pow(x, 6) * (65 * f3 + 11 * (-f5 + f6)) -
                 5 * x *
                     (39 * f1 + 39 * f2 + 32 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      3 * quick_pow(pmag, 2) * f5 + 3 * quick_pow(ppmag, 2) * f5 + 3 * quick_pow(pmag, 2) * f6 +
                      3 * quick_pow(ppmag, 2) * f6 - 6 * quick_pow(pmag, 2) * f7 + 6 * quick_pow(ppmag, 2) * f7) +
                 10 * quick_pow(x, 3) *
                     (91 * f1 + 91 * f2 + 86 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      7 * quick_pow(pmag, 2) * f5 + 7 * quick_pow(ppmag, 2) * f5 + 7 * quick_pow(pmag, 2) * f6 +
                      7 * quick_pow(ppmag, 2) * f6 - 14 * quick_pow(pmag, 2) * f7 + 14 * quick_pow(ppmag, 2) * f7) -
                 7 * quick_pow(x, 5) *
                     (117 * f1 + 117 * f2 + 184 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      9 * quick_pow(pmag, 2) * f5 + 9 * quick_pow(ppmag, 2) * f5 + 9 * quick_pow(pmag, 2) * f6 +
                      9 * quick_pow(ppmag, 2) * f6 - 18 * quick_pow(pmag, 2) * f7 + 18 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 5 && s1.l == 7 && s1.s == 1 && s1.j == 6)
    {
        return -0.038461538461538464 *
               (sqrt(10.5) * ppi *
                (2 * pmag * ppmag * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) * (-5 + 35 * quick_pow(x, 2) - 63 * quick_pow(x, 4) + 33 * quick_pow(x, 6)) *
                          f4 +
                      2 * (15 - 70 * quick_pow(x, 2) + 63 * quick_pow(x, 4)) * (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * x *
                     (-35 + 315 * quick_pow(x, 2) - 693 * quick_pow(x, 4) + 429 * quick_pow(x, 6)) *
                     (f5 + f6 + 2 * f7)));
    }
    else if (s2.l == 7 && s1.l == 5 && s1.s == 1 && s1.j == 6)
    {
        return -0.038461538461538464 *
               (sqrt(10.5) * ppi *
                (2 * pmag * ppmag * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) * (-5 + 35 * quick_pow(x, 2) - 63 * quick_pow(x, 4) + 33 * quick_pow(x, 6)) *
                          f4 +
                      (-35 + 315 * quick_pow(x, 2) - 693 * quick_pow(x, 4) + 429 * quick_pow(x, 6)) *
                          (f5 + f6 - 2 * f7)) +
                 2 * quick_pow(ppmag, 2) * x * (15 - 70 * quick_pow(x, 2) + 63 * quick_pow(x, 4)) *
                     (f5 + f6 + 2 * f7)));
    }
    else if (s2.l == 7 && s1.l == 7 && s1.s == 1 && s1.j == 6)
    {
        return -0.009615384615384616 *
               (ppi *
                (-11154 * pmag * ppmag * quick_pow(x, 8) * f3 +
                 5577 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) * f4 +
                 70 * pmag * ppmag * quick_pow(x, 2) * (52 * f3 + 3 * f5 - 3 * f6) -
                 10 * pmag * ppmag * (13 * f3 + f5 - f6) - 630 * pmag * ppmag * quick_pow(x, 4) * (26 * f3 + f5 - f6) +
                 462 * pmag * ppmag * quick_pow(x, 6) * (52 * f3 + f5 - f6) -
                 33 * quick_pow(x, 7) *
                     (169 * f1 + 169 * f2 + 454 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      13 * quick_pow(pmag, 2) * f5 - 13 * quick_pow(ppmag, 2) * f5 - 13 * quick_pow(pmag, 2) * f6 -
                      13 * quick_pow(ppmag, 2) * f6 + 26 * quick_pow(pmag, 2) * f7 - 26 * quick_pow(ppmag, 2) * f7) -
                 35 * quick_pow(x, 3) *
                     (117 * f1 + 117 * f2 + 142 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      9 * quick_pow(pmag, 2) * f5 - 9 * quick_pow(ppmag, 2) * f5 - 9 * quick_pow(pmag, 2) * f6 -
                      9 * quick_pow(ppmag, 2) * f6 + 18 * quick_pow(pmag, 2) * f7 - 18 * quick_pow(ppmag, 2) * f7) +
                 5 * x *
                     (91 * f1 + 91 * f2 + 103 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      7 * quick_pow(pmag, 2) * f5 - 7 * quick_pow(ppmag, 2) * f5 - 7 * quick_pow(pmag, 2) * f6 -
                      7 * quick_pow(ppmag, 2) * f6 + 14 * quick_pow(pmag, 2) * f7 - 14 * quick_pow(ppmag, 2) * f7) +
                 693 * quick_pow(x, 5) *
                     (13 * f1 + 13 * f2 + 20 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 - quick_pow(pmag, 2) * f5 -
                      quick_pow(ppmag, 2) * f5 - quick_pow(pmag, 2) * f6 - quick_pow(ppmag, 2) * f6 +
                      2 * quick_pow(pmag, 2) * f7 - 2 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 7 && s1.l == 7 && s1.s == 0 && s1.j == 7)
    {
        return (ppi * x * (-35 + 315 * quick_pow(x, 2) - 693 * quick_pow(x, 4) + 429 * quick_pow(x, 6)) *
                (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                 quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                 quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                 2 * quick_pow(ppmag, 2) * f7)) /
               8.;
    }
    else if (s2.l == 7 && s1.l == 7 && s1.s == 1 && s1.j == 7)
    {
        return (ppi *
                (1287 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) * f4 +
                 429 * pmag * ppmag * quick_pow(x, 8) * (f3 + 7 * f5 - 7 * f6) -
                 924 * pmag * ppmag * quick_pow(x, 6) * (f3 + 5 * f5 - 5 * f6) +
                 630 * pmag * ppmag * quick_pow(x, 4) * (f3 + 3 * f5 - 3 * f6) -
                 140 * pmag * ppmag * quick_pow(x, 2) * (f3 + f5 - f6) + 5 * pmag * ppmag * (f3 - f5 + f6) +
                 1260 * quick_pow(x, 3) *
                     (f1 + f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 + quick_pow(pmag, 2) * f5 +
                      quick_pow(ppmag, 2) * f5 + quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 -
                      2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7) +
                 132 * quick_pow(x, 7) *
                     (13 * f1 + 13 * f2 - 27 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      13 * quick_pow(pmag, 2) * f5 + 13 * quick_pow(ppmag, 2) * f5 + 13 * quick_pow(pmag, 2) * f6 +
                      13 * quick_pow(ppmag, 2) * f6 - 26 * quick_pow(pmag, 2) * f7 + 26 * quick_pow(ppmag, 2) * f7) -
                 126 * quick_pow(x, 5) *
                     (22 * f1 + 22 * f2 - 27 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      22 * quick_pow(pmag, 2) * f5 + 22 * quick_pow(ppmag, 2) * f5 + 22 * quick_pow(pmag, 2) * f6 +
                      22 * quick_pow(ppmag, 2) * f6 - 44 * quick_pow(pmag, 2) * f7 + 44 * quick_pow(ppmag, 2) * f7) -
                 5 * x *
                     (28 * f1 + 28 * f2 - 27 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      28 * quick_pow(pmag, 2) * f5 + 28 * quick_pow(ppmag, 2) * f5 + 28 * quick_pow(pmag, 2) * f6 +
                      28 * quick_pow(ppmag, 2) * f6 - 56 * quick_pow(pmag, 2) * f7 + 56 * quick_pow(ppmag, 2) * f7))) /
               32.;
    }
    else if (s2.l == 6 && s1.l == 6 && s1.s == 1 && s1.j == 7)
    {
        return (ppi *
                (15 * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) * f1 +
                 15 * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) * f2 +
                 900 * pmag * ppmag * x * f3 - 6300 * pmag * ppmag * quick_pow(x, 3) * f3 +
                 11340 * pmag * ppmag * quick_pow(x, 5) * f3 - 5940 * pmag * ppmag * quick_pow(x, 7) * f3 -
                 65 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 1370 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 -
                 5040 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 +
                 6342 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 -
                 2607 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 - 5 * quick_pow(pmag, 2) * f5 -
                 5 * quick_pow(ppmag, 2) * f5 - 70 * pmag * ppmag * x * f5 +
                 105 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 + 105 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 +
                 630 * pmag * ppmag * quick_pow(x, 3) * f5 - 315 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 -
                 315 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 - 1386 * pmag * ppmag * quick_pow(x, 5) * f5 +
                 231 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 + 231 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 +
                 858 * pmag * ppmag * quick_pow(x, 7) * f5 - 5 * quick_pow(pmag, 2) * f6 -
                 5 * quick_pow(ppmag, 2) * f6 + 70 * pmag * ppmag * x * f6 +
                 105 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 + 105 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 -
                 630 * pmag * ppmag * quick_pow(x, 3) * f6 - 315 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 -
                 315 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 + 1386 * pmag * ppmag * quick_pow(x, 5) * f6 +
                 231 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 + 231 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 -
                 858 * pmag * ppmag * quick_pow(x, 7) * f6 + 10 * quick_pow(pmag, 2) * f7 -
                 10 * quick_pow(ppmag, 2) * f7 - 210 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 +
                 210 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 + 630 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 -
                 630 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 - 462 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 +
                 462 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7)) /
               120.;
    }
    else if (s2.l == 6 && s1.l == 8 && s1.s == 1 && s1.j == 7)
    {
        return -0.008333333333333333 *
               (sqrt(3.5) * ppi *
                (16 * pmag * ppmag * x * (-35 + 315 * quick_pow(x, 2) - 693 * quick_pow(x, 4) + 429 * quick_pow(x, 6)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) *
                     (quick_pow(ppmag, 2) *
                          (5 - 140 * quick_pow(x, 2) + 630 * quick_pow(x, 4) - 924 * quick_pow(x, 6) +
                           429 * quick_pow(x, 8)) *
                          f4 +
                      8 * (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) *
                          (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     (f5 + f6 + 2 * f7)));
    }
    else if (s2.l == 8 && s1.l == 6 && s1.s == 1 && s1.j == 7)
    {
        return -0.008333333333333333 *
               (sqrt(3.5) * ppi *
                (16 * pmag * ppmag * x * (-35 + 315 * quick_pow(x, 2) - 693 * quick_pow(x, 4) + 429 * quick_pow(x, 6)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * (quick_pow(ppmag, 2) *
                                           (5 - 140 * quick_pow(x, 2) + 630 * quick_pow(x, 4) - 924 * quick_pow(x, 6) +
                                            429 * quick_pow(x, 8)) *
                                           f4 +
                                       (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                                        6435 * quick_pow(x, 8)) *
                                           (f5 + f6 - 2 * f7)) +
                 8 * quick_pow(ppmag, 2) *
                     (-5 + 105 * quick_pow(x, 2) - 315 * quick_pow(x, 4) + 231 * quick_pow(x, 6)) *
                     (f5 + f6 + 2 * f7)));
    }
    else if (s2.l == 8 && s1.l == 8 && s1.s == 1 && s1.j == 7)
    {
        return (ppi *
                (15 *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     f1 +
                 15 *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     f2 +
                 9450 * pmag * ppmag * x * f3 - 113400 * pmag * ppmag * quick_pow(x, 3) * f3 +
                 374220 * pmag * ppmag * quick_pow(x, 5) * f3 - 463320 * pmag * ppmag * quick_pow(x, 7) * f3 +
                 193050 * pmag * ppmag * quick_pow(x, 9) * f3 + 595 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 21385 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                 131670 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 -
                 297066 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 +
                 282711 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 -
                 96525 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) * f4 -
                 35 * quick_pow(pmag, 2) * f5 - 35 * quick_pow(ppmag, 2) * f5 + 560 * pmag * ppmag * x * f5 +
                 1260 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 + 1260 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 -
                 5040 * pmag * ppmag * quick_pow(x, 3) * f5 - 6930 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 -
                 6930 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 + 11088 * pmag * ppmag * quick_pow(x, 5) * f5 +
                 12012 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 +
                 12012 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 - 6864 * pmag * ppmag * quick_pow(x, 7) * f5 -
                 6435 * quick_pow(pmag, 2) * quick_pow(x, 8) * f5 - 6435 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f5 -
                 35 * quick_pow(pmag, 2) * f6 - 35 * quick_pow(ppmag, 2) * f6 - 560 * pmag * ppmag * x * f6 +
                 1260 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 + 1260 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 +
                 5040 * pmag * ppmag * quick_pow(x, 3) * f6 - 6930 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 -
                 6930 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 - 11088 * pmag * ppmag * quick_pow(x, 5) * f6 +
                 12012 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 +
                 12012 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 + 6864 * pmag * ppmag * quick_pow(x, 7) * f6 -
                 6435 * quick_pow(pmag, 2) * quick_pow(x, 8) * f6 - 6435 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f6 +
                 70 * quick_pow(pmag, 2) * f7 - 70 * quick_pow(ppmag, 2) * f7 -
                 2520 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 + 2520 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 +
                 13860 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 -
                 13860 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 -
                 24024 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 +
                 24024 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7 +
                 12870 * quick_pow(pmag, 2) * quick_pow(x, 8) * f7 -
                 12870 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f7)) /
               960.;
    }
    else if (s2.l == 8 && s1.l == 8 && s1.s == 0 && s1.j == 8)
    {
        return (ppi *
                (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                 6435 * quick_pow(x, 8)) *
                (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                 quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                 quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                 2 * quick_pow(ppmag, 2) * f7)) /
               64.;
    }
    else if (s2.l == 8 && s1.l == 8 && s1.s == 1 && s1.j == 8)
    {
        return (ppi *
                ((35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                  6435 * quick_pow(x, 8)) *
                     f1 +
                 (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                  6435 * quick_pow(x, 8)) *
                     f2 +
                 70 * pmag * ppmag * x * f3 - 840 * pmag * ppmag * quick_pow(x, 3) * f3 +
                 2772 * pmag * ppmag * quick_pow(x, 5) * f3 - 3432 * pmag * ppmag * quick_pow(x, 7) * f3 +
                 1430 * pmag * ppmag * quick_pow(x, 9) * f3 - 35 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 1225 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 -
                 7350 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 +
                 16170 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 -
                 15015 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 +
                 5005 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) * f4 +
                 35 * quick_pow(pmag, 2) * f5 + 35 * quick_pow(ppmag, 2) * f5 -
                 1260 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 - 1260 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 -
                 1680 * pmag * ppmag * quick_pow(x, 3) * f5 + 6930 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 +
                 6930 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 + 11088 * pmag * ppmag * quick_pow(x, 5) * f5 -
                 12012 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 -
                 12012 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 - 20592 * pmag * ppmag * quick_pow(x, 7) * f5 +
                 6435 * quick_pow(pmag, 2) * quick_pow(x, 8) * f5 + 6435 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f5 +
                 11440 * pmag * ppmag * quick_pow(x, 9) * f5 + 35 * quick_pow(pmag, 2) * f6 +
                 35 * quick_pow(ppmag, 2) * f6 - 1260 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 -
                 1260 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 + 1680 * pmag * ppmag * quick_pow(x, 3) * f6 +
                 6930 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 + 6930 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 -
                 11088 * pmag * ppmag * quick_pow(x, 5) * f6 - 12012 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 -
                 12012 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 + 20592 * pmag * ppmag * quick_pow(x, 7) * f6 +
                 6435 * quick_pow(pmag, 2) * quick_pow(x, 8) * f6 + 6435 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f6 -
                 11440 * pmag * ppmag * quick_pow(x, 9) * f6 - 70 * quick_pow(pmag, 2) * f7 +
                 70 * quick_pow(ppmag, 2) * f7 + 2520 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 -
                 2520 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 - 13860 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 +
                 13860 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 +
                 24024 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 -
                 24024 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7 -
                 12870 * quick_pow(pmag, 2) * quick_pow(x, 8) * f7 +
                 12870 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f7)) /
               64.;
    }
    else if (s2.l == 7 && s1.l == 7 && s1.s == 1 && s1.j == 8)
    {
        return -0.001838235294117647 *
               (ppi *
                (22737 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) * f4 +
                 35 * pmag * ppmag * (17 * f3 - f5 + f6) -
                 140 * pmag * ppmag * quick_pow(x, 2) * (119 * f3 - 9 * f5 + 9 * f6) +
                 630 * pmag * ppmag * quick_pow(x, 4) * (119 * f3 + 11 * (-f5 + f6)) -
                 924 * pmag * ppmag * quick_pow(x, 6) * (119 * f3 + 13 * (-f5 + f6)) +
                 429 * pmag * ppmag * quick_pow(x, 8) * (119 * f3 + 15 * (-f5 + f6)) +
                 35 * x *
                     (68 * f1 + 68 * f2 + 59 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      4 * quick_pow(pmag, 2) * f5 + 4 * quick_pow(ppmag, 2) * f5 + 4 * quick_pow(pmag, 2) * f6 +
                      4 * quick_pow(ppmag, 2) * f6 - 8 * quick_pow(pmag, 2) * f7 + 8 * quick_pow(ppmag, 2) * f7) -
                 140 * quick_pow(x, 3) *
                     (153 * f1 + 153 * f2 + 143 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      9 * quick_pow(pmag, 2) * f5 + 9 * quick_pow(ppmag, 2) * f5 + 9 * quick_pow(pmag, 2) * f6 +
                      9 * quick_pow(ppmag, 2) * f6 - 18 * quick_pow(pmag, 2) * f7 + 18 * quick_pow(ppmag, 2) * f7) -
                 132 * quick_pow(x, 7) *
                     (221 * f1 + 221 * f2 + 461 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      13 * quick_pow(pmag, 2) * f5 + 13 * quick_pow(ppmag, 2) * f5 + 13 * quick_pow(pmag, 2) * f6 +
                      13 * quick_pow(ppmag, 2) * f6 - 26 * quick_pow(pmag, 2) * f7 + 26 * quick_pow(ppmag, 2) * f7) +
                 126 * quick_pow(x, 5) *
                     (374 * f1 + 374 * f2 + 445 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      22 * quick_pow(pmag, 2) * f5 + 22 * quick_pow(ppmag, 2) * f5 + 22 * quick_pow(pmag, 2) * f6 +
                      22 * quick_pow(ppmag, 2) * f6 - 44 * quick_pow(pmag, 2) * f7 + 44 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 7 && s1.l == 9 && s1.s == 1 && s1.j == 8)
    {
        return (-3 * ppi *
                (2 * pmag * ppmag *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) *
                          (35 - 420 * quick_pow(x, 2) + 1386 * quick_pow(x, 4) - 1716 * quick_pow(x, 6) +
                           715 * quick_pow(x, 8)) *
                          f4 +
                      8 * (-35 + 315 * quick_pow(x, 2) - 693 * quick_pow(x, 4) + 429 * quick_pow(x, 6)) *
                          (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * x *
                     (315 - 4620 * quick_pow(x, 2) + 18018 * quick_pow(x, 4) - 25740 * quick_pow(x, 6) +
                      12155 * quick_pow(x, 8)) *
                     (f5 + f6 + 2 * f7))) /
               (136. * sqrt(2));
    }
    else if (s2.l == 9 && s1.l == 7 && s1.s == 1 && s1.j == 8)
    {
        return (-3 * ppi *
                (2 * pmag * ppmag *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) *
                          (35 - 420 * quick_pow(x, 2) + 1386 * quick_pow(x, 4) - 1716 * quick_pow(x, 6) +
                           715 * quick_pow(x, 8)) *
                          f4 +
                      (315 - 4620 * quick_pow(x, 2) + 18018 * quick_pow(x, 4) - 25740 * quick_pow(x, 6) +
                       12155 * quick_pow(x, 8)) *
                          (f5 + f6 - 2 * f7)) +
                 8 * quick_pow(ppmag, 2) * x *
                     (-35 + 315 * quick_pow(x, 2) - 693 * quick_pow(x, 4) + 429 * quick_pow(x, 6)) *
                     (f5 + f6 + 2 * f7))) /
               (136. * sqrt(2));
    }
    else if (s2.l == 9 && s1.l == 9 && s1.s == 1 && s1.j == 8)
    {
        return -0.0009191176470588235 *
               (ppi *
                (-413270 * pmag * ppmag * quick_pow(x, 10) * f3 +
                 206635 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) * f4 -
                 630 * pmag * ppmag * quick_pow(x, 2) * (85 * f3 + 4 * f5 - 4 * f6) +
                 4620 * pmag * ppmag * quick_pow(x, 4) * (85 * f3 + 3 * f5 - 3 * f6) -
                 12012 * pmag * ppmag * quick_pow(x, 6) * (85 * f3 + 2 * f5 - 2 * f6) +
                 70 * pmag * ppmag * (17 * f3 + f5 - f6) +
                 12870 * pmag * ppmag * quick_pow(x, 8) * (85 * f3 + f5 - f6) +
                 105 * quick_pow(x, 3) *
                     (748 * f1 + 748 * f2 + 863 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      44 * quick_pow(pmag, 2) * f5 - 44 * quick_pow(ppmag, 2) * f5 - 44 * quick_pow(pmag, 2) * f6 -
                      44 * quick_pow(ppmag, 2) * f6 + 88 * quick_pow(pmag, 2) * f7 - 88 * quick_pow(ppmag, 2) * f7) -
                 462 * quick_pow(x, 5) *
                     (663 * f1 + 663 * f2 + 881 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      39 * quick_pow(pmag, 2) * f5 - 39 * quick_pow(ppmag, 2) * f5 - 39 * quick_pow(pmag, 2) * f6 -
                      39 * quick_pow(ppmag, 2) * f6 + 78 * quick_pow(pmag, 2) * f7 - 78 * quick_pow(ppmag, 2) * f7) +
                 858 * quick_pow(x, 7) *
                     (510 * f1 + 510 * f2 + 899 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      30 * quick_pow(pmag, 2) * f5 - 30 * quick_pow(ppmag, 2) * f5 - 30 * quick_pow(pmag, 2) * f6 -
                      30 * quick_pow(ppmag, 2) * f6 + 60 * quick_pow(pmag, 2) * f7 - 60 * quick_pow(ppmag, 2) * f7) -
                 715 * quick_pow(x, 9) *
                     (289 * f1 + 289 * f2 + 917 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      17 * quick_pow(pmag, 2) * f5 - 17 * quick_pow(ppmag, 2) * f5 - 17 * quick_pow(pmag, 2) * f6 -
                      17 * quick_pow(ppmag, 2) * f6 + 34 * quick_pow(pmag, 2) * f7 - 34 * quick_pow(ppmag, 2) * f7) -
                 35 * x *
                     (153 * f1 + 153 * f2 + 169 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      9 * quick_pow(pmag, 2) * f5 - 9 * quick_pow(ppmag, 2) * f5 - 9 * quick_pow(pmag, 2) * f6 -
                      9 * quick_pow(ppmag, 2) * f6 + 18 * quick_pow(pmag, 2) * f7 - 18 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 9 && s1.l == 9 && s1.s == 0 && s1.j == 9)
    {
        return (ppi * x *
                (315 - 4620 * quick_pow(x, 2) + 18018 * quick_pow(x, 4) - 25740 * quick_pow(x, 6) +
                 12155 * quick_pow(x, 8)) *
                (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                 quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                 quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                 2 * quick_pow(ppmag, 2) * f7)) /
               64.;
    }
    else if (s2.l == 9 && s1.l == 9 && s1.s == 1 && s1.j == 9)
    {
        return (ppi *
                (9724 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) * f4 +
                 2431 * pmag * ppmag * quick_pow(x, 10) * (f3 + 9 * f5 - 9 * f6) -
                 6435 * pmag * ppmag * quick_pow(x, 8) * (f3 + 7 * f5 - 7 * f6) +
                 6006 * pmag * ppmag * quick_pow(x, 6) * (f3 + 5 * f5 - 5 * f6) -
                 2310 * pmag * ppmag * quick_pow(x, 4) * (f3 + 3 * f5 - 3 * f6) +
                 315 * pmag * ppmag * quick_pow(x, 2) * (f3 + f5 - f6) - 7 * pmag * ppmag * (f3 - f5 + f6) -
                 4620 * quick_pow(x, 3) *
                     (f1 + f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 + quick_pow(pmag, 2) * f5 +
                      quick_pow(ppmag, 2) * f5 + quick_pow(pmag, 2) * f6 + quick_pow(ppmag, 2) * f6 -
                      2 * quick_pow(pmag, 2) * f7 + 2 * quick_pow(ppmag, 2) * f7) -
                 1716 * quick_pow(x, 7) *
                     (15 * f1 + 15 * f2 - 22 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      15 * quick_pow(pmag, 2) * f5 + 15 * quick_pow(ppmag, 2) * f5 + 15 * quick_pow(pmag, 2) * f6 +
                      15 * quick_pow(ppmag, 2) * f6 - 30 * quick_pow(pmag, 2) * f7 + 30 * quick_pow(ppmag, 2) * f7) +
                 715 * quick_pow(x, 9) *
                     (17 * f1 + 17 * f2 - 44 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      17 * quick_pow(pmag, 2) * f5 + 17 * quick_pow(ppmag, 2) * f5 + 17 * quick_pow(pmag, 2) * f6 +
                      17 * quick_pow(ppmag, 2) * f6 - 34 * quick_pow(pmag, 2) * f7 + 34 * quick_pow(ppmag, 2) * f7) +
                 462 * quick_pow(x, 5) *
                     (39 * f1 + 39 * f2 - 44 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      39 * quick_pow(pmag, 2) * f5 + 39 * quick_pow(ppmag, 2) * f5 + 39 * quick_pow(pmag, 2) * f6 +
                      39 * quick_pow(ppmag, 2) * f6 - 78 * quick_pow(pmag, 2) * f7 + 78 * quick_pow(ppmag, 2) * f7) +
                 7 * x *
                     (45 * f1 + 45 * f2 - 44 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      45 * quick_pow(pmag, 2) * f5 + 45 * quick_pow(ppmag, 2) * f5 + 45 * quick_pow(pmag, 2) * f6 +
                      45 * quick_pow(ppmag, 2) * f6 - 90 * quick_pow(pmag, 2) * f7 + 90 * quick_pow(ppmag, 2) * f7))) /
               64.;
    }
    else if (s2.l == 8 && s1.l == 8 && s1.s == 1 && s1.j == 9)
    {
        return (ppi *
                (19 *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     f1 +
                 19 *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     f2 -
                 10640 * pmag * ppmag * x * f3 + 127680 * pmag * ppmag * quick_pow(x, 3) * f3 -
                 421344 * pmag * ppmag * quick_pow(x, 5) * f3 + 521664 * pmag * ppmag * quick_pow(x, 7) * f3 -
                 217360 * pmag * ppmag * quick_pow(x, 9) * f3 + 595 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 21455 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                 132510 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 -
                 299838 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 +
                 286143 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 -
                 97955 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) * f4 +
                 35 * quick_pow(pmag, 2) * f5 + 35 * quick_pow(ppmag, 2) * f5 + 630 * pmag * ppmag * x * f5 -
                 1260 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 - 1260 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 -
                 9240 * pmag * ppmag * quick_pow(x, 3) * f5 + 6930 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 +
                 6930 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 + 36036 * pmag * ppmag * quick_pow(x, 5) * f5 -
                 12012 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 -
                 12012 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 - 51480 * pmag * ppmag * quick_pow(x, 7) * f5 +
                 6435 * quick_pow(pmag, 2) * quick_pow(x, 8) * f5 + 6435 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f5 +
                 24310 * pmag * ppmag * quick_pow(x, 9) * f5 + 35 * quick_pow(pmag, 2) * f6 +
                 35 * quick_pow(ppmag, 2) * f6 - 630 * pmag * ppmag * x * f6 -
                 1260 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 - 1260 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 +
                 9240 * pmag * ppmag * quick_pow(x, 3) * f6 + 6930 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 +
                 6930 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 - 36036 * pmag * ppmag * quick_pow(x, 5) * f6 -
                 12012 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 -
                 12012 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 + 51480 * pmag * ppmag * quick_pow(x, 7) * f6 +
                 6435 * quick_pow(pmag, 2) * quick_pow(x, 8) * f6 + 6435 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f6 -
                 24310 * pmag * ppmag * quick_pow(x, 9) * f6 - 70 * quick_pow(pmag, 2) * f7 +
                 70 * quick_pow(ppmag, 2) * f7 + 2520 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 -
                 2520 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 - 13860 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 +
                 13860 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 +
                 24024 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 -
                 24024 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7 -
                 12870 * quick_pow(pmag, 2) * quick_pow(x, 8) * f7 +
                 12870 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f7)) /
               1216.;
    }
    else if (s2.l == 8 && s1.l == 10 && s1.s == 1 && s1.j == 9)
    {
        return (-3 * sqrt(2.5) * ppi *
                (4 * pmag * ppmag * x *
                     (315 - 4620 * quick_pow(x, 2) + 18018 * quick_pow(x, 4) - 25740 * quick_pow(x, 6) +
                      12155 * quick_pow(x, 8)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * (quick_pow(ppmag, 2) *
                                           (-7 + 315 * quick_pow(x, 2) - 2310 * quick_pow(x, 4) +
                                            6006 * quick_pow(x, 6) - 6435 * quick_pow(x, 8) + 2431 * quick_pow(x, 10)) *
                                           f4 +
                                       2 *
                                           (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) -
                                            12012 * quick_pow(x, 6) + 6435 * quick_pow(x, 8)) *
                                           (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) *
                     (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                      109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                     (f5 + f6 + 2 * f7))) /
               608.;
    }
    else if (s2.l == 10 && s1.l == 8 && s1.s == 1 && s1.j == 9)
    {
        return (-3 * sqrt(2.5) * ppi *
                (4 * pmag * ppmag * x *
                     (315 - 4620 * quick_pow(x, 2) + 18018 * quick_pow(x, 4) - 25740 * quick_pow(x, 6) +
                      12155 * quick_pow(x, 8)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * (quick_pow(ppmag, 2) *
                                           (-7 + 315 * quick_pow(x, 2) - 2310 * quick_pow(x, 4) +
                                            6006 * quick_pow(x, 6) - 6435 * quick_pow(x, 8) + 2431 * quick_pow(x, 10)) *
                                           f4 +
                                       (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) +
                                        90090 * quick_pow(x, 6) - 109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                                           (f5 + f6 - 2 * f7)) +
                 2 * quick_pow(ppmag, 2) *
                     (35 - 1260 * quick_pow(x, 2) + 6930 * quick_pow(x, 4) - 12012 * quick_pow(x, 6) +
                      6435 * quick_pow(x, 8)) *
                     (f5 + f6 + 2 * f7))) /
               608.;
    }
    else if (s2.l == 10 && s1.l == 10 && s1.s == 1 && s1.j == 9)
    {
        return (ppi *
                (19 *
                     (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                      109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                     f1 +
                 19 *
                     (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                      109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                     f2 -
                 26334 * pmag * ppmag * x * f3 + 482790 * pmag * ppmag * quick_pow(x, 3) * f3 -
                 2510508 * pmag * ppmag * quick_pow(x, 5) * f3 + 5379660 * pmag * ppmag * quick_pow(x, 7) * f3 -
                 5080790 * pmag * ppmag * quick_pow(x, 9) * f3 + 1755182 * pmag * ppmag * quick_pow(x, 11) * f3 -
                 1323 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 72702 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 -
                 677985 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 +
                 2390388 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 -
                 3906045 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 +
                 2999854 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) * f4 -
                 877591 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) * f4 +
                 63 * quick_pow(pmag, 2) * f5 + 63 * quick_pow(ppmag, 2) * f5 - 1260 * pmag * ppmag * x * f5 -
                 3465 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 - 3465 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 +
                 18480 * pmag * ppmag * quick_pow(x, 3) * f5 + 30030 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 +
                 30030 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 - 72072 * pmag * ppmag * quick_pow(x, 5) * f5 -
                 90090 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 -
                 90090 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 + 102960 * pmag * ppmag * quick_pow(x, 7) * f5 +
                 109395 * quick_pow(pmag, 2) * quick_pow(x, 8) * f5 +
                 109395 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f5 - 48620 * pmag * ppmag * quick_pow(x, 9) * f5 -
                 46189 * quick_pow(pmag, 2) * quick_pow(x, 10) * f5 -
                 46189 * quick_pow(ppmag, 2) * quick_pow(x, 10) * f5 + 63 * quick_pow(pmag, 2) * f6 +
                 63 * quick_pow(ppmag, 2) * f6 + 1260 * pmag * ppmag * x * f6 -
                 3465 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 - 3465 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 -
                 18480 * pmag * ppmag * quick_pow(x, 3) * f6 + 30030 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 +
                 30030 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 + 72072 * pmag * ppmag * quick_pow(x, 5) * f6 -
                 90090 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 -
                 90090 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 - 102960 * pmag * ppmag * quick_pow(x, 7) * f6 +
                 109395 * quick_pow(pmag, 2) * quick_pow(x, 8) * f6 +
                 109395 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f6 + 48620 * pmag * ppmag * quick_pow(x, 9) * f6 -
                 46189 * quick_pow(pmag, 2) * quick_pow(x, 10) * f6 -
                 46189 * quick_pow(ppmag, 2) * quick_pow(x, 10) * f6 - 126 * quick_pow(pmag, 2) * f7 +
                 126 * quick_pow(ppmag, 2) * f7 + 6930 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 -
                 6930 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 - 60060 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 +
                 60060 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 +
                 180180 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 -
                 180180 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7 -
                 218790 * quick_pow(pmag, 2) * quick_pow(x, 8) * f7 +
                 218790 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f7 +
                 92378 * quick_pow(pmag, 2) * quick_pow(x, 10) * f7 -
                 92378 * quick_pow(ppmag, 2) * quick_pow(x, 10) * f7)) /
               2432.;
    }
    else if (s2.l == 10 && s1.l == 10 && s1.s == 0 && s1.j == 10)
    {
        return (ppi *
                (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                 109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                (f1 - 3 * f2 - quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                 quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 - quick_pow(pmag, 2) * f5 -
                 quick_pow(ppmag, 2) * f5 - 2 * pmag * ppmag * x * f5 - quick_pow(pmag, 2) * f6 -
                 quick_pow(ppmag, 2) * f6 + 2 * pmag * ppmag * x * f6 + 2 * quick_pow(pmag, 2) * f7 -
                 2 * quick_pow(ppmag, 2) * f7)) /
               128.;
    }
    else if (s2.l == 10 && s1.l == 10 && s1.s == 1 && s1.j == 10)
    {
        return (ppi *
                ((-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                  109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                     f1 +
                 (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                  109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                     f2 -
                 126 * pmag * ppmag * x * f3 + 2310 * pmag * ppmag * quick_pow(x, 3) * f3 -
                 12012 * pmag * ppmag * quick_pow(x, 5) * f3 + 25740 * pmag * ppmag * quick_pow(x, 7) * f3 -
                 24310 * pmag * ppmag * quick_pow(x, 9) * f3 + 8398 * pmag * ppmag * quick_pow(x, 11) * f3 +
                 63 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                 3402 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) * f4 +
                 31185 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) * f4 -
                 108108 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) * f4 +
                 173745 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) * f4 -
                 131274 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) * f4 +
                 37791 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) * f4 -
                 63 * quick_pow(pmag, 2) * f5 - 63 * quick_pow(ppmag, 2) * f5 +
                 3465 * quick_pow(pmag, 2) * quick_pow(x, 2) * f5 + 3465 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f5 +
                 4620 * pmag * ppmag * quick_pow(x, 3) * f5 - 30030 * quick_pow(pmag, 2) * quick_pow(x, 4) * f5 -
                 30030 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f5 - 48048 * pmag * ppmag * quick_pow(x, 5) * f5 +
                 90090 * quick_pow(pmag, 2) * quick_pow(x, 6) * f5 +
                 90090 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f5 + 154440 * pmag * ppmag * quick_pow(x, 7) * f5 -
                 109395 * quick_pow(pmag, 2) * quick_pow(x, 8) * f5 -
                 109395 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f5 - 194480 * pmag * ppmag * quick_pow(x, 9) * f5 +
                 46189 * quick_pow(pmag, 2) * quick_pow(x, 10) * f5 +
                 46189 * quick_pow(ppmag, 2) * quick_pow(x, 10) * f5 + 83980 * pmag * ppmag * quick_pow(x, 11) * f5 -
                 63 * quick_pow(pmag, 2) * f6 - 63 * quick_pow(ppmag, 2) * f6 +
                 3465 * quick_pow(pmag, 2) * quick_pow(x, 2) * f6 + 3465 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f6 -
                 4620 * pmag * ppmag * quick_pow(x, 3) * f6 - 30030 * quick_pow(pmag, 2) * quick_pow(x, 4) * f6 -
                 30030 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f6 + 48048 * pmag * ppmag * quick_pow(x, 5) * f6 +
                 90090 * quick_pow(pmag, 2) * quick_pow(x, 6) * f6 +
                 90090 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f6 - 154440 * pmag * ppmag * quick_pow(x, 7) * f6 -
                 109395 * quick_pow(pmag, 2) * quick_pow(x, 8) * f6 -
                 109395 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f6 + 194480 * pmag * ppmag * quick_pow(x, 9) * f6 +
                 46189 * quick_pow(pmag, 2) * quick_pow(x, 10) * f6 +
                 46189 * quick_pow(ppmag, 2) * quick_pow(x, 10) * f6 - 83980 * pmag * ppmag * quick_pow(x, 11) * f6 +
                 126 * quick_pow(pmag, 2) * f7 - 126 * quick_pow(ppmag, 2) * f7 -
                 6930 * quick_pow(pmag, 2) * quick_pow(x, 2) * f7 + 6930 * quick_pow(ppmag, 2) * quick_pow(x, 2) * f7 +
                 60060 * quick_pow(pmag, 2) * quick_pow(x, 4) * f7 -
                 60060 * quick_pow(ppmag, 2) * quick_pow(x, 4) * f7 -
                 180180 * quick_pow(pmag, 2) * quick_pow(x, 6) * f7 +
                 180180 * quick_pow(ppmag, 2) * quick_pow(x, 6) * f7 +
                 218790 * quick_pow(pmag, 2) * quick_pow(x, 8) * f7 -
                 218790 * quick_pow(ppmag, 2) * quick_pow(x, 8) * f7 -
                 92378 * quick_pow(pmag, 2) * quick_pow(x, 10) * f7 +
                 92378 * quick_pow(ppmag, 2) * quick_pow(x, 10) * f7)) /
               128.;
    }
    else if (s2.l == 9 && s1.l == 9 && s1.s == 1 && s1.j == 10)
    {
        return -0.000744047619047619 *
               (ppi *
                (209066 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) * f4 -
                 63 * pmag * ppmag * (21 * f3 - f5 + f6) +
                 18018 * pmag * ppmag * quick_pow(x, 6) * (63 * f3 - 5 * f5 + 5 * f6) +
                 315 * pmag * ppmag * quick_pow(x, 2) * (189 * f3 + 11 * (-f5 + f6)) -
                 2310 * pmag * ppmag * quick_pow(x, 4) * (189 * f3 + 13 * (-f5 + f6)) -
                 6435 * pmag * ppmag * quick_pow(x, 8) * (189 * f3 + 17 * (-f5 + f6)) +
                 2431 * pmag * ppmag * quick_pow(x, 10) * (189 * f3 + 19 * (-f5 + f6)) -
                 63 * x *
                     (105 * f1 + 105 * f2 + 94 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      5 * quick_pow(pmag, 2) * f5 + 5 * quick_pow(ppmag, 2) * f5 + 5 * quick_pow(pmag, 2) * f6 +
                      5 * quick_pow(ppmag, 2) * f6 - 10 * quick_pow(pmag, 2) * f7 + 10 * quick_pow(ppmag, 2) * f7) +
                 5148 * quick_pow(x, 7) *
                     (105 * f1 + 105 * f2 + 151 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      5 * quick_pow(pmag, 2) * f5 + 5 * quick_pow(ppmag, 2) * f5 + 5 * quick_pow(pmag, 2) * f6 +
                      5 * quick_pow(ppmag, 2) * f6 - 10 * quick_pow(pmag, 2) * f7 + 10 * quick_pow(ppmag, 2) * f7) -
                 715 * quick_pow(x, 9) *
                     (357 * f1 + 357 * f2 + 926 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      17 * quick_pow(pmag, 2) * f5 + 17 * quick_pow(ppmag, 2) * f5 + 17 * quick_pow(pmag, 2) * f6 +
                      17 * quick_pow(ppmag, 2) * f6 - 34 * quick_pow(pmag, 2) * f7 + 34 * quick_pow(ppmag, 2) * f7) +
                 210 * quick_pow(x, 3) *
                     (462 * f1 + 462 * f2 + 433 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      22 * quick_pow(pmag, 2) * f5 + 22 * quick_pow(ppmag, 2) * f5 + 22 * quick_pow(pmag, 2) * f6 +
                      22 * quick_pow(ppmag, 2) * f6 - 44 * quick_pow(pmag, 2) * f7 + 44 * quick_pow(ppmag, 2) * f7) -
                 462 * quick_pow(x, 5) *
                     (819 * f1 + 819 * f2 + 886 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 +
                      39 * quick_pow(pmag, 2) * f5 + 39 * quick_pow(ppmag, 2) * f5 + 39 * quick_pow(pmag, 2) * f6 +
                      39 * quick_pow(ppmag, 2) * f6 - 78 * quick_pow(pmag, 2) * f7 + 78 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 9 && s1.l == 11 && s1.s == 1 && s1.j == 10)
    {
        return -0.001488095238095238 *
               (sqrt(27.5) * ppi *
                (2 * pmag * ppmag *
                     (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                      109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) *
                          (-63 + 1155 * quick_pow(x, 2) - 6006 * quick_pow(x, 4) + 12870 * quick_pow(x, 6) -
                           12155 * quick_pow(x, 8) + 4199 * quick_pow(x, 10)) *
                          f4 +
                      2 *
                          (315 - 4620 * quick_pow(x, 2) + 18018 * quick_pow(x, 4) - 25740 * quick_pow(x, 6) +
                           12155 * quick_pow(x, 8)) *
                          (f5 + f6 - 2 * f7)) +
                 quick_pow(ppmag, 2) * x *
                     (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                      230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) *
                     (f5 + f6 + 2 * f7)));
    }
    else if (s2.l == 11 && s1.l == 9 && s1.s == 1 && s1.j == 10)
    {
        return -0.001488095238095238 *
               (sqrt(27.5) * ppi *
                (2 * pmag * ppmag *
                     (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                      109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) *
                     (f5 - f6) +
                 quick_pow(pmag, 2) * x *
                     (quick_pow(ppmag, 2) *
                          (-63 + 1155 * quick_pow(x, 2) - 6006 * quick_pow(x, 4) + 12870 * quick_pow(x, 6) -
                           12155 * quick_pow(x, 8) + 4199 * quick_pow(x, 10)) *
                          f4 +
                      (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                       230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) *
                          (f5 + f6 - 2 * f7)) +
                 2 * quick_pow(ppmag, 2) * x *
                     (315 - 4620 * quick_pow(x, 2) + 18018 * quick_pow(x, 4) - 25740 * quick_pow(x, 6) +
                      12155 * quick_pow(x, 8)) *
                     (f5 + f6 + 2 * f7)));
    }
    else if (s2.l == 11 && s1.l == 11 && s1.s == 1 && s1.j == 10)
    {
        return -0.0003720238095238095 *
               (ppi *
                (-3703518 * pmag * ppmag * quick_pow(x, 12) * f3 +
                 1851759 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 13) * f4 +
                 1386 * pmag * ppmag * quick_pow(x, 2) * (126 * f3 + 5 * f5 - 5 * f6) -
                 30030 * pmag * ppmag * quick_pow(x, 4) * (63 * f3 + 2 * f5 - 2 * f6) -
                 126 * pmag * ppmag * (21 * f3 + f5 - f6) +
                 180180 * pmag * ppmag * quick_pow(x, 6) * (42 * f3 + f5 - f6) -
                 218790 * pmag * ppmag * quick_pow(x, 8) * (63 * f3 + f5 - f6) +
                 92378 * pmag * ppmag * quick_pow(x, 10) * (126 * f3 + f5 - f6) -
                 231 * quick_pow(x, 3) *
                     (1365 * f1 + 1365 * f2 + 1528 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      65 * quick_pow(pmag, 2) * f5 - 65 * quick_pow(ppmag, 2) * f5 - 65 * quick_pow(pmag, 2) * f6 -
                      65 * quick_pow(ppmag, 2) * f6 + 130 * quick_pow(pmag, 2) * f7 - 130 * quick_pow(ppmag, 2) * f7) -
                 4199 * quick_pow(x, 11) *
                     (441 * f1 + 441 * f2 + 1616 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      21 * quick_pow(pmag, 2) * f5 - 21 * quick_pow(ppmag, 2) * f5 - 21 * quick_pow(pmag, 2) * f6 -
                      21 * quick_pow(ppmag, 2) * f6 + 42 * quick_pow(pmag, 2) * f7 - 42 * quick_pow(ppmag, 2) * f7) +
                 12155 * quick_pow(x, 9) *
                     (399 * f1 + 399 * f2 + 797 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      19 * quick_pow(pmag, 2) * f5 - 19 * quick_pow(ppmag, 2) * f5 - 19 * quick_pow(pmag, 2) * f6 -
                      19 * quick_pow(ppmag, 2) * f6 + 38 * quick_pow(pmag, 2) * f7 - 38 * quick_pow(ppmag, 2) * f7) -
                 12870 * quick_pow(x, 7) *
                     (357 * f1 + 357 * f2 + 524 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      17 * quick_pow(pmag, 2) * f5 - 17 * quick_pow(ppmag, 2) * f5 - 17 * quick_pow(pmag, 2) * f6 -
                      17 * quick_pow(ppmag, 2) * f6 + 34 * quick_pow(pmag, 2) * f7 - 34 * quick_pow(ppmag, 2) * f7) +
                 63 * x *
                     (231 * f1 + 231 * f2 + 251 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      11 * quick_pow(pmag, 2) * f5 - 11 * quick_pow(ppmag, 2) * f5 - 11 * quick_pow(pmag, 2) * f6 -
                      11 * quick_pow(ppmag, 2) * f6 + 22 * quick_pow(pmag, 2) * f7 - 22 * quick_pow(ppmag, 2) * f7) +
                 15015 * quick_pow(x, 5) *
                     (126 * f1 + 126 * f2 + 155 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * f4 -
                      6 * quick_pow(pmag, 2) * f5 - 6 * quick_pow(ppmag, 2) * f5 - 6 * quick_pow(pmag, 2) * f6 -
                      6 * quick_pow(ppmag, 2) * f6 + 12 * quick_pow(pmag, 2) * f7 - 12 * quick_pow(ppmag, 2) * f7)));
    }
    else if (s2.l == 11 && s1.l == 11 && s1.s == 0 && s1.j == 11)
    {
        return (ppi * x *
                (f1 - 3 * f2 - f5 * quick_pow(pmag, 2) - f6 * quick_pow(pmag, 2) + 2 * f7 * quick_pow(pmag, 2) -
                 f5 * quick_pow(ppmag, 2) - f6 * quick_pow(ppmag, 2) - 2 * f7 * quick_pow(ppmag, 2) -
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) - 2 * f5 * pmag * ppmag * x + 2 * f6 * pmag * ppmag * x +
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2)) *
                (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                 230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10))) /
               128.;
    }
    else if (s2.l == 11 && s1.l == 11 && s1.s == 1 && s1.j == 11)
    {
        return (ppi * (21 * f6 * pmag * ppmag - 1386 * f1 * x - 1386 * f2 * x - 1386 * f6 * quick_pow(pmag, 2) * x +
                       2772 * f7 * quick_pow(pmag, 2) * x - 1386 * f6 * quick_pow(ppmag, 2) * x -
                       2772 * f7 * quick_pow(ppmag, 2) * x + 1365 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * x +
                       1386 * f6 * pmag * ppmag * quick_pow(x, 2) + 30030 * f1 * quick_pow(x, 3) +
                       30030 * f2 * quick_pow(x, 3) + 30030 * f6 * quick_pow(pmag, 2) * quick_pow(x, 3) -
                       60060 * f7 * quick_pow(pmag, 2) * quick_pow(x, 3) +
                       30030 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 3) +
                       60060 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                       30030 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                       45045 * f6 * pmag * ppmag * quick_pow(x, 4) - 180180 * f1 * quick_pow(x, 5) -
                       180180 * f2 * quick_pow(x, 5) - 180180 * f6 * quick_pow(pmag, 2) * quick_pow(x, 5) +
                       360360 * f7 * quick_pow(pmag, 2) * quick_pow(x, 5) -
                       180180 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 5) -
                       360360 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                       195195 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                       300300 * f6 * pmag * ppmag * quick_pow(x, 6) + 437580 * f1 * quick_pow(x, 7) +
                       437580 * f2 * quick_pow(x, 7) + 437580 * f6 * quick_pow(pmag, 2) * quick_pow(x, 7) -
                       875160 * f7 * quick_pow(pmag, 2) * quick_pow(x, 7) +
                       437580 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 7) +
                       875160 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                       557700 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                       765765 * f6 * pmag * ppmag * quick_pow(x, 8) - 461890 * f1 * quick_pow(x, 9) -
                       461890 * f2 * quick_pow(x, 9) - 461890 * f6 * quick_pow(pmag, 2) * quick_pow(x, 9) +
                       923780 * f7 * quick_pow(pmag, 2) * quick_pow(x, 9) -
                       461890 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 9) -
                       923780 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                       790075 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                       831402 * f6 * pmag * ppmag * quick_pow(x, 10) + 176358 * f1 * quick_pow(x, 11) +
                       176358 * f2 * quick_pow(x, 11) + 176358 * f6 * quick_pow(pmag, 2) * quick_pow(x, 11) -
                       352716 * f7 * quick_pow(pmag, 2) * quick_pow(x, 11) +
                       176358 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 11) +
                       352716 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                       545870 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                       323323 * f6 * pmag * ppmag * quick_pow(x, 12) +
                       146965 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 13) +
                       f3 * pmag * ppmag *
                           (21 - 1386 * quick_pow(x, 2) + 15015 * quick_pow(x, 4) - 60060 * quick_pow(x, 6) +
                            109395 * quick_pow(x, 8) - 92378 * quick_pow(x, 10) + 29393 * quick_pow(x, 12)) +
                       f5 * (2 * quick_pow(pmag, 2) * x *
                                 (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                                  230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                             2 * quick_pow(ppmag, 2) * x *
                                 (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                                  230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                             pmag * ppmag *
                                 (-21 - 1386 * quick_pow(x, 2) + 45045 * quick_pow(x, 4) - 300300 * quick_pow(x, 6) +
                                  765765 * quick_pow(x, 8) - 831402 * quick_pow(x, 10) + 323323 * quick_pow(x, 12))))) /
               256.;
    }
    else if (s2.l == 10 && s1.l == 10 && s1.s == 1 && s1.j == 11)
    {
        return (ppi *
                (-63 * f5 * quick_pow(pmag, 2) - 63 * f6 * quick_pow(pmag, 2) + 126 * f7 * quick_pow(pmag, 2) -
                 63 * f5 * quick_pow(ppmag, 2) - 63 * f6 * quick_pow(ppmag, 2) - 126 * f7 * quick_pow(ppmag, 2) -
                 1323 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) + 28980 * f3 * pmag * ppmag * x -
                 1386 * f5 * pmag * ppmag * x + 1386 * f6 * pmag * ppmag * x +
                 3465 * f5 * quick_pow(pmag, 2) * quick_pow(x, 2) + 3465 * f6 * quick_pow(pmag, 2) * quick_pow(x, 2) -
                 6930 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) + 3465 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 3465 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 2) + 6930 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 72828 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 531300 * f3 * pmag * ppmag * quick_pow(x, 3) + 30030 * f5 * pmag * ppmag * quick_pow(x, 3) -
                 30030 * f6 * pmag * ppmag * quick_pow(x, 3) - 30030 * f5 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 30030 * f6 * quick_pow(pmag, 2) * quick_pow(x, 4) + 60060 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 30030 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 30030 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 60060 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 680295 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 2762760 * f3 * pmag * ppmag * quick_pow(x, 5) - 180180 * f5 * pmag * ppmag * quick_pow(x, 5) +
                 180180 * f6 * pmag * ppmag * quick_pow(x, 5) + 90090 * f5 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 90090 * f6 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 180180 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 90090 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 90090 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 180180 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 2402400 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 5920200 * f3 * pmag * ppmag * quick_pow(x, 7) + 437580 * f5 * pmag * ppmag * quick_pow(x, 7) -
                 437580 * f6 * pmag * ppmag * quick_pow(x, 7) - 109395 * f5 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 109395 * f6 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 218790 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 109395 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 109395 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 218790 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 3931785 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 5591300 * f3 * pmag * ppmag * quick_pow(x, 9) - 461890 * f5 * pmag * ppmag * quick_pow(x, 9) +
                 461890 * f6 * pmag * ppmag * quick_pow(x, 9) + 46189 * f5 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 46189 * f6 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 92378 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 46189 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 46189 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 92378 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 3024164 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 1931540 * f3 * pmag * ppmag * quick_pow(x, 11) + 176358 * f5 * pmag * ppmag * quick_pow(x, 11) -
                 176358 * f6 * pmag * ppmag * quick_pow(x, 11) -
                 885989 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 23 * f1 *
                     (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                      109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) +
                 23 * f2 *
                     (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                      109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)))) /
               2944.;
    }
    else if (s2.l == 10 && s1.l == 12 && s1.s == 1 && s1.j == 11)
    {
        return (sqrt(33) * ppi *
                (504 * f7 * quick_pow(pmag, 2) + 462 * f7 * quick_pow(ppmag, 2) +
                 21 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) -
                 27720 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) -
                 36036 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 1386 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 240240 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 450450 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 15015 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 720720 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 2042040 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 60060 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 875160 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 4157010 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 109395 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 369512 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 3879876 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 92378 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 1352078 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 29393 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 f6 * (4 * quick_pow(pmag, 2) *
                           (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                            109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) -
                       8 * pmag * ppmag * x *
                           (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                            230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                       quick_pow(ppmag, 2) *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12))) +
                 f5 * (4 * quick_pow(pmag, 2) *
                           (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                            109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) +
                       8 * pmag * ppmag * x *
                           (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                            230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                       quick_pow(ppmag, 2) *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12))))) /
               2944.;
    }
    else if (s2.l == 12 && s1.l == 10 && s1.s == 1 && s1.j == 11)
    {
        return (sqrt(33) * ppi *
                (-462 * f7 * quick_pow(pmag, 2) - 504 * f7 * quick_pow(ppmag, 2) +
                 21 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) +
                 36036 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) +
                 27720 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 1386 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 450450 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 240240 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 15015 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 2042040 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 720720 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 60060 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 4157010 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 875160 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 109395 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 3879876 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 369512 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 92378 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 1352078 * f7 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 29393 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 f6 * (4 * quick_pow(ppmag, 2) *
                           (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                            109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) -
                       8 * pmag * ppmag * x *
                           (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                            230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                       quick_pow(pmag, 2) *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12))) +
                 f5 * (4 * quick_pow(ppmag, 2) *
                           (-63 + 3465 * quick_pow(x, 2) - 30030 * quick_pow(x, 4) + 90090 * quick_pow(x, 6) -
                            109395 * quick_pow(x, 8) + 46189 * quick_pow(x, 10)) +
                       8 * pmag * ppmag * x *
                           (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                            230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                       quick_pow(pmag, 2) *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12))))) /
               2944.;
    }
    else if (s2.l == 12 && s1.l == 12 && s1.s == 1 && s1.j == 11)
    {
        return (ppi *
                (-231 * f5 * quick_pow(pmag, 2) - 231 * f6 * quick_pow(pmag, 2) + 462 * f7 * quick_pow(pmag, 2) -
                 231 * f5 * quick_pow(ppmag, 2) - 231 * f6 * quick_pow(ppmag, 2) - 462 * f7 * quick_pow(ppmag, 2) +
                 5775 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) + 138138 * f3 * pmag * ppmag * x +
                 5544 * f5 * pmag * ppmag * x - 5544 * f6 * pmag * ppmag * x +
                 18018 * f5 * quick_pow(pmag, 2) * quick_pow(x, 2) + 18018 * f6 * quick_pow(pmag, 2) * quick_pow(x, 2) -
                 36036 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) +
                 18018 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 18018 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 36036 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 450219 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 3591588 * f3 * pmag * ppmag * quick_pow(x, 3) - 120120 * f5 * pmag * ppmag * quick_pow(x, 3) +
                 120120 * f6 * pmag * ppmag * quick_pow(x, 3) - 225225 * f5 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 225225 * f6 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 450450 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 225225 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 225225 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 450450 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 5924919 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 26936910 * f3 * pmag * ppmag * quick_pow(x, 5) + 720720 * f5 * pmag * ppmag * quick_pow(x, 5) -
                 720720 * f6 * pmag * ppmag * quick_pow(x, 5) + 1021020 * f5 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 1021020 * f6 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 2042040 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 1021020 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 1021020 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 2042040 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 29984955 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 87224280 * f3 * pmag * ppmag * quick_pow(x, 7) - 1750320 * f5 * pmag * ppmag * quick_pow(x, 7) +
                 1750320 * f6 * pmag * ppmag * quick_pow(x, 7) - 2078505 * f5 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 2078505 * f6 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 4157010 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 2078505 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 2078505 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 4157010 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 73695765 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 138105110 * f3 * pmag * ppmag * quick_pow(x, 9) + 1847560 * f5 * pmag * ppmag * quick_pow(x, 9) -
                 1847560 * f6 * pmag * ppmag * quick_pow(x, 9) + 1939938 * f5 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 1939938 * f6 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 3879876 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 1939938 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 1939938 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 3879876 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 94456505 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 105462084 * f3 * pmag * ppmag * quick_pow(x, 11) - 705432 * f5 * pmag * ppmag * quick_pow(x, 11) +
                 705432 * f6 * pmag * ppmag * quick_pow(x, 11) - 676039 * f5 * quick_pow(pmag, 2) * quick_pow(x, 12) -
                 676039 * f6 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 1352078 * f7 * quick_pow(pmag, 2) * quick_pow(x, 12) -
                 676039 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 676039 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 1352078 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 60814117 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 31097794 * f3 * pmag * ppmag * quick_pow(x, 13) -
                 15548897 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 23 * f1 *
                     (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                      2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                 23 * f2 *
                     (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                      2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)))) /
               11776.;
    }
    else if (s2.l == 12 && s1.l == 12 && s1.s == 0 && s1.j == 12)
    {
        return (ppi *
                (f1 - 3 * f2 - f5 * quick_pow(pmag, 2) - f6 * quick_pow(pmag, 2) + 2 * f7 * quick_pow(pmag, 2) -
                 f5 * quick_pow(ppmag, 2) - f6 * quick_pow(ppmag, 2) - 2 * f7 * quick_pow(ppmag, 2) -
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) - 2 * f5 * pmag * ppmag * x + 2 * f6 * pmag * ppmag * x +
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2)) *
                (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                 2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12))) /
               512.;
    }
    else if (s2.l == 12 && s1.l == 12 && s1.s == 1 && s1.j == 12)
    {
        return (ppi *
                (231 * f5 * quick_pow(pmag, 2) + 231 * f6 * quick_pow(pmag, 2) - 462 * f7 * quick_pow(pmag, 2) +
                 231 * f5 * quick_pow(ppmag, 2) + 231 * f6 * quick_pow(ppmag, 2) + 462 * f7 * quick_pow(ppmag, 2) -
                 231 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) + 462 * f3 * pmag * ppmag * x -
                 18018 * f5 * quick_pow(pmag, 2) * quick_pow(x, 2) - 18018 * f6 * quick_pow(pmag, 2) * quick_pow(x, 2) +
                 36036 * f7 * quick_pow(pmag, 2) * quick_pow(x, 2) -
                 18018 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 18018 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 36036 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 2) +
                 17787 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 2) -
                 12012 * f3 * pmag * ppmag * quick_pow(x, 3) - 24024 * f5 * pmag * ppmag * quick_pow(x, 3) +
                 24024 * f6 * pmag * ppmag * quick_pow(x, 3) + 225225 * f5 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 225225 * f6 * quick_pow(pmag, 2) * quick_pow(x, 4) -
                 450450 * f7 * quick_pow(pmag, 2) * quick_pow(x, 4) +
                 225225 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 225225 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 450450 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 4) -
                 231231 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 4) +
                 90090 * f3 * pmag * ppmag * quick_pow(x, 5) + 360360 * f5 * pmag * ppmag * quick_pow(x, 5) -
                 360360 * f6 * pmag * ppmag * quick_pow(x, 5) - 1021020 * f5 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 1021020 * f6 * quick_pow(pmag, 2) * quick_pow(x, 6) +
                 2042040 * f7 * quick_pow(pmag, 2) * quick_pow(x, 6) -
                 1021020 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 1021020 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 2042040 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 6) +
                 1156155 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 6) -
                 291720 * f3 * pmag * ppmag * quick_pow(x, 7) - 1750320 * f5 * pmag * ppmag * quick_pow(x, 7) +
                 1750320 * f6 * pmag * ppmag * quick_pow(x, 7) + 2078505 * f5 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 2078505 * f6 * quick_pow(pmag, 2) * quick_pow(x, 8) -
                 4157010 * f7 * quick_pow(pmag, 2) * quick_pow(x, 8) +
                 2078505 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 2078505 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 4157010 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 8) -
                 2807805 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 8) +
                 461890 * f3 * pmag * ppmag * quick_pow(x, 9) + 3695120 * f5 * pmag * ppmag * quick_pow(x, 9) -
                 3695120 * f6 * pmag * ppmag * quick_pow(x, 9) - 1939938 * f5 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 1939938 * f6 * quick_pow(pmag, 2) * quick_pow(x, 10) +
                 3879876 * f7 * quick_pow(pmag, 2) * quick_pow(x, 10) -
                 1939938 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 1939938 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 3879876 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 10) +
                 3556553 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 10) -
                 352716 * f3 * pmag * ppmag * quick_pow(x, 11) - 3527160 * f5 * pmag * ppmag * quick_pow(x, 11) +
                 3527160 * f6 * pmag * ppmag * quick_pow(x, 11) + 676039 * f5 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 676039 * f6 * quick_pow(pmag, 2) * quick_pow(x, 12) -
                 1352078 * f7 * quick_pow(pmag, 2) * quick_pow(x, 12) +
                 676039 * f5 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 676039 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 1352078 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 12) -
                 2263261 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 12) +
                 104006 * f3 * pmag * ppmag * quick_pow(x, 13) + 1248072 * f5 * pmag * ppmag * quick_pow(x, 13) -
                 1248072 * f6 * pmag * ppmag * quick_pow(x, 13) +
                 572033 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 14) +
                 f1 * (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                       2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                 f2 * (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                       2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)))) /
               512.;
    }
    else if (s2.l == 11 && s1.l == 11 && s1.s == 1 && s1.j == 12)
    {
        return -0.00015625 *
               (ppi *
                (231 * f6 * pmag * ppmag + 34650 * f1 * x + 34650 * f2 * x + 1386 * f6 * quick_pow(pmag, 2) * x -
                 2772 * f7 * quick_pow(pmag, 2) * x + 1386 * f6 * quick_pow(ppmag, 2) * x +
                 2772 * f7 * quick_pow(ppmag, 2) * x + 31647 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * x -
                 18018 * f6 * pmag * ppmag * quick_pow(x, 2) - 750750 * f1 * quick_pow(x, 3) -
                 750750 * f2 * quick_pow(x, 3) - 30030 * f6 * quick_pow(pmag, 2) * quick_pow(x, 3) +
                 60060 * f7 * quick_pow(pmag, 2) * quick_pow(x, 3) -
                 30030 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                 60060 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                 707322 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 3) +
                 225225 * f6 * pmag * ppmag * quick_pow(x, 4) + 4504500 * f1 * quick_pow(x, 5) +
                 4504500 * f2 * quick_pow(x, 5) + 180180 * f6 * quick_pow(pmag, 2) * quick_pow(x, 5) -
                 360360 * f7 * quick_pow(pmag, 2) * quick_pow(x, 5) +
                 180180 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                 360360 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                 4669665 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) -
                 1021020 * f6 * pmag * ppmag * quick_pow(x, 6) - 10939500 * f1 * quick_pow(x, 7) -
                 10939500 * f2 * quick_pow(x, 7) - 437580 * f6 * quick_pow(pmag, 2) * quick_pow(x, 7) +
                 875160 * f7 * quick_pow(pmag, 2) * quick_pow(x, 7) -
                 437580 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                 875160 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                 13547820 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) +
                 2078505 * f6 * pmag * ppmag * quick_pow(x, 8) + 11547250 * f1 * quick_pow(x, 9) +
                 11547250 * f2 * quick_pow(x, 9) + 461890 * f6 * quick_pow(pmag, 2) * quick_pow(x, 9) -
                 923780 * f7 * quick_pow(pmag, 2) * quick_pow(x, 9) +
                 461890 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                 923780 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                 19484465 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) -
                 1939938 * f6 * pmag * ppmag * quick_pow(x, 10) - 4408950 * f1 * quick_pow(x, 11) -
                 4408950 * f2 * quick_pow(x, 11) - 176358 * f6 * quick_pow(pmag, 2) * quick_pow(x, 11) +
                 352716 * f7 * quick_pow(pmag, 2) * quick_pow(x, 11) -
                 176358 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                 352716 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                 13663546 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) +
                 676039 * f6 * pmag * ppmag * quick_pow(x, 12) +
                 3732911 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 13) +
                 275 * f3 * pmag * ppmag *
                     (21 - 1386 * quick_pow(x, 2) + 15015 * quick_pow(x, 4) - 60060 * quick_pow(x, 6) +
                      109395 * quick_pow(x, 8) - 92378 * quick_pow(x, 10) + 29393 * quick_pow(x, 12)) +
                 f5 * (2 * quick_pow(ppmag, 2) * x *
                           (693 - 15015 * quick_pow(x, 2) + 90090 * quick_pow(x, 4) - 218790 * quick_pow(x, 6) +
                            230945 * quick_pow(x, 8) - 88179 * quick_pow(x, 10)) -
                       2 * quick_pow(pmag, 2) * x *
                           (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                            230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                       pmag * ppmag *
                           (-231 + 18018 * quick_pow(x, 2) - 225225 * quick_pow(x, 4) + 1021020 * quick_pow(x, 6) -
                            2078505 * quick_pow(x, 8) + 1939938 * quick_pow(x, 10) - 676039 * quick_pow(x, 12)))));
    }
    else if (s2.l == 11 && s1.l == 13 && s1.s == 1 && s1.j == 12)
    {
        return (sqrt(39) * ppi *
                (4 * f6 * quick_pow(pmag, 2) * x *
                     (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                      230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * x *
                     (231 - 6006 * quick_pow(x, 2) + 45045 * quick_pow(x, 4) - 145860 * quick_pow(x, 6) +
                      230945 * quick_pow(x, 8) - 176358 * quick_pow(x, 10) + 52003 * quick_pow(x, 12)) -
                 2 * f6 * pmag * ppmag *
                     (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                      2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                 f6 * quick_pow(ppmag, 2) * x *
                     (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                      4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) -
                 2 * f7 * x *
                     (4 * quick_pow(pmag, 2) *
                          (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                           230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                      quick_pow(ppmag, 2) *
                          (-3003 + 90090 * quick_pow(x, 2) - 765765 * quick_pow(x, 4) + 2771340 * quick_pow(x, 6) -
                           4849845 * quick_pow(x, 8) + 4056234 * quick_pow(x, 10) - 1300075 * quick_pow(x, 12))) +
                 f5 * (4 * quick_pow(pmag, 2) * x *
                           (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                            230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                       2 * pmag * ppmag *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                       quick_pow(ppmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12))))) /
               3200.;
    }
    else if (s2.l == 13 && s1.l == 11 && s1.s == 1 && s1.j == 12)
    {
        return (sqrt(39) * ppi *
                (4 * f6 * quick_pow(ppmag, 2) * x *
                     (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                      230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                 f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * x *
                     (231 - 6006 * quick_pow(x, 2) + 45045 * quick_pow(x, 4) - 145860 * quick_pow(x, 6) +
                      230945 * quick_pow(x, 8) - 176358 * quick_pow(x, 10) + 52003 * quick_pow(x, 12)) -
                 2 * f6 * pmag * ppmag *
                     (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                      2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                 f6 * quick_pow(pmag, 2) * x *
                     (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                      4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) -
                 2 * f7 * x *
                     (4 * quick_pow(ppmag, 2) *
                          (693 - 15015 * quick_pow(x, 2) + 90090 * quick_pow(x, 4) - 218790 * quick_pow(x, 6) +
                           230945 * quick_pow(x, 8) - 88179 * quick_pow(x, 10)) +
                      quick_pow(pmag, 2) *
                          (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                           4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12))) +
                 f5 * (4 * quick_pow(ppmag, 2) * x *
                           (-693 + 15015 * quick_pow(x, 2) - 90090 * quick_pow(x, 4) + 218790 * quick_pow(x, 6) -
                            230945 * quick_pow(x, 8) + 88179 * quick_pow(x, 10)) +
                       2 * pmag * ppmag *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                       quick_pow(pmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12))))) /
               3200.;
    }
    else if (s2.l == 13 && s1.l == 13 && s1.s == 1 && s1.j == 12)
    {
        return (ppi *
                (462 * f6 * pmag * ppmag + 75075 * f1 * x + 75075 * f2 * x - 3003 * f6 * quick_pow(pmag, 2) * x +
                 6006 * f7 * quick_pow(pmag, 2) * x - 3003 * f6 * quick_pow(ppmag, 2) * x -
                 6006 * f7 * quick_pow(ppmag, 2) * x + 80619 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * x -
                 36036 * f6 * pmag * ppmag * quick_pow(x, 2) - 2252250 * f1 * quick_pow(x, 3) -
                 2252250 * f2 * quick_pow(x, 3) + 90090 * f6 * quick_pow(pmag, 2) * quick_pow(x, 3) -
                 180180 * f7 * quick_pow(pmag, 2) * quick_pow(x, 3) +
                 90090 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 3) +
                 180180 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 3) -
                 2471469 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 3) +
                 450450 * f6 * pmag * ppmag * quick_pow(x, 4) + 19144125 * f1 * quick_pow(x, 5) +
                 19144125 * f2 * quick_pow(x, 5) - 765765 * f6 * quick_pow(pmag, 2) * quick_pow(x, 5) +
                 1531530 * f7 * quick_pow(pmag, 2) * quick_pow(x, 5) -
                 765765 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 5) -
                 1531530 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 5) +
                 22477455 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 5) -
                 2042040 * f6 * pmag * ppmag * quick_pow(x, 6) - 69283500 * f1 * quick_pow(x, 7) -
                 69283500 * f2 * quick_pow(x, 7) + 2771340 * f6 * quick_pow(pmag, 2) * quick_pow(x, 7) -
                 5542680 * f7 * quick_pow(pmag, 2) * quick_pow(x, 7) +
                 2771340 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 7) +
                 5542680 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 7) -
                 91928265 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 7) +
                 4157010 * f6 * pmag * ppmag * quick_pow(x, 8) + 121246125 * f1 * quick_pow(x, 9) +
                 121246125 * f2 * quick_pow(x, 9) - 4849845 * f6 * quick_pow(pmag, 2) * quick_pow(x, 9) +
                 9699690 * f7 * quick_pow(pmag, 2) * quick_pow(x, 9) -
                 4849845 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 9) -
                 9699690 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 9) +
                 196072305 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 9) -
                 3879876 * f6 * pmag * ppmag * quick_pow(x, 10) - 101405850 * f1 * quick_pow(x, 11) -
                 101405850 * f2 * quick_pow(x, 11) + 4056234 * f6 * quick_pow(pmag, 2) * quick_pow(x, 11) -
                 8112468 * f7 * quick_pow(pmag, 2) * quick_pow(x, 11) +
                 4056234 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 11) +
                 8112468 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 11) -
                 226884567 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 11) +
                 1352078 * f6 * pmag * ppmag * quick_pow(x, 12) + 32501875 * f1 * quick_pow(x, 13) +
                 32501875 * f2 * quick_pow(x, 13) - 1300075 * f6 * quick_pow(pmag, 2) * quick_pow(x, 13) +
                 2600150 * f7 * quick_pow(pmag, 2) * quick_pow(x, 13) -
                 1300075 * f6 * quick_pow(ppmag, 2) * quick_pow(x, 13) -
                 2600150 * f7 * quick_pow(ppmag, 2) * quick_pow(x, 13) +
                 135155797 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 13) -
                 32501875 * f4 * quick_pow(pmag, 2) * quick_pow(ppmag, 2) * quick_pow(x, 15) +
                 350 * f3 * pmag * ppmag *
                     (-33 + 3003 * quick_pow(x, 2) - 45045 * quick_pow(x, 4) + 255255 * quick_pow(x, 6) -
                      692835 * quick_pow(x, 8) + 969969 * quick_pow(x, 10) - 676039 * quick_pow(x, 12) +
                      185725 * quick_pow(x, 14)) -
                 f5 * (2 * pmag * ppmag *
                           (231 - 18018 * quick_pow(x, 2) + 225225 * quick_pow(x, 4) - 1021020 * quick_pow(x, 6) +
                            2078505 * quick_pow(x, 8) - 1939938 * quick_pow(x, 10) + 676039 * quick_pow(x, 12)) +
                       quick_pow(pmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12)) +
                       quick_pow(ppmag, 2) * x *
                           (3003 - 90090 * quick_pow(x, 2) + 765765 * quick_pow(x, 4) - 2771340 * quick_pow(x, 6) +
                            4849845 * quick_pow(x, 8) - 4056234 * quick_pow(x, 10) + 1300075 * quick_pow(x, 12))))) /
               12800.;
    }
    else
    {
        error_message_print_abort("J out of aPWD method!");
    }
    return 0;
}
/**/

// ome interaction in isospin space.
// isospin_channel can be 1, 2, 3, 4.
// 1: Lambda N -> Lambda N  (I=1/2)
// 2: Lambda N -> Sigma  N  (I=1/2)
// 3: Sigma  N -> Sigma  N  (I=1/2)
// 4: Sigma  N -> Sigma  N  (I=3/2)
double V_isospin_ome(const int &isospin_channel, const states::LSJ_State &s1, const states::LSJ_State &s2,
                     const YN::YN_configs &configs)
{
    double alpha = configs.alpha;
    double ff_para = configs.mb_coupling * configs.mb_coupling;

    // Constants for long-range pion exchange coefficients
    double long_range_pion_exchange_coeff_1 = 0.0;
    double long_range_eta_exchange_coeff_1 = (2.0 / 3.0) * (1.0 - alpha) * (4.0 * alpha - 1.0) * ff_para;
    double long_range_kaon_exchange_coeff_1 = -(1.0 / 3.0) * (1.0 + 2.0 * alpha) * (1.0 + 2.0 * alpha) * ff_para;

    double long_range_pion_exchange_coeff_2 = 2.0 * (1.0 - alpha) * ff_para;
    double long_range_eta_exchange_coeff_2 = 0.0;
    double long_range_kaon_exchange_coeff_2 = -(1.0 + 2.0 * alpha) * (1.0 - 2.0 * alpha) * ff_para;

    double long_range_pion_exchange_coeff_3 = 4.0 * alpha * ff_para;
    double long_range_eta_exchange_coeff_3 = -(2.0 / 3.0) * (1.0 - alpha) * (4.0 * alpha - 1.0) * ff_para;
    double long_range_kaon_exchange_coeff_3 = (1.0 - 2.0 * alpha) * (1.0 - 2.0 * alpha) * ff_para;

    double long_range_pion_exchange_coeff_4 = -2.0 * alpha * ff_para;
    double long_range_eta_exchange_coeff_4 = -(2.0 / 3.0) * (1.0 - alpha) * (4.0 * alpha - 1.0) * ff_para;
    double long_range_kaon_exchange_coeff_4 = -2.0 * (1.0 - 2.0 * alpha) * (1.0 - 2.0 * alpha) * ff_para;

    double pion_exchange_coeff = 0.0;
    double kaon_exchange_coeff = 0.0;
    double eta_exchange_coeff = 0.0;
    if (isospin_channel == 1)
    {
        pion_exchange_coeff = long_range_pion_exchange_coeff_1;
        kaon_exchange_coeff = long_range_kaon_exchange_coeff_1;
        eta_exchange_coeff = long_range_eta_exchange_coeff_1;
    }
    else if (isospin_channel == 2)
    {
        pion_exchange_coeff = long_range_pion_exchange_coeff_2;
        kaon_exchange_coeff = long_range_kaon_exchange_coeff_2;
        eta_exchange_coeff = long_range_eta_exchange_coeff_2;
    }
    else if (isospin_channel == 3)
    {
        pion_exchange_coeff = long_range_pion_exchange_coeff_3;
        kaon_exchange_coeff = long_range_kaon_exchange_coeff_3;
        eta_exchange_coeff = long_range_eta_exchange_coeff_3;
    }
    else if (isospin_channel == 4)
    {
        pion_exchange_coeff = long_range_pion_exchange_coeff_4;
        kaon_exchange_coeff = long_range_kaon_exchange_coeff_4;
        eta_exchange_coeff = long_range_eta_exchange_coeff_4;
    }
    else
    {
        std::cerr << "Isospin not in the table!" << std::endl;
        std::exit(-1);
    }

    std::vector<double> masslist = mass_correction(isospin_channel, configs);
    double mass_pion = masslist[0];
    double mass_kaon = masslist[1];
    double mass_eta = masslist[2];

    double pmag = s1.momentum;
    double ppmag = s2.momentum;

    constexpr int number = 16;
    double x, w;
    double f1, f2, f3, f4, f5, f6, f7, f8, f6p, f6e, f1k, f2k, f5k, fa;
    double temp = 0.0;
#pragma omp parallel for private(x, w, f1, f2, f3, f4, f5, f6, f7, f8, f6p, f6e, f1k, f2k, f5k, fa) reduction(+ : temp)
    for (int i = 0; i < number; i = i + 1)
    {
        x = constants::gauss_legendre_zeros[i];
        w = constants::gauss_legendre_weights[i];
        f1 = 0.0;
        f2 = 0.0;
        f3 = 0.0;
        f4 = 0.0;
        f5 = 0.0;
        f6 = 0.0;
        f7 = 0.0;
        f8 = 0.0;

        f6p = pion_exchange_coeff / (pmag * pmag + ppmag * ppmag - 2.0 * pmag * ppmag * x + mass_pion * mass_pion);
        f6e = eta_exchange_coeff / (pmag * pmag + ppmag * ppmag - 2.0 * pmag * ppmag * x + mass_eta * mass_eta);

        f1k = kaon_exchange_coeff / (pmag * pmag + ppmag * ppmag + 2.0 * pmag * ppmag * x + mass_kaon * mass_kaon) *
              (-0.5) * (pmag * pmag + ppmag * ppmag + 2.0 * pmag * ppmag * x);
        f2k = kaon_exchange_coeff / (pmag * pmag + ppmag * ppmag + 2.0 * pmag * ppmag * x + mass_kaon * mass_kaon) *
              (-0.5) * (-pmag * pmag - ppmag * ppmag - 2.0 * pmag * ppmag * x);
        f5k = kaon_exchange_coeff / (pmag * pmag + ppmag * ppmag + 2.0 * pmag * ppmag * x + mass_kaon * mass_kaon) *
              (-0.5) * (2.0);

        if (configs.is_exchange_pion)
        {
            f6 = f6 + f6p;
        }
        if (configs.is_exchange_eta)
        {
            f6 = f6 + f6e;
        }
        if (configs.is_exchange_kaon)
        {
            f1 = f1 + f1k;
            f2 = f2 + f2k;
            f5 = f5 + f5k;
        }

        fa = V_kernal(s1, s2, f1, f2, f3, f4, f5, f6, f7, f8, x);
        temp = temp + fa * w;
    }
    return temp;
}

// contact interaction in isospin space.
double V_isospin_contact(const int &isospin_channel, const states::LSJ_State &s1, const states::LSJ_State &s2,
                         const YN::YN_configs &configs)
{
    if (isospin_channel == 1)
    {
        if (s1 == s2 && s1.l == 0 && s1.s == 0 && s1.j == 0)
        {
            return configs.C_ll_1s0; // 1S0 channel
        }
        else if (s1 == s2 && s1.l == 0 && s1.s == 1 && s1.j == 1)
        {
            return configs.C_ll_3s1; // 3S1 channel
        }
        else
        {
            return 0.0;
        }
    }
    else if (isospin_channel == 2)
    {
        if (s1 == s2 && s1.l == 0 && s1.s == 0 && s1.j == 0)
        {
            return configs.C_ls_1s0; // 1S0 channel
        }
        else if (s1 == s2 && s1.l == 0 && s1.s == 1 && s1.j == 1)
        {
            return configs.C_ls_3s1; // 3S1 channel
        }
        else
        {
            return 0.0;
        }
    }
    else if (isospin_channel == 3)
    {
        if (s1 == s2 && s1.l == 0 && s1.s == 0 && s1.j == 0)
        {
            return configs.CC_ss_1s0; // 1S0 channel
        }
        else if (s1 == s2 && s1.l == 0 && s1.s == 1 && s1.j == 1)
        {
            return configs.CC_ss_3s1; // 3S1 channel
        }
        else
        {
            return 0.0;
        }
    }
    else if (isospin_channel == 4)
    {
        if (s1 == s2 && s1.l == 0 && s1.s == 0 && s1.j == 0)
        {
            return configs.C_ss_1s0; // 1S0 channel
        }
        else if (s1 == s2 && s1.l == 0 && s1.s == 1 && s1.j == 1)
        {
            return configs.C_ss_3s1; // 3S1 channel
        }
        else
        {
            return 0.0;
        }
    }
    else
    {
        return 0.0;
    }
}

// LO YN interaction in isospin space.
// chanel 1 : Lambda N -> Lambda N , I = 1/2
// chanel 2 : Lambda N -> Sigma  N , I = 1/2
// chanel 3 : Sigma  N -> Sigma  N , I = 1/2
// chanel 4 : Sigma  N -> Sigma  N , I = 3/2
double V_isospin(const int &isospin_channel, const states::LSJ_State &s1, const states::LSJ_State &s2,
                 const YN::YN_configs &configs)
{
    return V_isospin_contact(isospin_channel, s1, s2, configs) + V_isospin_ome(isospin_channel, s1, s2, configs);
}

double V_ome_np(const states::LSJ_State &s1, const states::LSJ_State &s2)
{
    constexpr double lp = -48.7276522179;

    double pmag = s1.momentum;
    double ppmag = s2.momentum;
    constexpr double m_pi_0 = 0.1349766;
    constexpr double m_pi_p = 0.1395702;
    constexpr double m_pi_m = 0.1395702;

    constexpr int number = 16;
    int i;
    double x, w;
    double f1, f2, f3, f4, f5, f6, f7, f8, f6p0, f6pp, f6pm, f6_T0, f6_T1, fa;
    double temp = 0.0;
#pragma omp parallel for private(x,w,f1, f2, f3, f4, f5, f6, f7, f8, f6p0, f6pp, f6pm, f6_T0, f6_T1, fa) reduction(+ : temp)
    for (i = 0; i < number; i = i + 1)
    {
        x = constants::gauss_legendre_zeros[i];
        w = constants::gauss_legendre_weights[i];
        f1 = 0.0;
        f2 = 0.0;
        f3 = 0.0;
        f4 = 0.0;
        f5 = 0.0;
        f7 = 0.0;
        f8 = 0.0;

        f6p0 = lp / (pmag * pmag + ppmag * ppmag - 2.0 * pmag * ppmag * x + m_pi_0 * m_pi_0);
        f6pp = lp / (pmag * pmag + ppmag * ppmag - 2.0 * pmag * ppmag * x + m_pi_p * m_pi_p);
        f6pm = lp / (pmag * pmag + ppmag * ppmag - 2.0 * pmag * ppmag * x + m_pi_m * m_pi_m);

        f6_T0 = -f6p0 - 2.0 * f6pp;
        f6_T1 = -f6p0 + 2.0 * f6pp;
        f6;
        if ((s1.l + s1.s) % 2 == 0)
        {
            f6 = f6_T1;
        }
        else
        {
            f6 = f6_T0;
        }

        fa = V_kernal(s1, s2, f1, f2, f3, f4, f5, f6, f7, f8, x);

        temp = temp + fa * w;
    }
    return temp;
}

double V_contact_np(const states::LSJ_State &s1, const states::LSJ_State &s2)
{
    if (s1 == s2 && s1.l == 0 && s1.s == 0 && s1.j == 0)
    {
        return -1115.64593; // 1S0 channel
    }
    else if (s1 == s2 && s1.l == 0 && s1.s == 1 && s1.j == 1)
    {
        return -826.251323; // 3S1 channel
    }
    else
    {
        return 0.0;
    }
}

} // end namespace interaction_aPWD

#endif // INTERACTION_aPWD_HPP
