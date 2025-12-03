#pragma once
#ifndef WIGNER_SIGNS_HPP
#define WIGNER_SIGNS_HPP

#include "array_vector_class/array_vector_class.hpp"
#include "basic_math/basic_math.hpp"
#include "constants.hpp"
#include <cmath>
#include <cstring>
#include <iostream>
#include <string>

namespace Wigner_signs
{

using namespace array_vector;
using std::complex;
using std::max;
using std::min;
using std::string;

// Wigner signs and associated routines
// ------------------------------------

// Factorial n! for a double x=n which is in fact an integer.
// ----------------------------------------------------------
double factorial(const double x)
{
    const int n = basic_math::make_int(x);

    return basic_math::factorial(n);
}

// Double factorial n!! for a double x=n which is in fact an integer.
// ------------------------------------------------------------------
double double_factorial(const double x)
{
    const int n = basic_math::make_int(x);

    return basic_math::doublefactorial(n);
}

// Test to know if the three j's verify the triangle relation (integers)
// ---------------------------------------------------------------------
bool is_it_triangle_integer(const int j1, const int j2, const int j3)
{
    return ((abs(j1 - j2) <= j3) && (j1 + j2 >= j3));
}

// Test to know if a double is a integer.
// -----------------------------------------
bool is_it_integer(const double x) { return (fabs(x - rint(x)) < constants::precision); }

// Test to know if the three j's verify the triangle relation.
// -----------------------------------------------------------
bool is_it_triangle(const double j1, const double j2, const double j3)
{
    return (is_it_integer(j1 + j2 + j3) && (basic_math::make_int(abs(j1 - j2) - j3) <= 0) &&
            (basic_math::make_int(j1 + j2 - j3) >= 0));
}

// Wigner 3j table.
// ----------------
// See K. Schulten , R.G. Gordon , Comput. Phys. Commun. , Vol. 11 , (1976) p. 269 for method and notations.
// This a very stable method , with full numerical accuracy for parameters ~ 1000.
// One must have jmin <= jmax. No test is made.
//
// All non trivially zero Wigner 3j symbols W(j , j2 , j3 , m1 , m2 , m3) are calculated , with |j2-j3| <= j <= j2+j3 .
//
// If max (|m1| , |j2-j3|) = j2+j3 , there is only only symbol in the table equal to (-1)^(j2-j3-m1)/sqrt[2.[j2+j3] +
// 1].
//
// In other cases , the following recurrence relation is used :
// j.A(j + 1).W(j + 1) + B(j).W(j) + (j + 1).A(j).W(j - 1) = 0 , for jmin = max (|m1| , |j2-j3|) < j < jmax = j2+j3 ,
// with : W(j) = Wigner_3j (j , j2 , j3 , m1 , m2 , m3). A(j) = sqrt ([j - (j2-j3)^2][(j2+j3 + 1)^2 - j^2][j^2 - m1^2])
// B(j) = -(2j + 1)[m1.j2.(j2 + 1) - m1.j3.(j3 + 1) - j.(j + 1).(m3-m2)]
//
// The recurrence relation is stable only for increasing |W(j)| , so that forward and backward recursions are used.
//
// For forward recursion : W(jmin) = 1 (arbitrary value to be normalized).
//                         W(jmin + 1) = -B(jmin)/jmin/A(jmin + 1) if jmin > 0 , as W(jmin - 1) = 0 and W(jmin) = 1 ,
//                         -(m3-m2)/A(jmin + 1) if jmin = 0 , The formula for jmin = 0 is the limit of -B(j)/j/A(j + 1)
//                         for j2=j3 (necessary to have jmin=0) with j -> 0. There is no problem of other zero
//                         denominator as A(j + 1) > 0 for jmin < j < jmax.
//
// For backward recursion : W(jmax) = 1 (arbitrary value to be normalized).
//                          W(jmax - 1) = -B(jmax)/[jmax + 1]/A(jmax) , as W(jmax + 1) = 0 and W(jmax) = 1.
//                          There is no problem of zero denominator as A(j) > 0 for jmin < j < jmax.
//
// In order to avoid overflows , W[forward/backward] is multiplied by 1E-5 in case |W[forward/backward](j)| > 1E5 during
// recursion.
//
// For large angular momenta , |W(j)| increases very quickly at jmin and jmax , so that both recursions are stable
// until an intermediate j=j_int. It is determined with the forward recursion with the condition |B(j_int)/j_int/A(j_int
// + 1)| minimal. In order to avoid side effects , j_int can be a bit before or after the true minimum. With both
// recursions , W[forward] is known up to a normalization constant from jmin to j_int and so is W[backward] from j_int
// to jmax. W[forward] and W[backward] are matched at j_int using the value of lambda giving the minimum of : \sum_{i
// \in {-1 , 0 , 1}} (lambda.W[forward](j_int+i) - W[backward](j_int+i))^2 W[forward/backward](j_int+i) are set to 0 if
// j_int+i < jmin or j_int+i > jmax for i \in {-1 , 0 , 1}. This expression insures that the denominator of the lambda
// expression cannot be zero or too small. One then has : lambda = [\sum_{i \in {-1 , 0 , 1}}
// W[forward](j_int+i).W[backward](j_int+i)]/[\sum_{i \in {-1 , 0 , 1}} W[forward](j_int+i)^2]. For small angular
// momenta , the method works also as one cannot have instabilities in this case.
//
// After matching W[forward] and W[backward] , the norm of W is calculated with the conditions :
// \sum_{j : jmin->jmax} (2j + 1).W(j)^2 = 1 (normality of Wigner 3j symbols)
// sign (W(jmax)) = (-1)^(j2-j3-m1) (phase convention)
//
// Variables
// ---------
// j2 , j3 , m1 , m2 , m3 : parameters of the Wigner 3j symbol , so it is : | j  j2 j3 |
//                                                                 | m1 m2 m3 |
// jmin0 , jmin , jmax : |j2-j3| , max(|m1| , |j2-j3|) , j2+j3
// N : number of j's between jmin and jmax. It is jmax-jmin + 1.
// Wig_table : table of Wigner 3j symbols between jmin and jmax to be calculated. Wig_table(i) = W(jmin+i) , i in [0:N -
// 1]. jmin0_square , B_const , m_const , jmax_p_1_square , m1_square : constants used in A and B tables. They are
// (j2-j3)^2 , m1.j2.(j2 + 1) - m1.j3.(j3 + 1) , (jmax + 1)^2 , m1^2. A , B , Wig_forw , Wig_back : tables A , B and
// Wigner signs for forward and backward recursions. j , j_square , Wig_j : values of j , j^2 , and Wigner sign of j for
// loops with jmin < j < jmax. i0 , int : j_int = jmin + i_int , with i_int = i0 to be determined , i_int is const but
// i0 is not. is_it_max : false if one has not reached the minimal value of |B(j)/j/A(j + 1)| , true if one has.
// one_over_den : 1/j/A(j + 1) for forward recursion and 1/[j + 1]/A(j) for backward recursion.
// alpha , beta : -B(j)/j/A(j + 1) and -(j + 1).A(j)/j/A(j + 1) for forward recursion , -j.A(j + 1)/[j + 1]/A(j) and
// -B(j)/j/A(j + 1) for backward recursion. abs_alpha , abs_alpha_bef , abs_alpha_bef_bef : |B(j)/j/A(j + 1)| , |B(j -
// 1)/[j - 1]/A(j)| and |B(j-2)/[j-2]/A(j - 1)|.
//                                             They are used to determine the minimal value of |B(j)/j/A(j + 1)| during
//                                             forward recursion. The bef are initialized to constants::INFINITE_NUMBER
//                                             (=1E300).
// num_int_m1 , den_int_m1 , den_int_p1 , num_int_p1 : W[forward](j_int+i).W[backward](j_int+i)] and
// W[forward](j_int+i)^2 for i=-1 and i=1. lambda : matching constant for W[forward] and W[backward] norm_square :
// \sum_{j : jmin->jmax} (2j + 1).W(j)^2 one_over_norm_wig : (-1)^(j2-j3-m1).sign (W(jmax))/sqrt[\sum_{j : jmin->jmax}
// (2j + 1).W(j)^2]

void Wigner_3j_tab_calc(const double j2, const double j3, const double m1, const double m2, const double m3,
                        class array_vector::array<double> &Wig_table)
{
    const double jmin0 = abs(j2 - j3);

    const double jmin = max(jmin0, abs(m1));

    const double jmax = j2 + j3;

    const int N = basic_math::make_int(jmax - jmin) + 1;

    if (N == 1)
    {
        Wig_table(0) = basic_math::minus_one_pow(j2 - j3 - m1) / sqrt(2.0 * jmax + 1.0);

        return;
    }

    const double jmin0_square = jmin0 * jmin0;

    const double B_const = m1 * (j2 * (j2 + 1) - j3 * (j3 + 1));

    const double m_const = m3 - m2;

    const double jmax_p_1_square = (jmax + 1.0) * (jmax + 1.0);

    const double m1_square = m1 * m1;

    class array_vector::array<double> A(N);
    class array_vector::array<double> B(N);

    class array_vector::array<double> Wig_forw(N);
    class array_vector::array<double> Wig_back(N);

    for (int i = 0; i < N; i++)
    {
        const double j = i + jmin;

        const double j_square = j * j;

        A(i) = sqrt(abs((j_square - jmin0_square) * (jmax_p_1_square - j_square) * (j_square - m1_square)));

        B(i) = -(j + j + 1.0) * (B_const - (j_square + j) * m_const);
    }

    Wig_forw(0) = Wig_back(N - 1) = 1.0;

    Wig_forw(1) = (jmin == 0.0) ? (-m_const / A(1)) : (-B(0) / jmin / A(1));

    Wig_back(N - 2) = -B(N - 1) / A(N - 1) / (jmax + 1.0);

    int i0 = 1;

    bool is_it_max = false;

    double abs_alpha_bef = constants::INFINITE_NUMBER;

    double abs_alpha_bef_bef = constants::INFINITE_NUMBER;

    while ((!is_it_max) && (i0 < N - 1))
    {
        const double j = jmin + i0;

        const double one_over_den = 1.0 / (A(i0 + 1) * j);

        const double alpha = -B(i0) * one_over_den;

        const double beta = -(j + 1.0) * A(i0) * one_over_den;

        const double abs_alpha = abs(alpha);

        Wig_forw(i0 + 1) = alpha * Wig_forw(i0) + beta * Wig_forw(i0 - 1);

        if (abs(Wig_forw(i0 + 1)) > 1E5)
        {
            for (int ii = 0; ii <= i0 + 1; ii++)
                Wig_forw(ii) *= 1E-5;
        }

        if ((abs_alpha_bef < abs_alpha_bef_bef) && (abs_alpha_bef < abs_alpha))
            is_it_max = true;

        abs_alpha_bef_bef = abs_alpha_bef;

        abs_alpha_bef = abs_alpha;

        i0++;
    }

    const int i_int = i0;

    if (i_int + 1 < N)
    {
        const double j = jmin + i_int;

        const double one_over_den = 1.0 / (A(i_int + 1) * j);

        const double alpha = -B(i_int) * one_over_den;

        const double beta = -(j + 1.0) * A(i_int) * one_over_den;

        Wig_forw(i_int + 1) = alpha * Wig_forw(i_int) + beta * Wig_forw(i_int - 1);
    }

    for (int i = N - 2; i >= i_int; i--)
    {
        const double j = jmin + i;

        const double one_over_den = 1.0 / (A(i) * (j + 1.0));

        const double alpha = -B(i) * one_over_den;

        const double beta = -j * A(i + 1) * one_over_den;

        Wig_back(i - 1) = beta * Wig_back(i + 1) + alpha * Wig_back(i);

        if (abs(Wig_back(i - 1)) > 1E5)
        {
            for (int ii = i - 1; ii < N; ii++)
                Wig_back(ii) *= 1E-5;
        }
    }

    const double num_int_p1 = (i_int + 1 < N) ? (Wig_forw(i_int + 1) * Wig_back(i_int + 1)) : (0);
    const double den_int_p1 = (i_int + 1 < N) ? (Wig_forw(i_int + 1) * Wig_forw(i_int + 1)) : (0);

    const double num_int_m1 = (i_int >= 1) ? (Wig_forw(i_int - 1) * Wig_back(i_int - 1)) : (0);
    const double den_int_m1 = (i_int - 1 >= 0) ? (Wig_forw(i_int - 1) * Wig_forw(i_int - 1)) : (0);

    const double lambda = (num_int_p1 + Wig_forw(i_int) * Wig_back(i_int) + num_int_m1) /
                          (den_int_p1 + Wig_forw(i_int) * Wig_forw(i_int) + den_int_m1);

    for (int i = 0; i <= i_int; i++)
        Wig_forw(i) *= lambda;

    double norm_square = 0.0;

    for (int i = 0; i < N; i++)
    {
        const double j = jmin + i;

        const double Wig_j = (i <= i_int) ? (Wig_forw(i)) : (Wig_back(i));

        norm_square += (2.0 * j + 1.0) * Wig_j * Wig_j;
    }

    const double one_over_norm_wig =
        basic_math::minus_one_pow(j2 - j3 - m1) * basic_math::SIGN(Wig_back(N - 1)) / sqrt(norm_square);

    for (int i = 0; i < N; i++)
        Wig_table(i) = (i <= i_int) ? (Wig_forw(i) * one_over_norm_wig) : (Wig_back(i) * one_over_norm_wig);
}

// Wigner 3j.
// ----------------
// See K. Schulten , R.G. Gordon , Comput. Phys. Commun. , Vol. 11 , (1976) p. 269 for method and notations.
//
// First , it is checked if the Wigner 3j is not a trivial zero , in which case 0 is returned.
// In other cases , one uses the method explained in Wigner_3j_tab_calc.
// One chooses the even permutation of angular momenta which demands the least number of calculations in
// Wigner_3j_tab_calc. It is the one which makes the dimension N of Wig_table as small as possible.
//
// Variables
// ---------
// j1 , j2 , j3 , m1 , m2 , m3 : parameters of the Wigner 3j symbol , so it is : | j1 j2 j3 |
//                                                                    | m1 m2 m3 |
// m_sum : m1 + m2 + m3
// jmin0_12 , jmin_12 , jmax_12 : |j1-j2| , max(|m3| , |j1-j2|) , j1+j2
// jmin0_23 , jmin_23 , jmax_23 : |j2-j3| , max(|m1| , |j2-j3|) , j2+j3
// jmin0_13 , jmin_13 , jmax_13 : |j1-j3| , max(|m2| , |j1-j3|) , j1+j3
// N_12 : number of j's between jmin_12 and jmax_12. It is jmax_12-jmin_12 + 1.
// N_23 : number of j's between jmin_23 and jmax_23. It is jmax_23-jmin_23 + 1.
// N_13 : number of j's between jmin_13 and jmax_13. It is jmax_13-jmin_13 + 1.
// N : minimum of N_12 , N_23 , N_13
// Wig_table : table of Wigner 3j of N elements.
// j1_index : index of j1 in Wig_table. It is j1-jmin_23.
// j2_index : index of j2 in Wig_table. It is j2-jmin_13.
// j3_index : index of j3 in Wig_table. It is j3-jmin_12.

double Wigner_3j(const double j1, const double j2, const double j3, const double m1, const double m2, const double m3)
{
    const double m_sum = m1 + m2 + m3;

    if (!is_it_integer(m_sum) || !is_it_triangle(j1, j2, j3) || !is_it_integer(j1 - m1) || !is_it_integer(j2 - m2) ||
        !is_it_integer(j3 - m3))
        return 0.0;

    if ((rint(m_sum) != 0.0) || (rint(abs(m1) - j1) > 0.0) || (rint(abs(m2) - j2) > 0.0) || (rint(abs(m3) - j3) > 0.0))
        return 0.0;

    const double jmin0_12 = abs(j1 - j2), jmin_12 = max(jmin0_12, abs(m3)), jmax_12 = j1 + j2;
    const double jmin0_23 = abs(j2 - j3), jmin_23 = max(jmin0_23, abs(m1)), jmax_23 = j2 + j3;
    const double jmin0_13 = abs(j1 - j3), jmin_13 = max(jmin0_13, abs(m2)), jmax_13 = j1 + j3;

    const int N_12 = basic_math::make_int(jmax_12 - jmin_12) + 1;
    const int N_23 = basic_math::make_int(jmax_23 - jmin_23) + 1;
    const int N_13 = basic_math::make_int(jmax_13 - jmin_13) + 1;

    const int N = min(N_12, min(N_13, N_23));

    class array_vector::array<double> Wig_table(N);

    if (N == N_12)
    {
        Wigner_3j_tab_calc(j1, j2, m3, m1, m2, Wig_table);

        const int j3_index = basic_math::make_int(j3 - jmin_12);

        return Wig_table(j3_index);
    }

    if (N == N_13)
    {
        Wigner_3j_tab_calc(j3, j1, m2, m3, m1, Wig_table);

        const int j2_index = basic_math::make_int(j2 - jmin_13);

        return Wig_table(j2_index);
    }

    if (N == N_23)
    {
        Wigner_3j_tab_calc(j2, j3, m1, m2, m3, Wig_table);

        const int j1_index = basic_math::make_int(j1 - jmin_23);

        return Wig_table(j1_index);
    }

    return constants::NADA;
}

// Clebsch - Gordan.
// -----------------
// It is calculated with the corresponding 3j.

double Clebsch_Gordan(const double j1, const double m1, const double j2, const double m2, const double J,
                      const double M)
{
    return basic_math::hat(J) * basic_math::minus_one_pow(j1 - j2 + M) * Wigner_3j(j1, j2, J, m1, m2, -M);
}

// Wigner 6j table
// ---------------
// See K. Schulten , R.G. Gordon , Comput. Phys. Commun. , Vol. 11 , (1976) p. 269 for method and notations.
// This a very stable method , with full numerical accuracy for parameters ~ 1000.
// One must have jmin <= jmax. No test is made.
//
// All non trivially zero Wigner 6j symbols W(j , j2 , j3 , l1 , l2 , l3) are calculated , with |j2-j3| <= j <= j2+j3 .
//
// If max (|j2-j3| , |l2-l3|) = min (j2+j3 , l2+l3) , there is one symbol in the table equal to
// (-1)^(j2+j3+l2+l3)/sqrt[(2.[j2+j3] + 1).(2.l1 + 1)].
//
// In other cases , the following recurrence relation is used :
// j.E(j + 1).W(j + 1) + F(j).W(j) + (j + 1).E(j).W(j - 1) = 0 , for  jmin = max (|j2-j3| , |l2-l3|) < j < jmax = min
// (j2+j3 , l2+l3) , with : W(j) = Wigner_6j (j , j2 , j3 , l1 , l2 , l3). E(j) = sqrt ([j^2 - (j2-j3)^2].[(j2+j3 + 1)^2
// - j^2].[j^2 - (l2-l3)^2].[(l2+l3 + 1)^2 - j^2]) F(j) = (2.j + 1).[j(j + 1)[-j(j + 1)+j2(j2 + 1)+j3(j3 + 1)] + l2(l2 +
// 1)[j(j + 1)+j2(j2 + 1)-j3(j3 + 1)] + l3(l3 + 1)[j(j + 1)-j2(j2 + 1)+j3(j3 + 1)] - 2.j(j + 1).l1(l1 + 1)]
//
// This relation is stable only for increasing |W(j)| , so that forward and backward recursions are used.
//
// For forward recursion : W(jmin) = 1 (arbitrary value to be normalized).
//                         W(jmin + 1) = -F(jmin)/jmin/E(jmin + 1) if jmin > 0 , as W(jmin - 1) = 0 and W(jmin) = 1 ,
//                         2[l1(l1 + 1)-l2(l2 + 1)-j2(j2 + 1)]/E(jmin + 1) if jmin = 0. The formula for jmin = 0 is the
//                         limit of -F(j)/j/E(j + 1) for j2=j3 and l2=l3 (necessary to have jmin=0) for j -> 0. There is
//                         no other problem of zero denominator as E(j + 1) > 0 for jmin < j < jmax.
//
// For backward recursion : W(jmax) = 1 (arbitrary value to be normalized).
//                          W(jmax - 1) = -F(jmax)/[jmax + 1]/E(jmax) , as W(jmax + 1) = 0 and W(jmax) = 1.
//                          There is no problem of zero denominator as E(j) > 0 for jmin < j < jmax.
//
// In order to avoid overflows , W[forward/backward] is multiplied by 1E-5 in case |W[forward/backward](j)| > 1E5 during
// recursion.
//
// For large angular momenta , |W(j)| increases very quickly at jmin and jmax , so that both recursions are stable
// until an intermediate j=j_int. It is determined with the forward recursion with condition |F(j_int)/j_int/E(j_int +
// 1)| minimal. In order to avoid side effects , j_int can be a bit before or after the true minimum. With both
// recursions , W[forward] is known up to a normalization constant from jmin to j_int and so is W[backward] from j_int
// to jmax. W[forward] and W[backward] are matched at j_int using the value of lambda giving the minimum of : \sum_{i
// \in {-1 , 0 , 1}} (lambda.W[forward](j_int+i) - W[backward](j_int+i))^2 This expression insures that the denominator
// of the lambda expression is not zero or too small. W[forward/backward](j_int+i) are set to 0 if j_int+i < jmin or
// j_int+i > jmax for i \in {-1 , 0 , 1}. One then has : lambda = [\sum_{i \in {-1 , 0 , 1}}
// W[forward](j_int+i).W[backward](j_int+i)]/[\sum_{i \in {-1 , 0 , 1}} W[forward](j_int+i)^2]. For small angular
// momenta , the method works also as one cannot have instabilities in this case.
//
// After matching W[forward] and W[backward] , the norm of W is calculated with the conditions :
// \sum_{j : jmin->jmax} (2j + 1).(2.l1 + 1).W(j)^2 = 1 (normality of Wigner 6j symbols)
// sign (W(jmax)) = (-1)^(j2+j3+l2+l3) (phase convention)
//
// Variables
// ---------
// j , j2 , j3 , l1 , l2 , l3 : parameters of the Wigner 6j symbol , so it is : | j  j2 j3 |
//                                                                              | l1 l2 l3 |
//
// jmin0 , lmin , jmin , jmax0 , lmax , jmax : |j2-j3| , |l2-l3| , max(|j2-j3| , |l2-l3|) , j2+j3 , l2+l3 , min(l2+l3 ,
// j2+j3). N : number of j's between jmin and jmax. It is jmax-jmin + 1. Wig_table : table of Wigner 6j symbols between
// jmin and jmax to be calculated. Wig_table(i) = W(jmin+i) , i in [0:N - 1]. jmin0_square , jmax0_p_1_square ,
// lmin_square : constants used in E and F tables. They are (j2-j3)^2 , (j2+j3 + 1)^2 , (l2-l3)^2 j2_j2_p1 , j3_j3_p1 ,
// l1_l1_p1 , l2_l2_p1 : constants used in E and F tables. They are j2(j2 + 1) , j3(j3 + 1) , l1(l1 + 1) , l2(l2 + 1)
// jjp1_l1_l1_p1 : j(j + 1).l1(l1 + 1)
// E , F , Wig_forw , Wig_back : tables E , F and Wigner signs for forward and backward recursions.
// j , j_square , jjp1 , Wig_j : values of j , j^2 , j(j + 1) and Wigner sign of j for loops with jmin < j < jmax.
// i0 , int : j_int = jmin + i_int , with i_int = i0 to be determined , i_int is const but i0 is not.
// is_it_max : false if one has not reached the minimal value of |F(j)/j/E(j + 1)| , true if one has.
// one_over_den : 1/j/E(j + 1) for forward recursion and 1/[j + 1]/E(j) for backward recursion.
// alpha , beta : -F(j)/j/E(j + 1) and -(j + 1).E(j)/j/E(j + 1) for forward recursion , -j.E(j + 1)/[j + 1]/E(j) and
// -F(j)/j/E(j + 1) for backward recursion. abs_alpha , abs_alpha_bef , abs_alpha_bef_bef : |F(j)/j/E(j + 1)| , |F(j -
// 1)/[j - 1]/E(j)| and |F(j-2)/[j-2]/E(j - 1)|.
//                                             They are used to determine the minimal value of |F(j)/j/E(j + 1)| during
//                                             forward recursion. The bef are initialized to constants::INFINITE_NUMBER
//                                             (=1E300).
// num_int_m1 , den_int_m1 , den_int_p1 , num_int_p1 : W[forward](j_int+i).W[backward](j_int+i)] and
// W[forward](j_int+i)^2 for i=-1 and i=1. lambda : matching constant for W[forward] and W[backward] norm_square :
// \sum_{j : jmin->jmax} (2j + 1).(2.l1 + 1).W(j)^2 one_over_norm_wig : (-1)^(j2+j3+l2+l3).sign (W(jmax))/sqrt[\sum_{j :
// jmin->jmax} (2j + 1).(2.l1 + 1).W(j)^2]

void Wigner_6j_tab_calc(const double j2, const double j3, const double l1, const double l2, const double l3,
                        class array_vector::array<double> &Wig_table)
{
    const double jmin0 = abs(j2 - j3);

    const double lmin = abs(l2 - l3);

    const double jmin = max(jmin0, lmin);

    const double jmax0 = j2 + j3;

    const double lmax = l2 + l3;

    const double jmax = min(jmax0, lmax);

    const int N = basic_math::make_int(jmax - jmin) + 1;

    if (N == 1)
    {
        Wig_table(0) = basic_math::minus_one_pow(j2 + j3 + l2 + l3) / sqrt((2.0 * jmax + 1.0) * (2.0 * l1 + 1.0));

        return;
    }

    const double jmin0_square = jmin0 * jmin0;

    const double jmax0_p_1_square = (jmax0 + 1.0) * (jmax0 + 1.0);

    const double lmin_square = lmin * lmin;

    const double lmax_p_1_square = (lmax + 1.0) * (lmax + 1.0);

    const double j2_j2_p1 = j2 * (j2 + 1.0);
    const double j3_j3_p1 = j3 * (j3 + 1.0);

    const double l1_l1_p1 = l1 * (l1 + 1.0);
    const double l2_l2_p1 = l2 * (l2 + 1.0);
    const double l3_l3_p1 = l3 * (l3 + 1.0);

    class array_vector::array<double> E(N);
    class array_vector::array<double> F(N);

    class array_vector::array<double> Wig_forw(N);
    class array_vector::array<double> Wig_back(N);

    for (int i = 0; i < N; i++)
    {
        const double j = i + jmin;

        const double j_square = j * j;

        const double jjp1 = j_square + j;

        const double jjp1_l1_l1_p1 = jjp1 * l1_l1_p1;

        E(i) = sqrt((j_square - jmin0_square) * (j_square - lmin_square) * (jmax0_p_1_square - j_square) *
                    (lmax_p_1_square - j_square));

        F(i) = (j + j + 1.0) * (jjp1 * (-jjp1 + j2_j2_p1 + j3_j3_p1) + l2_l2_p1 * (jjp1 + j2_j2_p1 - j3_j3_p1) +
                                l3_l3_p1 * (jjp1 - j2_j2_p1 + j3_j3_p1) - jjp1_l1_l1_p1 - jjp1_l1_l1_p1);
    }

    Wig_forw(0) = Wig_back(N - 1) = 1.0;

    Wig_forw(1) = (jmin == 0.0) ? (2.0 * (l1_l1_p1 - l2_l2_p1 - j2_j2_p1) / E(1)) : (-F(0) / jmin / E(1));

    Wig_back(N - 2) = -F(N - 1) / E(N - 1) / (jmax + 1.0);

    int i0 = 1;

    bool is_it_max = false;

    double abs_alpha_bef = constants::INFINITE_NUMBER;

    double abs_alpha_bef_bef = constants::INFINITE_NUMBER;

    while ((!is_it_max) && (i0 < N - 1))
    {
        const double j = jmin + i0;

        const double one_over_den = 1.0 / (E(i0 + 1) * j);

        const double alpha = -F(i0) * one_over_den;

        const double beta = -(j + 1.0) * E(i0) * one_over_den;

        const double abs_alpha = abs(alpha);

        Wig_forw(i0 + 1) = alpha * Wig_forw(i0) + beta * Wig_forw(i0 - 1);

        if (abs(Wig_forw(i0 + 1)) > 1E5)
        {
            for (int ii = 0; ii <= i0 + 1; ii++)
                Wig_forw(ii) *= 1E-5;
        }

        if ((abs_alpha_bef < abs_alpha_bef_bef) && (abs_alpha_bef < abs_alpha))
            is_it_max = true;

        abs_alpha_bef_bef = abs_alpha_bef;

        abs_alpha_bef = abs_alpha;

        i0++;
    }

    const int i_int = i0;

    if (i_int + 1 < N)
    {
        const double j = jmin + i_int;

        const double one_over_den = 1.0 / (E(i_int + 1) * j);

        const double alpha = -F(i_int) * one_over_den;

        const double beta = -(j + 1.0) * E(i_int) * one_over_den;

        Wig_forw(i_int + 1) = alpha * Wig_forw(i_int) + beta * Wig_forw(i_int - 1);
    }

    for (int i = N - 2; i >= i_int; i--)
    {
        const double j = jmin + i;

        const double one_over_den = 1.0 / (E(i) * (j + 1.0));

        const double alpha = -F(i) * one_over_den;

        const double beta = -j * E(i + 1) * one_over_den;

        Wig_back(i - 1) = beta * Wig_back(i + 1) + alpha * Wig_back(i);

        if (abs(Wig_back(i - 1)) > 1E5)
        {
            for (int ii = i - 1; ii < N; ii++)
                Wig_back(ii) *= 1E-5;
        }
    }

    const double num_int_p1 = (i_int + 1 < N) ? (Wig_forw(i_int + 1) * Wig_back(i_int + 1)) : (0);
    const double den_int_p1 = (i_int + 1 < N) ? (Wig_forw(i_int + 1) * Wig_forw(i_int + 1)) : (0);

    const double num_int_m1 = (i_int >= 1) ? (Wig_forw(i_int - 1) * Wig_back(i_int - 1)) : (0);
    const double den_int_m1 = (i_int - 1 >= 0) ? (Wig_forw(i_int - 1) * Wig_forw(i_int - 1)) : (0);

    const double lambda = (num_int_p1 + Wig_forw(i_int) * Wig_back(i_int) + num_int_m1) /
                          (den_int_p1 + Wig_forw(i_int) * Wig_forw(i_int) + den_int_m1);

    for (int i = 0; i <= i_int; i++)
        Wig_forw(i) *= lambda;

    double norm_square = 0.0;

    for (int i = 0; i < N; i++)
    {
        const double j = jmin + i;

        const double Wig_j = (i <= i_int) ? (Wig_forw(i)) : (Wig_back(i));

        norm_square += (j + j + 1.0) * Wig_j * Wig_j;
    }

    norm_square *= l1 + l1 + 1.0;

    const double one_over_norm_wig =
        basic_math::minus_one_pow(j2 + j3 + l2 + l3) * basic_math::SIGN(Wig_back(N - 1)) / sqrt(norm_square);

    for (int i = 0; i < N; i++)
        Wig_table(i) = (i <= i_int) ? (Wig_forw(i) * one_over_norm_wig) : (Wig_back(i) * one_over_norm_wig);
}

// Wigner 6j.
// ----------
// See K. Schulten , R.G. Gordon , Comput. Phys. Commun. , Vol. 11 , (1976) p. 269 for method and notations.
//
// First, it is checked if the Wigner 6j is not a trivial zero , in which case 0 is returned.
// In other cases , one uses the method explained above.
// One chooses the column permutation of angular momenta which demands the least number of calculations in
// Wigner_6j_tab_calc. It is the one which makes the dimension N of Wig_table as small as possible.
//
// Variables
// ---------
// j1 , j2 , j3 , l1 , l2 , l3 : parameters of the Wigner 6j symbol , so it is : | j1 j2 j3 |
//                                                                               | l1 l2 l3 |
//
// jmin0_12 , lmin_12 , jmin_12 , jmax0_12 , lmax_12 , jmax_12 : |j1-j2| , |l1-l2| , max(|j1-j2| , |l1-l2|) , j1+j2 ,
// l1+l2 , min(l1+l2 , j1-j2). jmin0_23 , lmin_23 , jmin_23 , jmax0_23 , lmax_23 , jmax_23 : |j2-j3| , |l2-l3| ,
// max(|j2-j3| , |l2-l3|) , j2+j3 , l2+l3 , min(l2+l3 , j2-j3). jmin0_13 , lmin_13 , jmin_13 , jmax0_13 , lmax_13 ,
// jmax_13 : |j1-j3| , |l1-l3| , max(|j1-j3| , |l1-l3|) , j1+j3 , l1+l3 , min(l1+l3 , j1-j3). N_12 : number of j's
// between jmin_12 and jmax_12. It is jmax_12-jmin_12 + 1. N_23 : number of j's between jmin_23 and jmax_23. It is
// jmax_23-jmin_23 + 1. N_13 : number of j's between jmin_13 and jmax_13. It is jmax_13-jmin_13 + 1. N : minimum of N_12
// , N_23 , N_13 Wig_table : table of Wigner 6j of N elements. j1_index : index of j1 in Wig_table. It is j1-jmin_23.
// j2_index : index of j2 in Wig_table. It is j2-jmin_13.
// j3_index : index of j3 in Wig_table. It is j3-jmin_12.

double Wigner_6j(const double j1, const double j2, const double j3, const double l1, const double l2, const double l3)
{
    if ((!is_it_triangle(j1, j2, j3)) || (!is_it_triangle(j1, l2, l3)) || (!is_it_triangle(l1, j2, l3)) ||
        (!is_it_triangle(l1, l2, j3)))
        return 0.0;

    if ((!is_it_integer(j1 + j2 + j3)) || (!is_it_integer(j1 + l2 + l3)) || (!is_it_integer(l1 + j2 + l3)) ||
        (!is_it_integer(l1 + l2 + j3)))
        return 0.0;

    const double jmin0_12 = abs(j1 - j2), lmin_12 = abs(l1 - l2), jmin_12 = max(jmin0_12, lmin_12), jmax0_12 = j1 + j2,
                 lmax_12 = l1 + l2, jmax_12 = min(jmax0_12, lmax_12);
    const double jmin0_23 = abs(j2 - j3), lmin_23 = abs(l2 - l3), jmin_23 = max(jmin0_23, lmin_23), jmax0_23 = j2 + j3,
                 lmax_23 = l2 + l3, jmax_23 = min(jmax0_23, lmax_23);
    const double jmin0_13 = abs(j1 - j3), lmin_13 = abs(l1 - l3), jmin_13 = max(jmin0_13, lmin_13), jmax0_13 = j1 + j3,
                 lmax_13 = l1 + l3, jmax_13 = min(jmax0_13, lmax_13);

    const int N_12 = basic_math::make_int(jmax_12 - jmin_12) + 1;
    const int N_23 = basic_math::make_int(jmax_23 - jmin_23) + 1;
    const int N_13 = basic_math::make_int(jmax_13 - jmin_13) + 1;

    const int N = min(N_12, min(N_13, N_23));

    class array_vector::array<double> Wig_table(N);

    if (N == N_12)
    {
        Wigner_6j_tab_calc(j1, j2, l3, l1, l2, Wig_table);

        const int j3_index = basic_math::make_int(j3 - jmin_12);

        return Wig_table(j3_index);
    }

    if (N == N_13)
    {
        Wigner_6j_tab_calc(j1, j3, l2, l1, l3, Wig_table);

        const int j2_index = basic_math::make_int(j2 - jmin_13);

        return Wig_table(j2_index);
    }

    if (N == N_23)
    {
        Wigner_6j_tab_calc(j2, j3, l1, l2, l3, Wig_table);

        const int j1_index = basic_math::make_int(j1 - jmin_23);

        return Wig_table(j1_index);
    }

    return constants::NADA;
}

// Wigner 9j.
// ----------
// It is calculated with 6j's : formula (41) p.917 in Messiah 2.
// Tables of Wigner 6j's are calculated with recursion formulas ,
// so one table costs the calculation of one Wigner 6j with the above routine.

double Wigner_9j(const double j1, const double j2, const double J12, const double j3, const double j4, const double J34,
                 const double J13, const double J24, const double J)
{
    if (!is_it_triangle(j1, j2, J12) || !is_it_triangle(j3, j4, J34) || !is_it_triangle(J13, J24, J))
        return 0.0;
    if (!is_it_triangle(j1, j3, J13) || !is_it_triangle(j2, j4, J24) || !is_it_triangle(J12, J34, J))
        return 0.0;

    if (!is_it_integer(j1 + j2 + J12) || !is_it_integer(j3 + j4 + J34) || !is_it_integer(J13 + J24 + J))
        return 0.0;
    if (!is_it_integer(j1 + j3 + J13) || !is_it_integer(j2 + j4 + J24) || !is_it_integer(J12 + J34 + J))
        return 0.0;

    const double gmin_j1 = abs(j1 - J), gmax_j1 = j1 + J;
    const double gmin_j2 = abs(j2 - J34), gmax_j2 = j2 + J34;
    const double gmin_j3 = abs(j3 - J24), gmax_j3 = j3 + J24;

    const double gmin1 = max(gmin_j2, gmin_j3), gmax1 = min(gmax_j2, gmax_j3);
    const double gmin2 = max(gmin_j1, gmin_j3), gmax2 = min(gmax_j1, gmax_j3);
    const double gmin3 = max(gmin_j1, gmin_j2), gmax3 = min(gmax_j1, gmax_j2);

    const int N1 = basic_math::make_int(gmax1 - gmin1) + 1;
    const int N2 = basic_math::make_int(gmax2 - gmin2) + 1;
    const int N3 = basic_math::make_int(gmax3 - gmin3) + 1;

    class array_vector::array<double> Wig_6j_table_1(N1);
    class array_vector::array<double> Wig_6j_table_2(N2);
    class array_vector::array<double> Wig_6j_table_3(N3);

    Wigner_6j_tab_calc(j3, J24, j4, j2, J34, Wig_6j_table_1);
    Wigner_6j_tab_calc(j1, J, J13, J24, j3, Wig_6j_table_2);
    Wigner_6j_tab_calc(J34, j2, J12, j1, J, Wig_6j_table_3);

    const double gmin = max(gmin1, max(gmin2, gmin3));
    const double gmax = min(gmax1, min(gmax2, gmax3));

    const int i_max = basic_math::make_int(gmax - gmin);

    const int shift_1 = basic_math::make_int(gmin - gmin1);
    const int shift_2 = basic_math::make_int(gmin - gmin2);
    const int shift_3 = basic_math::make_int(gmin - gmin3);

    double Wigner_sign_no_phase = 0.0;

    for (int i = 0; i <= i_max; i++)
    {
        const double g = gmin + i;

        Wigner_sign_no_phase +=
            (g + g + 1.0) * Wig_6j_table_1(i + shift_1) * Wig_6j_table_2(i + shift_2) * Wig_6j_table_3(i + shift_3);
    }

    return (is_it_integer(gmin)) ? (Wigner_sign_no_phase) : (-Wigner_sign_no_phase);
}

} // namespace Wigner_signs

#endif // WIGNER_SIGNS_HPP