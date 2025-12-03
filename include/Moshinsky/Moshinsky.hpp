#ifndef MOSHINSKY_H
#define MOSHINSKY_H

#include "Wigner_signs/Wigner_signs.hpp"
#include "array_vector_class/array_vector_class.hpp"
#include "basic_math/basic_math.hpp"

namespace Moshinsky
{

using namespace array_vector;
using namespace Wigner_signs;
using std::swap;

// Talmi-Brody-Moshinsky transformation bracket table
// --------------------------------------------------

class Moshinsky_table
{
  public:
    Moshinsky_table();

    Moshinsky_table(const int n1_c, const int l1_c, const int n2_c, const int l2_c, const int lambda_c,
                    const double d_c);

    Moshinsky_table(const class Moshinsky_table &X);

    void allocate(const int n1_c, const int l1_c, const int n2_c, const int l2_c, const int lambda_c, const double d_c);

    void allocate_fill(const class Moshinsky_table &X);

    void deallocate();

    bool is_it_filled() const;

    void calc();

    void symmetric_table(const class Moshinsky_table &symmetric_table);

    double operator()(const int n, const int l, const int N, const int L) const;

    unsigned int index_determine(const int n, const int l, const int N, const int L) const;

    // friend double used_memory_calc(const class Moshinsky_table &T);

  private:
    int n1, l1, e1;
    int n2, l2, e2;

    int e1_plus_e2;

    int lambda;

    double d;

    bool is_d_equal_to_one;

    class array_vector::array<double> Moshinsky_table_values;

    void binom_trinom_tables_calc(class array_vector::array<double> &binom,
                                  class array_vector::array<double> &trinom) const;

    double G_function(const int ee, const int ll, const int ea, const int la, const int eb, const int lb,
                      const class array_vector::array<double> &binom,
                      const class array_vector::array<double> &trinom) const;

    void Wigner_9j_table_lL_fixed_calc(const int l, const int L, class array_vector::array<double> &Wigner_9j_table,
                                       class array_vector::array<bool> &is_Wigner_9j_calculated_table) const;

    void G_function_tabs_calc(const int n, const int l, const int N, const int L, const int ea, const int eb,
                              const int ec, const int ed, const class array_vector::array<double> &binom,
                              const class array_vector::array<double> &trinom,
                              class array_vector::array<double> &G_function_tab_ab,
                              class array_vector::array<double> &G_function_tab_ac,
                              class array_vector::array<double> &G_function_tab_bd,
                              class array_vector::array<double> &G_function_tab_cd) const;

    void table_rest_from_symmetry();
};

// Tables shuffle for optimal Open MP distribution of calculations
// ---------------------------------------------------------------

// void l1_l2_tabs_shuffle_for_optimal_OpenMP_distribution(class array<int> &l1_tab, class array<int> &l2_tab);

// void Moshinsky_recoupling_relative_lab_tables_alloc_calc(const bool is_there_cout, const double mass_ratio,
//                                                          const int Jmin_global, const int Jmax_global,
//                                                          const class array<int> &nmax_HO_lab_tab,
//                                                          class array<class Moshinsky_table> &Moshinsky_tables,
//                                                          class array<double> &three_js_recoupling_table,
//                                                          class array<double> &four_js_recoupling_table);

// void Moshinsky_coefficients_recoupling_tables_non_spurious_reaction_channels_calc(
//     const double J_intrinsic_T, const double J_intrinsic_p, const double J_relative, const double J,
//     const double mass_ratio, class array<class Moshinsky_table> &Moshinsky_tables,
//     class array<double> &three_js_recoupling_table, class array<double> &four_js_recoupling_table);
// Parity from binary parity
// -------------------------
// provides +1 if bp = 0, -1 if bp = 1

int parity_from_binary_parity(const unsigned int BP)
{
    switch (BP)
    {
        case 0: return 1;
        case 1: return -1;

        default: return 666;
    }
}

// Talmi - Moshinsky transformation bracket table
//-----------------------------------------------
// cf G.P. Kamuntavicius et al, Nuclear Physics A 695 (2001) 191 - 202 for the method.
//
// <(N , L) (n , l) ; lambda | (n1 , l1) , (n2 , l2) ; lambda> for all n , l , N , L.
//
// It is stored in Moshinsky_table_values(l , i[L] = (L - L[min])/2 , n) with :
//
// l : 0 -> (e1 + e2 + lambda)/2.
// One uses the fact that l[max] + L <= e1 + e2 and l[max] - L >= lambda.
// l[max] is larger than all possible l and L because l and L play symmetric roles.
//
// i[L] : 0 -> min [lambda , (e1 + e2 - lambda)/2].
// Parity conservation , l + L <= e1 + e2 and l , L , lambda coupling is used.
// L[min] is |l - lambda| if l1 + l2 - l is even , |l - lambda| + 1 if it is odd.
//
// n : 0 -> (e1 + e2 - lambda)/2.
// One uses n : 0 -> (e1_plus_e2 - l - L)/2 and L + l >= lambda.
//
//
//
// N is given by 2(n + N) + l + L = 2(n1 + n2) + l1 + l2.
//
// If one wants <(N , L) , (n , l) ; lambda | (n1 , l1) , (n2 , l2) ; lambda> for all n1 , l1 , l2 , l2 ,
// one has to use the symmetry <(N , L) , (n , l) ; lambda | (n1 , l1) , (n2 , l2) ; lambda> = <(n1 , l1) , (n2 , l2) ;
// lambda | (N , L) , (n , l) ; lambda>.
//
// d = m1/m2 : mass ratio of the particles
//
// All Wigner 9j signs for l1 , l2 , l , L are calculated and stored during the n loop calculation.
//
// For d = 1 (worst case) , the average precision is about 10^(-13), the worst precision is about 10^(-11) and
// dispersion about 10^(-12).

Moshinsky_table::Moshinsky_table()
    : n1(0), l1(0), e1(0), n2(0), l2(0), e2(0), e1_plus_e2(0), lambda(0), d(0.0), is_d_equal_to_one(false)
{}

Moshinsky_table::Moshinsky_table(const int n1_c, const int l1_c, const int n2_c, const int l2_c, const int lambda_c,
                                 const double d_c)
{
    allocate(n1_c, l1_c, n2_c, l2_c, lambda_c, d_c);
}

Moshinsky_table::Moshinsky_table(const class Moshinsky_table &X)
{
    Moshinsky_table_values.allocate_fill(X.Moshinsky_table_values);
}

void Moshinsky_table::allocate(const int n1_c, const int l1_c, const int n2_c, const int l2_c, const int lambda_c,
                               const double d_c)
{
    if (Moshinsky_table_values.is_it_filled())
        error_message_print_abort("Moshinsky_table cannot be allocated twice in Moshinsky_table::allocate");

    n1 = n1_c;
    l1 = l1_c;

    n2 = n2_c;
    l2 = l2_c;

    lambda = lambda_c;

    d = d_c;

    if (n1 < 0)
        error_message_print_abort("One must have n1 >= 0 in Moshinsky_table::allocate");
    if (l1 < 0)
        error_message_print_abort("One must have l1 >= 0 in Moshinsky_table::allocate");

    if (n2 < 0)
        error_message_print_abort("One must have n2 >= 0 in Moshinsky_table::allocate");
    if (l2 < 0)
        error_message_print_abort("One must have l2 >= 0 in Moshinsky_table::allocate");

    if (lambda < 0)
        error_message_print_abort("One must have lambda >= 0 in Moshinsky_table::allocate");

    if (d <= 0.0)
        error_message_print_abort("One must have d >= 0 in Moshinsky_table::allocate");

    if (!is_it_triangle_integer(l1, l2, lambda))
        error_message_print_abort("l1 and l2 cannot couple to lambda in Moshinsky_table::allocate");

    e1 = 2 * n1 + l1;
    e2 = 2 * n2 + l2;

    e1_plus_e2 = e1 + e2;

    is_d_equal_to_one = (abs(d - 1.0) < 1E-13);

    const unsigned int l_number = (e1_plus_e2 + lambda) / 2 + 1;

    const unsigned int L_number = min(lambda, (e1_plus_e2 - lambda) / 2) + 1;

    const unsigned int n_number = (e1_plus_e2 - lambda) / 2 + 1;

    Moshinsky_table_values.allocate(l_number, L_number, n_number);

    Moshinsky_table_values = 0.0;
}

void Moshinsky_table::allocate_fill(const class Moshinsky_table &X)
{
    if (Moshinsky_table_values.is_it_filled())
        error_message_print_abort("Moshinsky_table cannot be allocated twice in Moshinsky_table::allocate_fill");

    n1 = X.n1;
    l1 = X.l1;
    e1 = X.e1;

    n2 = X.n2;
    l2 = X.l2;
    e2 = X.e2;

    e1_plus_e2 = X.e1_plus_e2;

    lambda = X.lambda;

    d = X.d;

    is_d_equal_to_one = X.is_d_equal_to_one;

    Moshinsky_table_values.allocate_fill(X.Moshinsky_table_values);
}

void Moshinsky_table::deallocate()
{
    Moshinsky_table_values.deallocate();

    n1 = l1 = e1 = 0;
    n2 = l2 = e2 = 0;

    e1_plus_e2 = 0;

    lambda = 0;

    d = 0.0;

    is_d_equal_to_one = false;
}

bool Moshinsky_table::is_it_filled() const { return Moshinsky_table_values.is_it_filled(); }

// Calculation of  <(N , L) , (n , l) ; lambda|(n1 , l1) , (n2 , l2) ; lambda> from the analytic formulas
//-------------------------------------------------------------------------------------------------------

void Moshinsky_table::calc()
{
    const int e2_plus_one = e2 + 1;

    const double minus_d = -d;

    const double sqrt_pow_one_plus_d_minus_e1_minus_e2 = sqrt(pow(1.0 + d, -e1_plus_e2));

    const int e1_plus_e2_plus_one = e1_plus_e2 + 1;

    const int two_e1_plus_e2 = 2 * e1_plus_e2;

    const int two_e1_plus_e2_plus_two = two_e1_plus_e2 + 2;

    const int e1_plus_e2_over_two = e1_plus_e2 / 2;

    const int e1_plus_e2_over_two_plus_one = e1_plus_e2_over_two + 1;

    const int e2_over_two = e2 / 2;

    const int e2_over_two_plus_one = e2_over_two + 1;

    const int L_index_max = min(lambda, (e1_plus_e2 - lambda) / 2);

    const bool is_e1_plus_e2_plus_lambda_even = ((e1_plus_e2 + lambda) % 2 == 0);

    class array_vector::array<double> binom(two_e1_plus_e2_plus_two, two_e1_plus_e2_plus_two);

    class array_vector::array<double> trinom(two_e1_plus_e2_plus_two, two_e1_plus_e2_plus_two, two_e1_plus_e2_plus_two);

    binom_trinom_tables_calc(binom, trinom);

    class array_vector::array<double> Wigner_9j_table(e2_plus_one, e1_plus_e2_over_two_plus_one, e2_over_two_plus_one,
                                                      e1_plus_e2_over_two_plus_one);

    class array_vector::array<bool> is_Wigner_9j_calculated_table(e2_plus_one, e1_plus_e2_over_two_plus_one,
                                                                  e2_over_two_plus_one, e1_plus_e2_over_two_plus_one);

    class array_vector::array<double> pow_e_term_tab(e1_plus_e2_plus_one);

    class array_vector::array<double> p_ed_tab(e2_plus_one);

    class array_vector::array<double> G_function_tab_ab(e1_plus_e2_over_two_plus_one, e1_plus_e2_over_two_plus_one);
    class array_vector::array<double> G_function_tab_ac(e1_plus_e2_over_two_plus_one, e1_plus_e2_over_two_plus_one);
    class array_vector::array<double> G_function_tab_bd(e1_plus_e2_over_two_plus_one, e1_plus_e2_over_two_plus_one);
    class array_vector::array<double> G_function_tab_cd(e1_plus_e2_over_two_plus_one, e1_plus_e2_over_two_plus_one);

    pow_e_term_tab(0) = pow(d, e1);

    for (int e = 1; e <= e1_plus_e2; e++)
        pow_e_term_tab(e) = pow_e_term_tab(e - 1) / d;

    for (int e = 0; e <= e1_plus_e2; e++)
        pow_e_term_tab(e) = sqrt(pow_e_term_tab(e));

    pow_e_term_tab *= sqrt_pow_one_plus_d_minus_e1_minus_e2;

    p_ed_tab(0) = 1.0;

    for (int ed = 1; ed <= e2; ed++)
        p_ed_tab(ed) = minus_d * p_ed_tab(ed - 1);

    for (int l = 0; l <= e1_plus_e2; l++)
    {
        const int L_min = (is_e1_plus_e2_plus_lambda_even) ? (abs(l - lambda)) : (abs(l - lambda) + 1);

        for (int L_index = 0; L_index <= L_index_max; L_index++)
        {
            const int L = L_min + 2 * L_index;

            if ((is_it_triangle_integer(l, L, lambda)) && (L <= e1_plus_e2 - l))
            {
                Wigner_9j_table_lL_fixed_calc(l, L, Wigner_9j_table, is_Wigner_9j_calculated_table);

                const int n_max_lL = (e1_plus_e2 - l - L) / 2;

                const unsigned int bin_phase =
                    (n_max_lL + n1 + n2) % 2; // phase is (-1)^(n + N + n1 + n2) = (-1)^(n_max_lL + n1 + n2)

                const int phase = parity_from_binary_parity(bin_phase);

                for (int n = 0; n <= n_max_lL; n++)
                {
                    const int N = n_max_lL - n;

                    if (!is_d_equal_to_one || ((n < N) || ((n == N) && (l <= L))))
                    {
                        const int e = 2 * n + l;

                        const int ed_max = min(e, e2);

                        double sum = 0.0;

                        for (int ed = 0; ed <= ed_max; ed++)
                        {
                            const int ea = e1 - e + ed;
                            const int eb = e - ed;
                            const int ec = e2 - ed;

                            G_function_tabs_calc(n, l, N, L, ea, eb, ec, ed, binom, trinom, G_function_tab_ab,
                                                 G_function_tab_ac, G_function_tab_bd, G_function_tab_cd);

                            double sub_sum = 0.0;

                            for (int ld = ed; ld >= 0; ld -= 2)
                            {
                                const int ld_over_two = ld / 2;

                                for (int lb = eb; lb >= 0; lb -= 2)
                                {
                                    if (is_it_triangle_integer(lb, ld, l))
                                    {
                                        const int lb_over_two = lb / 2;

                                        for (int lc = ec; lc >= 0; lc -= 2)
                                        {
                                            if (is_it_triangle_integer(lc, ld, l2))
                                            {
                                                const int lc_over_two = lc / 2;

                                                for (int la = ea; la >= 0; la -= 2)
                                                {
                                                    if (is_it_triangle_integer(la, lb, l1) &&
                                                        is_it_triangle_integer(la, lc, L))
                                                    {
                                                        const int la_over_two = la / 2;

                                                        const double Wigner_9j_value =
                                                            Wigner_9j_table(ld, lb_over_two, lc_over_two, la_over_two);

                                                        const double G_function_ab =
                                                            G_function_tab_ab(la_over_two, lb_over_two);
                                                        const double G_function_ac =
                                                            G_function_tab_ac(la_over_two, lc_over_two);
                                                        const double G_function_bd =
                                                            G_function_tab_bd(lb_over_two, ld_over_two);
                                                        const double G_function_cd =
                                                            G_function_tab_cd(lc_over_two, ld_over_two);

                                                        sub_sum += Wigner_9j_value * G_function_ab * G_function_ac *
                                                                   G_function_bd * G_function_cd;
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }

                            sub_sum *= p_ed_tab(ed);

                            sum += sub_sum;
                        }

                        sum *= pow_e_term_tab(e);

                        Moshinsky_table_values(l, L_index, n) = (phase == 1) ? (sum) : (-sum);
                    }
                }
            }
        }
    }

    if (is_d_equal_to_one)
        table_rest_from_symmetry();
}

// Calculation of  <(N , L) , (n , l) ; lambda|(n1 , l1) , (n2 , l2) ; lambda> from the table <(N , L) , (n , l) ;
// lambda|(n2 , l2) , (n1 , l1) ; lambda>
//-------------------------------------------------------------------------------------------------------------------------------------------------------
// d=1 only, as the symmetry would otherwise link brackets defined with d and 1/d.
// They are equal up to (-1)^(L - lambda).

void Moshinsky_table::symmetric_table(const class Moshinsky_table &symmetric_table)
{
    if ((n1 != symmetric_table.n2) || (l1 != symmetric_table.l2) || (n2 != symmetric_table.n1) ||
        (l2 != symmetric_table.l1) || !is_d_equal_to_one || !symmetric_table.is_d_equal_to_one)
        error_message_print_abort("One must have symmetric_table constituted of <(n , l) , (N , L) ; lambda|(n2 , l2) "
                                  ", (n1 , l1) ; lambda> brackets with d = 1 in Moshinsky_table.symmetric_table_calc.");

    const int L_index_max = min(lambda, (e1_plus_e2 - lambda) / 2);

    const bool is_e1_plus_e2_plus_lambda_even = ((e1_plus_e2 + lambda) % 2 == 0);

    for (int l = 0; l <= e1_plus_e2; l++)
    {
        const int L_min = (is_e1_plus_e2_plus_lambda_even) ? (abs(l - lambda)) : (abs(l - lambda) + 1);

        for (int L_index = 0; L_index <= L_index_max; L_index++)
        {
            const int L = L_min + 2 * L_index;

            if ((is_it_triangle_integer(l, L, lambda)) && (L <= e1_plus_e2 - l))
            {
                const unsigned int bin_phase = (L - lambda) % 2;

                const int n_max_lL = (e1_plus_e2 - l - L) / 2;

                const int phase = parity_from_binary_parity(bin_phase);

                for (int n = 0; n <= n_max_lL; n++)
                {
                    const int N = n_max_lL - n;

                    Moshinsky_table_values(l, L_index, n) =
                        (phase == 1) ? (symmetric_table(n, l, N, L)) : (-symmetric_table(n, l, N, L));
                }
            }
        }
    }
}

// Moshinsky coefficient
// ---------------------
// All n, l, N, L values are assumed to be positive or zero. No test is made.
// The coupling is |NL nl ; lambda> in that order, even though one gives relative quantum numbers first and center of
// mass quantum numbers after. If neither the coupling condition on (l,L,lambda) nor the energy condition is fulfilled,
// zero is returned. If the coupling condition on (l,L,lambda) is fulfilled, one has L >= |l - lambda|, so that L[index]
// >= 0. The bracket is then well defined and returned.

double Moshinsky_table::operator()(const int n, const int l, const int N, const int L) const
{
    if (!is_it_triangle_integer(l, L, lambda) || (2 * (n + N) + l + L != e1_plus_e2))
        return 0.0;

    const int L_index = (L - abs(l - lambda)) / 2;

    return Moshinsky_table_values(l, L_index, n);
}

// Calculation of binomial and trinomial tables
//---------------------------------------------

void Moshinsky_table::binom_trinom_tables_calc(class array_vector::array<double> &binom,
                                               class array_vector::array<double> &trinom) const
{
    const int two_e1_plus_e2 = 2 * e1_plus_e2;

    const int two_e1_plus_e2_plus_one = two_e1_plus_e2 + 1;

    for (int n = 0; n <= two_e1_plus_e2_plus_one; n++)
    {
        binom(n, 0) = binom(n, n) = 1.0;

        const int n_over_two = n / 2;

        for (int p = 1; p <= n_over_two; p++)
        {
            binom(n, p) = rint((binom(n, p - 1) / static_cast<double>(p)) * (n - p + 1));

            binom(n, n - p) = binom(n, p);
        }
    }

    trinom(0, 0, 0) = trinom(1, 1, 1) = 1.0;

    for (int nn1 = 2; nn1 <= two_e1_plus_e2_plus_one; nn1++)
    {
        const int M = nn1 - (nn1 / 2) * 2;

        const int N = M + 2;

        trinom(nn1, nn1, M) = trinom(nn1, M, nn1) = 1.0;

        for (int nn2 = nn1; nn2 >= N; nn2 -= 2)
        {
            for (int nn3 = N; nn3 <= nn2; nn3 += 2)
            {
                trinom(nn1, nn2, nn3) = trinom(nn1, nn2, nn3 - 2) / nn3;

                trinom(nn1, nn3, nn2) = trinom(nn1, nn2, nn3);
            }

            trinom(nn1, nn2 - 2, M) = trinom(nn1, nn2, M) * nn2;

            trinom(nn1, M, nn2 - 2) = trinom(nn1, nn2 - 2, M);
        }
    }
}

// The G-function (cf. article mentioned above)
//---------------------------------------------
//
double Moshinsky_table::G_function(const int ee, const int ll, const int ea, const int la, const int eb, const int lb,
                                   const class array_vector::array<double> &binom,
                                   const class array_vector::array<double> &trinom) const
{
    const int la_mlb_ll = la - lb + ll;

    const int la_lb_mll = la + lb - ll;

    const int la_lb_ll = la + lb + ll;

    const int two_ll = 2 * ll;

    const int la_lb_factor = (2 * la + 1) * (2 * lb + 1);

    const double binom_product = binom(ll, la_mlb_ll / 2) * binom(la_lb_ll / 2, ll);

    const double ratio_1 = trinom(ee - ll, ea - la, eb - lb) / binom(two_ll, la_mlb_ll);

    const double ratio_2 = trinom(ee + ll + 1, ea + la + 1, eb + lb + 1) / binom(la_lb_ll + 1, two_ll + 1);

    const double G = (la_lb_mll % 4 == 0) ? (binom_product * sqrt(la_lb_factor * ratio_1 * ratio_2))
                                          : (-binom_product * sqrt(la_lb_factor * ratio_1 * ratio_2));

    return G;
}

// Calculation of the Wigner 9j signs occurring at fixed l and L
//--------------------------------------------------------------
// The full array is_Wigner_9j_calculated_table is not put to false at the beginning as it takes too much time.
// Only array values which can be accessed in the calculation are considered.

void Moshinsky_table::Wigner_9j_table_lL_fixed_calc(
    const int l, const int L, class array_vector::array<double> &Wigner_9j_table,
    class array_vector::array<bool> &is_Wigner_9j_calculated_table) const
{
    const int n_max_lL = (e1_plus_e2 - l - L) / 2;

    for (int ld = 0; ld <= e2; ld++)
    {
        for (int lb = (l + ld) % 2; lb <= e1_plus_e2; lb += 2)
        {
            if (is_it_triangle_integer(lb, ld, l))
            {
                for (int lc = (l2 + ld) % 2; lc <= e2; lc += 2)
                {
                    if (is_it_triangle_integer(lc, ld, l2))
                    {
                        for (int la = (l1 + lb) % 2; la <= e1_plus_e2; la += 2)
                        {
                            if (is_it_triangle_integer(la, lb, l1) && is_it_triangle_integer(la, lc, L))
                            {
                                const int la_over_two = la / 2;
                                const int lb_over_two = lb / 2;
                                const int lc_over_two = lc / 2;

                                is_Wigner_9j_calculated_table(ld, lb_over_two, lc_over_two, la_over_two) = false;
                            }
                        }
                    }
                }
            }
        }
    }

    for (int n = 0; n <= n_max_lL; n++)
    {
        const int N = n_max_lL - n;

        if (!is_d_equal_to_one || ((n < N) || ((n == N) && (l <= L))))
        {
            const int e = 2 * n + l;

            const int ed_max = min(e, e2);

            for (int ed = 0; ed <= ed_max; ed++)
            {
                const int ea = e1 - e + ed;

                const int eb = e - ed;
                const int ec = e2 - ed;

                for (int ld = ed; ld >= 0; ld -= 2)
                {
                    for (int lb = eb; lb >= 0; lb -= 2)
                    {
                        if (is_it_triangle_integer(lb, ld, l))
                        {
                            for (int lc = ec; lc >= 0; lc -= 2)
                            {
                                if (is_it_triangle_integer(lc, ld, l2))
                                {
                                    for (int la = ea; la >= 0; la -= 2)
                                    {
                                        if (is_it_triangle_integer(la, lb, l1) && is_it_triangle_integer(la, lc, L))
                                        {
                                            const int la_over_two = la / 2;
                                            const int lb_over_two = lb / 2;
                                            const int lc_over_two = lc / 2;

                                            const unsigned int index = is_Wigner_9j_calculated_table.index_determine(
                                                ld, lb_over_two, lc_over_two, la_over_two);

                                            bool &is_Wigner_9j_calculated = is_Wigner_9j_calculated_table[index];

                                            if (!is_Wigner_9j_calculated)
                                            {
                                                Wigner_9j_table[index] =
                                                    Wigner_9j(la, lb, l1, lc, ld, l2, L, l, lambda);

                                                is_Wigner_9j_calculated = true;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

// Calculation of G functions tables
//----------------------------------

void Moshinsky_table::G_function_tabs_calc(
    const int n, const int l, const int N, const int L, const int ea, const int eb, const int ec, const int ed,
    const class array_vector::array<double> &binom, const class array_vector::array<double> &trinom,
    class array_vector::array<double> &G_function_tab_ab, class array_vector::array<double> &G_function_tab_ac,
    class array_vector::array<double> &G_function_tab_bd, class array_vector::array<double> &G_function_tab_cd) const
{
    const int e = 2 * n + l;
    const int E = 2 * N + L;

    for (int la = ea; la >= 0; la -= 2)
        for (int lb = eb; lb >= 0; lb -= 2)
            if (is_it_triangle_integer(la, lb, l1))
                G_function_tab_ab(la / 2, lb / 2) = G_function(e1, l1, ea, la, eb, lb, binom, trinom);

    for (int la = ea; la >= 0; la -= 2)
        for (int lc = ec; lc >= 0; lc -= 2)
            if (is_it_triangle_integer(la, lc, L))
                G_function_tab_ac(la / 2, lc / 2) = G_function(E, L, ea, la, ec, lc, binom, trinom);

    for (int lb = eb; lb >= 0; lb -= 2)
        for (int ld = ed; ld >= 0; ld -= 2)
            if (is_it_triangle_integer(lb, ld, l))
                G_function_tab_bd(lb / 2, ld / 2) = G_function(e, l, eb, lb, ed, ld, binom, trinom);

    for (int lc = ec; lc >= 0; lc -= 2)
        for (int ld = ed; ld >= 0; ld -= 2)
            if (is_it_triangle_integer(lc, ld, l2))
                G_function_tab_cd(lc / 2, ld / 2) = G_function(e2, l2, ec, lc, ed, ld, binom, trinom);
}

// Calculation of the rest of Moshinsky coefficient using symmetry relations
//--------------------------------------------------------------------------
// One uses <(n , l) , (N , L) ; lambda|(n1 , l1) , (n2 , l2) ; lambda> = (-1)^(l1 - lambda) <(N , L) , (n , l) ;
// lambda|(n1 , l1) , (n2 , l2) ; lambda>

void Moshinsky_table::table_rest_from_symmetry()
{
    if (!is_d_equal_to_one)
        error_message_print_abort(
            "Moshinsky symmetry can only be used if d = 1 in Moshinsky_table::table_rest_from_symmetry");

    const int L_index_max = min(lambda, (e1_plus_e2 - lambda) / 2);

    const bool is_e1_plus_e2_plus_lambda_even = ((e1_plus_e2 + lambda) % 2 == 0);

    const unsigned int bin_phase = (l1 - lambda) % 2;

    const int phase = parity_from_binary_parity(bin_phase);

    for (int l = 0; l <= e1_plus_e2; l++)
    {
        const int L_min = (is_e1_plus_e2_plus_lambda_even) ? (abs(l - lambda)) : (abs(l - lambda) + 1);

        for (int L_index = 0; L_index <= L_index_max; L_index++)
        {
            const int L = L_min + 2 * L_index;

            const int l_index_sym = (l - abs(L - lambda)) / 2;

            if (is_it_triangle_integer(l, L, lambda) && (L <= e1_plus_e2 - l))
            {
                const int n_max_lL = (e1_plus_e2 - l - L) / 2;

                for (int n = 0; n <= n_max_lL; n++)
                {
                    const int N = n_max_lL - n;

                    if ((n > N) || ((n == N) && (l > L)))
                        Moshinsky_table_values(l, L_index, n) = (phase == 1)
                                                                    ? (Moshinsky_table_values(L, l_index_sym, N))
                                                                    : (-Moshinsky_table_values(L, l_index_sym, N));
                }
            }
        }
    }
}

// Tables shuffle for optimal Open MP distribution of calculations
// ---------------------------------------------------------------
// Moshinsky coefficients are more and more expensive numerically when their quantum numbers l1, l2 increase.
// Hence, a direct Open MP distribution of arrays involving som of these quantum numbers is very unbalanced.
// To counter it, arrays of considered quantum numbers are shuffled so that small and large values of quantum numbers
// are found for all indices. The sum of considered quantum numbers is used for that matter. 50 random shuffles are done
// so that considered quantum numbers are well scattered. The Open MP distribution of the shuffled arrays of Moshinsky
// coefficients indexed on previous quantum numbers is then well balanced.

// void l1_l2_tabs_shuffle_for_optimal_OpenMP_distribution(class array<int> &l1_tab, class array<int> &l2_tab)
// {
//     const unsigned int dimension_l_tabs = l1_tab.dimension(0);

//     const unsigned int shift = dimension_l_tabs / NUMBER_OF_THREADS;

//     const unsigned int N_random_tries = 50;

//     const int largest_l1_plus_l2_sums = l1_tab.sum() + l2_tab.sum();

//     int smallest_l1_plus_l2_sums_per_thread = largest_l1_plus_l2_sums;

//     class array<int> l1_tab_try(dimension_l_tabs);
//     class array<int> l2_tab_try(dimension_l_tabs);

//     for (unsigned int random_try = 0; random_try < N_random_tries; random_try++)
//     {
//         l1_tab_try = l1_tab;
//         l2_tab_try = l2_tab;

//         for (unsigned int index = 0; index < dimension_l_tabs; index++)
//         {
//             const unsigned random_index = rand_int(dimension_l_tabs);

//             swap<int>(l1_tab_try(index), l1_tab_try(random_index));
//             swap<int>(l2_tab_try(index), l2_tab_try(random_index));
//         }

//         int smallest_l1_plus_l2_sums_per_thread_try = largest_l1_plus_l2_sums;

//         for (unsigned int thread = 0; thread < NUMBER_OF_THREADS; thread++)
//         {
//             int l1_plus_l2_sums = 0;

//             for (unsigned int i = 0; i < shift; i++)
//             {
//                 const unsigned int index = i + shift * thread;

//                 l1_plus_l2_sums += l1_tab_try(index) + l2_tab_try(index);
//             }

//             smallest_l1_plus_l2_sums_per_thread_try = min(smallest_l1_plus_l2_sums_per_thread_try, l1_plus_l2_sums);
//         }

//         if (smallest_l1_plus_l2_sums_per_thread_try > smallest_l1_plus_l2_sums_per_thread)
//         {
//             smallest_l1_plus_l2_sums_per_thread = smallest_l1_plus_l2_sums_per_thread_try;

//             l1_tab = l1_tab_try;
//             l2_tab = l2_tab_try;
//         }
//     }
// }

// Calculation of arrays of Moshinsky coefficients along with recoupling coefficients (two-particle systems with spin)
// -------------------------------------------------------------------------------------------------------------------
// The full Brody-Moshinsky transformation of a laboratory two-body state taking into account spin reads:
//
// |n1,l1,j1 n2,l2,j2>_J = \sum <n1 l1 n2 l2 | N L n[rel] l[rel]>_lambda
//                               6j(J , S , lambda , l[rel] , L , J[rel]) hat[J[rel]].hat[lambda] .(-1)^(L + l[rel] + S
//                               + J) is stored in three_js_recoupling_table(l , L , lambda , S , J_rel , J) 9j(l1 , 1/2
//                               , j1 , l2 , 1/2 , j2 , lambda , S , J) hat[j1].hat[j2].hat[S].hat[lambda]
//                              |n[rel],l[rel],S,J[rel] N,L>_J
//
// where n[rel],l[rel],J[rel] are relative quantum numbers and N,L are center of mass quantum numbers.
//
// l1,l2 and L,l are coupled to lambda.
//
// j1,j2 and lambda,S are coupled to J.
//
// l[rel] and S are coupled to J[rel].
//
// One sums over n[rel], l[rel], lambda, N, L, S, J[rel].
//
// The arrays of Moshinsky coefficients are allocated and calculated first using the shuffle method explained above
// (OpenMP only).
//
// The additional Wigner signs and phases appearing above are calculated afterwards:
//
// 6j(J , S , lambda , l[rel] , L , J[rel]) hat[J[rel]].hat[lambda] .(-1)^(L + l[rel] + S + J) is stored in
// three_js_recoupling_table(l , L , lambda , S , J_rel , J)
//
// 9j(l1 , 1/2 , j1 , l2 , 1/2 , j2 , lambda , S , J) hat[j1].hat[j2].hat[S].hat[lambda] is stored in
// four_js_recoupling_table(l1 , ij1 , l2 , ij2 , lambda , S , J), with ij1 = 0, 1 for j1 = l1 - 1/2, l1 + 1/2 (same for
// l2, j2, ij2)
//

// void Moshinsky_recoupling_relative_lab_tables_alloc_calc(const bool is_there_cout, const double mass_ratio,
//                                                          const int Jmin_global, const int Jmax_global,
//                                                          const class array<int> &nmax_HO_lab_tab,
//                                                          class array<class Moshinsky_table> &Moshinsky_tables,
//                                                          class array<double> &three_js_recoupling_table,
//                                                          class array<double> &four_js_recoupling_table)
// {
//     const double reference_time =
//         (is_there_cout && (THIS_PROCESS == MASTER_PROCESS)) ? (absolute_time_determine()) : (NADA);

//     const int lmax_global = Moshinsky_tables.dimension(1) - 1;

//     const int lambda_max_global = Moshinsky_tables.dimension(4) - 1;

//     const int lmax_global_plus_one = lmax_global + 1;

//     const int l_relative_max_global = three_js_recoupling_table.dimension(0) - 1;

//     const int Lmax_global = three_js_recoupling_table.dimension(1) - 1;

//     const int J_relative_max_global = three_js_recoupling_table.dimension(4) - 1;

//     const unsigned int lmax_global_plus_one_square = lmax_global_plus_one * lmax_global_plus_one;

//     const bool is_mass_ratio_equal_to_one = (abs(mass_ratio - 1.0) < 1E-13);

//     class array<int> l1_tab(lmax_global_plus_one_square);
//     class array<int> l2_tab(lmax_global_plus_one_square);

//     unsigned int index_init = 0;

//     for (int l1 = 0; l1 <= lmax_global; l1++)
//         for (int l2 = 0; l2 <= lmax_global; l2++)
//         {
//             const int n1_max_l1 = nmax_HO_lab_tab(l1);
//             const int n2_max_l2 = nmax_HO_lab_tab(l2);

//             const int lambda_min = abs(l1 - l2);
//             const int lambda_max = min(l1 + l2, lambda_max_global);

//             for (int n1 = 0; n1 <= n1_max_l1; n1++)
//                 for (int n2 = 0; n2 <= n2_max_l2; n2++)
//                     for (int lambda = lambda_min; lambda <= lambda_max; lambda++)
//                         Moshinsky_tables(n1, l1, n2, l2, lambda).allocate(n1, l1, n2, l2, lambda, mass_ratio);

//             l1_tab(index_init) = l1;
//             l2_tab(index_init) = l2;

//             index_init++;
//         }

// #ifdef UseOpenMP
//     l1_l2_tabs_shuffle_for_optimal_OpenMP_distribution(l1_tab, l2_tab);
// #endif

// #ifdef UseOpenMP
// #pragma omp parallel for default(shared) if (is_it_OpenMP_parallelized) schedule(dynamic)
// #endif
//     for (unsigned int index = 0; index < lmax_global_plus_one_square; index++)
//     {
//         const int l1 = l1_tab(index);
//         const int l2 = l2_tab(index);

//         const int n1_max_l1 = nmax_HO_lab_tab(l1);
//         const int n2_max_l2 = nmax_HO_lab_tab(l2);

//         const int lambda_min = abs(l1 - l2);
//         const int lambda_max = min(l1 + l2, lambda_max_global);

//         for (int n1 = 0; n1 <= n1_max_l1; n1++)
//             for (int n2 = 0; n2 <= n2_max_l2; n2++)
//             {
//                 if (!is_mass_ratio_equal_to_one || ((n2 < n1) || ((n2 == n1) && (l2 <= l1))))
//                 {
//                     for (int lambda = lambda_min; lambda <= lambda_max; lambda++)
//                         Moshinsky_tables(n1, l1, n2, l2, lambda).calc();
//                 }
//             }
//     }

//     if (is_mass_ratio_equal_to_one)
//     {
//         for (int l1 = 0; l1 <= lmax_global; l1++)
//             for (int l2 = 0; l2 <= lmax_global; l2++)
//             {
//                 const int n1_max_l1 = nmax_HO_lab_tab(l1);
//                 const int n2_max_l2 = nmax_HO_lab_tab(l2);

//                 const int lambda_min = abs(l1 - l2);
//                 const int lambda_max = min(l1 + l2, lambda_max_global);

//                 for (int n1 = 0; n1 <= n1_max_l1; n1++)
//                     for (int n2 = 0; n2 <= n2_max_l2; n2++)
//                     {
//                         if ((n2 > n1) || ((n2 == n1) && (l2 > l1)))
//                         {
//                             for (int lambda = lambda_min; lambda <= lambda_max; lambda++)
//                             {
//                                 const class Moshinsky_table &Moshinsky_n2_l2_n1_l1_table =
//                                     Moshinsky_tables(n2, l2, n1, l1, lambda);

//                                 Moshinsky_tables(n1, l1, n2, l2,
//                                 lambda).symmetric_table(Moshinsky_n2_l2_n1_l1_table);
//                             }
//                         }
//                     }
//             }
//     }

// #ifdef UseOpenMP
// #pragma omp parallel for default(shared) if (is_it_OpenMP_parallelized) schedule(dynamic)
// #endif
//     for (int L = 0; L <= Lmax_global; L++)
//         for (int l_relative = 0; l_relative <= l_relative_max_global; l_relative++)
//         {
//             const int lambda_min = abs(L - l_relative);
//             const int lambda_max = min(L + l_relative, lambda_max_global);

//             for (int lambda = lambda_min; lambda <= lambda_max; lambda++)
//                 for (int S = 0; S <= 1; S++)
//                 {
//                     const int J_relative_min = abs(l_relative - S);
//                     const int J_relative_max = min(l_relative + S, J_relative_max_global);

//                     const int Jmin_lambda_S = abs(lambda - S);

//                     const int Jmax_lambda_S = lambda + S;

//                     for (int J_relative = J_relative_min; J_relative <= J_relative_max; J_relative++)
//                     {
//                         const int Jmin_L_J_relative = abs(J_relative - L);

//                         const int Jmax_L_J_relative = J_relative + L;

//                         const int Jmin_local = max(Jmin_L_J_relative, Jmin_lambda_S);
//                         const int Jmax_local = min(Jmax_L_J_relative, Jmax_lambda_S);

//                         const int J_number_local = Jmax_local - Jmin_local + 1;

//                         class array<double> Wig_partial_table(J_number_local);

//                         Wigner_6j_tab_calc(S, lambda, l_relative, L, J_relative, Wig_partial_table);

//                         const int Jmin = max(Jmin_local, Jmin_global);
//                         const int Jmax = min(Jmax_local, Jmax_global);

//                         for (int J = Jmin; J <= Jmax; J++)
//                         {
//                             const double hat_J_relative_lambda_phase =
//                                 hat(J_relative) * hat(lambda) * minus_one_pow(L + l_relative + S + J);

//                             // old phase mistake
//                             // const double hat_J_relative_lambda_phase = hat (J_relative)*hat (lambda)*minus_one_pow
//                             // (lambda + J_relative + L + S);

//                             three_js_recoupling_table(l_relative, L, lambda, S, J_relative, J) =
//                                 Wig_partial_table(J - Jmin_local) * hat_J_relative_lambda_phase;
//                         }
//                     }
//                 }
//         }

// #ifdef UseOpenMP
// #pragma omp parallel for default(shared) if (is_it_OpenMP_parallelized) schedule(dynamic)
// #endif
//     for (int l1 = 0; l1 <= lmax_global; l1++)
//         for (int l2 = 0; l2 <= lmax_global; l2++)
//         {
//             const int lambda_min = abs(l1 - l2);
//             const int lambda_max = min(l1 + l2, lambda_max_global);

//             for (int lambda = lambda_min; lambda <= lambda_max; lambda++)
//                 for (int S = 0; S <= 1; S++)
//                 {
//                     const int Jmin_lambda_S = abs(lambda - S);

//                     const int Jmax_lambda_S = lambda + S;

//                     const double hats_lambda_S = hat(S) * hat(lambda);

//                     for (double j1 = (l1 == 0) ? (0.5) : (l1 - 0.5); rint(j1 - l1 - 0.5) <= 0.0; j1++)
//                         for (double j2 = (l2 == 0) ? (0.5) : (l2 - 0.5); rint(j2 - l2 - 0.5) <= 0.0; j2++)
//                         {
//                             const int Jmin_j1_j2 = abs(make_int(j1 - j2));

//                             const int Jmax_j1_j2 = make_int(j1 + j2);

//                             const int Jmin_local = max(Jmin_j1_j2, Jmin_lambda_S);
//                             const int Jmax_local = min(Jmax_j1_j2, Jmax_lambda_S);

//                             const int Jmin = max(Jmin_local, Jmin_global);
//                             const int Jmax = min(Jmax_local, Jmax_global);

//                             const double hats = hat(j1) * hat(j2) * hats_lambda_S;

//                             const unsigned int ij1 = (j1 > l1) ? (1) : (0);
//                             const unsigned int ij2 = (j2 > l2) ? (1) : (0);

//                             for (int J = Jmin; J <= Jmax; J++)
//                                 four_js_recoupling_table(l1, ij1, l2, ij2, lambda, S, J) =
//                                     Wigner_9j(l1, 0.5, j1, l2, 0.5, j2, lambda, S, J) * hats;
//                         }
//                 }
//         }

//     if (is_there_cout && (THIS_PROCESS == MASTER_PROCESS))
//     {
//         const double now = absolute_time_determine(), relative_time = now - reference_time;

//         cout << endl
//              << "Moshinsky coefficients and recoupling terms calculated (two-nucleon systems). time:" <<
//              relative_time
//              << " s" << endl
//              << endl;
//     }
// }

// Calculation of arrays of Moshinsky coefficients along with recoupling coefficients for no-core reaction channels
// ----------------------------------------------------------------------------------------------------------------
// One considers a target T and a projectile p, of respective intrinsic, center of mass and total angular quantum
// numbers Jint[T], LCM[T], J[T] and Jint[p], LCM[p], J[p]. A channel of the form [|int[T] 0s-CM[T]> |int[p]
// 0s-CM[p]>]^J has center of mass spuriosity in the total target + projectile system, even though target and projectile
// wave functions do not have. One then has to use a Brody-Moshinsky transformation of |(int[T] CM[T])^J[T] (int[p]
// CM[p])^J[p]>_J states to obtain the non-spurious channel |int[T]^Jint[T] (int[p] NCM[rel] LCM[rel])^J[rel]>_J
// 0s-CM[total]. |int[p] NCM[rel] LCM[rel]>_J[rel] is the relative wave function of the projectile in the target +
// projectile center of mass frame, where RCM[rel] = RCM[p] - RCM[T] and A.RCM[total] = A[T].RCM[T] + A[p].RCM[p]. Note
// that one does not use RCM[rel] = RCM[T] - RCM[p], as onw wants RCM[rel] ~ RCM[p] in the asymptotic region. This will
// induce an additional phase.
//
// The full Brody-Moshinsky transformation of a reaction channel without center of mass spuriosity reads:
//
// |(int[T] int[p])^J[int] (NCM[rel] LCM[rel] 0s-CM[total])^LCM[rel]>_J = \sum <NCM[T] LCM[T] NCM[p] LCM[p] | NCM[rel]
// LCM[rel] 0 0 >_LCM[rel]
//                                                                             6j(J , Jint[T] , J[rel] , Jint[p] ,
//                                                                             LCM[rel] , J[int])
//                                                                             hat[J[int]].hat[J[rel]] 9j(Jint[T] ,
//                                                                             LCM[T] , J[T] , Jint[p] , LCM[p] , J[p] ,
//                                                                             J[int] , LCM[rel] , J)
//                                                                             hat[J[int]].hat[LCM[rel]].hat[J[T]].hat[J[p]]
//                                                                             (-1)^(Jint[T] + Jint[p] + J)
//                                                                             |int[T]^Jint[T] (int[p] NCM[rel]
//                                                                             LCM[rel])^J[rel]>_J 0s-CM[total].
//
// where NCM[rel],LCM[rel],J[rel] are relative quantum numbers and the center of mass part is a 0s state as one wants
// channels to be non-spurious. The phase is (-1)^(Jint[T] + Jint[p] + J) and not (-1)^(Jint[T] + Jint[p] + J +
// LCM[rel]), as would occur with 3j recoupling. This is the case because the relative wave function in  |(int[T]
// int[p])^J[int] (NCM[rel] LCM[rel] 0s-CM[total])^LCM[rel]>_J must be defined with RCM[rel] = RCM[p] - RCM[T], and not
// RCM[rel] = RCM[T] - RCM[p]. When one applies the Brody-Moshinsky-Talmi transformation, one has the beginning RCM[rel]
// = RCM[T] - RCM[p] and A.RCM[total] = A[T].RCM[T] + A[p].RCM[p]. Thus, one applies the RCM[rel] -> -RCM[rel]
// transformation, which induces another (-1)^LCM[rel] phase.
//
// LCM[T],LCM[p] are coupled to LCM[rel].
//
// Jint[T],Jint[p] are coupled to J[int].
//
// Jint[p],LCM[rel] are coupled to J[rel].
//
// J[T],J[p], J[int],LCM[rel] and Jint[T],J[rel] are coupled to J.
//
// Jint[T],LCM[T] are coupled to J[T].
// Jint[p],LCM[p] are coupled to J[p].
//
// One sums over NCM[T], LCM[T], J[T], NCM[p], LCM[p], J[p], J[int].
//
// The array of Moshinsky coefficients is allocated and calculated by alternating between small and large values of
// NCM[rel] so that the calculation is well balanced (OpenMP only).
//
// The additional Wigner signs and phases appearing above are calculated afterwards:
//
// 6j(J , Jint[T] , J[rel] , Jint[p] , LCM[rel] , J[int]) hat[J[int]].hat[J[rel]] is stored in
// three_js_recoupling_table(iJ_intrinsic , LCM_relative , iJ_relative_global , iJ_global) where iJ_intrinsic = J[int] -
// min(J[int]), iJ_relative_global = J[rel] - min(J[rel]), iJ_global = J - min(J)
//
// 9j(Jint[T] , LCM[T] , J[T] , Jint[p] , LCM[p] , J[p] , J[int] , LCM[rel] , J)
// hat[J[int]].hat[LCM[rel]].hat[J[T]].hat[J[p]] is stored in four_js_recoupling_table(iJ_intrinsic , LCM_T , LCM_p ,
// LCM_relative , iJT , iJp , iJ_global) where iJ_intrinsic = J[int] - min(J[int]), iJT = J[T] - min(J[T]),iJT = J[p] -
// min(J[p]),  iJ_global = J - min(J)
//
// Minima of angular momenta are 0 if one considers an integer angular momentum and 1/2 if one considers an odd angular
// momentum.
//
//

// void Moshinsky_coefficients_recoupling_tables_non_spurious_reaction_channels_calc(
//     const double J_intrinsic_T, const double J_intrinsic_p, const double J_relative, const double J,
//     const double mass_ratio, class array<class Moshinsky_table> &Moshinsky_tables,
//     class array<double> &three_js_recoupling_table, class array<double> &four_js_recoupling_table)

// {
//     const int NCM_relative_max_plus_one = Moshinsky_tables.dimension(0);
//     const int LCM_relative_max_plus_one = Moshinsky_tables.dimension(1);

//     const int LCM_relative = LCM_relative_max_plus_one - 1;

//     if (!is_it_triangle_integer(J_intrinsic_p, LCM_relative, J_relative))
//         error_message_print_abort("Jint[p] and LCM[rel] cannot couple to J[rel] in "
//                                   "Moshinsky_coefficients_recoupling_tables_non_spurious_reaction_channels_calc");

//     if (!is_it_triangle_integer(J_intrinsic_T, J_relative, J))
//         error_message_print_abort("Jint[T] and J[rel] cannot couple to J in "
//                                   "Moshinsky_coefficients_recoupling_tables_non_spurious_reaction_channels_calc");

//     const int JT_number = four_js_recoupling_table.dimension(3);
//     const int Jp_number = four_js_recoupling_table.dimension(4);

//     const int NCM_relative_max = NCM_relative_max_plus_one - 1;

//     const int NCM_relative_max_over_two = NCM_relative_max / 2;

//     const int E_HO_relative_max = 2 * NCM_relative_max + LCM_relative;

//     const int two_J_intrinsic_T = basic_math::make_int(2.0 * J_intrinsic_T);
//     const int two_J_intrinsic_p = basic_math::make_int(2.0 * J_intrinsic_p);

//     const double JT_min = (two_J_intrinsic_T % 2 == 0) ? (0) : (0.5);
//     const double Jp_min = (two_J_intrinsic_p % 2 == 0) ? (0) : (0.5);

//     const double J_intrinsic_min_T_p = abs(J_intrinsic_T - J_intrinsic_p);
//     const double J_intrinsic_max_T_p = J_intrinsic_T + J_intrinsic_p;

//     const double J_intrinsic_min_LCM_relative_J = abs(LCM_relative - J);
//     const double J_intrinsic_max_LCM_relative_J = LCM_relative + J;

//     const double J_intrinsic_min = max(J_intrinsic_min_T_p, J_intrinsic_min_LCM_relative_J);
//     const double J_intrinsic_max = min(J_intrinsic_max_T_p, J_intrinsic_max_LCM_relative_J);

//     const int J_intrinsic_number = basic_math::make_int(J_intrinsic_max - J_intrinsic_min) + 1;

//     const double Jmin_J_intrinsic_T_J_relative = abs(J_intrinsic_T - J_relative);
//     const double Jmax_J_intrinsic_T_J_relative = J_intrinsic_T + J_relative;

//     class array<double> Wig_partial_table(J_intrinsic_number);

//     class array<int> NCM_relative_shuffled_tab(NCM_relative_max_plus_one);

//     for (int NCM_relative = 0; NCM_relative <= NCM_relative_max; NCM_relative++)
//         NCM_relative_shuffled_tab(NCM_relative) = NCM_relative;

//     for (int NCM_relative = 0; NCM_relative <= NCM_relative_max_over_two; NCM_relative += 2)
//         swap<int>(NCM_relative_shuffled_tab(NCM_relative), NCM_relative_shuffled_tab(NCM_relative_max -
//         NCM_relative));

//     Wigner_6j_tab_calc(LCM_relative, J, J_relative, J_intrinsic_T, J_intrinsic_p, Wig_partial_table);

//     three_js_recoupling_table = 0.0;

//     four_js_recoupling_table = 0.0;

// #ifdef UseOpenMP
// #pragma omp parallel for default(shared) if (is_it_OpenMP_parallelized) schedule(dynamic)
// #endif
//     for (int NCM_relative_index = 0; NCM_relative_index <= NCM_relative_max; NCM_relative_index++)
//     {
//         const int NCM_relative = NCM_relative_shuffled_tab(NCM_relative_index);

//         Moshinsky_tables(NCM_relative).allocate(NCM_relative, LCM_relative, 0, 0, LCM_relative, mass_ratio);

//         Moshinsky_tables(NCM_relative).calc();
//     }

// #ifdef UseOpenMP
// #pragma omp parallel for default(shared) if (is_it_OpenMP_parallelized) schedule(dynamic)
// #endif
//     for (int iJ_intrinsic = 0; iJ_intrinsic < J_intrinsic_number; iJ_intrinsic++)
//     {
//         const double J_intrinsic = iJ_intrinsic + J_intrinsic_min;

//         const double Jmin_LCM_relative_J_intrinsic = abs(LCM_relative - J_intrinsic);
//         const double Jmax_LCM_relative_J_intrinsic = LCM_relative + J_intrinsic;

//         const double Jmin = max(Jmin_LCM_relative_J_intrinsic, Jmin_J_intrinsic_T_J_relative);
//         const double Jmax = min(Jmax_LCM_relative_J_intrinsic, Jmax_J_intrinsic_T_J_relative);

//         if ((rint(J - Jmin) >= 0.0) && (rint(J - Jmax) <= 0.0))
//         {
//             const double hat_J_intrinsic_J_relative_phase =
//                 basic_math::hat(J_intrinsic) * basic_math::hat(J_relative) *
//                 basic_math::minus_one_pow(J_intrinsic_T + J_intrinsic_p + J); // No LCM[rel] in the phase (see above)

//             three_js_recoupling_table(iJ_intrinsic) =
//                 Wig_partial_table(J_intrinsic - J_intrinsic_min) * hat_J_intrinsic_J_relative_phase;
//         }

//         for (int LCM_T = 0; LCM_T <= LCM_relative; LCM_T++)
//             for (int LCM_p = 0; LCM_p <= LCM_relative; LCM_p++)
//             {
//                 if (LCM_T + LCM_p <= E_HO_relative_max)
//                 {
//                     const int LCM_relative_min = abs(LCM_T - LCM_p);
//                     const int LCM_relative_max = LCM_T + LCM_p;

//                     if ((LCM_relative >= LCM_relative_min) && (LCM_relative <= LCM_relative_max))
//                     {
//                         const double J_intrinsic = iJ_intrinsic + J_intrinsic_min;

//                         const double Jmin_LCM_relative_J_intrinsic = abs(LCM_relative - J_intrinsic);
//                         const double Jmax_LCM_relative_J_intrinsic = LCM_relative + J_intrinsic;

//                         const double hats_LCM_relative_J_intrinsic =
//                             basic_math::hat(LCM_relative) * basic_math::hat(J_intrinsic);

//                         for (int iJT = 0; iJT < JT_number; iJT++)
//                             for (int iJp = 0; iJp < Jp_number; iJp++)
//                             {
//                                 const double JT = iJT + JT_min;
//                                 const double Jp = iJp + Jp_min;

//                                 const double Jmin_JT_Jp = abs(JT - Jp);
//                                 const double Jmax_JT_Jp = JT + Jp;

//                                 const double Jmin = max(Jmin_JT_Jp, Jmin_LCM_relative_J_intrinsic);
//                                 const double Jmax = min(Jmax_JT_Jp, Jmax_LCM_relative_J_intrinsic);

//                                 if ((rint(J - Jmin) >= 0.0) && (rint(J - Jmax) <= 0.0))
//                                 {
//                                     const double hats =
//                                         basic_math::hat(JT) * basic_math::hat(Jp) * hats_LCM_relative_J_intrinsic;

//                                     four_js_recoupling_table(iJ_intrinsic, LCM_T, LCM_p, iJT, iJp) =
//                                         Wigner_9j(J_intrinsic_T, J_intrinsic_p, J_intrinsic, LCM_T, LCM_p,
//                                         LCM_relative,
//                                                   JT, Jp, J) *
//                                         hats;
//                                 }
//                             }
//                     }
//                 }
//             }
//     }
// }

// double used_memory_calc(const class Moshinsky_table &T)
// {
//     return (sizeof(T) / 1000000.0 + used_memory_calc(T.Moshinsky_table_values) -
//             sizeof(T.Moshinsky_table_values) / 1000000.0);
// }
} // namespace Moshinsky
#endif
