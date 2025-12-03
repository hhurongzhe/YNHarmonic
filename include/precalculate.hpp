#pragma once
#ifndef PRECALCULATE_HPP
#define PRECALCULATE_HPP

#include "lib_define.hpp"

namespace precalculate
{

struct SixJ_Symbols_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(int j1, int j2, int j3, int j4, int j5, int j6)
    {
        // compute key using bitwise XOR.(more efficient than addition or multiplication in general)
        unsigned long long int key = ((unsigned long long int)(j1)) ^ (((unsigned long long int)(j2)) << 12) ^
                                     (((unsigned long long int)(j3)) << 24) ^ (((unsigned long long int)(j4)) << 36) ^
                                     (((unsigned long long int)(j5)) << 48) ^ (((unsigned long long int)(j6)) << 60);
        return key;
    }

  public:
    SixJ_Symbols_Container() {}
    double get_value(int j1, int j2, int j3, int j4, int j5, int j6)
    {
        auto key = get_key(j1, j2, j3, j4, j5, j6);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        double value = Wigner_signs::Wigner_6j(j1, j2, j3, j4, j5, j6);
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct NineJ_Symbols_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;

  public:
    NineJ_Symbols_Container() {}
    double get_value(double j1, double j2, double J12, double j3, double j4, double J34, double J13, double J24,
                     double J)
    {
        int k1 = 2 * j1;
        int k2 = 2 * j2;
        int K12 = 2 * J12;
        int k3 = 2 * j3;
        int k4 = 2 * j4;
        int K34 = 2 * J34;
        int K13 = 2 * J13;
        int K24 = 2 * J24;
        int K = 2 * J;
        std::array<int, 9> klist = {k1, k2, K12, k3, k4, K34, K13, K24, K};
        std::array<double, 9> jlist = {j1, j2, J12, j3, j4, J34, J13, J24, J};
        int imin = min_element(klist.begin(), klist.end()) - klist.begin();
        switch (imin)
        {
            case 0:
                klist = {k4, K34, k3, K24, K, K13, k2, K12, k1};
                jlist = {j4, J34, j3, J24, J, J13, j2, J12, j1};
                break;
            case 1:
                klist = {K13, K, K24, k3, K34, k4, k1, K12, k2};
                jlist = {J13, J, J24, j3, J34, j4, j1, J12, j2};
                break;
            case 2:
                klist = {k3, k4, K34, K13, K24, K, k1, k2, K12};
                jlist = {j3, j4, J34, J13, J24, J, j1, j2, J12};
                break;
            case 3:
                klist = {K12, k2, k1, K, K24, K13, K34, k4, k3};
                jlist = {J12, j2, j1, J, J24, J13, J34, j4, j3};
                break;
            case 4:
                klist = {k1, K12, k2, K13, K, K24, k3, K34, k4};
                jlist = {j1, J12, j2, J13, J, J24, j3, J34, j4};
                break;
            case 5:
                klist = {K13, K24, K, k1, k2, K12, k3, k4, K34};
                jlist = {J13, J24, J, j1, j2, J12, j3, j4, J34};
                break;
            case 6:
                klist = {k2, K12, k1, k4, K34, k3, K24, K, K13};
                jlist = {j2, J12, j1, j4, J34, j3, J24, J, J13};
                break;
            case 7:
                klist = {K12, k1, k2, K34, k3, k4, K, K13, K24};
                jlist = {J12, j1, j2, J34, j3, j4, J, J13, J24};
                break;
            case 8: break;
        }
        unsigned long long int key =
            ((unsigned long long int)(klist[0])) ^ (((unsigned long long int)(klist[1])) << 7) ^
            (((unsigned long long int)(klist[2])) << 14) ^ (((unsigned long long int)(klist[3])) << 21) ^
            (((unsigned long long int)(klist[4])) << 28) ^ (((unsigned long long int)(klist[5])) << 35) ^
            (((unsigned long long int)(klist[6])) << 42) ^ (((unsigned long long int)(klist[7])) << 49) ^
            (((unsigned long long int)(klist[8])) << 56);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        double value = Wigner_signs::Wigner_9j(jlist[0], jlist[1], jlist[2], jlist[3], jlist[4], jlist[5], jlist[6],
                                               jlist[7], jlist[8]);
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct Morsh_Container
{
  private:
    std::unordered_map<long long unsigned int, double> container;
    unsigned long long int get_key(int N, int Lam, int n, int lam, int n1, int l1, int n2, int l2, int L)
    {
        unsigned long long int key = ((unsigned long long int)N << 40) ^ ((unsigned long long int)Lam << 34) ^
                                     ((unsigned long long int)n << 30) ^ ((unsigned long long int)lam << 26) ^
                                     ((unsigned long long int)n1 << 22) ^ ((unsigned long long int)l1 << 16) ^
                                     ((unsigned long long int)n2 << 12) ^ ((unsigned long long int)l2 << 6) ^ L;

        return key;
    }

  public:
    Morsh_Container() {}
    double get_value(int N, int Lam, int n, int lam, int n1, int l1, int n2, int l2, int L, double d)
    {
        auto key = get_key(N, Lam, n, lam, n1, l1, n2, l2, L);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        Moshinsky::Moshinsky_table T_tab(n1, l1, n2, l2, L, d);
        T_tab.calc();
        double value = T_tab(n, lam, N, Lam);
        container[key] = value;
        int E_max = 2 * n1 + l1 + 2 * n2 + l2;
        for (int Lambda_iter = 0; Lambda_iter <= E_max; Lambda_iter = Lambda_iter + 1)
        {
            int two_N_max = E_max - Lambda_iter;
            for (int two_N = 0; two_N <= two_N_max; two_N = two_N + 2)
            {
                int N_iter = two_N / 2;
                int lambda_iter_max = E_max - Lambda_iter - 2 * N_iter;
                for (int lambda_iter = 0; lambda_iter <= lambda_iter_max; lambda_iter = lambda_iter + 1)
                {
                    int two_n = E_max - Lambda_iter - 2 * N_iter - lambda_iter;
                    if ((two_n & 0x01) || (two_n < 0)) //* 2n must be even and positive
                    {
                        continue;
                    }
                    int n_iter = two_n / 2;
                    double temp_value = T_tab(n_iter, lambda_iter, N_iter, Lambda_iter);
                    auto temp_key = get_key(N_iter, Lambda_iter, n_iter, lambda_iter, n1, l1, n2, l2, L);
#pragma omp critical
                    container[temp_key] = temp_value;
                }
            }
        }
        return value;
    }
};
/**/

struct V_pn_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_pn_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double length,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, length, state_final.momentum);
            part_3 = interaction::V_LO_np(state_initi, state_final);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_11_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_11_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass1 =
            configs.mass_lambda * configs.mass_neutron / (configs.mass_lambda + configs.mass_neutron);
        const double reduced_mass2 =
            configs.mass_sigma_neutral * configs.mass_neutron / (configs.mass_sigma_neutral + configs.mass_neutron);
        const double reduced_mass3 =
            configs.mass_sigma_negative * configs.mass_proton / (configs.mass_sigma_negative + configs.mass_proton);
        const double length1 = 1.0 / sqrt(reduced_mass1 * configs.Omega);
        const double length2 = 1.0 / sqrt(reduced_mass2 * configs.Omega);
        const double length3 = 1.0 / sqrt(reduced_mass3 * configs.Omega);
        const double lengthp = length1;
        const double length = length1;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_11(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_12_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_12_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass1 =
            configs.mass_lambda * configs.mass_neutron / (configs.mass_lambda + configs.mass_neutron);
        const double reduced_mass2 =
            configs.mass_sigma_neutral * configs.mass_neutron / (configs.mass_sigma_neutral + configs.mass_neutron);
        const double reduced_mass3 =
            configs.mass_sigma_negative * configs.mass_proton / (configs.mass_sigma_negative + configs.mass_proton);
        const double length1 = 1.0 / sqrt(reduced_mass1 * configs.Omega);
        const double length2 = 1.0 / sqrt(reduced_mass2 * configs.Omega);
        const double length3 = 1.0 / sqrt(reduced_mass3 * configs.Omega);
        const double lengthp = length1;
        const double length = length2;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_12(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_13_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_13_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass1 =
            configs.mass_lambda * configs.mass_neutron / (configs.mass_lambda + configs.mass_neutron);
        const double reduced_mass2 =
            configs.mass_sigma_neutral * configs.mass_neutron / (configs.mass_sigma_neutral + configs.mass_neutron);
        const double reduced_mass3 =
            configs.mass_sigma_negative * configs.mass_proton / (configs.mass_sigma_negative + configs.mass_proton);
        const double length1 = 1.0 / sqrt(reduced_mass1 * configs.Omega);
        const double length2 = 1.0 / sqrt(reduced_mass2 * configs.Omega);
        const double length3 = 1.0 / sqrt(reduced_mass3 * configs.Omega);
        const double lengthp = length1;
        const double length = length3;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_13(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_21_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_21_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass1 =
            configs.mass_lambda * configs.mass_neutron / (configs.mass_lambda + configs.mass_neutron);
        const double reduced_mass2 =
            configs.mass_sigma_neutral * configs.mass_neutron / (configs.mass_sigma_neutral + configs.mass_neutron);
        const double reduced_mass3 =
            configs.mass_sigma_negative * configs.mass_proton / (configs.mass_sigma_negative + configs.mass_proton);
        const double length1 = 1.0 / sqrt(reduced_mass1 * configs.Omega);
        const double length2 = 1.0 / sqrt(reduced_mass2 * configs.Omega);
        const double length3 = 1.0 / sqrt(reduced_mass3 * configs.Omega);
        const double lengthp = length2;
        const double length = length1;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_21(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_22_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_22_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass1 =
            configs.mass_lambda * configs.mass_neutron / (configs.mass_lambda + configs.mass_neutron);
        const double reduced_mass2 =
            configs.mass_sigma_neutral * configs.mass_neutron / (configs.mass_sigma_neutral + configs.mass_neutron);
        const double reduced_mass3 =
            configs.mass_sigma_negative * configs.mass_proton / (configs.mass_sigma_negative + configs.mass_proton);
        const double length1 = 1.0 / sqrt(reduced_mass1 * configs.Omega);
        const double length2 = 1.0 / sqrt(reduced_mass2 * configs.Omega);
        const double length3 = 1.0 / sqrt(reduced_mass3 * configs.Omega);
        const double lengthp = length2;
        const double length = length2;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_22(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_23_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_23_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass1 =
            configs.mass_lambda * configs.mass_neutron / (configs.mass_lambda + configs.mass_neutron);
        const double reduced_mass2 =
            configs.mass_sigma_neutral * configs.mass_neutron / (configs.mass_sigma_neutral + configs.mass_neutron);
        const double reduced_mass3 =
            configs.mass_sigma_negative * configs.mass_proton / (configs.mass_sigma_negative + configs.mass_proton);
        const double length1 = 1.0 / sqrt(reduced_mass1 * configs.Omega);
        const double length2 = 1.0 / sqrt(reduced_mass2 * configs.Omega);
        const double length3 = 1.0 / sqrt(reduced_mass3 * configs.Omega);
        const double lengthp = length2;
        const double length = length3;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_23(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_31_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_31_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass1 =
            configs.mass_lambda * configs.mass_neutron / (configs.mass_lambda + configs.mass_neutron);
        const double reduced_mass2 =
            configs.mass_sigma_neutral * configs.mass_neutron / (configs.mass_sigma_neutral + configs.mass_neutron);
        const double reduced_mass3 =
            configs.mass_sigma_negative * configs.mass_proton / (configs.mass_sigma_negative + configs.mass_proton);
        const double length1 = 1.0 / sqrt(reduced_mass1 * configs.Omega);
        const double length2 = 1.0 / sqrt(reduced_mass2 * configs.Omega);
        const double length3 = 1.0 / sqrt(reduced_mass3 * configs.Omega);
        const double lengthp = length3;
        const double length = length1;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_31(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_32_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_32_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass1 =
            configs.mass_lambda * configs.mass_neutron / (configs.mass_lambda + configs.mass_neutron);
        const double reduced_mass2 =
            configs.mass_sigma_neutral * configs.mass_neutron / (configs.mass_sigma_neutral + configs.mass_neutron);
        const double reduced_mass3 =
            configs.mass_sigma_negative * configs.mass_proton / (configs.mass_sigma_negative + configs.mass_proton);
        const double length1 = 1.0 / sqrt(reduced_mass1 * configs.Omega);
        const double length2 = 1.0 / sqrt(reduced_mass2 * configs.Omega);
        const double length3 = 1.0 / sqrt(reduced_mass3 * configs.Omega);
        const double lengthp = length3;
        const double length = length2;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_32(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_33_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_33_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass1 =
            configs.mass_lambda * configs.mass_neutron / (configs.mass_lambda + configs.mass_neutron);
        const double reduced_mass2 =
            configs.mass_sigma_neutral * configs.mass_neutron / (configs.mass_sigma_neutral + configs.mass_neutron);
        const double reduced_mass3 =
            configs.mass_sigma_negative * configs.mass_proton / (configs.mass_sigma_negative + configs.mass_proton);
        const double length1 = 1.0 / sqrt(reduced_mass1 * configs.Omega);
        const double length2 = 1.0 / sqrt(reduced_mass2 * configs.Omega);
        const double length3 = 1.0 / sqrt(reduced_mass3 * configs.Omega);
        const double lengthp = length3;
        const double length = length3;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_33(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_44_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_44_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass4 =
            configs.mass_lambda * configs.mass_proton / (configs.mass_lambda + configs.mass_proton);
        const double reduced_mass5 =
            configs.mass_sigma_positive * configs.mass_neutron / (configs.mass_sigma_positive + configs.mass_neutron);
        const double reduced_mass6 =
            configs.mass_sigma_neutral * configs.mass_proton / (configs.mass_sigma_neutral + configs.mass_proton);
        const double length4 = 1.0 / sqrt(reduced_mass4 * configs.Omega);
        const double length5 = 1.0 / sqrt(reduced_mass5 * configs.Omega);
        const double length6 = 1.0 / sqrt(reduced_mass6 * configs.Omega);
        const double lengthp = length4;
        const double length = length4;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_44(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_45_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_45_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass4 =
            configs.mass_lambda * configs.mass_proton / (configs.mass_lambda + configs.mass_proton);
        const double reduced_mass5 =
            configs.mass_sigma_positive * configs.mass_neutron / (configs.mass_sigma_positive + configs.mass_neutron);
        const double reduced_mass6 =
            configs.mass_sigma_neutral * configs.mass_proton / (configs.mass_sigma_neutral + configs.mass_proton);
        const double length4 = 1.0 / sqrt(reduced_mass4 * configs.Omega);
        const double length5 = 1.0 / sqrt(reduced_mass5 * configs.Omega);
        const double length6 = 1.0 / sqrt(reduced_mass6 * configs.Omega);
        const double lengthp = length4;
        const double length = length5;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_45(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_46_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_46_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass4 =
            configs.mass_lambda * configs.mass_proton / (configs.mass_lambda + configs.mass_proton);
        const double reduced_mass5 =
            configs.mass_sigma_positive * configs.mass_neutron / (configs.mass_sigma_positive + configs.mass_neutron);
        const double reduced_mass6 =
            configs.mass_sigma_neutral * configs.mass_proton / (configs.mass_sigma_neutral + configs.mass_proton);
        const double length4 = 1.0 / sqrt(reduced_mass4 * configs.Omega);
        const double length5 = 1.0 / sqrt(reduced_mass5 * configs.Omega);
        const double length6 = 1.0 / sqrt(reduced_mass6 * configs.Omega);
        const double lengthp = length4;
        const double length = length6;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_46(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_54_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_54_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass4 =
            configs.mass_lambda * configs.mass_proton / (configs.mass_lambda + configs.mass_proton);
        const double reduced_mass5 =
            configs.mass_sigma_positive * configs.mass_neutron / (configs.mass_sigma_positive + configs.mass_neutron);
        const double reduced_mass6 =
            configs.mass_sigma_neutral * configs.mass_proton / (configs.mass_sigma_neutral + configs.mass_proton);
        const double length4 = 1.0 / sqrt(reduced_mass4 * configs.Omega);
        const double length5 = 1.0 / sqrt(reduced_mass5 * configs.Omega);
        const double length6 = 1.0 / sqrt(reduced_mass6 * configs.Omega);
        const double lengthp = length5;
        const double length = length4;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_54(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_55_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_55_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass4 =
            configs.mass_lambda * configs.mass_proton / (configs.mass_lambda + configs.mass_proton);
        const double reduced_mass5 =
            configs.mass_sigma_positive * configs.mass_neutron / (configs.mass_sigma_positive + configs.mass_neutron);
        const double reduced_mass6 =
            configs.mass_sigma_neutral * configs.mass_proton / (configs.mass_sigma_neutral + configs.mass_proton);
        const double length4 = 1.0 / sqrt(reduced_mass4 * configs.Omega);
        const double length5 = 1.0 / sqrt(reduced_mass5 * configs.Omega);
        const double length6 = 1.0 / sqrt(reduced_mass6 * configs.Omega);
        const double lengthp = length5;
        const double length = length5;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_55(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_56_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_56_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass4 =
            configs.mass_lambda * configs.mass_proton / (configs.mass_lambda + configs.mass_proton);
        const double reduced_mass5 =
            configs.mass_sigma_positive * configs.mass_neutron / (configs.mass_sigma_positive + configs.mass_neutron);
        const double reduced_mass6 =
            configs.mass_sigma_neutral * configs.mass_proton / (configs.mass_sigma_neutral + configs.mass_proton);
        const double length4 = 1.0 / sqrt(reduced_mass4 * configs.Omega);
        const double length5 = 1.0 / sqrt(reduced_mass5 * configs.Omega);
        const double length6 = 1.0 / sqrt(reduced_mass6 * configs.Omega);
        const double lengthp = length5;
        const double length = length6;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_56(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_64_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_64_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass4 =
            configs.mass_lambda * configs.mass_proton / (configs.mass_lambda + configs.mass_proton);
        const double reduced_mass5 =
            configs.mass_sigma_positive * configs.mass_neutron / (configs.mass_sigma_positive + configs.mass_neutron);
        const double reduced_mass6 =
            configs.mass_sigma_neutral * configs.mass_proton / (configs.mass_sigma_neutral + configs.mass_proton);
        const double length4 = 1.0 / sqrt(reduced_mass4 * configs.Omega);
        const double length5 = 1.0 / sqrt(reduced_mass5 * configs.Omega);
        const double length6 = 1.0 / sqrt(reduced_mass6 * configs.Omega);
        const double lengthp = length6;
        const double length = length4;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_64(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_65_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_65_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass4 =
            configs.mass_lambda * configs.mass_proton / (configs.mass_lambda + configs.mass_proton);
        const double reduced_mass5 =
            configs.mass_sigma_positive * configs.mass_neutron / (configs.mass_sigma_positive + configs.mass_neutron);
        const double reduced_mass6 =
            configs.mass_sigma_neutral * configs.mass_proton / (configs.mass_sigma_neutral + configs.mass_proton);
        const double length4 = 1.0 / sqrt(reduced_mass4 * configs.Omega);
        const double length5 = 1.0 / sqrt(reduced_mass5 * configs.Omega);
        const double length6 = 1.0 / sqrt(reduced_mass6 * configs.Omega);
        const double lengthp = length6;
        const double length = length5;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_65(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_66_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_66_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass4 =
            configs.mass_lambda * configs.mass_proton / (configs.mass_lambda + configs.mass_proton);
        const double reduced_mass5 =
            configs.mass_sigma_positive * configs.mass_neutron / (configs.mass_sigma_positive + configs.mass_neutron);
        const double reduced_mass6 =
            configs.mass_sigma_neutral * configs.mass_proton / (configs.mass_sigma_neutral + configs.mass_proton);
        const double length4 = 1.0 / sqrt(reduced_mass4 * configs.Omega);
        const double length5 = 1.0 / sqrt(reduced_mass5 * configs.Omega);
        const double length6 = 1.0 / sqrt(reduced_mass6 * configs.Omega);
        const double lengthp = length6;
        const double length = length6;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_66(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_77_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_77_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass7 =
            configs.mass_sigma_positive * configs.mass_proton / (configs.mass_sigma_positive + configs.mass_proton);
        const double length7 = 1.0 / sqrt(reduced_mass7 * configs.Omega);
        const double lengthp = length7;
        const double length = length7;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_7(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

struct V_88_harmonic_CM_Container
{
  private:
    std::unordered_map<unsigned long long int, double> container;
    unsigned long long int get_key(const int n_final, const int l_final, const int s_final, const int j_final,
                                   const int n_initi, const int l_initi, const int s_initi, const int j_initi)
    {
        unsigned long long int key =
            ((unsigned long long int)(n_final)) ^ (((unsigned long long int)(l_final)) << 7) ^
            (((unsigned long long int)(s_final)) << 14) ^ (((unsigned long long int)(j_final)) << 21) ^
            (((unsigned long long int)(n_initi)) << 28) ^ (((unsigned long long int)(l_initi)) << 35) ^
            (((unsigned long long int)(s_initi)) << 42) ^ (((unsigned long long int)(j_initi)) << 49);

        return key;
    }

  public:
    V_88_harmonic_CM_Container() {}
    double get_value(const int n_final, const int l_final, const int s_final, const int j_final, const int n_initi,
                     const int l_initi, const int s_initi, const int j_initi, const double omega,
                     const YN::YN_configs &configs, const std::vector<double> &klist, const std::vector<double> &slist)
    {
        const double reduced_mass8 =
            configs.mass_sigma_negative * configs.mass_neutron / (configs.mass_sigma_negative + configs.mass_neutron);
        const double length8 = 1.0 / sqrt(reduced_mass8 * configs.Omega);
        const double lengthp = length8;
        const double length = length8;
        auto key = get_key(n_final, l_final, s_final, j_final, n_initi, l_initi, s_initi, j_initi);
        auto it = container.find(key);
        if (it != container.end())
        {
            return it->second;
        }
        const int number = configs.mesh_points_gausslegendre;

        double temp = 0.0;
        double part_1, part_2, part_3, part_4;
        int i, j;
        int index;
        states::LSJ_State state_initi, state_final;
#pragma omp parallel for private(i, j, state_initi, state_final, part_1, part_2, part_3, part_4) reduction(+ : temp)
        for (index = 0; index < number * number; index = index + 1)
        {
            i = index % number;
            j = (index - i) / number;
            state_initi = states::LSJ_State::ini_LSJ_state(l_initi, s_initi, j_initi, j_initi, klist[i]);
            state_final = states::LSJ_State::ini_LSJ_state(l_final, s_final, j_final, j_final, klist[j]);
            part_1 = slist[i] * slist[j] * klist[i] * klist[i] * klist[j] * klist[j];
            part_2 = HO_wave_function::HO_wave_function_momentumspace(n_final, l_final, lengthp, state_final.momentum);
            part_3 = interaction::V_LO_8(state_initi, state_final, configs);
            part_4 = HO_wave_function::HO_wave_function_momentumspace(n_initi, l_initi, length, state_initi.momentum);
            temp = temp + part_1 * part_2 * part_3 * part_4;
        }
        double value = temp;
#pragma omp critical
        container[key] = value;
        return value;
    }
};

} // namespace precalculate

#endif // PRECALCULATE_HPP