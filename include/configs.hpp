#pragma once
#ifndef YN_CONFIGS_HPP
#define YN_CONFIGS_HPP

#include "mymath.hpp"
#include "util/inifile.hpp"

namespace YN
{

struct YN_configs
{

    // ***** interaction section *****
    double axial_current_coupling_constant;
    double pion_decay_constant; // in MeV
    double alpha;
    double mb_coupling;
    double C_ll_1s0, C_ll_3s1, C_ss_1s0, C_ss_3s1, C_ls_3s1; // in 10^4 GeV^(-2)
    double C_ls_1s0, CC_ss_1s0, CC_ss_3s1;
    double Lambda; // in MeV
    double Omega;  // in MeV
    double mix;

    // ***** nucleus section ****
    int neutron_number;
    int lambda_number;

    // ***** meson masses section ****
    double mass_pion; // in MeV
    double mass_kaon;
    double mass_eta;

    // ***** baryon masses section ****
    double mass_proton; // in MeV
    double mass_neutron;
    double mass_nucleon;
    double mass_sigma_neutral;
    double mass_sigma_positive;
    double mass_sigma_negative;
    double mass_sigma_averaged;
    double mass_lambda;

    // ***** interaction components section ****
    bool is_exchange_pion;
    bool is_exchange_kaon;
    bool is_exchange_eta;
    bool is_loop_correction;
    bool is_add_strong;
    bool is_add_coulomb;

    // ***** numerical parameters section ****
    int mesh_points_gausslegendre;
    double C_Gaussian; // in MeV
    double R_Coulomb;  // in fm
    // std::vector<double> momentum_mesh_points;
    // std::vector<double> momentum_mesh_weights;
    // std::vector<double> legendre_integral_points;
    // std::vector<double> legendre_integral_weights;

    // ***** input and output section *****
    std::string input_file;
    std::string input_file_orbit;
    std::string input_file_interaction;
    std::string result_dir;
    std::string result_name;

    // constructor
    YN_configs(const inifile_system::inifile &ini);

    // generate a result file name
    std::string result_file() const;
};

YN_configs::YN_configs(const inifile_system::inifile &ini)
{

    // ***** interaction section *****
    auto sec = ini.section("interaction");
    axial_current_coupling_constant = sec.get_double("axial_current_coupling_constant");
    pion_decay_constant = 0.001 * sec.get_double("pion_decay_constant");
    alpha = sec.get_double("alpha");
    mb_coupling = axial_current_coupling_constant / (2.0 * pion_decay_constant);
    Lambda = 0.001 * sec.get_double("Lambda");
    C_ll_1s0 = 10000.0 * sec.get_double("C_ll_1s0");
    C_ll_3s1 = 10000.0 * sec.get_double("C_ll_3s1");
    C_ss_1s0 = 10000.0 * sec.get_double("C_ss_1s0");
    C_ss_3s1 = 10000.0 * sec.get_double("C_ss_3s1");
    C_ls_3s1 = 10000.0 * sec.get_double("C_ls_3s1");
    C_ls_1s0 = 3.0 * (C_ll_1s0 - C_ss_1s0);
    CC_ss_1s0 = 9.0 * C_ll_1s0 - 8.0 * C_ss_1s0;
    CC_ss_3s1 = C_ll_3s1;
    Omega = 0.001 * sec.get_double("Omega");
    mix = sec.get_double("mix");

    // ***** nucleus section ****
    sec = ini.section("nucleus");
    neutron_number = sec.get_int("neutron_number");
    lambda_number = sec.get_int("lambda_number");

    // ***** meson masses section ****
    sec = ini.section("meson-masses");
    mass_pion = 0.001 * sec.get_double("mass_pion");
    mass_kaon = 0.001 * sec.get_double("mass_kaon");
    mass_eta = 0.001 * sec.get_double("mass_eta");

    // ***** baryon masses section ****
    sec = ini.section("baryon-masses");
    mass_proton = 0.001 * sec.get_double("mass_proton");
    mass_neutron = 0.001 * sec.get_double("mass_neutron");
    mass_nucleon = 0.001 * sec.get_double("mass_nucleon");
    mass_sigma_neutral = 0.001 * sec.get_double("mass_sigma_neutral");
    mass_sigma_positive = 0.001 * sec.get_double("mass_sigma_positive");
    mass_sigma_negative = 0.001 * sec.get_double("mass_sigma_negative");
    mass_sigma_averaged = 0.001 * sec.get_double("mass_sigma_averaged");
    mass_lambda = 0.001 * sec.get_double("mass_lambda");

    // ***** interaction components section ****
    sec = ini.section("interaction-components");
    is_exchange_pion = sec.get_bool("is_exchange_pion");
    is_exchange_kaon = sec.get_bool("is_exchange_kaon");
    is_exchange_eta = sec.get_bool("is_exchange_eta");
    is_loop_correction = sec.get_bool("is_loop_correction");
    is_add_strong = sec.get_bool("is_add_strong");
    is_add_coulomb = sec.get_bool("is_add_coulomb");

    // ***** numerical parameters section ****
    sec = ini.section("numerical-parameters");
    mesh_points_gausslegendre = sec.get_int("mesh_points_gausslegendre");
    C_Gaussian = 0.001 * sec.get_double("C_Gaussian");
    R_Coulomb = 5.06773125 * sec.get_double("R_Coulomb");
    // legendre_integral_points = util::get_gausslegendre_xlist(mesh_points_gausslegendre);
    // legendre_integral_weights = util::get_gausslegendre_wlist(mesh_points_gausslegendre);
    // momentum_mesh_points = util::make_klist(mesh_points_gausslegendre, C_Gaussian);
    // momentum_mesh_weights = util::make_slist(mesh_points_gausslegendre, C_Gaussian);

    // ***** input output section *****
    sec = ini.section("input-output");
    input_file = sec.get_string("input_file");
    result_dir = sec.get_string("result_dir");
    result_name = sec.get_string("result_name");
    if (result_dir.back() != '/')
    {
        result_dir += "/";
    }
    input_file_orbit = input_file + "_orb.dat";
    input_file_interaction = input_file + ".dat";
};

std::string file_stem(const std::string &file)
{
    auto p1 = file.find_last_of('/') + 1;
    auto p2 = file.find_last_of('.');
    return file.substr(p1, p2 - p1);
}

std::string YN_configs::result_file() const
{
    std::ostringstream oss;
    oss << result_dir << result_name;
    return oss.str();
}

} // namespace YN

#endif // NN_CONFIGS_HPP