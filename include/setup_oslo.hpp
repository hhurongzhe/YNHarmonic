#pragma once
#ifndef SETUP_OSLO_HPP
#define SETUP_OSLO_HPP

#include "indicators/cursor_control.hpp"
#include "indicators/progress_bar.hpp"
#include "interaction_harmonic.hpp"
#include "lib_define.hpp"

namespace setup_oslo
{
using namespace indicators;

// write TBMEs in format with Nicolas Michel,
// for calculating with his no-core shell model method.
void write_lambdan_Nicolas_Michel(YN::YN_configs &configs)
{
    std::string n3lo_orb = configs.input_file_orbit;       // orbit file name
    std::string n3lo_ini = configs.input_file_interaction; // interaction file name

    //* containers of 6j, 9j , morshinsky symbols.
    precalculate::SixJ_Symbols_Container container_6j;
    precalculate::NineJ_Symbols_Container container_9j;
    precalculate::Morsh_Container container_morsh;
    //* containers interaction matrix elements in c.m. frame under HO basis,
    //* this is the most time-consuming part in the hole calculation,
    //!* without this precalculating structure, hole programe will be slower 10 times at least.
    precalculate::V_11_harmonic_CM_Container container_V_lambdan_harmonic_CM;

    //************************begin reading single-particle orbits************************
    std::ifstream fp_sp(n3lo_orb);
    if (!fp_sp.is_open())
    {
        std::cerr << "failed to open n3lo_orb file: " << n3lo_orb << '\n';
        std::exit(-1);
    }
    stringfunction::skip_lines(fp_sp, 1);
    std::string line = stringfunction::get_useful_line(fp_sp);
    auto nums = stringfunction::split(line, " ");
    int massnum_of_chosen_nucleus = std::stoi(nums.back());
    std::string string_dummy;
    double oscillator_length; // Oscillator length in [fm]
    double oscillator_energy; // Oscillator energy in [MeV]
    fp_sp >> string_dummy >> string_dummy >> string_dummy >> string_dummy >> oscillator_length >> oscillator_energy;
    stringfunction::skip_lines(fp_sp, 6);
    line = stringfunction::get_useful_line(fp_sp);
    nums = stringfunction::split(line, " ");
    int num_of_sporbits = stoi(nums.back()); // total number of single-particle orbits
    stringfunction::skip_lines(fp_sp, 1);
    std::vector<orbit::Orbit> j_orbits;
    for (int i = 0; i < num_of_sporbits; ++i)
    {
        orbit::Orbit ob;
        std::string string_dummy;
        double obenergy;
        int n, l, two_j, two_tz;
        int n_useless;
        fp_sp >> string_dummy >> ob.index >> n >> l >> two_j >> two_tz >> n_useless >> ob.energy >> string_dummy >>
            string_dummy >> string_dummy;
        ob.n = n;
        ob.l = l;
        ob.j = two_j;
        ob.tz = two_tz;
        j_orbits.emplace_back(ob);
    }
    fp_sp.close(); // finish reading single-particle basis
    //************************finish reading single-particle orbits************************

    //****************************begin reading interaction file***************************
    std::ifstream fp_int(n3lo_ini);
    if (!fp_int.is_open())
    {
        std::cerr << "failed to open n3lo_ini file: " << n3lo_ini << '\n';
        std::exit(-1);
    }
    stringfunction::skip_lines(fp_int, 5);
    line = stringfunction::get_useful_line(fp_int);
    nums = stringfunction::split(line, " ");
    int Nint = std::stoi(nums[6]); // number of interaction matrix elements
    int Nhcom = std::stoi(nums[7]);
    int Nrirj = std::stoi(nums[8]);
    int Npipj = std::stoi(nums[9]);
    stringfunction::skip_lines(fp_int, 2);
    std::ofstream fp_new(configs.result_file());
    fp_new << oscillator_length << "\n";
    std::cout.precision(6); //*setting precision
    // Hide cursor
    show_console_cursor(false);
    // Progress Bar settings
    ProgressBar bar{option::BarWidth{50},
                    option::Start{"["},
                    option::Fill{"■"},
                    option::Lead{"■"},
                    option::Remainder{"-"},
                    option::End{" ]"},
                    option::ForegroundColor{Color::green},
                    option::ShowPercentage{true},
                    option::ShowElapsedTime{true},
                    option::ShowRemainingTime{true},
                    option::PrefixText{"Calculating matrix elemenmts "},
                    option::ProgressType{ProgressType::incremental},
                    option::MaxProgress{Nint},
                    option::FontStyles{std::vector<FontStyle>{FontStyle::bold}}};

    int percent_of_Nint = rint(Nint / 1000.);
    for (int i = 0; i < Nint; i = i + 1)
    {
        if (i % percent_of_Nint == 0)
        { // bar progress update
            bar.set_progress(i);
        }

        int a, b, c, d, two_j, j;
        int tz, parity;
        double e_v, e_hcom, e_rirj, e_pipj;
        fp_int >> tz >> parity >> two_j >> a >> b >> c >> d >> e_v >> e_hcom >> e_rirj >> e_pipj;
        a = a - 1;
        b = b - 1;
        c = c - 1;
        d = d - 1;
        j = two_j / 2; // original total angular momentum should be divided by 2
        fp_new << orbit::orbit_name(j_orbits[a]) << " " << orbit::orbit_name(j_orbits[b]) << " "
               << orbit::orbit_name(j_orbits[c]) << " " << orbit::orbit_name(j_orbits[d]) << " " << j << " " << tz
               << " ";
        if (tz == -1)
        {
            fp_new << 0 << "\n";
            continue;
        }
        if (tz == 1)
        {
            fp_new << e_v << "\n";
            continue;
        }
        if (tz == 0) // only check for pn interaction, so skip for pp or nn interaction
        {
            // for <ab|V|cd>, switching to order of <pn|V|pn>.
            double per = 1.0;
            int tza = j_orbits[a].tz;
            int tzc = j_orbits[c].tz;
            int jaja = j_orbits[a].j;
            int jbjb = j_orbits[b].j;
            int jcjc = j_orbits[c].j;
            int jdjd = j_orbits[d].j;
            // two_tz of neutron is +1.
            if (tza == 1)
            {
                // phase factor due to exchange particles.
                per = per * basic_math::iphase((jaja + jbjb) / 2 - j + 1);
                std::swap(a, b);
            }
            if (tzc == 1)
            {
                per = per * basic_math::iphase((jcjc + jdjd) / 2 - j + 1);
                std::swap(c, d);
            }
            int na = j_orbits[a].n;
            int la = j_orbits[a].l;
            double ja = j_orbits[a].j / 2.0;
            int nb = j_orbits[b].n;
            int lb = j_orbits[b].l;
            double jb = j_orbits[b].j / 2.0;
            int nc = j_orbits[c].n;
            int lc = j_orbits[c].l;
            double jc = j_orbits[c].j / 2.0;
            int nd = j_orbits[d].n;
            int ld = j_orbits[d].l;
            double jd = j_orbits[d].j / 2.0;
            double e_v_recal = 1000.0 * per *
                               interaction_harmonic::V_11_harmonic_lab(
                                   na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld, jd, j, configs, container_6j,
                                   container_9j, container_morsh, container_V_lambdan_harmonic_CM);
            fp_new << e_v_recal << "\n";
        }
    }
    bar.mark_as_completed();
    // Show cursor
    show_console_cursor(true);

    fp_int.close();
    fp_new.close();
}

// write TBMEs in format with Nicolas Michel,
// for calculating with his no-core shell model method,
// reading from miyagi format.
void write_lambdan_Nicolas_Michel_frommiyagi(YN::YN_configs &configs)
{
    std::string n3lo_ini = configs.input_file + ".snt"; // interaction file name

    //* containers of 6j, 9j , morshinsky symbols.
    precalculate::SixJ_Symbols_Container container_6j;
    precalculate::NineJ_Symbols_Container container_9j;
    precalculate::Morsh_Container container_morsh;
    //* containers interaction matrix elements in c.m. frame under HO basis,
    //* this is the most time-consuming part in the hole calculation,
    //!* without this precalculating structure, hole programe will be slower 10 times at least.
    precalculate::V_11_harmonic_CM_Container container_V_lambdan_harmonic_CM;

    //************************begin reading single-particle orbits************************
    std::ifstream fp(n3lo_ini);
    if (!fp.is_open())
    {
        std::cerr << "failed to open n3lo_ini file: " << n3lo_ini << '\n';
        std::exit(-1);
    }
    stringfunction::skip_lines(fp, 1);
    std::string line = stringfunction::get_useful_line(fp);
    auto nums = stringfunction::split(line, " ");
    int num_of_sporbits = 2 * stoi(nums.front()); // total number of single-particle orbits
    std::cout << "number of single-particle orbits: " << num_of_sporbits << std::endl;
    std::vector<orbit::Orbit> j_orbits;
    for (int i = 0; i < num_of_sporbits; ++i)
    {
        orbit::Orbit ob;
        fp >> ob.index >> ob.n >> ob.l >> ob.j >> ob.tz;
        j_orbits.emplace_back(ob);
    }
    //************************finish reading single-particle orbits************************

    //****************************begin reading interaction file***************************
    stringfunction::skip_lines(fp, 4);
    int Nint; // number of interaction matrix elements
    int Ndummy;
    fp >> Nint >> Ndummy;
    std::cout << "number of interaction matrix elements: " << Nint << std::endl;
    stringfunction::skip_lines(fp, 3);

    std::ofstream fp_new(configs.result_file());
    constexpr double averaged_mass = 938.918725;
    const double oscillator_length = 197.326968 / sqrt(averaged_mass * 1000 * configs.Omega);
    fp_new << oscillator_length << "\n";
    std::cout.precision(6); //*setting precision

    for (int i = 0; i < Nint; i = i + 1)
    {
        int a, b, c, d, j;
        double e_v;
        fp >> a >> b >> c >> d >> j >> e_v;
        a = a - 1;
        b = b - 1;
        c = c - 1;
        d = d - 1;
        int tz = (j_orbits[a].tz + j_orbits[b].tz) / 2;
        fp_new << orbit::orbit_name(j_orbits[a]) << " " << orbit::orbit_name(j_orbits[b]) << " "
               << orbit::orbit_name(j_orbits[c]) << " " << orbit::orbit_name(j_orbits[d]) << " " << j << " " << tz
               << " ";
        if (tz == -1)
        {
            fp_new << 0 << "\n";
            continue;
        }
        if (tz == 1)
        {
            fp_new << e_v << "\n";
            continue;
        }
        if (tz == 0) // only check for np interaction, so skip for pp or nn interaction
        {
            // for <ab|V|cd>, switching to order of <pn|V|pn>.
            double per = 1.0;
            int tza = j_orbits[a].tz;
            int tzc = j_orbits[c].tz;
            int jaja = j_orbits[a].j;
            int jbjb = j_orbits[b].j;
            int jcjc = j_orbits[c].j;
            int jdjd = j_orbits[d].j;
            if (tza == 1)
            {
                // phase factor due to exchange particles.
                per = per * basic_math::iphase((jaja + jbjb) / 2 - j + 1);
                std::swap(a, b);
            }
            if (tzc == 1)
            {
                per = per * basic_math::iphase((jcjc + jdjd) / 2 - j + 1);
                std::swap(c, d);
            }
            int na = j_orbits[a].n;
            int la = j_orbits[a].l;
            double ja = j_orbits[a].j / 2.0;
            int nb = j_orbits[b].n;
            int lb = j_orbits[b].l;
            double jb = j_orbits[b].j / 2.0;
            int nc = j_orbits[c].n;
            int lc = j_orbits[c].l;
            double jc = j_orbits[c].j / 2.0;
            int nd = j_orbits[d].n;
            int ld = j_orbits[d].l;
            double jd = j_orbits[d].j / 2.0;
            double e_v_recal =
                1000.0 * per *
                interaction_harmonic::V_11_harmonic_lab(
                    na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld, jd, j, configs, container_6j, container_9j,
                    container_morsh, container_V_lambdan_harmonic_CM); // interaction matrix elements evaluated, in MeV
            fp_new << e_v + configs.mix * (e_v_recal - e_v) << "\n";
        }
    }
    fp.close();
    fp_new.close();
}

// write TBMEs in standard Oslo format,
// consistent with codes written by Hjorth Jensen.
void write_lambdan_Hjorth_Jensen(YN::YN_configs &configs)
{

    std::string n3lo_orb = configs.input_file_orbit;       // orbit file name
    std::string n3lo_ini = configs.input_file_interaction; // interaction file name

    //* containers of 6j, 9j , morshinsky symbols.
    precalculate::SixJ_Symbols_Container container_6j;
    precalculate::NineJ_Symbols_Container container_9j;
    precalculate::Morsh_Container container_morsh;
    //* containers interaction matrix elements in c.m. frame under HO basis,
    //* this is the most time-consuming part in the hole calculation,
    //!* without this precalculating structure, hole programe will be slower 10 times at least.
    precalculate::V_11_harmonic_CM_Container container_V_lambdan_harmonic_CM;

    //************************begin reading single-particle orbits************************
    std::ifstream fp_sp(n3lo_orb);
    if (!fp_sp.is_open())
    {
        std::cerr << "failed to open n3lo_orb file: " << n3lo_orb << '\n';
        std::exit(-1);
    }
    stringfunction::skip_lines(fp_sp, 1);
    std::string line = stringfunction::get_useful_line(fp_sp);
    auto nums = stringfunction::split(line, " ");
    int massnum_of_chosen_nucleus = std::stoi(nums.back());
    std::string string_dummy;
    double oscillator_length; // Oscillator length in [fm]
    double oscillator_energy; // Oscillator energy in [MeV]
    fp_sp >> string_dummy >> string_dummy >> string_dummy >> string_dummy >> oscillator_length >> oscillator_energy;
    stringfunction::skip_lines(fp_sp, 6);
    line = stringfunction::get_useful_line(fp_sp);
    nums = stringfunction::split(line, " ");
    int num_of_sporbits = stoi(nums.back()); // total number of single-particle orbits
    stringfunction::skip_lines(fp_sp, 1);
    std::vector<orbit::Orbit> j_orbits;
    for (int i = 0; i < num_of_sporbits; ++i)
    {
        orbit::Orbit ob;
        std::string string_dummy;
        double obenergy;
        int n, l, two_j, two_tz;
        int n_useless;
        fp_sp >> string_dummy >> ob.index >> n >> l >> two_j >> two_tz >> n_useless >> ob.energy >> string_dummy >>
            string_dummy >> string_dummy;
        ob.n = n;
        ob.l = l;
        ob.j = two_j;
        ob.tz = two_tz;
        j_orbits.emplace_back(ob);
    }
    fp_sp.close(); // finish reading single-particle basis
    //************************finish reading single-particle orbits************************

    //****************************begin reading interaction file***************************
    std::ifstream fp_int(n3lo_ini);
    if (!fp_int.is_open())
    {
        std::cerr << "failed to open n3lo_ini file: " << n3lo_ini << '\n';
        std::exit(-1);
    }
    stringfunction::skip_lines(fp_int, 5);
    line = stringfunction::get_useful_line(fp_int);
    nums = stringfunction::split(line, " ");
    int Nint = std::stoi(nums[6]); // number of interaction matrix elements
    int Nhcom = std::stoi(nums[7]);
    int Nrirj = std::stoi(nums[8]);
    int Npipj = std::stoi(nums[9]);
    stringfunction::skip_lines(fp_int, 2);
    std::ofstream fp_new(configs.result_file());
    fp_new << "   ----> Interaction part\n";
    fp_new << "Nucleon-Nucleon interaction model:n3lo\n";
    fp_new << "Type of calculation:v-krg\n";
    fp_new << "Number and value of starting energies:   1\n";
    fp_new << " 0.000000E+00\n";
    fp_new << "Total number of twobody matx elements:          " << Nint
           << "           5781           22758           5781\n";
    fp_new << "Matrix elements with the following legend, NOTE no hbar_omega/A for Hcom, p_ip_j and r_ir_j\n";
    fp_new
        << "  Tz Par  2J   a   b   c   d          <ab|V|cd>        <ab|Hcom|cd>     <ab|r_ir_j|cd>   <ab|p_ip_j|cd>\n";
    std::cout.precision(6); //*setting precision
    // Hide cursor
    show_console_cursor(false);
    // Progress Bar settings
    ProgressBar bar{option::BarWidth{50},
                    option::Start{"["},
                    option::Fill{"■"},
                    option::Lead{"■"},
                    option::Remainder{"-"},
                    option::End{" ]"},
                    option::ForegroundColor{Color::green},
                    option::ShowPercentage{true},
                    option::ShowElapsedTime{true},
                    option::ShowRemainingTime{true},
                    option::PrefixText{"Calculating matrix elemenmts "},
                    option::ProgressType{ProgressType::incremental},
                    option::MaxProgress{Nint},
                    option::FontStyles{std::vector<FontStyle>{FontStyle::bold}}};

    int percent_of_Nint = rint(Nint / 1000.);

    double reduced_mass_lambdaneutron =
        2.0 * configs.mass_lambda * configs.mass_nucleon / (configs.mass_lambda + configs.mass_nucleon);
    double mass_correction_tzminus = configs.mass_lambda / configs.mass_nucleon;
    double mass_correction_tzzero = reduced_mass_lambdaneutron / configs.mass_nucleon;

    for (int i = 0; i < Nint; i = i + 1)
    {
        if (i % percent_of_Nint == 0)
        { // bar progress update
            bar.set_progress(i);
        }

        int a, b, c, d, two_j, j;
        int tz, parity;
        double e_v, e_hcom, e_rirj, e_pipj;
        fp_int >> tz >> parity >> two_j >> a >> b >> c >> d >> e_v >> e_hcom >> e_rirj >> e_pipj;
        fp_new << tz << " " << parity << " " << two_j << " " << a << " " << b << " " << c << " " << d << " ";
        a = a - 1;
        b = b - 1;
        c = c - 1;
        d = d - 1;
        j = two_j / 2; // original total angular momentum should be divided by 2
        if (tz == -1)
        {
            // pp part, needed to be corrected for different mass of lambda and neucleon.
            double e_hcom_corrected =
                mass_correction_tzminus * e_hcom +
                configs.Omega * (1.0 / mass_correction_tzminus - mass_correction_tzminus) * e_pipj;
            double e_rirj_corrected = mass_correction_tzminus * e_rirj;
            double e_pipj_corrected = e_pipj / mass_correction_tzminus;
            fp_new << 0 << " " << e_hcom_corrected << " " << e_rirj_corrected << " " << e_pipj_corrected << "\n";
            continue;
        }
        if (tz == 1) // nn part
        {
            fp_new << e_v << " " << e_hcom << " " << e_rirj << " " << e_pipj << "\n";
            continue;
        }
        if (tz == 0) // only check for pn interaction, so skip for pp or nn interaction
        {
            // for <ab|V|cd>, switching to order of <pn|V|pn>.
            double per = 1.0;
            int tza = j_orbits[a].tz;
            int tzc = j_orbits[c].tz;
            int jaja = j_orbits[a].j;
            int jbjb = j_orbits[b].j;
            int jcjc = j_orbits[c].j;
            int jdjd = j_orbits[d].j;
            // two_tz of neutron is +1.
            if (tza == 1)
            {
                // phase factor due to exchange particles.
                per = per * basic_math::iphase((jaja + jbjb) / 2 - j + 1);
                std::swap(a, b);
            }
            if (tzc == 1)
            {
                per = per * basic_math::iphase((jcjc + jdjd) / 2 - j + 1);
                std::swap(c, d);
            }
            int na = j_orbits[a].n;
            int la = j_orbits[a].l;
            double ja = j_orbits[a].j / 2.0;
            int nb = j_orbits[b].n;
            int lb = j_orbits[b].l;
            double jb = j_orbits[b].j / 2.0;
            int nc = j_orbits[c].n;
            int lc = j_orbits[c].l;
            double jc = j_orbits[c].j / 2.0;
            int nd = j_orbits[d].n;
            int ld = j_orbits[d].l;
            double jd = j_orbits[d].j / 2.0;
            double e_v_recal = 1000.0 * per *
                               interaction_harmonic::V_11_harmonic_lab(
                                   na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld, jd, j, configs, container_6j,
                                   container_9j, container_morsh, container_V_lambdan_harmonic_CM);

            // pn part, needed to be corrected for different mass of lambda and neucleon.
            double e_hcom_corrected = mass_correction_tzzero * e_hcom +
                                      configs.Omega * (1.0 / mass_correction_tzzero - mass_correction_tzzero) * e_pipj;
            double e_rirj_corrected = mass_correction_tzzero * e_rirj;
            double e_pipj_corrected = e_pipj / mass_correction_tzzero;

            fp_new << e_v_recal << " " << e_hcom_corrected << " " << e_rirj_corrected << " " << e_pipj_corrected
                   << "\n";
        }
    }
    bar.mark_as_completed();
    // Show cursor
    show_console_cursor(true);

    fp_int.close();
    fp_new.close();
}

// format interaction files of hjorth jensen for input of nicolas code.
void write_nn_Nicolas_Michel(YN::YN_configs &configs)
{

    std::string n3lo_orb = configs.input_file_orbit;       // orbit file name
    std::string n3lo_ini = configs.input_file_interaction; // interaction file name

    //************************begin reading single-particle orbits************************
    std::ifstream fp_sp(n3lo_orb);
    if (!fp_sp.is_open())
    {
        std::cerr << "failed to open n3lo_orb file: " << n3lo_orb << '\n';
        std::exit(-1);
    }
    stringfunction::skip_lines(fp_sp, 1);
    std::string line = stringfunction::get_useful_line(fp_sp);
    auto nums = stringfunction::split(line, " ");
    int massnum_of_chosen_nucleus = std::stoi(nums.back());
    std::string string_dummy;
    double oscillator_length; // Oscillator length in [fm]
    double oscillator_energy; // Oscillator energy in [MeV]
    fp_sp >> string_dummy >> string_dummy >> string_dummy >> string_dummy >> oscillator_length >> oscillator_energy;
    stringfunction::skip_lines(fp_sp, 6);
    line = stringfunction::get_useful_line(fp_sp);
    nums = stringfunction::split(line, " ");
    int num_of_sporbits = stoi(nums.back()); // total number of single-particle orbits
    stringfunction::skip_lines(fp_sp, 1);
    std::vector<orbit::Orbit> j_orbits;
    for (int i = 0; i < num_of_sporbits; ++i)
    {
        orbit::Orbit ob;
        std::string string_dummy;
        double obenergy;
        int n, l, two_j, two_tz;
        int n_useless;
        fp_sp >> string_dummy >> ob.index >> n >> l >> two_j >> two_tz >> n_useless >> ob.energy >> string_dummy >>
            string_dummy >> string_dummy;
        ob.n = n;
        ob.l = l;
        ob.j = two_j;
        ob.tz = two_tz;
        j_orbits.emplace_back(ob);
    }
    fp_sp.close(); // finish reading single-particle basis
    //************************finish reading single-particle orbits************************

    //****************************begin reading interaction file***************************
    std::ifstream fp_int(n3lo_ini);
    if (!fp_int.is_open())
    {
        std::cerr << "failed to open n3lo_ini file: " << n3lo_ini << '\n';
        std::exit(-1);
    }
    stringfunction::skip_lines(fp_int, 5);
    line = stringfunction::get_useful_line(fp_int);
    nums = stringfunction::split(line, " ");
    int Nint = std::stoi(nums[6]); // number of interaction matrix elements
    int Nhcom = std::stoi(nums[7]);
    int Nrirj = std::stoi(nums[8]);
    int Npipj = std::stoi(nums[9]);
    stringfunction::skip_lines(fp_int, 2);
    std::ofstream fp_new(configs.result_file());
    fp_new << oscillator_length << "\n";
    std::cout.precision(6); //*setting precision
    // Hide cursor
    show_console_cursor(false);
    // Progress Bar settings
    ProgressBar bar{option::BarWidth{50},
                    option::Start{"["},
                    option::Fill{"■"},
                    option::Lead{"■"},
                    option::Remainder{"-"},
                    option::End{" ]"},
                    option::ForegroundColor{Color::green},
                    option::ShowPercentage{true},
                    option::ShowElapsedTime{true},
                    option::ShowRemainingTime{true},
                    option::PrefixText{"Calculating matrix elemenmts "},
                    option::ProgressType{ProgressType::incremental},
                    option::MaxProgress{Nint},
                    option::FontStyles{std::vector<FontStyle>{FontStyle::bold}}};

    int percent_of_Nint = rint(Nint / 1000.);
    for (int i = 0; i < Nint; i = i + 1)
    {
        if (i % percent_of_Nint == 0)
        { // bar progress update
            bar.set_progress(i);
        }

        int a, b, c, d, two_j, j;
        int tz, parity;
        double e_v, e_hcom, e_rirj, e_pipj;
        fp_int >> tz >> parity >> two_j >> a >> b >> c >> d >> e_v >> e_hcom >> e_rirj >> e_pipj;
        a = a - 1;
        b = b - 1;
        c = c - 1;
        d = d - 1;
        j = two_j / 2; // original total angular momentum should be divided by 2
        fp_new << orbit::orbit_name(j_orbits[a]) << " " << orbit::orbit_name(j_orbits[b]) << " "
               << orbit::orbit_name(j_orbits[c]) << " " << orbit::orbit_name(j_orbits[d]) << " " << j << " " << tz
               << " " << e_v << "\n";
    }
    bar.mark_as_completed();
    // Show cursor
    show_console_cursor(true);

    fp_int.close();
    fp_new.close();
}

void write_nn_Nicolas_Michel_frommiyagi(YN::YN_configs &configs)
{
    std::string n3lo_ini = configs.input_file + ".snt"; // interaction file name

    //************************begin reading single-particle orbits************************
    std::ifstream fp(n3lo_ini);
    if (!fp.is_open())
    {
        std::cerr << "failed to open n3lo_ini file: " << n3lo_ini << '\n';
        std::exit(-1);
    }
    stringfunction::skip_lines(fp, 1);
    std::string line = stringfunction::get_useful_line(fp);
    auto nums = stringfunction::split(line, " ");
    int num_of_sporbits = 2 * stoi(nums.front()); // total number of single-particle orbits
    std::cout << "number of single-particle orbits: " << num_of_sporbits << std::endl;
    std::vector<orbit::Orbit> j_orbits;
    for (int i = 0; i < num_of_sporbits; ++i)
    {
        orbit::Orbit ob;
        fp >> ob.index >> ob.n >> ob.l >> ob.j >> ob.tz;
        j_orbits.emplace_back(ob);
    }
    //************************finish reading single-particle orbits************************

    //****************************begin reading interaction file***************************
    stringfunction::skip_lines(fp, 4);
    int Nint; // number of interaction matrix elements
    int Ndummy;
    fp >> Nint >> Ndummy;
    std::cout << "number of interaction matrix elements: " << Nint << std::endl;
    stringfunction::skip_lines(fp, 3);

    std::ofstream fp_new(configs.result_file());
    constexpr double averaged_mass = 938.918725;
    const double oscillator_length = 197.326968 / sqrt(averaged_mass * 1000 * configs.Omega);
    fp_new << oscillator_length << "\n";
    std::cout.precision(6); //*setting precision

    for (int i = 0; i < Nint; i = i + 1)
    {
        int a, b, c, d, j;
        double e_v;
        fp >> a >> b >> c >> d >> j >> e_v;
        a = a - 1;
        b = b - 1;
        c = c - 1;
        d = d - 1;
        int tz = (j_orbits[a].tz + j_orbits[b].tz) / 2;
        fp_new << orbit::orbit_name(j_orbits[a]) << " " << orbit::orbit_name(j_orbits[b]) << " "
               << orbit::orbit_name(j_orbits[c]) << " " << orbit::orbit_name(j_orbits[d]) << " " << j << " " << tz
               << " " << e_v << "\n";
    }
    fp.close();
    fp_new.close();
}

// write TBMEs in .snt format,
// for Y-IMSRG calculations,
// reading from .snt format from NuHamil.
void write_YN_from_snt(YN::YN_configs &configs)
{
    std::string nn_ini = configs.input_file + ".snt"; // input nn interaction file name

    //* containers of 6j, 9j , morshinsky symbols.
    precalculate::SixJ_Symbols_Container container_6j;
    precalculate::NineJ_Symbols_Container container_9j;
    precalculate::Morsh_Container container_morsh;
    //* containers interaction matrix elements in c.m. frame under HO basis,
    //* this is the most time-consuming part in the hole calculation,
    //!* without this precalculating structure, hole programe will be slower 10 times at least.
    precalculate::V_11_harmonic_CM_Container container_V_11_harmonic_CM;
    precalculate::V_12_harmonic_CM_Container container_V_12_harmonic_CM;
    precalculate::V_13_harmonic_CM_Container container_V_13_harmonic_CM;
    precalculate::V_21_harmonic_CM_Container container_V_21_harmonic_CM;
    precalculate::V_22_harmonic_CM_Container container_V_22_harmonic_CM;
    precalculate::V_23_harmonic_CM_Container container_V_23_harmonic_CM;
    precalculate::V_31_harmonic_CM_Container container_V_31_harmonic_CM;
    precalculate::V_32_harmonic_CM_Container container_V_32_harmonic_CM;
    precalculate::V_33_harmonic_CM_Container container_V_33_harmonic_CM;
    precalculate::V_44_harmonic_CM_Container container_V_44_harmonic_CM;
    precalculate::V_45_harmonic_CM_Container container_V_45_harmonic_CM;
    precalculate::V_46_harmonic_CM_Container container_V_46_harmonic_CM;
    precalculate::V_54_harmonic_CM_Container container_V_54_harmonic_CM;
    precalculate::V_55_harmonic_CM_Container container_V_55_harmonic_CM;
    precalculate::V_56_harmonic_CM_Container container_V_56_harmonic_CM;
    precalculate::V_64_harmonic_CM_Container container_V_64_harmonic_CM;
    precalculate::V_65_harmonic_CM_Container container_V_65_harmonic_CM;
    precalculate::V_66_harmonic_CM_Container container_V_66_harmonic_CM;
    precalculate::V_77_harmonic_CM_Container container_V_77_harmonic_CM;
    precalculate::V_88_harmonic_CM_Container container_V_88_harmonic_CM;

    //************************begin reading single-particle orbits************************
    std::ifstream fp(nn_ini);
    if (!fp.is_open())
    {
        std::cerr << "failed to open nn_ini file: " << nn_ini << '\n';
        std::exit(-1);
    }
    stringfunction::skip_lines(fp, 1);
    std::string line = stringfunction::get_useful_line(fp);
    auto nums = stringfunction::split(line, " ");
    int num_of_sporbits = 2 * stoi(nums.front()); // total number of single-particle orbits
    std::cout << "number of single-particle orbits: " << num_of_sporbits << std::endl;
    std::vector<orbit::Orbit> j_orbits;
    for (int i = 0; i < num_of_sporbits; ++i)
    {
        orbit::Orbit ob;
        fp >> ob.index >> ob.n >> ob.l >> ob.j >> ob.tz;
        j_orbits.emplace_back(ob);
    }
    //************************finish reading single-particle orbits************************

    //****************************begin reading interaction file***************************
    stringfunction::skip_lines(fp, 4);
    int Nint; // number of interaction matrix elements
    int Ndummy;
    fp >> Nint >> Ndummy;
    std::cout << "number of nn interaction matrix elements: " << Nint << std::endl;
    stringfunction::skip_lines(fp, 3);

    std::ofstream fp_new_11(configs.result_file() + "_11.snt");
    std::ofstream fp_new_12(configs.result_file() + "_12.snt");
    std::ofstream fp_new_13(configs.result_file() + "_13.snt");
    std::ofstream fp_new_21(configs.result_file() + "_21.snt");
    std::ofstream fp_new_22(configs.result_file() + "_22.snt");
    std::ofstream fp_new_23(configs.result_file() + "_23.snt");
    std::ofstream fp_new_31(configs.result_file() + "_31.snt");
    std::ofstream fp_new_32(configs.result_file() + "_32.snt");
    std::ofstream fp_new_33(configs.result_file() + "_33.snt");
    std::ofstream fp_new_44(configs.result_file() + "_44.snt");
    std::ofstream fp_new_45(configs.result_file() + "_45.snt");
    std::ofstream fp_new_46(configs.result_file() + "_46.snt");
    std::ofstream fp_new_54(configs.result_file() + "_54.snt");
    std::ofstream fp_new_55(configs.result_file() + "_55.snt");
    std::ofstream fp_new_56(configs.result_file() + "_56.snt");
    std::ofstream fp_new_64(configs.result_file() + "_64.snt");
    std::ofstream fp_new_65(configs.result_file() + "_65.snt");
    std::ofstream fp_new_66(configs.result_file() + "_66.snt");
    std::ofstream fp_new_77(configs.result_file() + "_77.snt");
    std::ofstream fp_new_88(configs.result_file() + "_88.snt");

    fp_new_11 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_12 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_13 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_21 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_22 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_23 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_31 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_32 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_33 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_44 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_45 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_46 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_54 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_55 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_56 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_64 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_65 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_66 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_77 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_88 << "## na, la, 2ja, nb, lb, 2jb, nc, lc, 2jc, j, <ab|v|cd>\n";
    fp_new_11 << "## 11 channel\n";
    fp_new_12 << "## 12 channel\n";
    fp_new_13 << "## 13 channel\n";
    fp_new_21 << "## 21 channel\n";
    fp_new_22 << "## 22 channel\n";
    fp_new_23 << "## 23 channel\n";
    fp_new_31 << "## 31 channel\n";
    fp_new_32 << "## 32 channel\n";
    fp_new_33 << "## 33 channel\n";
    fp_new_44 << "## 44 channel\n";
    fp_new_45 << "## 45 channel\n";
    fp_new_46 << "## 46 channel\n";
    fp_new_54 << "## 54 channel\n";
    fp_new_55 << "## 55 channel\n";
    fp_new_56 << "## 56 channel\n";
    fp_new_64 << "## 64 channel\n";
    fp_new_65 << "## 65 channel\n";
    fp_new_66 << "## 66 channel\n";
    fp_new_77 << "## 77 channel\n";
    fp_new_88 << "## 88 channel\n";
    std::cout.precision(6); //*setting precision

    for (int i = 0; i < Nint; i = i + 1)
    {
        int a, b, c, d, j;
        double e_v;
        fp >> a >> b >> c >> d >> j >> e_v;
        a = a - 1;
        b = b - 1;
        c = c - 1;
        d = d - 1;
        int tz = (j_orbits[a].tz + j_orbits[b].tz) / 2;
        if (tz == -1)
        {
            continue;
        }
        if (tz == 1)
        {
            continue;
        }
        if (tz == 0) // only need the np channel for quantum numbers.
        {
            // for <ab|V|cd>, switching to order of <pn|V|pn>.
            double per = 1.0;
            int tza = j_orbits[a].tz;
            int tzc = j_orbits[c].tz;
            int jaja = j_orbits[a].j;
            int jbjb = j_orbits[b].j;
            int jcjc = j_orbits[c].j;
            int jdjd = j_orbits[d].j;
            if (tza == 1)
            {
                // phase factor due to exchange particles.
                per = per * basic_math::iphase((jaja + jbjb) / 2 - j + 1);
                std::swap(a, b);
            }
            if (tzc == 1)
            {
                per = per * basic_math::iphase((jcjc + jdjd) / 2 - j + 1);
                std::swap(c, d);
            }
            int na = j_orbits[a].n;
            int la = j_orbits[a].l;
            double ja = j_orbits[a].j / 2.0;
            int nb = j_orbits[b].n;
            int lb = j_orbits[b].l;
            double jb = j_orbits[b].j / 2.0;
            int nc = j_orbits[c].n;
            int lc = j_orbits[c].l;
            double jc = j_orbits[c].j / 2.0;
            int nd = j_orbits[d].n;
            int ld = j_orbits[d].l;
            double jd = j_orbits[d].j / 2.0;
            // interaction matrix elements evaluated, in MeV:
            double e_v_recal_11 = 1000.0 * per *
                                  interaction_harmonic::V_11_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_11_harmonic_CM);
            double e_v_recal_12 = 1000.0 * per *
                                  interaction_harmonic::V_12_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_12_harmonic_CM);
            double e_v_recal_13 = 1000.0 * per *
                                  interaction_harmonic::V_13_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_13_harmonic_CM);
            double e_v_recal_21 = 1000.0 * per *
                                  interaction_harmonic::V_21_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_21_harmonic_CM);
            double e_v_recal_22 = 1000.0 * per *
                                  interaction_harmonic::V_22_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_22_harmonic_CM);
            double e_v_recal_23 = 1000.0 * per *
                                  interaction_harmonic::V_23_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_23_harmonic_CM);
            double e_v_recal_31 = 1000.0 * per *
                                  interaction_harmonic::V_31_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_31_harmonic_CM);
            double e_v_recal_32 = 1000.0 * per *
                                  interaction_harmonic::V_32_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_32_harmonic_CM);
            double e_v_recal_33 = 1000.0 * per *
                                  interaction_harmonic::V_33_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_33_harmonic_CM);
            double e_v_recal_44 = 1000.0 * per *
                                  interaction_harmonic::V_44_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_44_harmonic_CM);
            double e_v_recal_45 = 1000.0 * per *
                                  interaction_harmonic::V_45_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_45_harmonic_CM);
            double e_v_recal_46 = 1000.0 * per *
                                  interaction_harmonic::V_46_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_46_harmonic_CM);
            double e_v_recal_54 = 1000.0 * per *
                                  interaction_harmonic::V_54_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_54_harmonic_CM);
            double e_v_recal_55 = 1000.0 * per *
                                  interaction_harmonic::V_55_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_55_harmonic_CM);
            double e_v_recal_56 = 1000.0 * per *
                                  interaction_harmonic::V_56_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_56_harmonic_CM);
            double e_v_recal_64 = 1000.0 * per *
                                  interaction_harmonic::V_64_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_64_harmonic_CM);
            double e_v_recal_65 = 1000.0 * per *
                                  interaction_harmonic::V_65_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_65_harmonic_CM);
            double e_v_recal_66 = 1000.0 * per *
                                  interaction_harmonic::V_66_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_66_harmonic_CM);
            double e_v_recal_77 = 1000.0 * per *
                                  interaction_harmonic::V_77_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_77_harmonic_CM);
            double e_v_recal_88 = 1000.0 * per *
                                  interaction_harmonic::V_88_harmonic_lab(na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld,
                                                                          jd, j, configs, container_6j, container_9j,
                                                                          container_morsh, container_V_88_harmonic_CM);
            fp_new_11 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_11 << "\n";
            fp_new_12 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_12 << "\n";
            fp_new_13 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_13 << "\n";
            fp_new_21 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_21 << "\n";
            fp_new_22 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_22 << "\n";
            fp_new_23 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_23 << "\n";
            fp_new_31 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_31 << "\n";
            fp_new_32 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_32 << "\n";
            fp_new_33 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_33 << "\n";
            fp_new_44 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_44 << "\n";
            fp_new_45 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_45 << "\n";
            fp_new_46 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_46 << "\n";
            fp_new_54 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_54 << "\n";
            fp_new_55 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_55 << "\n";
            fp_new_56 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_56 << "\n";
            fp_new_64 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_64 << "\n";
            fp_new_65 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_65 << "\n";
            fp_new_66 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_66 << "\n";
            fp_new_77 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_77 << "\n";
            fp_new_88 << na << " " << la << " " << 2 * ja << " " << nb << " " << lb << " " << 2 * jb << " " << nc << " "
                      << lc << " " << 2 * jc << " " << nd << " " << ld << " " << 2 * jd << " " << j << " "
                      << e_v_recal_88 << "\n";
        }
    }
    fp.close();
    fp_new_11.close();
    fp_new_12.close();
    fp_new_13.close();
    fp_new_21.close();
    fp_new_22.close();
    fp_new_23.close();
    fp_new_31.close();
    fp_new_32.close();
    fp_new_33.close();
    fp_new_44.close();
    fp_new_45.close();
    fp_new_46.close();
    fp_new_54.close();
    fp_new_55.close();
    fp_new_56.close();
    fp_new_64.close();
    fp_new_65.close();
    fp_new_66.close();
    fp_new_77.close();
    fp_new_88.close();
}

} // namespace setup_oslo

#endif // SETUP_OSLO_HPP