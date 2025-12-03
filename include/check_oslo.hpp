#pragma once
#ifndef CHECK_OSLO_HPP
#define CHECK_OSLO_HPP

#include "indicators/cursor_control.hpp"
#include "indicators/progress_bar.hpp"
#include "interaction_harmonic.hpp"
#include "lib_define.hpp"

namespace check_oslo
{
using namespace indicators;

void check_np_Hjorth_Jensen(YN::YN_configs &configs)
{

    std::string n3lo_orb = configs.input_file_orbit;       // orbit file name
    std::string n3lo_ini = configs.input_file_interaction; // interaction file name

    precalculate::SixJ_Symbols_Container container_6j;
    precalculate::NineJ_Symbols_Container container_9j;
    precalculate::Morsh_Container container_morsh;
    precalculate::V_pn_harmonic_CM_Container container_V_pn_harmonic_CM;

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
    double oscillator_length; // Oscillator length
    double oscillator_energy; // Oscillator energy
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
        int n_useless;
        fp_sp >> string_dummy >> ob.index >> ob.n >> ob.l >> ob.j >> ob.tz >> n_useless >> ob.energy >> string_dummy >>
            string_dummy >> string_dummy;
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
    stringfunction::skip_lines(fp_int, 2);
    std::ofstream fp_new(configs.result_file());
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

    double success_rate = 0;
    double all_rate = 0;
    int percent_of_Nint = rint(Nint / 1000.);
    for (int i = 0; i < Nint; i = i + 1)
    {
        if (i % percent_of_Nint == 0)
        { // bar progress update
            bar.set_progress(i);
        }

        int a, b, c, d, j;
        int tz, parity;
        double e_v, e_hcom, e_rirj, e_pipj;
        fp_int >> tz >> parity >> j >> a >> b >> c >> d >> e_v >> e_hcom >> e_rirj >> e_pipj;
        a = a - 1;
        b = b - 1;
        c = c - 1;
        d = d - 1;
        j = j / 2;   // original total angular momentum should be divided by 2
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
                interaction_harmonic::V_pn_harmonic_lab(
                    na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld, jd, j, configs, container_6j, container_9j,
                    container_morsh, container_V_pn_harmonic_CM); // interaction matrix elements evaluated, in MeV
            bool is_correct = abs(e_v_recal - e_v) <= 0.0001;
            fp_new << std::fixed << std::setw(15) << e_v_recal << "\t" << std::setw(15) << e_v << "\t" << std::setw(15)
                   << i << "/" << Nint << "\t" << std::setw(15) << is_correct << "\n";
            all_rate = all_rate + 1;
            if (is_correct)
            {
                success_rate = success_rate + 1;
            }
        }
    }
    bar.mark_as_completed();
    // Show cursor
    show_console_cursor(true);

    success_rate = 100 * success_rate / all_rate;
    std::cout << "success rate:    " << success_rate << "%" << std::endl;
    fp_new << success_rate << "%";
    fp_int.close();
    fp_new.close();
}

void check_np_Miyagi(YN::YN_configs &configs)
{
    std::string n3lo_ini = configs.input_file + ".snt"; // interaction file name

    precalculate::SixJ_Symbols_Container container_6j;
    precalculate::NineJ_Symbols_Container container_9j;
    precalculate::Morsh_Container container_morsh;
    precalculate::V_pn_harmonic_CM_Container container_V_pn_harmonic_CM;

    //************************begin reading single-particle orbits************************
    std::ifstream fp(n3lo_ini);
    if (!fp.is_open())
    {
        std::cerr << "failed to open n3lo_orb file: " << n3lo_ini << '\n';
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
    // // Hide cursor
    // show_console_cursor(false);
    // // Progress Bar settings
    // ProgressBar bar{option::BarWidth{50},
    //                 option::Start{"["},
    //                 option::Fill{"■"},
    //                 option::Lead{"■"},
    //                 option::Remainder{"-"},
    //                 option::End{" ]"},
    //                 option::ForegroundColor{Color::green},
    //                 option::ShowPercentage{true},
    //                 option::ShowElapsedTime{true},
    //                 option::ShowRemainingTime{true},
    //                 option::PrefixText{"Calculating matrix elemenmts "},
    //                 option::ProgressType{ProgressType::incremental},
    //                 option::MaxProgress{Nint},
    //                 option::FontStyles{std::vector<FontStyle>{FontStyle::bold}}};

    double success_rate = 0;
    double all_rate = 0;
    int percent_of_Nint = rint(Nint / 1000.);
    for (int i = 0; i < Nint; i = i + 1)
    {
        // if (i % percent_of_Nint == 0)
        // { // bar progress update
        //     bar.set_progress(i);
        // }

        int a, b, c, d, j;
        double e_v;
        fp >> a >> b >> c >> d >> j >> e_v;
        a = a - 1;
        b = b - 1;
        c = c - 1;
        d = d - 1;
        int tz = (j_orbits[a].tz + j_orbits[b].tz) / 2;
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
                interaction_harmonic::V_pn_harmonic_lab(
                    na, la, ja, nb, lb, jb, nc, lc, jc, nd, ld, jd, j, configs, container_6j, container_9j,
                    container_morsh, container_V_pn_harmonic_CM); // interaction matrix elements evaluated, in MeV
            bool is_correct = abs(e_v_recal - e_v) <= 0.001;
            std::cout << std::fixed << std::setw(15) << e_v << "\t" << std::setw(15) << e_v_recal << "\t"
                      << std::setw(15) << is_correct << "\n";
            all_rate = all_rate + 1;
            if (is_correct)
            {
                success_rate = success_rate + 1;
            }
        }
    }
    // bar.mark_as_completed();
    // // Show cursor
    // show_console_cursor(true);

    success_rate = 100 * success_rate / all_rate;
    std::cout << "success rate:    " << success_rate << "%" << std::endl;
    fp.close();
}

} // namespace check_oslo

#endif // CHECK_OSLO_HPP