#include "include/check_oslo.hpp"
#include "include/lib_define.hpp"
#include "include/setup_oslo.hpp"

int main()
{
    auto ini = inifile_system::inifile("files/YN.ini");
    if (!ini.good())
    {
        std::cerr << ini.error() << std::endl;
        exit(-1);
    }
    auto configs = YN::YN_configs(ini);
    std::cout << configs.result_file() << std::endl;
    std::cout.precision(10);
    auto start = std::chrono::high_resolution_clock::now();

    // set parallel threads in openpm.
    constexpr int64_t NUM_THREADS = 16;
    omp_set_num_threads(NUM_THREADS);

    // check_oslo::check_np_Miyagi(configs);

    // check_oslo::check_np_Hjorth_Jensen(configs);

    // setup_oslo::write_lambdan_Nicolas_Michel(configs);

    // setup_oslo::write_lambdan_Nicolas_Michel_frommiyagi(configs);

    // setup_oslo::write_lambdan_Hjorth_Jensen(configs);

    // setup_oslo::write_nn_Nicolas_Michel(configs);

    // setup_oslo::write_nn_Nicolas_Michel_frommiyagi(configs);

    setup_oslo::write_YN_from_snt(configs);

    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::seconds>(end - start);
    std::cout << "Duration:       " << duration.count() << " seconds\n";
}