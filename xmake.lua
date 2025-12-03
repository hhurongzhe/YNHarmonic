add_rules("mode.release")
add_requires("openmp")

target("YNHarmonic")
    set_kind("binary")
    set_languages("c17", "c++17")
    set_optimize("fastest")
    add_packages("openmp")
    add_files("main.cpp")
