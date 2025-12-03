#pragma once
#ifndef ORBIT_HPP
#define ORBIT_HPP

#include <string>

namespace orbit
{
constexpr char orbit_name_table[] = "spdfghijklmnoqrtuvwxyz";

// struct of one Orbit
struct Orbit
{
    int index;     // j-scheme orbital index
    int n;         // main quantum number
    int l;         // orbital angular momentum
    int j;         // total angular momentum, doubled.
    int m;         // megnetic quantum number
    int tz;        // isospin quantum number, doubled.
    double energy; // single particle orbital energy

    // determine if two Orbit are equal
    friend bool operator==(const Orbit &ob1, const Orbit &ob2)
    {
        return ob1.index == ob2.index && ob1.n == ob2.n && ob1.l == ob2.l && ob1.j == ob2.j && ob1.m == ob2.m &&
               ob1.tz == ob2.tz && ob1.energy == ob2.energy;
    }
};

// name of a j-scheme orbit, example: 0d5/2.
std::string orbit_name(const Orbit &ob)
{
    return std::to_string(ob.n) + orbit_name_table[std::min(ob.l, 13)] + std::to_string(ob.j) + "/2";
}

} // namespace orbit

#endif // ORBIT_HPP