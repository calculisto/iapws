#pragma once
#include <calculisto/array/array.hpp>

    namespace
calculisto::thermodynamics::h2o::iapws
{
    // The type of the tables of coefficients of the formulations.
        using
    calculisto::array::array_t;

        inline constexpr auto
    massic_gas_constant = 0.46151805e3;

        inline constexpr auto
    critical_temperature = 647.096;

        inline constexpr auto
    critical_pressure = 22.064e6;

        inline constexpr auto
    critical_density = 322.0;

        inline constexpr auto
    triple_point_temperature = 273.16;

        inline constexpr auto
    triple_point_pressure = 611.657;

        inline constexpr auto
    molar_mass = 0.018015268;
}
