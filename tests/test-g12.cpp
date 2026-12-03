#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <cmath>
#include <limits>
#include <utility>
#include <calculisto/iapws/g12.hpp>
    using namespace calculisto::thermodynamics::iapws::g12;

// The functions have no precondition: they don't throw.
    namespace
g12_noexcept_test
{
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                  \
    static_assert (noexcept (NAME##_tp (250., 1e5)));                        \
    static_assert (noexcept (NAME##_pt (1e5, 250.)));
CALCULISTO_IAPWS_TEST_FUNCTION(massic_volume)
CALCULISTO_IAPWS_TEST_FUNCTION(density)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_entropy)
CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_compressibility)
CALCULISTO_IAPWS_TEST_FUNCTION(isobaric_cubic_expansion_coefficient)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_isobaric_heat_capacity)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_isochoric_heat_capacity)
CALCULISTO_IAPWS_TEST_FUNCTION(speed_of_sound)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
static_assert (noexcept (
    homogeneous_ice_nucleation_limit_temperature_high_p (300e6)
));
static_assert (noexcept (
    homogeneous_ice_nucleation_limit_temperature_low_t (200.)
));
} // namespace g12_noexcept_test

TEST_CASE("g12.hpp")
{
    SUBCASE("Table 5 of G12-15")
    {
        // The values for program verification of G12-15, at (T, p), within
        // half a unit of their last digit (measured: 0.96 half unit at
        // worst, the thermal expansion coefficient at 273.15 K): the
        // density, the thermal expansion coefficient (1e-4/K), the
        // isothermal compressibility (1/MPa), the isobaric heat capacity, the
        // speed of sound, and x and L.
            struct
        row_t
        {
                double
            temperature, pressure;
                printed_t
              density
            , isobaric_cubic_expansion_coefficient
            , isothermal_compressibility
            , isobaric_heat_capacity
            , speed_of_sound
            , x
            , L;
        };
            row_t const
        table_5[] {
              { 273.15, 0.101325e6
                , { 999.84229, 5e-6 }
                , { -0.683042, 5e-7 }
                , { 5.088499e-4, 5e-11 }
                , { 4218.3002, 5e-5 }
                , { 1402.3886, 5e-5 }
                , { 0.0966547155, 5e-11 }
                , { 0.62120474, 5e-9 }
              }
            , { 235.15, 0.101325e6
                , { 968.09999, 5e-6 }
                , { -29.633816, 5e-7 }
                , { 11.580785e-4, 5e-11 }
                , { 5997.5632, 5e-5 }
                , { 1134.5855, 5e-5 }
                , { 0.2551028587, 5e-11 }
                , { 0.09176368, 5e-9 }
              }
            , { 250., 200e6
                , { 1090.45677, 5e-6 }
                , { 3.267768, 5e-7 }
                , { 3.361311e-4, 5e-11 }
                , { 3708.3902, 5e-5 }
                , { 1668.2020, 5e-5 }
                , { 0.0304292667, 5e-11 }
                , { 0.72377081, 5e-9 }
              }
            , { 200., 400e6
                , { 1185.02800, 5e-6 }
                , { 6.716009, 5e-7 }
                , { 2.567237e-4, 5e-11 }
                , { 3338.5250, 5e-5 }
                , { 1899.3294, 5e-5 }
                , { 0.0071700809, 5e-11 }
                , { 1.1553965, 5e-8 }
              }
            , { 250., 400e6
                , { 1151.71517, 5e-6 }
                , { 4.929927, 5e-7 }
                , { 2.277029e-4, 5e-11 }
                , { 3757.2144, 5e-5 }
                , { 2015.8782, 5e-5 }
                , { 0.0053588366, 5e-11 }
                , { 1.4345145, 5e-8 }
              }
        };
        for (auto const& row: table_5)
        {
                auto const
            t = row.temperature;
                auto const
            p = row.pressure;
                auto const
            tau = t / detail::T_LL - 1.;
                auto const
            pi = p / detail::rho_0 / detail::R / detail::T_LL;
            INFO ("T = ", t, ", p = ", p);
            CHECK (density_tp (t, p) == within_half_unit (row.density));
            CHECK (
                   isobaric_cubic_expansion_coefficient_tp (t, p) * 1e4
                == within_half_unit (row.isobaric_cubic_expansion_coefficient)
            );
            CHECK (
                   isothermal_compressibility_tp (t, p) * 1e6
                == within_half_unit (row.isothermal_compressibility)
            );
            CHECK (
                   massic_isobaric_heat_capacity_tp (t, p)
                == within_half_unit (row.isobaric_heat_capacity)
            );
            CHECK (
                   speed_of_sound_tp (t, p)
                == within_half_unit (row.speed_of_sound)
            );
            CHECK (detail::get_x (tau, pi) == within_half_unit (row.x));
            CHECK (detail::L (tau, pi) == within_half_unit (row.L));
        }
    }
    SUBCASE("Arguments in pressure and temperature")
    {
        // Each function in (p, T) gives the value of the function in (T, p),
        // bit for bit.
        for (auto const& [temperature, pressure]: {
              std::pair { 273.15, 0.101325e6 }
            , std::pair { 235.15, 0.101325e6 }
            , std::pair { 200., 400e6 }
        })
        {
            INFO ("T = ", temperature, ", p = ", pressure);
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                  \
            CHECK (                                                          \
                   NAME##_pt (pressure, temperature)                         \
                == NAME##_tp (temperature, pressure)                         \
            );
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_volume)
            CALCULISTO_IAPWS_TEST_FUNCTION(density)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_entropy)
            CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_compressibility)
            CALCULISTO_IAPWS_TEST_FUNCTION(isobaric_cubic_expansion_coefficient)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_isobaric_heat_capacity)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_isochoric_heat_capacity)
            CALCULISTO_IAPWS_TEST_FUNCTION(speed_of_sound)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
        }
    }
    SUBCASE("No root in the intervals of Table 4")
    {
        // Where the intervals of Table 4 don't contain the root of Eq. (8),
        // e.g. at 200 K and 0.1 MPa, below the homogeneous ice nucleation
        // curve, and for NaN or infinite arguments, the functions give NaN.
            auto const
        nan = std::numeric_limits <double>::quiet_NaN ();
            auto const
        infinity = std::numeric_limits <double>::infinity ();
        for (auto const& [temperature, pressure]: {
              std::pair { 200., 0.1e6 }
            , std::pair { nan, 0.1e6 }
            , std::pair { 250., nan }
            , std::pair { infinity, 0.1e6 }
            , std::pair { 250., -infinity }
        })
        {
            INFO ("T = ", temperature, ", p = ", pressure);
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                  \
            CHECK (std::isnan (NAME##_tp (temperature, pressure)));
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_volume)
            CALCULISTO_IAPWS_TEST_FUNCTION(density)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_entropy)
            CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_compressibility)
            CALCULISTO_IAPWS_TEST_FUNCTION(isobaric_cubic_expansion_coefficient)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_isobaric_heat_capacity)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_isochoric_heat_capacity)
            CALCULISTO_IAPWS_TEST_FUNCTION(speed_of_sound)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
        }
    }
    SUBCASE("Homogeneous ice nucleation temperature")
    {
        // Below 198.87 MPa, the temperature is found by root finding: the
        // pressure there must give back the pressure (within 3e-12 relative,
        // measured on 2001 pressures).
        for (auto const pressure: { 0.1e6, 10e6, 50e6, 100e6, 150e6, 198e6 })
        {
            INFO ("P = ", pressure);
                auto const
            temperature
                = homogeneous_ice_nucleation_limit_temperature_p (pressure);
            CHECK (
                   homogeneous_ice_nucleation_limit_temperature_low_t (
                    temperature
                   )
                == relative_approx (pressure, 1e-10)
            );
        }
    }
}
