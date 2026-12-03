#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <cmath>
#include <limits>
#include <type_traits>
#include <utility>
#include <calculisto/finite_difference/finite_difference.hpp>
#include <calculisto/iapws/g12.hpp>
#include <calculisto/iapws/r6.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
    using namespace calculisto::thermodynamics::iapws::g12;
    using calculisto::finite_difference::central_finite_difference;

// Each function computes in the type of its arguments, at least double.
    namespace
g12_argument_types_test
{
        using
    d = double;
        using
    ld = long double;
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                  \
    static_assert (std::is_same_v <decltype (NAME##_tp (d {}, d {})), d>);  \
    static_assert (std::is_same_v <decltype (NAME##_tp (ld {}, ld {})), ld>);\
    static_assert (std::is_same_v <decltype (NAME##_tp (ld {}, d {})), ld>); \
    static_assert (std::is_same_v <decltype (NAME##_tp (d {}, ld {})), ld>); \
    static_assert (std::is_same_v <decltype (NAME##_tp (0, 0)), d>);
CALCULISTO_IAPWS_TEST_FUNCTION(massic_volume)
CALCULISTO_IAPWS_TEST_FUNCTION(density)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_entropy)
CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_compressibility)
CALCULISTO_IAPWS_TEST_FUNCTION(isobaric_cubic_expansion_coefficient)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_isobaric_heat_capacity)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_isochoric_heat_capacity)
CALCULISTO_IAPWS_TEST_FUNCTION(speed_of_sound)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_gibbs_free_energy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_enthalpy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_internal_energy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_helmholtz_free_energy)
CALCULISTO_IAPWS_TEST_FUNCTION(isentropic_compressibility)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
} // namespace g12_argument_types_test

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
CALCULISTO_IAPWS_TEST_FUNCTION(massic_gibbs_free_energy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_enthalpy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_internal_energy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_helmholtz_free_energy)
CALCULISTO_IAPWS_TEST_FUNCTION(isentropic_compressibility)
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
        // half a unit of their last digit, in double and in long double
        // (measured: 0.96 half unit at worst in both, the thermal expansion
        // coefficient at 273.15 K): the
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
            , expansion_coefficient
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
            auto const
        check = [&] <class T> (std::type_identity <T>)
        {
                auto const
            d = [] (T value) { return static_cast <double> (value); };
            for (auto const& row: table_5)
            {
                    auto const
                t = T (row.temperature);
                    auto const
                p = T (row.pressure);
                    auto const
                tau = t / detail::T_LL - 1.;
                    auto const
                pi = p / detail::rho_0 / detail::R / detail::T_LL;
                INFO ("T = ", row.temperature, ", p = ", row.pressure);
                INFO ("sizeof (T) = ", sizeof (T));
                CHECK (d (density_tp (t, p)) == within_half_unit (row.density));
                CHECK (
                       d (isobaric_cubic_expansion_coefficient_tp (t, p) * 1e4)
                    == within_half_unit (row.expansion_coefficient)
                );
                CHECK (
                       d (isothermal_compressibility_tp (t, p) * 1e6)
                    == within_half_unit (row.isothermal_compressibility)
                );
                CHECK (
                       d (massic_isobaric_heat_capacity_tp (t, p))
                    == within_half_unit (row.isobaric_heat_capacity)
                );
                CHECK (
                       d (speed_of_sound_tp (t, p))
                    == within_half_unit (row.speed_of_sound)
                );
                CHECK (d (detail::get_x (tau, pi)) == within_half_unit (row.x));
                CHECK (d (detail::L (tau, pi)) == within_half_unit (row.L));
            }
        };
        check (std::type_identity <double> {});
        check (std::type_identity <long double> {});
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
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_gibbs_free_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_enthalpy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_internal_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_helmholtz_free_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(isentropic_compressibility)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
        }
    }
    SUBCASE("Triple point")
    {
        // At the triple point of Eq. (10), the entropy is 0, Eq. (9), and the
        // Gibbs free energy is that of IAPWS-95, Eq. (11), as far as the
        // rounding of the coefficients allows: half a unit of the last digit
        // of c_3 gives R 5e-14 = 2.3e-11 J/kg/K in s (measured: -4.6e-12),
        // and those of c_1 and c_3 of Table 2 and of n_1^0 and n_2^0 of R6,
        // 3.27e-8 J/kg in g (measured: -3.17e-8, with R6's liquid).
            namespace
        iapws = calculisto::thermodynamics::iapws;
            auto const
        temperature = 273.16;
            auto const
        pressure = 611.654771007894;
        CHECK (std::abs (massic_entropy_tp (temperature, pressure)) <= 2.3e-11);
            auto const
        liquid_density = iapws::r6_inverse::density_pt (
              pressure
            , temperature
            , 1000.
        );
            auto const
        r6_gibbs_free_energy = iapws::r6::massic_gibbs_free_energy_dt (
              liquid_density
            , temperature
        );
        CHECK (
               std::abs (
                  massic_gibbs_free_energy_tp (temperature, pressure)
                - r6_gibbs_free_energy
               )
            <= 3.27e-8
        );
    }
    SUBCASE("Thermodynamic relations")
    {
        // At the states of Table 5, the Gibbs free energy, the enthalpy and
        // the Helmholtz free energy have the derivatives of the
        // thermodynamic relations, within the error of central differences
        // of 4th order (measured, with steps of 0.1 K and 0.1 MPa: 7.7e-9
        // for the entropy, 2.9e-12 for the volume, 9.6e-9 for the heat
        // capacity, 5.6e-8 for the derivative of f, small at 273.15 K).
        // The isentropic compressibility is 1 / (rho w^2), and
        // u - f = h - g = T s, within 2 eps (measured: 1 eps).
            auto const
        gibbs_free_energy = [] (double t, double p)
        {
            return massic_gibbs_free_energy_tp (t, p);
        };
            auto const
        enthalpy = [] (double t, double p)
        {
            return massic_enthalpy_tp (t, p);
        };
            auto const
        helmholtz_free_energy = [] (double t, double p)
        {
            return massic_helmholtz_free_energy_tp (t, p);
        };
        for (auto const& [t, p]: {
              std::pair { 273.15, 0.101325e6 }
            , std::pair { 235.15, 0.101325e6 }
            , std::pair { 250., 200e6 }
            , std::pair { 200., 400e6 }
            , std::pair { 250., 400e6 }
        })
        {
            INFO ("T = ", t, ", p = ", p);
            CHECK (
                   -central_finite_difference <0, 1, 4> (
                      gibbs_free_energy
                    , 0.1
                    , t
                    , p
                   )
                == relative_approx (massic_entropy_tp (t, p), 2e-8)
            );
            CHECK (
                   central_finite_difference <1, 1, 4> (
                      gibbs_free_energy
                    , 1e5
                    , t
                    , p
                   )
                == relative_approx (massic_volume_tp (t, p), 1e-11)
            );
                auto const
            heat_capacity = massic_isobaric_heat_capacity_tp (t, p);
            CHECK (
                   central_finite_difference <0, 1, 4> (enthalpy, 0.1, t, p)
                == relative_approx (heat_capacity, 2e-8)
            );
                auto const
            d_helmholtz_free_energy_d_pressure = p
                * isothermal_compressibility_tp (t, p)
                * massic_volume_tp (t, p);
            CHECK (
                   central_finite_difference <1, 1, 4> (
                      helmholtz_free_energy
                    , 1e5
                    , t
                    , p
                   )
                == relative_approx (d_helmholtz_free_energy_d_pressure, 1e-7)
            );
                auto const
            density = density_tp (t, p);
                auto const
            speed = speed_of_sound_tp (t, p);
            CHECK (
                   isentropic_compressibility_tp (t, p)
                == relative_approx (1. / (density * speed * speed), 4.4e-16)
            );
            CHECK (
                   massic_internal_energy_tp (t, p)
                 - massic_helmholtz_free_energy_tp (t, p)
                == relative_approx (
                      massic_enthalpy_tp (t, p)
                    - massic_gibbs_free_energy_tp (t, p)
                    , 4.4e-16
                   )
            );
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
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_gibbs_free_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_enthalpy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_internal_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_helmholtz_free_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(isentropic_compressibility)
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
