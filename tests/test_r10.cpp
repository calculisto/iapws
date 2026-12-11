#include <doctest/doctest.h>
#include "test_tools.hpp"
#include "data_for_the_tests.hpp"
#include <type_traits>
#include <utility>
#include <calculisto/iapws/r10.hpp>
    using namespace calculisto::thermodynamics::h2o::iapws::r10;

// Each function computes in the type of its arguments, at least double:
// long double if one of them is a long double.
    namespace
r10_argument_types_test
{
        using
    d = double;
        using
    ld = long double;
#define CALCULISTO_IAPWS_TEST_TYPES(NAME)                                     \
    static_assert (std::is_same_v <decltype (NAME##_pt (d {}, d {})), d>);   \
    static_assert (std::is_same_v <decltype (NAME##_pt (ld {}, ld {})), ld>);\
    static_assert (std::is_same_v <decltype (NAME##_pt (d {}, ld {})), ld>); \
    static_assert (std::is_same_v <decltype (NAME##_pt (ld {}, d {})), ld>); \
    static_assert (std::is_same_v <decltype (NAME##_tp (ld {}, d {})), ld>); \
    static_assert (std::is_same_v <decltype (NAME##_tp (d {}, ld {})), ld>); \
    static_assert (noexcept (NAME##_pt (d {}, d {})));                       \
    static_assert (noexcept (NAME##_tp (d {}, d {})));
CALCULISTO_IAPWS_TEST_TYPES(massic_volume)
CALCULISTO_IAPWS_TEST_TYPES(density)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy)
CALCULISTO_IAPWS_TEST_TYPES(massic_entropy)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity)
CALCULISTO_IAPWS_TEST_TYPES(massic_enthalpy)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient)
CALCULISTO_IAPWS_TEST_TYPES(pressure_coefficient)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility)
CALCULISTO_IAPWS_TEST_TYPES(isentropic_compressibility)
#undef CALCULISTO_IAPWS_TEST_TYPES
} // namespace r10_argument_types_test

TEST_CASE("r10.hpp")
{
    SUBCASE("Table 6 of R10-06(2009)")
    {
        // The values for program verification of R10-06(2009): the Gibbs
        // energy, its derivatives and the properties at (p, T), within half
        // a unit of their last digit (measured: 0.996 half unit at worst,
        // for the isentropic compressibility at 101325 Pa). The massic
        // Gibbs free energy is g, and the massic volume its derivative in
        // pressure.
            struct
        row_t
        {
                double
            pressure, temperature;
                printed_t
              gibbs_energy
            , d_gibbs_energy_d_pressure
            , d_gibbs_energy_d_temperature
            , d2_gibbs_energy_d_pressure2
            , d2_gibbs_energy_d_temperature_d_pressure
            , d2_gibbs_energy_d_temperature2
            , enthalpy
            , helmholtz_free_energy
            , internal_energy
            , entropy
            , isobaric_heat_capacity
            , density
            , isobaric_cubic_expansion_coefficient
            , pressure_coefficient
            , isothermal_compressibility
            , isentropic_compressibility;
        };
            row_t const
        table_6[] {
              { 611.657, 273.16
                , { 0.611784135e0, 9 }
                , { 0.109085812737e-2, 12 }
                , { 0.122069433940e4, 12 }
                , { -0.128495941571e-12, 12 }
                , { 0.174387964700e-6, 12 }
                , { -0.767602985875e1, 12 }
                , { -0.333444253966e6, 12 }
                , { -0.55446875e-1, 8 }
                , { -0.333444921197e6, 12 }
                , { -0.122069433940e4, 12 }
                , { 0.209678431622e4, 12 }
                , { 0.916709492200e3, 12 }
                , { 0.159863102566e-3, 12 }
                , { 0.135714764659e7, 12 }
                , { 0.117793449348e-9, 12 }
                , { 0.114161597779e-9, 12 }
              }
            , { 101325., 273.152519
                , { 0.10134274069e3, 11 }
                , { 0.109084388214e-2, 12 }
                , { 0.122076932550e4, 12 }
                , { -0.128485364928e-12, 12 }
                , { 0.174362219972e-6, 12 }
                , { -0.767598233365e1, 12 }
                , { -0.333354873637e6, 12 }
                , { -0.918701567e1, 9 }
                , { -0.333465403393e6, 12 }
                , { -0.122076932550e4, 12 }
                , { 0.209671391024e4, 12 }
                , { 0.916721463419e3, 12 }
                , { 0.159841589458e-3, 12 }
                , { 0.135705899321e7, 12 }
                , { 0.117785291765e-9, 12 }
                , { 0.114154442556e-9, 12 }
              }
            , { 100e6, 100.
                , { -0.222296513088e6, 12 }
                , { 0.106193389260e-2, 12 }
                , { 0.261195122589e4, 12 }
                , { -0.941807981761e-13, 12 }
                , { 0.274505162488e-7, 12 }
                , { -0.866333195517e1, 12 }
                , { -0.483491635676e6, 12 }
                , { -0.328489902347e6, 12 }
                , { -0.589685024936e6, 12 }
                , { -0.261195122589e4, 12 }
                , { 0.866333195517e3, 12 }
                , { 0.941678203297e3, 12 }
                , { 0.258495528207e-4, 12 }
                , { 0.291466166994e6, 12 }
                , { 0.886880048115e-10, 12 }
                , { 0.886060982687e-10, 12 }
              }
        };
        // In double and in long double (measured: the same worst cases).
            auto const
        check_row = [] <class T> (std::type_identity <T>, row_t const& row)
        {
                auto const
            p = T (row.pressure);
                auto const
            t = T (row.temperature);
                auto const
            d = [] (T value) { return static_cast <double> (value); };
            INFO("p = ", row.pressure, ", T = ", row.temperature);
            INFO("sizeof (T) = ", sizeof (T));
            CHECK(within_half_unit (
                  d (detail::g (p, t))
                , row.gibbs_energy.value
                , row.gibbs_energy.digits
            ));
            CHECK(within_half_unit (
                  d (detail::g_p (p, t))
                , row.d_gibbs_energy_d_pressure.value
                , row.d_gibbs_energy_d_pressure.digits
            ));
            CHECK(within_half_unit (
                  d (detail::g_t (p, t))
                , row.d_gibbs_energy_d_temperature.value
                , row.d_gibbs_energy_d_temperature.digits
            ));
            CHECK(within_half_unit (
                  d (detail::g_pp (p, t))
                , row.d2_gibbs_energy_d_pressure2.value
                , row.d2_gibbs_energy_d_pressure2.digits
            ));
            CHECK(within_half_unit (
                  d (detail::g_tp (p, t))
                , row.d2_gibbs_energy_d_temperature_d_pressure.value
                , row.d2_gibbs_energy_d_temperature_d_pressure.digits
            ));
            CHECK(within_half_unit (
                  d (detail::g_tt (p, t))
                , row.d2_gibbs_energy_d_temperature2.value
                , row.d2_gibbs_energy_d_temperature2.digits
            ));
            CHECK(within_half_unit (
                  d (massic_gibbs_free_energy_pt (p, t))
                , row.gibbs_energy.value
                , row.gibbs_energy.digits
            ));
            CHECK(within_half_unit (
                  d (massic_volume_pt (p, t))
                , row.d_gibbs_energy_d_pressure.value
                , row.d_gibbs_energy_d_pressure.digits
            ));
            CHECK(within_half_unit (
                  d (massic_enthalpy_pt (p, t))
                , row.enthalpy.value
                , row.enthalpy.digits
            ));
            CHECK(within_half_unit (
                  d (massic_helmholtz_free_energy_pt (p, t))
                , row.helmholtz_free_energy.value
                , row.helmholtz_free_energy.digits
            ));
            CHECK(within_half_unit (
                  d (massic_internal_energy_pt (p, t))
                , row.internal_energy.value
                , row.internal_energy.digits
            ));
            CHECK(within_half_unit (
                  d (massic_entropy_pt (p, t))
                , row.entropy.value
                , row.entropy.digits
            ));
            CHECK(within_half_unit (
                  d (massic_isobaric_heat_capacity_pt (p, t))
                , row.isobaric_heat_capacity.value
                , row.isobaric_heat_capacity.digits
            ));
            CHECK(within_half_unit (
                  d (density_pt (p, t))
                , row.density.value
                , row.density.digits
            ));
            CHECK(within_half_unit (
                  d (isobaric_cubic_expansion_coefficient_pt (p, t))
                , row.isobaric_cubic_expansion_coefficient.value
                , row.isobaric_cubic_expansion_coefficient.digits
            ));
            CHECK(within_half_unit (
                  d (pressure_coefficient_pt (p, t))
                , row.pressure_coefficient.value
                , row.pressure_coefficient.digits
            ));
            CHECK(within_half_unit (
                  d (isothermal_compressibility_pt (p, t))
                , row.isothermal_compressibility.value
                , row.isothermal_compressibility.digits
            ));
            CHECK(within_half_unit (
                  d (isentropic_compressibility_pt (p, t))
                , row.isentropic_compressibility.value
                , row.isentropic_compressibility.digits
            ));
        };
        for (auto const& row: table_6)
        {
            check_row (std::type_identity <double> {}, row);
            check_row (std::type_identity <long double> {}, row);
        }
    }
    SUBCASE("Arguments in temperature and pressure")
    {
        // Each function in (T, p) gives the value of the function in (p, T),
        // bit for bit.
        for (auto const& [pressure, temperature]: {
              std::pair { 611.657, 273.16 }
            , std::pair { 101325., 273.152519 }
            , std::pair { 100e6, 100. }
            , std::pair { 210e6, 20. }
        })
        {
            INFO("p = ", pressure, ", T = ", temperature);
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                  \
            CHECK(                                                           \
                   NAME##_tp (temperature, pressure)                         \
                == NAME##_pt (pressure, temperature)                         \
            );
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_volume)
            CALCULISTO_IAPWS_TEST_FUNCTION(density)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_gibbs_free_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_entropy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_isobaric_heat_capacity)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_enthalpy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_internal_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_helmholtz_free_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(isobaric_cubic_expansion_coefficient)
            CALCULISTO_IAPWS_TEST_FUNCTION(pressure_coefficient)
            CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_compressibility)
            CALCULISTO_IAPWS_TEST_FUNCTION(isentropic_compressibility)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
        }
    }
}
