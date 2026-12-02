#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <utility>
#include <calculisto/iapws/r10.hpp>
    using namespace calculisto::thermodynamics::iapws::r10;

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
                , { 0.611784135e0, 5e-10 }
                , { 0.109085812737e-2, 5e-15 }
                , { 0.122069433940e4, 5e-9 }
                , { -0.128495941571e-12, 5e-25 }
                , { 0.174387964700e-6, 5e-19 }
                , { -0.767602985875e1, 5e-12 }
                , { -0.333444253966e6, 5e-7 }
                , { -0.55446875e-1, 5e-10 }
                , { -0.333444921197e6, 5e-7 }
                , { -0.122069433940e4, 5e-9 }
                , { 0.209678431622e4, 5e-9 }
                , { 0.916709492200e3, 5e-10 }
                , { 0.159863102566e-3, 5e-16 }
                , { 0.135714764659e7, 5e-6 }
                , { 0.117793449348e-9, 5e-22 }
                , { 0.114161597779e-9, 5e-22 }
              }
            , { 101325., 273.152519
                , { 0.10134274069e3, 5e-9 }
                , { 0.109084388214e-2, 5e-15 }
                , { 0.122076932550e4, 5e-9 }
                , { -0.128485364928e-12, 5e-25 }
                , { 0.174362219972e-6, 5e-19 }
                , { -0.767598233365e1, 5e-12 }
                , { -0.333354873637e6, 5e-7 }
                , { -0.918701567e1, 5e-9 }
                , { -0.333465403393e6, 5e-7 }
                , { -0.122076932550e4, 5e-9 }
                , { 0.209671391024e4, 5e-9 }
                , { 0.916721463419e3, 5e-10 }
                , { 0.159841589458e-3, 5e-16 }
                , { 0.135705899321e7, 5e-6 }
                , { 0.117785291765e-9, 5e-22 }
                , { 0.114154442556e-9, 5e-22 }
              }
            , { 100e6, 100.
                , { -0.222296513088e6, 5e-7 }
                , { 0.106193389260e-2, 5e-15 }
                , { 0.261195122589e4, 5e-9 }
                , { -0.941807981761e-13, 5e-26 }
                , { 0.274505162488e-7, 5e-20 }
                , { -0.866333195517e1, 5e-12 }
                , { -0.483491635676e6, 5e-7 }
                , { -0.328489902347e6, 5e-7 }
                , { -0.589685024936e6, 5e-7 }
                , { -0.261195122589e4, 5e-9 }
                , { 0.866333195517e3, 5e-10 }
                , { 0.941678203297e3, 5e-10 }
                , { 0.258495528207e-4, 5e-17 }
                , { 0.291466166994e6, 5e-7 }
                , { 0.886880048115e-10, 5e-23 }
                , { 0.886060982687e-10, 5e-23 }
              }
        };
        for (auto const& row: table_6)
        {
                auto const
            p = row.pressure;
                auto const
            t = row.temperature;
            INFO ("p = ", p, ", T = ", t);
            CHECK (detail::g (p, t) == within_half_unit (row.gibbs_energy));
            CHECK (
                   detail::g_p (p, t)
                == within_half_unit (row.d_gibbs_energy_d_pressure)
            );
            CHECK (
                   detail::g_t (p, t)
                == within_half_unit (row.d_gibbs_energy_d_temperature)
            );
            CHECK (
                   detail::g_pp (p, t)
                == within_half_unit (row.d2_gibbs_energy_d_pressure2)
            );
            CHECK (
                   detail::g_tp (p, t)
                == within_half_unit (
                    row.d2_gibbs_energy_d_temperature_d_pressure
                   )
            );
            CHECK (
                   detail::g_tt (p, t)
                == within_half_unit (row.d2_gibbs_energy_d_temperature2)
            );
            CHECK (
                   massic_gibbs_free_energy_pt (p, t)
                == within_half_unit (row.gibbs_energy)
            );
            CHECK (
                   massic_volume_pt (p, t)
                == within_half_unit (row.d_gibbs_energy_d_pressure)
            );
            CHECK (
                   massic_enthalpy_pt (p, t)
                == within_half_unit (row.enthalpy)
            );
            CHECK (
                   massic_helmholtz_free_energy_pt (p, t)
                == within_half_unit (row.helmholtz_free_energy)
            );
            CHECK (
                   massic_internal_energy_pt (p, t)
                == within_half_unit (row.internal_energy)
            );
            CHECK (
                   massic_entropy_pt (p, t)
                == within_half_unit (row.entropy)
            );
            CHECK (
                   massic_isobaric_heat_capacity_pt (p, t)
                == within_half_unit (row.isobaric_heat_capacity)
            );
            CHECK (density_pt (p, t) == within_half_unit (row.density));
            CHECK (
                   isobaric_cubic_expansion_coefficient_pt (p, t)
                == within_half_unit (
                    row.isobaric_cubic_expansion_coefficient
                   )
            );
            CHECK (
                   pressure_coefficient_pt (p, t)
                == within_half_unit (row.pressure_coefficient)
            );
            CHECK (
                   isothermal_compressibility_pt (p, t)
                == within_half_unit (row.isothermal_compressibility)
            );
            CHECK (
                   isentropic_compressibility_pt (p, t)
                == within_half_unit (row.isentropic_compressibility)
            );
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
            INFO ("p = ", pressure, ", T = ", temperature);
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                  \
            CHECK (                                                          \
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
