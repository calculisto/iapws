#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <calculisto/iapws/r14.hpp>
    using namespace calculisto::thermodynamics::iapws::r14;

TEST_CASE("r14.hpp")
{
    SUBCASE("Table 3 of R14-08(2011)")
    {
        // The pressures (MPa) on the melting curves and on the sublimation
        // curve, within half a unit of their last digit (measured: 0.85 half
        // unit at worst, ice VII).
        CHECK (
               ice_ih::melting_pressure_t (260.) / 1e6
            == within_half_unit ({ 138.268, 5e-4 })
        );
        CHECK (
               ice_iii::melting_pressure_t (254.) / 1e6
            == within_half_unit ({ 268.685, 5e-4 })
        );
        CHECK (
               ice_v::melting_pressure_t (265.) / 1e6
            == within_half_unit ({ 479.640, 5e-4 })
        );
        CHECK (
               ice_vi::melting_pressure_t (320.) / 1e6
            == within_half_unit ({ 1356.76, 5e-3 })
        );
        CHECK (
               ice_vii::melting_pressure_t (550.) / 1e6
            == within_half_unit ({ 6308.71, 5e-3 })
        );
        CHECK (
               ice_ih::sublimation_pressure_t (230.) / 1e6
            == within_half_unit ({ 8.94735e-6, 5e-12 })
        );
        CHECK (
               sublimation_pressure_t (230.)
            == ice_ih::sublimation_pressure_t (230.)
        );
    }
    SUBCASE("Triple point")
    {
        // At the triple point solid-liquid-gas, the melting pressure of ice
        // Ih, Eq. (1), and the sublimation pressure, Eq. (6), are the
        // triple-point pressure: each term of Eq. (1) vanishes, and the
        // coefficients of Eq. (6) sum to 0. Within 1e-15 (measured: exact),
        // which a change of a coefficient of Eq. (6) in its last digit
        // exceeds, where Table 3 doesn't see it.
        CHECK (
               ice_ih::melting_pressure_t (273.16)
            == relative_approx (611.657, 1e-15)
        );
        CHECK (
               ice_ih::sublimation_pressure_t (273.16)
            == relative_approx (611.657, 1e-15)
        );
    }
    SUBCASE("Melting temperatures")
    {
        // The melting temperatures of ices III, V and VI, Eqs. (2) to (4)
        // solved for the temperature, give back the temperature of the
        // pressure they solve for, within 2 eps, 4.4e-16 (measured: 1 eps at
        // worst, over their ranges).
            auto const
        check_round_trip = [] (
              auto const& pressure_t
            , auto const& temperature_p
            , auto const& temperatures
        ){
            for (auto t: temperatures)
            {
                INFO ("T = ", t);
                CHECK (
                       temperature_p (pressure_t (t))
                    == relative_approx (t, 4.4e-16)
                );
            }
        };
            double const
        ice_iii_temperatures[] { 251.165, 253., 254., 256.164 };
        check_round_trip (
              [] (double temperature)
              {
                return ice_iii::melting_pressure_t (temperature);
              }
            , [] (double pressure)
              {
                return ice_iii::melting_temperature_p (pressure);
              }
            , ice_iii_temperatures
        );
            double const
        ice_v_temperatures[] { 256.164, 260., 265., 273.31 };
        check_round_trip (
              [] (double temperature)
              {
                return ice_v::melting_pressure_t (temperature);
              }
            , [] (double pressure)
              {
                return ice_v::melting_temperature_p (pressure);
              }
            , ice_v_temperatures
        );
            double const
        ice_vi_temperatures[] { 273.31, 300., 320., 355. };
        check_round_trip (
              [] (double temperature)
              {
                return ice_vi::melting_pressure_t (temperature);
              }
            , [] (double pressure)
              {
                return ice_vi::melting_temperature_p (pressure);
              }
            , ice_vi_temperatures
        );
    }
}
