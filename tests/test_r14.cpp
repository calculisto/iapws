#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <cmath>
#include <limits>
#include <type_traits>
#include <calculisto/iapws/r14.hpp>
    using namespace calculisto::thermodynamics::h2o::iapws::r14;

// Each function computes in the type of its argument, at least double.
    namespace
r14_argument_types_test
{
        using
    d = double;
        using
    ld = long double;
#define CALCULISTO_IAPWS_TEST_TYPES(NAME)                                     \
    static_assert (std::is_same_v <decltype (NAME (d {})), d>);              \
    static_assert (std::is_same_v <decltype (NAME (ld {})), ld>);            \
    static_assert (std::is_same_v <decltype (NAME (0)), d>);                 \
    static_assert (noexcept (NAME (d {})));
CALCULISTO_IAPWS_TEST_TYPES(ice_ih::melting_pressure_t)
CALCULISTO_IAPWS_TEST_TYPES(ice_ih::sublimation_pressure_t)
CALCULISTO_IAPWS_TEST_TYPES(ice_iii::melting_pressure_t)
CALCULISTO_IAPWS_TEST_TYPES(ice_iii::melting_temperature_p)
CALCULISTO_IAPWS_TEST_TYPES(ice_v::melting_pressure_t)
CALCULISTO_IAPWS_TEST_TYPES(ice_v::melting_temperature_p)
CALCULISTO_IAPWS_TEST_TYPES(ice_vi::melting_pressure_t)
CALCULISTO_IAPWS_TEST_TYPES(ice_vi::melting_temperature_p)
CALCULISTO_IAPWS_TEST_TYPES(ice_vii::melting_pressure_t)
CALCULISTO_IAPWS_TEST_TYPES(sublimation_pressure_t)
#undef CALCULISTO_IAPWS_TEST_TYPES
} // namespace r14_argument_types_test

TEST_CASE("r14.hpp")
{
    SUBCASE("Table 3 of R14-08(2011)")
    {
        // The pressures (MPa) on the melting curves and on the sublimation
        // curve, within half a unit of their last digit, in double and in
        // long double (measured: 0.85 half unit at worst in both, ice VII).
            auto const
        check = [] <class T> (std::type_identity <T>)
        {
                auto const
            d = [] (T value) { return static_cast <double> (value / 1e6); };
            INFO("sizeof (T) = ", sizeof (T));
            CHECK(within_half_unit (
                  d (ice_ih::melting_pressure_t (T (260.)))
                , 138.268
                , 6
            ));
            CHECK(within_half_unit (
                  d (ice_iii::melting_pressure_t (T (254.)))
                , 268.685
                , 6
            ));
            CHECK(within_half_unit (
                  d (ice_v::melting_pressure_t (T (265.)))
                , 479.640
                , 6
            ));
            CHECK(within_half_unit (
                  d (ice_vi::melting_pressure_t (T (320.)))
                , 1356.76
                , 6
            ));
            CHECK(within_half_unit (
                  d (ice_vii::melting_pressure_t (T (550.)))
                , 6308.71
                , 6
            ));
            CHECK(within_half_unit (
                  d (ice_ih::sublimation_pressure_t (T (230.)))
                , 8.94735e-6
                , 6
            ));
            CHECK(
                   sublimation_pressure_t (T (230.))
                == ice_ih::sublimation_pressure_t (T (230.))
            );
        };
        check (std::type_identity <double> {});
        check (std::type_identity <long double> {});
    }
    SUBCASE("Triple point")
    {
        // At the triple point solid-liquid-gas, the melting pressure of ice
        // Ih, Eq. (1), and the sublimation pressure, Eq. (6), are the
        // triple-point pressure: each term of Eq. (1) vanishes, and the
        // coefficients of Eq. (6) sum to 0. Within 1e-15, in double and in
        // long double (measured: exact in both), which a change of a
        // coefficient of Eq. (6) in its last digit exceeds, where Table 3
        // doesn't see it.
            auto const
        check = [] <class T> (std::type_identity <T>)
        {
                auto const
            d = [] (T value) { return static_cast <double> (value); };
            INFO("sizeof (T) = ", sizeof (T));
            CHECK(within_relative (
                  d (ice_ih::melting_pressure_t (T (273.16)))
                , 611.657
                , 1e-15
            ));
            CHECK(within_relative (
                  d (ice_ih::sublimation_pressure_t (T (273.16)))
                , 611.657
                , 1e-15
            ));
        };
        check (std::type_identity <double> {});
        check (std::type_identity <long double> {});
    }
    SUBCASE("Melting temperatures")
    {
        // The melting temperatures of ices III, V and VI, Eqs. (2) to (4)
        // solved for the temperature, give back the temperature of the
        // pressure they solve for, within 2 eps of the type, in double and
        // in long double (measured: 1 eps at worst over their ranges, in
        // both).
            auto const
        check_round_trip = [] <class T> (
              std::type_identity <T>
            , auto const& pressure_t
            , auto const& temperature_p
            , auto const& temperatures
        ){
            for (auto temperature: temperatures)
            {
                    auto const
                t = T (temperature);
                    auto const
                error = std::abs (temperature_p (pressure_t (t)) - t) / t;
                INFO("T = ", temperature, ", sizeof (T) = ", sizeof (T));
                INFO("error = ", static_cast <double> (error));
                CHECK(error <= 2 * std::numeric_limits <T>::epsilon ());
            }
        };
            double const
        ice_iii_temperatures[] { 251.165, 253., 254., 256.164 };
            double const
        ice_v_temperatures[] { 256.164, 260., 265., 273.31 };
            double const
        ice_vi_temperatures[] { 273.31, 300., 320., 355. };
            auto const
        check = [&] <class T> (std::type_identity <T> type)
        {
            check_round_trip (
                  type
                , [] (T temperature)
                  {
                    return ice_iii::melting_pressure_t (temperature);
                  }
                , [] (T pressure)
                  {
                    return ice_iii::melting_temperature_p (pressure);
                  }
                , ice_iii_temperatures
            );
            check_round_trip (
                  type
                , [] (T temperature)
                  {
                    return ice_v::melting_pressure_t (temperature);
                  }
                , [] (T pressure)
                  {
                    return ice_v::melting_temperature_p (pressure);
                  }
                , ice_v_temperatures
            );
            check_round_trip (
                  type
                , [] (T temperature)
                  {
                    return ice_vi::melting_pressure_t (temperature);
                  }
                , [] (T pressure)
                  {
                    return ice_vi::melting_temperature_p (pressure);
                  }
                , ice_vi_temperatures
            );
        };
        check (std::type_identity <double> {});
        check (std::type_identity <long double> {});
    }
}
