#include <doctest/doctest.h>
#include "test_tools.hpp"
#include "no_convergence.hpp"
#include <cmath>
#include <limits>
#include <type_traits>
#include <utility>
#include <calculisto/iapws/r10_inverse.hpp>
    using namespace calculisto::thermodynamics::h2o::iapws;
    using namespace calculisto::thermodynamics::h2o::iapws::r10_inverse;

// The common interface of the functions that find roots: after their
// arguments, a guess, the options and the info, each of which may be omitted,
// in that order (detail/root_finding.hpp).
    namespace
r10_optional_arguments_test
{
        namespace
    root_finding = calculisto::root_finding;
        using
    d = double;
        using
    ld = long double;
        using
    options_t = root_finding::newton_options_t <double, double, double>;
        using
    evaluations_tag_t = decltype (info::evaluations);

        template <class... Arguments>
        concept
    pressure_vt_accepts = requires (Arguments const&... arguments)
    {
        pressure_vt (arguments...);
    };
        template <class... Arguments>
        concept
    pressure_td_accepts = requires (Arguments const&... arguments)
    {
        pressure_td (arguments...);
    };
        template <class... Arguments>
        concept
    temperature_pv_accepts = requires (Arguments const&... arguments)
    {
        temperature_pv (arguments...);
    };
        template <class... Arguments>
        concept
    massic_entropy_dp_accepts = requires (Arguments const&... arguments)
    {
        massic_entropy_dp (arguments...);
    };
        template <class... Arguments>
        concept
    massic_entropy_tv_accepts = requires (Arguments const&... arguments)
    {
        massic_entropy_tv (arguments...);
    };

#define CALCULISTO_IAPWS_TEST_FORMS(ACCEPTS)                                  \
    static_assert (ACCEPTS <d, d>);                                          \
    static_assert (ACCEPTS <d, d, d>);                                       \
    static_assert (ACCEPTS <d, d, options_t>);                               \
    static_assert (ACCEPTS <d, d, evaluations_tag_t>);                       \
    static_assert (ACCEPTS <d, d, d, options_t>);                            \
    static_assert (ACCEPTS <d, d, d, evaluations_tag_t>);                    \
    static_assert (ACCEPTS <d, d, options_t, evaluations_tag_t>);            \
    static_assert (ACCEPTS <d, d, d, options_t, evaluations_tag_t>);         \
    static_assert (not ACCEPTS <d, d, evaluations_tag_t, d>);                \
    static_assert (not ACCEPTS <d, d, options_t, d>);                        \
    static_assert (not ACCEPTS <d, d, evaluations_tag_t, options_t>);        \
    static_assert (not ACCEPTS <d, d, d, d>);                                \
    static_assert (not ACCEPTS <d, d, int>);                                 \
    static_assert (                                                           \
        not ACCEPTS <d, d, d, options_t, evaluations_tag_t, evaluations_tag_t> \
    );
CALCULISTO_IAPWS_TEST_FORMS(pressure_vt_accepts)
CALCULISTO_IAPWS_TEST_FORMS(pressure_td_accepts)
CALCULISTO_IAPWS_TEST_FORMS(massic_entropy_tv_accepts)
CALCULISTO_IAPWS_TEST_FORMS(temperature_pv_accepts)
CALCULISTO_IAPWS_TEST_FORMS(massic_entropy_dp_accepts)
#undef CALCULISTO_IAPWS_TEST_FORMS

// Each function can still be named with the types of its arguments, the
// optional ones omitted, e.g. to be passed to central_finite_difference.
    static_assert (std::is_pointer_v <decltype (&pressure_vt <d, d>)>);
    static_assert (std::is_pointer_v <decltype (&massic_entropy_td <d, d>)>);
    static_assert (std::is_pointer_v <decltype (&temperature_pd <d, d>)>);

// Each function computes in the type of its arguments, at least double:
// long double if one of them is a long double.
    static_assert (std::is_same_v <decltype (pressure_vt (d {}, d {})), d>);
    static_assert (std::is_same_v <decltype (pressure_vt (ld {}, ld {})), ld>);
    static_assert (std::is_same_v <decltype (pressure_td (d {}, ld {})), ld>);
    static_assert (
        std::is_same_v <decltype (massic_entropy_dt (ld {}, d {})), ld>
    );
    static_assert (
        std::is_same_v <decltype (temperature_pv (ld {}, ld {})), ld>
    );
    static_assert (
        std::is_same_v <decltype (massic_entropy_pd (d {}, ld {})), ld>
    );
} // namespace r10_optional_arguments_test

// The functions that find a root throw where the method doesn't converge:
// they aren't noexcept. The initial guesses have no precondition.
    namespace
r10_inverse_noexcept_test
{
        using
    d = double;
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                 \
    static_assert (not noexcept (NAME##_dp (d {}, d {})));                   \
    static_assert (not noexcept (NAME##_dt (d {}, d {})));                   \
    static_assert (not noexcept (NAME##_pd (d {}, d {})));                   \
    static_assert (not noexcept (NAME##_pv (d {}, d {})));                   \
    static_assert (not noexcept (NAME##_td (d {}, d {})));                   \
    static_assert (not noexcept (NAME##_tv (d {}, d {})));                   \
    static_assert (not noexcept (NAME##_vp (d {}, d {})));                   \
    static_assert (not noexcept (NAME##_vt (d {}, d {})));
CALCULISTO_IAPWS_TEST_FUNCTION(isentropic_compressibility)
CALCULISTO_IAPWS_TEST_FUNCTION(isobaric_cubic_expansion_coefficient)
CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_compressibility)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_enthalpy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_entropy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_gibbs_free_energy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_helmholtz_free_energy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_internal_energy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_isobaric_heat_capacity)
CALCULISTO_IAPWS_TEST_FUNCTION(pressure_coefficient)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
    static_assert (noexcept (initial_pressure_vt (d {}, d {})));
    static_assert (noexcept (initial_temperature_pv (d {}, d {})));
    static_assert (not noexcept (pressure_dt (d {}, d {})));
    static_assert (not noexcept (pressure_td (d {}, d {})));
    static_assert (not noexcept (pressure_tv (d {}, d {})));
    static_assert (not noexcept (pressure_vt (d {}, d {})));
    static_assert (not noexcept (temperature_dp (d {}, d {})));
    static_assert (not noexcept (temperature_pd (d {}, d {})));
    static_assert (not noexcept (temperature_pv (d {}, d {})));
    static_assert (not noexcept (temperature_vp (d {}, d {})));
} // namespace r10_inverse_noexcept_test

TEST_CASE("r10_inverse.hpp")
{
    SUBCASE("Table 6 of R10-06(2009)")
    {
        // The pressure at the density and the temperature of the values for
        // program verification of R10-06(2009), and the temperature at the
        // pressure and the density, within the half unit of the last digit
        // of the density, propagated: half_unit / (rho kappa_T) and
        // half_unit / (rho alpha) (measured: 0.85 of it at worst, for
        // both). The properties there are R10's (see "Every function");
        // they aren't compared with the table, whose density is too rounded
        // for them (e.g. the enthalpy is off by 10 half units at 100 MPa).
            struct
        row_t
        {
                double
              density, temperature, pressure
            , isothermal_compressibility
            , isobaric_cubic_expansion_coefficient;
        };
            row_t const
        table_6[] {
              { 0.916709492200e3, 273.16, 611.657
              , 0.117793449348e-9, 0.159863102566e-3 }
            , { 0.916721463419e3, 273.152519, 101325.
              , 0.117785291765e-9, 0.159841589458e-3 }
            , { 0.941678203297e3, 100., 100e6
              , 0.886880048115e-10, 0.258495528207e-4 }
        };
        for (auto const& row: table_6)
        {
            INFO("rho = ", row.density, ", T = ", row.temperature);
                auto const
            tolerance = 5e-10
                / (row.density * row.isothermal_compressibility)
                / row.pressure;
            CHECK(within_relative (
                  pressure_dt (row.density, row.temperature)
                , row.pressure
                , tolerance
            ));
            CHECK(within_relative (
                  pressure_td (row.temperature, row.density)
                , row.pressure
                , tolerance
            ));
                auto const
            temperature_tolerance = 5e-10
                / (row.density * row.isobaric_cubic_expansion_coefficient)
                / row.temperature;
            CHECK(within_relative (
                  temperature_pd (row.pressure, row.density)
                , row.temperature
                , temperature_tolerance
            ));
            CHECK(within_relative (
                  temperature_dp (row.density, row.pressure)
                , row.temperature
                , temperature_tolerance
            ));
        }
    }
    SUBCASE("Round trip")
    {
        // The massic volume at the pressure found is the massic volume given,
        // within 4 epsilons, in double and in long double, in at most 7
        // evaluations (measured: 2 epsilons and 7 evaluations, on a grid of
        // 41 x 41 points over 100-273.16 K, 611.657 Pa-200 MPa).
            auto const
        check_round_trip = [] <class T> (std::type_identity <T>)
        {
            for (auto const& [temperature, pressure]: {
                  std::pair <T, T> { 100., 611.657 }
                , std::pair <T, T> { 100., 200e6 }
                , std::pair <T, T> { 200., 0.1e6 }
                , std::pair <T, T> { 200., 100e6 }
                , std::pair <T, T> { 250., 100e6 }
                , std::pair <T, T> { 273.152519, 101325. }
            })
            {
                INFO("T = ", temperature, ", p = ", pressure);
                INFO("sizeof (T) = ", sizeof (T));
                    auto const
                massic_volume = r10::massic_volume_pt (pressure, temperature);
                    auto const
                [found, found_info] = pressure_vt (
                      massic_volume
                    , temperature
                    , info::evaluations
                );
                    using std::abs;
                CHECK(
                       abs (
                            r10::massic_volume_pt (found, temperature)
                          / massic_volume
                          - 1
                       )
                    <= 4 * std::numeric_limits <T>::epsilon ()
                );
                CHECK(found_info.evaluation_count <= 7);
            }
        };
        check_round_trip (std::type_identity <double> {});
        check_round_trip (std::type_identity <long double> {});
    }
    SUBCASE("Round trip in temperature")
    {
        // The massic volume at the temperature found is the massic volume
        // given, within 2 epsilons, in double and in long double, in at most
        // 25 evaluations: Newton's method slows down near 0 K, where the
        // massic volume varies as T^4 (measured: 1 epsilon, and 25
        // evaluations at 0.5 K, on a grid over 0.5-273.16 K, 0-210 MPa; the
        // temperature found is within its conditioning, epsilon / alpha).
            auto const
        check_round_trip = [] <class T> (std::type_identity <T>)
        {
            for (auto const& [temperature, pressure]: {
                  std::pair <T, T> { 1., 0. }
                , std::pair <T, T> { 10., 210e6 }
                , std::pair <T, T> { 100., 611.657 }
                , std::pair <T, T> { 200., 100e6 }
                , std::pair <T, T> { 273.152519, 101325. }
            })
            {
                INFO("T = ", temperature, ", p = ", pressure);
                INFO("sizeof (T) = ", sizeof (T));
                    auto const
                massic_volume = r10::massic_volume_pt (pressure, temperature);
                    auto const
                [found, found_info] = temperature_pv (
                      pressure
                    , massic_volume
                    , info::evaluations
                );
                    using std::abs;
                CHECK(
                       abs (
                            r10::massic_volume_pt (pressure, found)
                          / massic_volume
                          - 1
                       )
                    <= 2 * std::numeric_limits <T>::epsilon ()
                );
                CHECK(found_info.evaluation_count <= 25);
            }
        };
        check_round_trip (std::type_identity <double> {});
        check_round_trip (std::type_identity <long double> {});
    }
    SUBCASE("Low pressures")
    {
        // Down to 0 Pa, where the noise of the pressure, about
        // epsilon / kappa_T, exceeds the relative tests of root_finding's
        // default convergence test, the method converges, and the massic
        // volume at the pressure found is the massic volume given, within
        // 2 epsilons, in double and in long double (measured: 1 epsilon, and
        // 0 failures, on 101 temperatures over 1-273.16 K at each pressure).
        // With root_finding's default test, it doesn't converge at 9
        // of these 404 states in double, and 6 in long double.
            auto const
        check_low_pressures = [] <class T> (std::type_identity <T>)
        {
            for (auto const pressure: { T (0), T (1), T (10), T (100) })
            for (int i = 0; i <= 100; ++i)
            {
                    auto const
                temperature = T (1) + (T (273.16) - T (1)) * T (i) / 100;
                INFO("T = ", temperature, ", p = ", pressure);
                INFO("sizeof (T) = ", sizeof (T));
                    auto const
                massic_volume = r10::massic_volume_pt (pressure, temperature);
                    auto const
                [found, found_info] = pressure_vt (
                      massic_volume
                    , temperature
                    , info::evaluations
                );
                REQUIRE(found_info.converged);
                    using std::abs;
                CHECK(
                       abs (
                            r10::massic_volume_pt (found, temperature)
                          / massic_volume
                          - 1
                       )
                    <= 2 * std::numeric_limits <T>::epsilon ()
                );
            }
        };
        check_low_pressures (std::type_identity <double> {});
        check_low_pressures (std::type_identity <long double> {});
    }
    SUBCASE("Default convergence test")
    {
        // From 0.1 MPa, the convergence test used without options is that of
        // root_finding, given with its default options: the same pressure,
        // bit for bit, in as many evaluations.
        for (auto const& [temperature, pressure]: { 
              std::pair { 1., 0.1e6 }
            , std::pair { 100., 0.1e6 }
            , std::pair { 200., 100e6 }
            , std::pair { 273.152519, 101325. }
            , std::pair { 100., 200e6 }
         })
        {
            INFO("T = ", temperature, ", p = ", pressure);
                auto const
            massic_volume = r10::massic_volume_pt (pressure, temperature);
                auto const
            [found, found_info] = pressure_vt (
                  massic_volume
                , temperature
                , info::evaluations
            );
                auto const
            [expected, expected_info] = pressure_vt (
                  massic_volume
                , temperature
                , r10_optional_arguments_test::options_t {}
                , info::evaluations
            );
            CHECK(found == expected);
            CHECK(
                   found_info.evaluation_count
                == expected_info.evaluation_count
            );
        }
    }
    SUBCASE("Every function")
    {
        // Each function at (v, T), (T, v), (rho, T) and (T, rho) is R10's at
        // the pressure found, bit for bit.
        for (auto const& [massic_volume, temperature]: {
              std::pair { 1.0908581e-3, 273.16 }
            , std::pair { 1.08e-3, 250. }
            , std::pair { 1.0619339e-3, 100. }
            , std::pair { 1.05e-3, 20. }
        })
        {
                auto const
            density = 1. / massic_volume;
                auto const
            pressure = pressure_vt (massic_volume, temperature);
            INFO("v = ", massic_volume, ", T = ", temperature);
            CHECK(pressure_tv (temperature, massic_volume) == pressure);
            CHECK(pressure_dt (density, temperature) == pressure);
            CHECK(pressure_td (temperature, density) == pressure);
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                  \
            CHECK(                                                           \
                   NAME##_vt (massic_volume, temperature)                    \
                == r10::NAME##_pt (pressure, temperature)                    \
            );                                                               \
            CHECK(                                                           \
                   NAME##_tv (temperature, massic_volume)                    \
                == r10::NAME##_pt (pressure, temperature)                    \
            );                                                               \
            CHECK(                                                           \
                   NAME##_dt (density, temperature)                          \
                == r10::NAME##_pt (pressure, temperature)                    \
            );                                                               \
            CHECK(                                                           \
                   NAME##_td (temperature, density)                          \
                == r10::NAME##_pt (pressure, temperature)                    \
            );
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_gibbs_free_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_entropy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_isobaric_heat_capacity)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_enthalpy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_internal_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_helmholtz_free_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(
                isobaric_cubic_expansion_coefficient
            )
            CALCULISTO_IAPWS_TEST_FUNCTION(pressure_coefficient)
            CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_compressibility)
            CALCULISTO_IAPWS_TEST_FUNCTION(isentropic_compressibility)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
        }
    }
    SUBCASE("Every function in temperature")
    {
        // Each function at (p, v), (v, p), (p, rho) and (rho, p) is R10's at
        // the temperature found, bit for bit.
        for (auto const& [pressure, temperature_given]: {
              std::pair { 611.657, 273.16 }
            , std::pair { 100e6, 150. }
            , std::pair { 1e5, 20. }
        })
        {
                auto const
            massic_volume = r10::massic_volume_pt (pressure, temperature_given);
                auto const
            density = 1. / massic_volume;
                auto const
            temperature = temperature_pv (pressure, massic_volume);
            INFO("p = ", pressure, ", v = ", massic_volume);
            CHECK(temperature_vp (massic_volume, pressure) == temperature);
            CHECK(temperature_pd (pressure, density) == temperature);
            CHECK(temperature_dp (density, pressure) == temperature);
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                  \
            CHECK(                                                           \
                   NAME##_pv (pressure, massic_volume)                       \
                == r10::NAME##_pt (pressure, temperature)                    \
            );                                                               \
            CHECK(                                                           \
                   NAME##_vp (massic_volume, pressure)                       \
                == r10::NAME##_pt (pressure, temperature)                    \
            );                                                               \
            CHECK(                                                           \
                   NAME##_pd (pressure, density)                             \
                == r10::NAME##_pt (pressure, temperature)                    \
            );                                                               \
            CHECK(                                                           \
                   NAME##_dp (density, pressure)                             \
                == r10::NAME##_pt (pressure, temperature)                    \
            );
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_gibbs_free_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_entropy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_isobaric_heat_capacity)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_enthalpy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_internal_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_helmholtz_free_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(
                isobaric_cubic_expansion_coefficient
            )
            CALCULISTO_IAPWS_TEST_FUNCTION(pressure_coefficient)
            CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_compressibility)
            CALCULISTO_IAPWS_TEST_FUNCTION(isentropic_compressibility)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
        }
    }
    SUBCASE("Optional arguments")
    {
        // Each form passes its guess, options and info to pressure_vt: its
        // result is R10's at the pressure found with the same optional
        // arguments, with the same info. The options given stop at the
        // first convergence test and the guess differs from the default
        // one, so that each changes the pressure.
            auto const
        massic_volume = 1.08e-3;
            auto const
        density = 1. / massic_volume;
            auto const
        temperature = 250.;
            auto const
        guess = 2. * initial_pressure_vt (massic_volume, temperature);
            auto const
        options = r10_optional_arguments_test::options_t {
            .converged = [] (auto const&...) { return true; }
        };
        REQUIRE(
               pressure_vt (massic_volume, temperature, guess)
            != pressure_vt (massic_volume, temperature)
        );
        REQUIRE(
               pressure_vt (massic_volume, temperature, options)
            != pressure_vt (massic_volume, temperature)
        );
            auto const
        check_form = [&] (auto const&... optional)
        {
                auto const
            pressure = pressure_vt (massic_volume, temperature, optional...);
                auto const
            vt = massic_entropy_vt (massic_volume, temperature, optional...);
                auto const
            td = massic_entropy_td (temperature, density, optional...);
            if constexpr (std::is_floating_point_v <decltype (pressure)>)
            {
                    auto const
                expected = r10::massic_entropy_pt (pressure, temperature);
                CHECK(vt == expected);
                CHECK(td == expected);
            }
            else
            {
                    auto const
                expected
                    = r10::massic_entropy_pt (pressure.first, temperature);
                CHECK(vt.first == expected);
                CHECK(td.first == expected);
                CHECK(
                       vt.second.evaluation_count
                    == pressure.second.evaluation_count
                );
                CHECK(
                       td.second.evaluation_count
                    == pressure.second.evaluation_count
                );
            }
        };
        check_form ();
        check_form (guess);
        check_form (options);
        check_form (info::evaluations);
        check_form (guess, options);
        check_form (guess, info::evaluations);
        check_form (options, info::evaluations);
        check_form (guess, options, info::evaluations);
    }
    SUBCASE("Optional arguments in temperature")
    {
        // The same, for the forms in (p, v) and (rho, p).
            auto const
        pressure = 1e5;
            auto const
        massic_volume = r10::massic_volume_pt (pressure, 200.);
            auto const
        density = 1. / massic_volume;
            auto const
        guess = 0.5 * initial_temperature_pv (pressure, massic_volume);
            auto const
        options = r10_optional_arguments_test::options_t {
            .converged = [] (auto const&...) { return true; }
        };
        REQUIRE(
               temperature_pv (pressure, massic_volume, guess)
            != temperature_pv (pressure, massic_volume)
        );
        REQUIRE(
               temperature_pv (pressure, massic_volume, options)
            != temperature_pv (pressure, massic_volume)
        );
            auto const
        check_form = [&] (auto const&... optional)
        {
                auto const
            temperature = temperature_pv (
                  pressure
                , massic_volume
                , optional...
            );
                auto const
            pv = massic_entropy_pv (pressure, massic_volume, optional...);
                auto const
            dp = massic_entropy_dp (density, pressure, optional...);
            if constexpr (std::is_floating_point_v <decltype (temperature)>)
            {
                    auto const
                expected = r10::massic_entropy_pt (pressure, temperature);
                CHECK(pv == expected);
                CHECK(dp == expected);
            }
            else
            {
                    auto const
                expected
                    = r10::massic_entropy_pt (pressure, temperature.first);
                CHECK(pv.first == expected);
                CHECK(dp.first == expected);
                CHECK(
                       pv.second.evaluation_count
                    == temperature.second.evaluation_count
                );
                CHECK(
                       dp.second.evaluation_count
                    == temperature.second.evaluation_count
                );
            }
        };
        check_form ();
        check_form (guess);
        check_form (options);
        check_form (info::evaluations);
        check_form (guess, options);
        check_form (guess, info::evaluations);
        check_form (options, info::evaluations);
        check_form (guess, options, info::evaluations);
    }
}
TEST_CASE("r10_inverse.hpp: no convergence")
{
    // In one iteration, the methods can't converge: each function says so.
    check_no_convergence ([] (auto const&... info)
    {
        return pressure_vt (1.09e-3, 250., one_iteration, info...);
    });
    check_no_convergence ([] (auto const&... info)
    {
        return temperature_pv (1e5, 1.09e-3, one_iteration, info...);
    });
}
