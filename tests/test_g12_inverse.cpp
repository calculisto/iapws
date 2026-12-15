#include <doctest/doctest.h>
#include "test_tools.hpp"
#include "no_convergence.hpp"
#include <cmath>
#include <limits>
#include <type_traits>
#include <utility>
#include <calculisto/iapws/g12_inverse.hpp>
    using namespace calculisto::thermodynamics::h2o::iapws::g12_inverse;

// The common interface of the functions that find roots: after their
// arguments, a guess, the options and the info, each of which may be omitted,
// in that order (detail/root_finding.hpp).
    namespace
g12_optional_arguments_test
{
        namespace
    iapws = calculisto::thermodynamics::h2o::iapws;
        namespace
    root_finding = calculisto::root_finding;
        using
    d = double;
        using
    ld = long double;
        using
    options_t = root_finding::newton_options_t <double, double, double>;
        using
    evaluations_tag_t = decltype (iapws::info::evaluations);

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
    massic_entropy_tv_accepts = requires (Arguments const&... arguments)
    {
        massic_entropy_tv (arguments...);
    };
        template <class... Arguments>
        concept
    speed_of_sound_dt_accepts = requires (Arguments const&... arguments)
    {
        speed_of_sound_dt (arguments...);
    };

#define CALCULISTO_IAPWS_TEST_FORMS(ACCEPTS)                                 \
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
    static_assert (                                                          \
        not ACCEPTS <d, d, d, options_t, evaluations_tag_t, evaluations_tag_t> \
    );
CALCULISTO_IAPWS_TEST_FORMS(pressure_vt_accepts)
CALCULISTO_IAPWS_TEST_FORMS(pressure_td_accepts)
CALCULISTO_IAPWS_TEST_FORMS(massic_entropy_tv_accepts)
CALCULISTO_IAPWS_TEST_FORMS(speed_of_sound_dt_accepts)
#undef CALCULISTO_IAPWS_TEST_FORMS

        template <class... Arguments>
        concept
    temperature_accepts = requires (Arguments const&... arguments)
    {
        homogeneous_ice_nucleation_temperature_p (arguments...);
    };
static_assert (temperature_accepts <d>);
static_assert (temperature_accepts <d, d>);
static_assert (temperature_accepts <d, options_t>);
static_assert (temperature_accepts <d, evaluations_tag_t>);
static_assert (temperature_accepts <d, d, options_t>);
static_assert (temperature_accepts <d, d, evaluations_tag_t>);
static_assert (temperature_accepts <d, options_t, evaluations_tag_t>);
static_assert (temperature_accepts <d, d, options_t, evaluations_tag_t>);
static_assert (not temperature_accepts <d, evaluations_tag_t, d>);
static_assert (not temperature_accepts <d, options_t, d>);
static_assert (not temperature_accepts <d, evaluations_tag_t, options_t>);
static_assert (not temperature_accepts <d, d, d>);
static_assert (not temperature_accepts <d, int>);
static_assert (
    not temperature_accepts <
          d
        , d
        , options_t
        , evaluations_tag_t
        , evaluations_tag_t
    >
);

// Each function can still be named with the types of its arguments, the
// optional ones omitted, e.g. to be passed to central_finite_difference.
static_assert (std::is_pointer_v <decltype (&pressure_vt <d, d>)>);
static_assert (std::is_pointer_v <decltype (&massic_entropy_td <d, d>)>);

// Each function computes in the type of its arguments, at least double:
// long double if one of them is a long double.
static_assert (std::is_same_v <decltype (pressure_vt (d {}, d {})), d>);
static_assert (std::is_same_v <decltype (pressure_vt (ld {}, ld {})), ld>);
static_assert (std::is_same_v <decltype (pressure_td (d {}, ld {})), ld>);
static_assert (std::is_same_v <decltype (pressure_vt (d {}, 250)), d>);
static_assert (std::is_same_v <decltype (massic_entropy_dt (ld {}, d {})), ld>);
static_assert (std::is_same_v <
      decltype (homogeneous_ice_nucleation_temperature_p (d {}))
    , d
>);
static_assert (std::is_same_v <
      decltype (homogeneous_ice_nucleation_temperature_p (ld {}))
    , ld
>);
static_assert (std::is_same_v <
      decltype (homogeneous_ice_nucleation_temperature_p (0))
    , d
>);
} // namespace g12_optional_arguments_test

// The functions that find a root throw where the method doesn't converge:
// they aren't noexcept. The initial guesses have no precondition.
    namespace
g12_inverse_noexcept_test
{
        using
    d = double;
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                 \
    static_assert (not noexcept (NAME##_dt (d {}, d {})));                   \
    static_assert (not noexcept (NAME##_td (d {}, d {})));                   \
    static_assert (not noexcept (NAME##_tv (d {}, d {})));                   \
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
CALCULISTO_IAPWS_TEST_FUNCTION(massic_isochoric_heat_capacity)
CALCULISTO_IAPWS_TEST_FUNCTION(pressure)
CALCULISTO_IAPWS_TEST_FUNCTION(speed_of_sound)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
    static_assert (
        noexcept (initial_homogeneous_ice_nucleation_temperature_p (d {}))
    );
    static_assert (noexcept (initial_pressure_vt (d {}, d {})));
    static_assert (
        not noexcept (homogeneous_ice_nucleation_temperature_p (d {}))
    );
} // namespace g12_inverse_noexcept_test

TEST_CASE("g12_inverse.hpp: homogeneous ice nucleation temperature")
{
        namespace
    iapws = calculisto::thermodynamics::h2o::iapws;
        namespace
    g12 = iapws::g12;
        auto const
    intersection
        = g12::detail::homogeneous_ice_nucleation_intersection_pressure;
    SUBCASE("Round trip")
    {
        // Below the intersection, the temperature found at the pressure of
        // Eq. (18) at a temperature is that temperature, within 2 epsilons,
        // in double and in long double, in at most 6 evaluations (measured:
        // 1.33 and 1.39 epsilons, and 6 evaluations, on 20001 temperatures
        // from 181.5 K to 235.15 K).
            auto const
        check = [] <class T> (std::type_identity <T>)
        {
            for (auto temperature: { 181.5, 190., 200., 220., 230., 235.15 })
            {
                    auto const
                t = T (temperature);
                    auto const
                [found, found_info] = homogeneous_ice_nucleation_temperature_p (
                      g12::detail::homogeneous_ice_nucleation_pressure_t (t)
                    , iapws::info::evaluations
                );
                    using std::abs;
                    auto const
                error = abs (found - t) / t;
                INFO("T = ", temperature, ", sizeof (T) = ", sizeof (T));
                INFO("error = ", static_cast <double> (error));
                CHECK(error <= 2 * std::numeric_limits <T>::epsilon ());
                CHECK(found_info.evaluation_count <= 6);
            }
        };
        check (std::type_identity <double> {});
        check (std::type_identity <long double> {});
    }
    SUBCASE("Above the intersection")
    {
        // Above the intersection, the temperature is that of Eq. (19), bit
        // for bit, without evaluation.
        for (auto pressure: {
              std::nextafter (intersection, 2 * intersection)
            , 300e6
            , 1500e6
        })
        {
            INFO("p = ", pressure);
                auto const
            expected = g12::detail::homogeneous_ice_nucleation_temperature_p (
                pressure
            );
            CHECK(
                   homogeneous_ice_nucleation_temperature_p (pressure)
                == expected
            );
                auto const
            [found, found_info] = homogeneous_ice_nucleation_temperature_p (
                  pressure
                , iapws::info::evaluations
            );
            CHECK(found == expected);
            CHECK(found_info.converged);
            CHECK(found_info.evaluation_count == 0);
        }
    }
    SUBCASE("Intersection")
    {
        // Eqs. (18) and (19) intersect at about 181.4 K and 198.9 MPa
        // (Sec. 4): the temperature is continuous there, within 2 epsilons
        // (measured: 0.7).
            auto const
        temperature = homogeneous_ice_nucleation_temperature_p (intersection);
        CHECK(within_half_unit (temperature, 181.4, 4));
        CHECK(within_half_unit (intersection / 1e6, 198.9, 4));
        CHECK(within_relative (
              homogeneous_ice_nucleation_temperature_p (
                  std::nextafter (intersection, 2 * intersection)
              )
            , temperature
            , 2 * std::numeric_limits <double>::epsilon ()
        ));
    }
    SUBCASE("Optional arguments")
    {
        // Below the intersection, the guess is the default one when omitted,
        // and a guess, options and info given are used: the guess, the
        // temperature itself, takes fewer evaluations, the options given,
        // which stop at the first convergence test, change the temperature,
        // and the info doesn't change it. Above it, they are unused.
            auto const
        pressure = 100e6;
            auto const
        default_guess = initial_homogeneous_ice_nucleation_temperature_p (
            pressure
        );
            auto const
        options = g12_optional_arguments_test::options_t {
            .converged = [] (auto const&...) { return true; }
        };
            auto const
        [found, found_info] = homogeneous_ice_nucleation_temperature_p (
              pressure
            , iapws::info::evaluations
        );
            auto const
        guess = found;
        CHECK(homogeneous_ice_nucleation_temperature_p (pressure) == found);
        CHECK(
               homogeneous_ice_nucleation_temperature_p (
                    pressure
                  , default_guess
               )
            == found
        );
        CHECK(
               homogeneous_ice_nucleation_temperature_p (
                    pressure
                  , guess
                  , iapws::info::evaluations
               ).second.evaluation_count
            < found_info.evaluation_count
        );
        CHECK(
               homogeneous_ice_nucleation_temperature_p (pressure, options)
            != found
        );
            auto const
        check_form = [&] (auto const&... optional)
        {
            CHECK(
                   homogeneous_ice_nucleation_temperature_p (
                      pressure
                    , optional...
                   )
                == homogeneous_ice_nucleation_temperature_p (
                      pressure
                    , optional...
                    , iapws::info::evaluations
                   ).first
            );
        };
        check_form ();
        check_form (guess);
        check_form (options);
        check_form (guess, options);
            auto const
        [above, above_info] = homogeneous_ice_nucleation_temperature_p (
              300e6
            , guess
            , options
            , iapws::info::evaluations
        );
        CHECK(above == homogeneous_ice_nucleation_temperature_p (300e6));
        CHECK(above_info.evaluation_count == 0);
    }
}

TEST_CASE("g12_inverse.hpp: pressure")
{
        namespace
    iapws = calculisto::thermodynamics::h2o::iapws;
        namespace
    g12 = iapws::g12;
    SUBCASE("Table 5 of G12-15")
    {
        // The pressure at the density and the temperature of the values for
        // program verification of G12-15, within the half unit of the last
        // digit of the density, propagated: half_unit / (rho kappa_T)
        // (measured: 0.63 of it at worst). The properties there are G12's
        // (see "Every function"), checked against the table in test_g12.cpp.
            struct
        row_t
        {
                double
            temperature, pressure, density, isothermal_compressibility;
        };
            row_t const
        table_5[] {
              { 273.15, 0.101325e6, 999.84229, 5.088499e-10 }
            , { 235.15, 0.101325e6, 968.09999, 11.580785e-10 }
            , { 250., 200e6, 1090.45677, 3.361311e-10 }
            , { 200., 400e6, 1185.02800, 2.567237e-10 }
            , { 250., 400e6, 1151.71517, 2.277029e-10 }
        };
        for (auto const& row: table_5)
        {
            INFO("rho = ", row.density, ", T = ", row.temperature);
                auto const
            tolerance = 5e-6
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
        }
    }
    SUBCASE("Round trip")
    {
        // The massic volume at the pressure found is the massic volume given,
        // within 6 epsilons, in double and in long double, in at most 10
        // evaluations (measured: 4.5 epsilons in double, at 257.1 K and
        // 288 MPa, 4 in long double, and 10 evaluations, on a grid of 101 x
        // 100 points over 170-300 K, 4-400 MPa, above the homogeneous ice
        // nucleation curve).
            auto const
        check_round_trip = [] <class T> (std::type_identity <T>)
        {
            for (auto const& [temperature, pressure]: {
                  std::pair <T, T> { 236., 0.1e6 }
                , std::pair <T, T> { 300., 0.1e6 }
                , std::pair <T, T> { 182., 200e6 }
                , std::pair <T, T> { 241.5, 64e6 }
                , std::pair <T, T> { 257.1, 288e6 }
                , std::pair <T, T> { 193., 400e6 }
                , std::pair <T, T> { 300., 400e6 }
            })
            {
                INFO("T = ", temperature, ", p = ", pressure);
                INFO("sizeof (T) = ", sizeof (T));
                    auto const
                massic_volume = g12::massic_volume_tp (temperature, pressure);
                    auto const
                [found, found_info] = pressure_vt (
                      massic_volume
                    , temperature
                    , iapws::info::evaluations
                );
                    using std::abs;
                CHECK(
                       abs (
                            g12::massic_volume_tp (temperature, found)
                          / massic_volume
                          - 1
                       )
                    <= 6 * std::numeric_limits <T>::epsilon ()
                );
                CHECK(found_info.evaluation_count <= 10);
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
        // 6 epsilons, in double and in long double (measured: 4 epsilons, and
        // 0 failures, on 101 temperatures over 236-300 K at each pressure).
        // With root_finding's default test, it doesn't converge at 81
        // of these 404 states in double, and 43 in long double.
            auto const
        check_low_pressures = [] <class T> (std::type_identity <T>)
        {
            for (auto const pressure: { T (0), T (1), T (10), T (100) })
            for (int i = 0; i <= 100; ++i)
            {
                    auto const
                temperature = T (236) + (T (300) - T (236)) * T (i) / 100;
                INFO("T = ", temperature, ", p = ", pressure);
                INFO("sizeof (T) = ", sizeof (T));
                    auto const
                massic_volume = g12::massic_volume_tp (temperature, pressure);
                    auto const
                [found, found_info] = pressure_vt (
                      massic_volume
                    , temperature
                    , iapws::info::evaluations
                );
                REQUIRE(found_info.converged);
                    using std::abs;
                CHECK(
                       abs (
                            g12::massic_volume_tp (temperature, found)
                          / massic_volume
                          - 1
                       )
                    <= 6 * std::numeric_limits <T>::epsilon ()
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
              std::pair { 236., 0.1e6 }
            , std::pair { 300., 0.1e6 }
            , std::pair { 241.5, 64e6 }
            , std::pair { 257.1, 288e6 }
            , std::pair { 300., 400e6 }
         })
        {
            INFO("T = ", temperature, ", p = ", pressure);
                auto const
            massic_volume = g12::massic_volume_tp (temperature, pressure);
                auto const
            [found, found_info] = pressure_vt (
                  massic_volume
                , temperature
                , iapws::info::evaluations
            );
                auto const
            [expected, expected_info] = pressure_vt (
                  massic_volume
                , temperature
                , g12_optional_arguments_test::options_t {}
                , iapws::info::evaluations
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
        // Each function at (v, T), (T, v), (rho, T) and (T, rho) is G12's at
        // the pressure found, bit for bit.
        for (auto const& [temperature, pressure]: {
              std::pair { 273.15, 0.101325e6 }
            , std::pair { 200., 400e6 }
        })
        {
                auto const
            massic_volume = g12::massic_volume_tp (temperature, pressure);
                auto const
            density = 1. / massic_volume;
                auto const
            found = pressure_vt (massic_volume, temperature);
            INFO("v = ", massic_volume, ", T = ", temperature);
            CHECK(pressure_tv (temperature, massic_volume) == found);
            CHECK(pressure_dt (density, temperature) == found);
            CHECK(pressure_td (temperature, density) == found);
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                 \
            CHECK(                                                           \
                   NAME##_vt (massic_volume, temperature)                    \
                == g12::NAME##_pt (found, temperature)                       \
            );                                                               \
            CHECK(                                                           \
                   NAME##_tv (temperature, massic_volume)                    \
                == g12::NAME##_pt (found, temperature)                       \
            );                                                               \
            CHECK(                                                           \
                   NAME##_dt (density, temperature)                          \
                == g12::NAME##_pt (found, temperature)                       \
            );                                                               \
            CHECK(                                                           \
                   NAME##_td (temperature, density)                          \
                == g12::NAME##_pt (found, temperature)                       \
            );
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_gibbs_free_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_entropy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_isobaric_heat_capacity)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_isochoric_heat_capacity)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_enthalpy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_internal_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_helmholtz_free_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(
                isobaric_cubic_expansion_coefficient
            )
            CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_compressibility)
            CALCULISTO_IAPWS_TEST_FUNCTION(isentropic_compressibility)
            CALCULISTO_IAPWS_TEST_FUNCTION(speed_of_sound)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
        }
    }
    SUBCASE("Optional arguments")
    {
        // Each form passes its guess, options and info to pressure_vt: the
        // pressure at (T, v), (rho, T) and (T, rho) is that at (v, T), and
        // each property is G12's at the pressure found, with the same
        // optional arguments, with the same info. The options given stop at
        // the first convergence test and the guess differs from the default
        // one, so that each changes the pressure.
            auto const
        massic_volume = g12::massic_volume_tp (250., 200e6);
            auto const
        density = 1. / massic_volume;
            auto const
        temperature = 250.;
            auto const
        guess = 2. * initial_pressure_vt (massic_volume, temperature);
            auto const
        options = g12_optional_arguments_test::options_t {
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
            pressure_from_density = pressure_vt (
                  1. / density
                , temperature
                , optional...
            );
                auto const
            same = [] (auto const& a, auto const& b)
            {
                    using
                result_t = std::remove_cvref_t <decltype (a)>;
                if constexpr (std::is_floating_point_v <result_t>)
                {
                    return a == b;
                }
                else
                {
                    return
                            a.first == b.first
                        and a.second.evaluation_count
                            == b.second.evaluation_count
                    ;
                }
            };
            CHECK(same (
                  pressure_tv (temperature, massic_volume, optional...)
                , pressure
            ));
            CHECK(same (
                  pressure_dt (density, temperature, optional...)
                , pressure_from_density
            ));
            CHECK(same (
                  pressure_td (temperature, density, optional...)
                , pressure_from_density
            ));
                auto const
            vt = massic_entropy_vt (massic_volume, temperature, optional...);
                auto const
            td = massic_entropy_td (temperature, density, optional...);
            if constexpr (std::is_floating_point_v <decltype (pressure)>)
            {
                    auto const
                expected = g12::massic_entropy_pt (pressure, temperature);
                CHECK(vt == expected);
                CHECK(td == expected);
            }
            else
            {
                    auto const
                expected
                    = g12::massic_entropy_pt (pressure.first, temperature);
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
        check_form (iapws::info::evaluations);
        check_form (guess, options);
        check_form (guess, iapws::info::evaluations);
        check_form (options, iapws::info::evaluations);
        check_form (guess, options, iapws::info::evaluations);
    }
    SUBCASE("No convergence")
    {
        // Where no pressure gives the massic volume (NaN), or where the
        // iterates reach states at which G12 is NaN (at 170 K, below the
        // homogeneous ice nucleation curve, from the default guess), the
        // method doesn't converge: it throws, or notes it in the info.
            auto const
        nan = std::numeric_limits <double>::quiet_NaN ();
        for (auto const& [massic_volume, temperature]: {
              std::pair { nan, 250. }
            , std::pair { g12::massic_volume_tp (170., 192e6), 170. }
        })
        {
            INFO("v = ", massic_volume, ", T = ", temperature);
            CHECK_THROWS_AS(
                  pressure_vt (massic_volume, temperature)
                , calculisto::root_finding::newton_no_convergence_e <double>
            );
            CHECK_FALSE(
                pressure_vt (
                      massic_volume
                    , temperature
                    , iapws::info::evaluations
                ).second.converged
            );
        }
    }
}
TEST_CASE("g12_inverse.hpp: no convergence")
{
    // In one iteration, the methods can't converge: each function says so.
    check_no_convergence ([] (auto const&... info)
    {
        return pressure_vt (1e-3, 250., one_iteration, info...);
    });
    check_no_convergence ([] (auto const&... info)
    {
        return homogeneous_ice_nucleation_temperature_p (
              100e6
            , one_iteration
            , info...
        );
    });
}
