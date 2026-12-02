#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <cmath>
#include <limits>
#include <type_traits>
#include <utility>
#include <calculisto/iapws/r10_inverse.hpp>
    using namespace calculisto::thermodynamics::iapws;
    using namespace calculisto::thermodynamics::iapws::r10_inverse;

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
    info_e = decltype (info::evaluations);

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

#define CALCULISTO_IAPWS_TEST_FORMS(ACCEPTS)                                  \
    static_assert (ACCEPTS <d, d>);                                          \
    static_assert (ACCEPTS <d, d, d>);                                       \
    static_assert (ACCEPTS <d, d, options_t>);                               \
    static_assert (ACCEPTS <d, d, info_e>);                                  \
    static_assert (ACCEPTS <d, d, d, options_t>);                            \
    static_assert (ACCEPTS <d, d, d, info_e>);                               \
    static_assert (ACCEPTS <d, d, options_t, info_e>);                       \
    static_assert (ACCEPTS <d, d, d, options_t, info_e>);                    \
    static_assert (not ACCEPTS <d, d, info_e, d>);                           \
    static_assert (not ACCEPTS <d, d, options_t, d>);                        \
    static_assert (not ACCEPTS <d, d, info_e, options_t>);                   \
    static_assert (not ACCEPTS <d, d, d, d>);                                \
    static_assert (not ACCEPTS <d, d, int>);                                 \
    static_assert (not ACCEPTS <d, d, d, options_t, info_e, info_e>);
CALCULISTO_IAPWS_TEST_FORMS(pressure_vt_accepts)
CALCULISTO_IAPWS_TEST_FORMS(pressure_td_accepts)
CALCULISTO_IAPWS_TEST_FORMS(massic_entropy_tv_accepts)
#undef CALCULISTO_IAPWS_TEST_FORMS

// Each function can still be named with the types of its arguments, the
// optional ones omitted, e.g. to be passed to central_finite_difference.
    static_assert (std::is_pointer_v <decltype (&pressure_vt <d, d>)>);
    static_assert (std::is_pointer_v <decltype (&massic_entropy_td <d, d>)>);

// Each function computes in the type of its arguments, at least double:
// long double if one of them is a long double.
    static_assert (std::is_same_v <decltype (pressure_vt (d {}, d {})), d>);
    static_assert (std::is_same_v <decltype (pressure_vt (ld {}, ld {})), ld>);
    static_assert (std::is_same_v <decltype (pressure_td (d {}, ld {})), ld>);
    static_assert (
        std::is_same_v <decltype (massic_entropy_dt (ld {}, d {})), ld>
    );
} // namespace r10_optional_arguments_test

TEST_CASE("r10_inverse.hpp")
{
    SUBCASE("Table 6 of R10-06(2009)")
    {
        // The pressure at the density and the temperature of the values for
        // program verification of R10-06(2009), within the half unit of the
        // last digit of the density, propagated: half_unit / (rho kappa_T)
        // (measured: 0.85 of it at worst). The properties at this pressure
        // are R10's (see "Every function"); they aren't compared with the
        // table, whose density is too rounded for them (e.g. the enthalpy
        // is off by 10 half units at 100 MPa).
            struct
        row_t
        {
                double
            density, temperature, pressure, isothermal_compressibility;
        };
            row_t const
        table_6[] {
              { 0.916709492200e3, 273.16, 611.657, 0.117793449348e-9 }
            , { 0.916721463419e3, 273.152519, 101325., 0.117785291765e-9 }
            , { 0.941678203297e3, 100., 100e6, 0.886880048115e-10 }
        };
        for (auto const& row: table_6)
        {
            INFO ("rho = ", row.density, ", T = ", row.temperature);
                auto const
            tolerance = 5e-10
                / (row.density * row.isothermal_compressibility)
                / row.pressure;
            CHECK (
                   pressure_dt (row.density, row.temperature)
                == relative_approx (row.pressure, tolerance)
            );
            CHECK (
                   pressure_td (row.temperature, row.density)
                == relative_approx (row.pressure, tolerance)
            );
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
                INFO ("T = ", temperature, ", p = ", pressure);
                INFO ("sizeof (T) = ", sizeof (T));
                    auto const
                massic_volume = r10::massic_volume_pt (pressure, temperature);
                    auto const
                [found, found_info] = pressure_vt (
                      massic_volume
                    , temperature
                    , info::evaluations
                );
                    using std::abs;
                CHECK (
                       abs (
                            r10::massic_volume_pt (found, temperature)
                          / massic_volume
                          - 1
                       )
                    <= 4 * std::numeric_limits <T>::epsilon ()
                );
                CHECK (found_info.evaluation_count <= 7);
            }
        };
        check_round_trip (std::type_identity <double> {});
        check_round_trip (std::type_identity <long double> {});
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
            INFO ("v = ", massic_volume, ", T = ", temperature);
            CHECK (pressure_tv (temperature, massic_volume) == pressure);
            CHECK (pressure_dt (density, temperature) == pressure);
            CHECK (pressure_td (temperature, density) == pressure);
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                  \
            CHECK (                                                          \
                   NAME##_vt (massic_volume, temperature)                    \
                == r10::NAME##_pt (pressure, temperature)                    \
            );                                                               \
            CHECK (                                                          \
                   NAME##_tv (temperature, massic_volume)                    \
                == r10::NAME##_pt (pressure, temperature)                    \
            );                                                               \
            CHECK (                                                          \
                   NAME##_dt (density, temperature)                          \
                == r10::NAME##_pt (pressure, temperature)                    \
            );                                                               \
            CHECK (                                                          \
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
        REQUIRE (
               pressure_vt (massic_volume, temperature, guess)
            != pressure_vt (massic_volume, temperature)
        );
        REQUIRE (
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
                CHECK (vt == expected);
                CHECK (td == expected);
            }
            else
            {
                    auto const
                expected
                    = r10::massic_entropy_pt (pressure.first, temperature);
                CHECK (vt.first == expected);
                CHECK (td.first == expected);
                CHECK (
                       vt.second.evaluation_count
                    == pressure.second.evaluation_count
                );
                CHECK (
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
}
