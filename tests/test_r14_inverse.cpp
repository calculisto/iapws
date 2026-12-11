#include <doctest/doctest.h>
#include "test_tools.hpp"
#include "no_convergence.hpp"
#include "data_for_the_tests.hpp"
#include <cmath>
#include <limits>
#include <utility>
#include <type_traits>
#include <calculisto/iapws/r14_inverse.hpp>
    using namespace calculisto::thermodynamics::h2o::iapws;
    using namespace calculisto::thermodynamics::h2o::iapws::r14_inverse;

// The common interface of the functions that find roots: after their
// arguments, a guess, the options and the info, each of which may be omitted,
// in that order (detail/root_finding.hpp).
    namespace
r14_optional_arguments_test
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

#define CALCULISTO_IAPWS_TEST_FORMS(NAME, ACCEPTS)                            \
        template <class... Arguments>                                        \
        concept                                                              \
    ACCEPTS = requires (Arguments const&... arguments)                       \
    {                                                                        \
        NAME (arguments...);                                                 \
    };                                                                       \
    static_assert (ACCEPTS <d>);                                             \
    static_assert (ACCEPTS <d, d>);                                          \
    static_assert (ACCEPTS <d, options_t>);                                  \
    static_assert (ACCEPTS <d, evaluations_tag_t>);                          \
    static_assert (ACCEPTS <d, d, options_t>);                               \
    static_assert (ACCEPTS <d, d, evaluations_tag_t>);                       \
    static_assert (ACCEPTS <d, options_t, evaluations_tag_t>);               \
    static_assert (ACCEPTS <d, d, options_t, evaluations_tag_t>);            \
    static_assert (not ACCEPTS <d, evaluations_tag_t, d>);                   \
    static_assert (not ACCEPTS <d, options_t, d>);                           \
    static_assert (not ACCEPTS <d, evaluations_tag_t, options_t>);           \
    static_assert (not ACCEPTS <d, d, d>);                                   \
    static_assert (not ACCEPTS <d, int>);                                    \
    static_assert (                                                          \
        not ACCEPTS <d, d, options_t, evaluations_tag_t, evaluations_tag_t>  \
    );                                                                       \
    static_assert (std::is_same_v <decltype (NAME (d {})), d>);              \
    static_assert (std::is_same_v <decltype (NAME (ld {})), ld>);
CALCULISTO_IAPWS_TEST_FORMS(
      ice_ih::melting_temperature_p
    , ice_ih_melting_temperature_p_accepts
)
CALCULISTO_IAPWS_TEST_FORMS(
      ice_ih::sublimation_temperature_p
    , ice_ih_sublimation_temperature_p_accepts
)
CALCULISTO_IAPWS_TEST_FORMS(
      ice_vii::melting_temperature_p
    , ice_vii_melting_temperature_p_accepts
)
CALCULISTO_IAPWS_TEST_FORMS(
      sublimation_temperature_p
    , sublimation_temperature_p_accepts
)
CALCULISTO_IAPWS_TEST_FORMS(
      melting_temperature_p
    , melting_temperature_p_accepts
)
#undef CALCULISTO_IAPWS_TEST_FORMS

// Each function can still be named with the type of its argument, the
// optional ones omitted, e.g. to be passed to central_finite_difference.
    static_assert (
        std::is_pointer_v <decltype (&ice_ih::melting_temperature_p <d>)>
    );
} // namespace r14_optional_arguments_test

// The functions that find a root throw where the method doesn't converge:
// they aren't noexcept. The initial guesses have no precondition.
    namespace
r14_inverse_noexcept_test
{
        using
    d = double;
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                 \
    static_assert (noexcept (NAME##_p (d {})));
CALCULISTO_IAPWS_TEST_FUNCTION(ice_ih::initial_melting_temperature)
CALCULISTO_IAPWS_TEST_FUNCTION(ice_ih::initial_sublimation_temperature)
CALCULISTO_IAPWS_TEST_FUNCTION(ice_vii::initial_melting_temperature)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                 \
    static_assert (not noexcept (NAME##_p (d {})));
CALCULISTO_IAPWS_TEST_FUNCTION(ice_ih::melting_temperature)
CALCULISTO_IAPWS_TEST_FUNCTION(ice_ih::sublimation_temperature)
CALCULISTO_IAPWS_TEST_FUNCTION(ice_vii::melting_temperature)
CALCULISTO_IAPWS_TEST_FUNCTION(melting_temperature)
CALCULISTO_IAPWS_TEST_FUNCTION(sublimation_temperature)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
} // namespace r14_inverse_noexcept_test

TEST_CASE("r14_inverse.hpp")
{
    SUBCASE("Round trip")
    {
        // The temperature found at the pressure of a temperature is that
        // temperature, within 4 epsilons, in double and in long double, in
        // at most 8 evaluations, over the range of each curve (measured: 2.9
        // epsilons and 8 evaluations at worst, on 20001 temperatures over
        // each range, in both types).
            auto const
        check_curve = [] <class T> (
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
                [found, found_info] = temperature_p (pressure_t (t));
                    using std::abs;
                    auto const
                error = abs (found - t) / t;
                INFO("T = ", temperature, ", sizeof (T) = ", sizeof (T));
                INFO("error = ", static_cast <double> (error));
                CHECK(error <= 4 * std::numeric_limits <T>::epsilon ());
                CHECK(found_info.evaluation_count <= 8);
            }
        };
            double const
        ice_ih_melting_temperatures[] { 251.165, 255., 260., 273.16 };
            double const
        sublimation_temperatures[] { 50., 130., 230., 273.16 };
            double const
        ice_vii_melting_temperatures[] { 355., 550., 700., 715. };
            auto const
        check = [&] <class T> (std::type_identity <T> type)
        {
            check_curve (
                  type
                , [] (T temperature)
                  {
                    return r14::ice_ih::melting_pressure_t (temperature);
                  }
                , [] (T pressure)
                  {
                    return ice_ih::melting_temperature_p (
                          pressure
                        , info::evaluations
                    );
                  }
                , ice_ih_melting_temperatures
            );
            check_curve (
                  type
                , [] (T temperature)
                  {
                    return r14::ice_ih::sublimation_pressure_t (temperature);
                  }
                , [] (T pressure)
                  {
                    return ice_ih::sublimation_temperature_p (
                          pressure
                        , info::evaluations
                    );
                  }
                , sublimation_temperatures
            );
            check_curve (
                  type
                , [] (T temperature)
                  {
                    return r14::ice_vii::melting_pressure_t (temperature);
                  }
                , [] (T pressure)
                  {
                    return ice_vii::melting_temperature_p (
                          pressure
                        , info::evaluations
                    );
                  }
                , ice_vii_melting_temperatures
            );
        };
        check (std::type_identity <double> {});
        check (std::type_identity <long double> {});
    }
    SUBCASE("Table 3 of R14-08(2011)")
    {
        // The temperatures of Table 3 at its pressures (Pa), within the half
        // unit of the pressure divided by the slope of the curve (measured:
        // 0.23, 0.55 and 0.85 of it, as the pressures at those temperatures).
            auto const
        check_row = [] (
              auto const& temperature_p
            , auto const& d_pressure_d_temperature
            , double temperature
            , printed_t pressure
        ){
                auto const
            tolerance = half_unit (pressure.value, pressure.digits)
                / d_pressure_d_temperature (temperature) / temperature;
            INFO("T = ", temperature);
            CHECK(within_relative (
                  temperature_p (pressure.value)
                , temperature
                , tolerance
            ));
        };
        check_row (
              [] (double p) { return ice_ih::melting_temperature_p (p); }
            , [] (double t)
              {
                return std::abs (
                      r14::ice_ih::detail
                        ::d_reduced_melting_pressure_d_temperature_t (t)
                    * r14::detail::triple_point_pressure
                );
              }
            , 260.
            , { 138.268e6, 6 }
        );
        check_row (
              [] (double p) { return sublimation_temperature_p (p); }
            , [] (double t)
              {
                return r14::sublimation_pressure_t (t)
                    * r14::ice_ih::detail
                        ::d_log_reduced_sublimation_pressure_d_temperature_t (
                            t
                        );
              }
            , 230.
            , { 8.94735e-6 * 1e6, 6 }
        );
        check_row (
              [] (double p) { return ice_vii::melting_temperature_p (p); }
            , [] (double t)
              {
                return r14::ice_vii::melting_pressure_t (t)
                    * r14::ice_vii::detail
                        ::d_log_reduced_melting_pressure_d_temperature_t (t);
              }
            , 550.
            , { 6308.71e6, 6 }
        );
    }
    SUBCASE("Initial guesses")
    {
        // Each guess is exact at the ends of its curve that it interpolates
        // from, the triple points, within 1e-15 (measured: exact).
        CHECK(within_relative (
              ice_ih::initial_melting_temperature_p (611.657)
            , 273.16
            , 1e-15
        ));
        CHECK(within_relative (
              ice_ih::initial_melting_temperature_p (208.566e6)
            , 251.165
            , 1e-15
        ));
        CHECK(within_relative (
              ice_ih::initial_sublimation_temperature_p (611.657)
            , 273.16
            , 1e-15
        ));
        CHECK(within_relative (
              ice_vii::initial_melting_temperature_p (2216e6)
            , 355.
            , 1e-15
        ));
    }
    SUBCASE("Sublimation temperature")
    {
        // The sublimation temperature is that of ice Ih, bit for bit.
        for (auto pressure: { 1e-30, 1e-5, 1., 611.657 })
        {
            INFO("p = ", pressure);
            CHECK(
                   sublimation_temperature_p (pressure)
                == ice_ih::sublimation_temperature_p (pressure)
            );
        }
    }
    SUBCASE("Optional arguments")
    {
        // The guess is the default one when omitted, and a guess, options
        // and info given are used: the guess, the temperature itself, takes
        // fewer evaluations, the options given, which stop at the first
        // convergence test, change the temperature, and the info doesn't
        // change it.
            auto const
        pressure = 138.268e6;
            auto const
        default_guess = ice_ih::initial_melting_temperature_p (pressure);
            auto const
        options = r14_optional_arguments_test::options_t {
            .converged = [] (auto const&...) { return true; }
        };
            auto const
        [found, found_info] = ice_ih::melting_temperature_p (
              pressure
            , info::evaluations
        );
            auto const
        guess = found;
        CHECK(ice_ih::melting_temperature_p (pressure) == found);
        CHECK(
               ice_ih::melting_temperature_p (pressure, default_guess)
            == found
        );
        CHECK(
               ice_ih::melting_temperature_p (
                    pressure
                  , guess
                  , info::evaluations
               ).second.evaluation_count
            < found_info.evaluation_count
        );
        CHECK(ice_ih::melting_temperature_p (pressure, options) != found);
            auto const
        check_form = [&] (auto const&... optional)
        {
            CHECK(
                   ice_ih::melting_temperature_p (pressure, optional...)
                == ice_ih::melting_temperature_p (
                      pressure
                    , optional...
                    , info::evaluations
                   ).first
            );
        };
        check_form ();
        check_form (guess);
        check_form (options);
        check_form (guess, options);
    }
    SUBCASE("No temperature")
    {
        // Above the maximum of Eq. (5), 20.7 GPa at 720.3 K, no temperature
        // of its range gives the pressure: at 30 GPa, the method doesn't
        // converge, and says so in the info or throws root_finding's
        // exception (at 25 GPa, it converges to a root of Eq. (5) at -533 K).
            auto const
        pressure = 30e9;
        CHECK(
            not ice_vii::melting_temperature_p (
                  pressure
                , info::evaluations
            ).second.converged
        );
        CHECK_THROWS(ice_vii::melting_temperature_p (pressure));
    }
    SUBCASE("Melting temperature")
    {
        // The melting temperature is that of the ice of the pressure, bit
        // for bit: ice Ih up to 208.566 MPa, then ices III, V, VI and VII,
        // each curve including the triple point at its upper end.
            auto const
        ice_ih_t = [] (double p)
        {
            return ice_ih::melting_temperature_p (p);
        };
            auto const
        ice_iii_t = [] (double p)
        {
            return r14::ice_iii::melting_temperature_p (p);
        };
            auto const
        ice_v_t = [] (double p)
        {
            return r14::ice_v::melting_temperature_p (p);
        };
            auto const
        ice_vi_t = [] (double p)
        {
            return r14::ice_vi::melting_temperature_p (p);
        };
            auto const
        ice_vii_t = [] (double p)
        {
            return ice_vii::melting_temperature_p (p);
        };
            auto const
        check = [] (double pressure, auto const& expected)
        {
            INFO("p = ", pressure);
            CHECK(melting_temperature_p (pressure) == expected (pressure));
        };
            auto const
        above = [] (double pressure)
        {
            return std::nextafter (pressure, 2 * pressure);
        };
        check (611.657, ice_ih_t);
        check (138.268e6, ice_ih_t);
        check (208.566e6, ice_ih_t);
        check (above (208.566e6), ice_iii_t);
        check (268.685e6, ice_iii_t);
        check (350.1e6, ice_iii_t);
        check (above (350.1e6), ice_v_t);
        check (479.640e6, ice_v_t);
        check (632.4e6, ice_v_t);
        check (above (632.4e6), ice_vi_t);
        check (1356.76e6, ice_vi_t);
        check (2216e6, ice_vi_t);
        check (above (2216e6), ice_vii_t);
        check (6308.71e6, ice_vii_t);
    }
    SUBCASE("Melting temperature at the triple points")
    {
        // The equations of two ices meet at their triple point only within
        // their fits: the melting temperature jumps there by less than
        // 1e-4 K (measured: 7.7e-5 K at worst, at 2216 MPa).
        for (auto pressure: { 208.566e6, 350.1e6, 632.4e6, 2216e6 })
        {
            INFO("p = ", pressure);
            CHECK(
                   std::abs (
                        melting_temperature_p (
                            std::nextafter (pressure, 2 * pressure)
                        )
                      - melting_temperature_p (pressure)
                   )
                <= 1e-4
            );
        }
    }
    SUBCASE("Melting temperature: optional arguments")
    {
        // Where the temperature is found by Newton's method (ices Ih and
        // VII), the optional arguments are passed on; where it has a closed
        // form (ices III, V and VI), they are unused, and the info notes a
        // convergence without evaluation.
            auto const
        guess = 255.;
            auto const
        options = r14_optional_arguments_test::options_t {
            .converged = [] (auto const&...) { return true; }
        };
        for (auto pressure: { 138.268e6, 6308.71e6 })
        {
            INFO("p = ", pressure);
                auto const
            expected = pressure < 208.566e6
                ? ice_ih::melting_temperature_p (
                      pressure
                    , guess
                    , options
                    , info::evaluations
                  )
                : ice_vii::melting_temperature_p (
                      pressure
                    , guess
                    , options
                    , info::evaluations
                  )
            ;
                auto const
            found = melting_temperature_p (
                  pressure
                , guess
                , options
                , info::evaluations
            );
            CHECK(found.first == expected.first);
            CHECK(
                   found.second.evaluation_count
                == expected.second.evaluation_count
            );
        }
        for (auto pressure: { 268.685e6, 479.640e6, 1356.76e6 })
        {
            INFO("p = ", pressure);
                auto const
            [found, found_info] = melting_temperature_p (
                  pressure
                , guess
                , options
                , info::evaluations
            );
            CHECK(found == melting_temperature_p (pressure));
            CHECK(found_info.converged);
            CHECK(found_info.evaluation_count == 0);
        }
    }
}
TEST_CASE("r14_inverse.hpp: no convergence")
{
    // In one iteration, the methods can't converge: each function says so.
    check_no_convergence ([] (auto const&... info)
    {
        return ice_ih::melting_temperature_p (100e6, one_iteration, info...);
    });
    check_no_convergence ([] (auto const&... info)
    {
        return ice_ih::sublimation_temperature_p (100., one_iteration, info...);
    });
    check_no_convergence ([] (auto const&... info)
    {
        return ice_vii::melting_temperature_p (5e9, one_iteration, info...);
    });
    check_no_convergence ([] (auto const&... info)
    {
        return melting_temperature_p (100e6, one_iteration, info...);
    });
    check_no_convergence ([] (auto const&... info)
    {
        return sublimation_temperature_p (100., one_iteration, info...);
    });
}
