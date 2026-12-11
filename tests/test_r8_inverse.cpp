#include <doctest/doctest.h>
#include "test_tools.hpp"
#include "no_convergence.hpp"
#include "data_for_the_tests.hpp"
#include <type_traits>
#include <calculisto/iapws/r8_inverse.hpp>
    using namespace calculisto::thermodynamics::h2o::iapws;
    using namespace calculisto::thermodynamics::h2o::iapws::r8_inverse;

// The common interface of the functions that find roots: after their
// arguments, a guess, the options and the info, each of which may be omitted,
// in that order (detail/root_finding.hpp).
    namespace
r8_optional_arguments_test
{
        namespace
    root_finding = calculisto::root_finding;
        using
    d = double;
        using
    options_t = root_finding::newton_options_t <double, double, double>;
        using
    evaluations_tag_t = decltype (info::evaluations);

        template <class... Arguments>
        concept
    relative_permittivity_pt_accepts = requires (
        Arguments const&... arguments
    ){
        relative_permittivity_pt (arguments...);
    };
        template <class... Arguments>
        concept
    relative_permittivity_tp_accepts = requires (
        Arguments const&... arguments
    ){
        relative_permittivity_tp (arguments...);
    };
        template <class... Arguments>
        concept
    d2_at_pressure_pt_accepts = requires (Arguments const&... arguments)
    {
        d2_relative_permittivity_d_temperature2_at_pressure_pt (arguments...);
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
CALCULISTO_IAPWS_TEST_FORMS(relative_permittivity_pt_accepts)
CALCULISTO_IAPWS_TEST_FORMS(relative_permittivity_tp_accepts)
CALCULISTO_IAPWS_TEST_FORMS(d2_at_pressure_pt_accepts)
#undef CALCULISTO_IAPWS_TEST_FORMS

// Each function can still be named with the types of its arguments, the
// optional ones omitted, e.g. to be passed to central_finite_difference.
    static_assert (
        std::is_pointer_v <decltype (&relative_permittivity_pt <d, d>)>
    );
    static_assert (
        std::is_pointer_v <decltype (&relative_permittivity_tp <d, d>)>
    );
} // namespace r8_optional_arguments_test

// The functions that find a root throw where the method doesn't converge:
// they aren't noexcept. The initial guesses have no precondition.
    namespace
r8_inverse_noexcept_test
{
        using
    d = double;
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                 \
    static_assert (not noexcept (NAME##_pt (d {}, d {})));                   \
    static_assert (not noexcept (NAME##_tp (d {}, d {})));
CALCULISTO_IAPWS_TEST_FUNCTION(
    d2_relative_permittivity_d_density2_at_temperature
)
CALCULISTO_IAPWS_TEST_FUNCTION(
    d2_relative_permittivity_d_temperature2_at_density
)
CALCULISTO_IAPWS_TEST_FUNCTION(
    d2_relative_permittivity_d_temperature2_at_pressure
)
CALCULISTO_IAPWS_TEST_FUNCTION(d_relative_permittivity_d_density_at_temperature)
CALCULISTO_IAPWS_TEST_FUNCTION(
    d_relative_permittivity_d_density_at_temperature_d_temperature_at_density
)
CALCULISTO_IAPWS_TEST_FUNCTION(
    d_relative_permittivity_d_pressure_at_temperature
)
CALCULISTO_IAPWS_TEST_FUNCTION(d_relative_permittivity_d_temperature_at_density)
CALCULISTO_IAPWS_TEST_FUNCTION(
    d_relative_permittivity_d_temperature_at_pressure
)
CALCULISTO_IAPWS_TEST_FUNCTION(relative_permittivity)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
} // namespace r8_inverse_noexcept_test

TEST_CASE("r8_inverse.hpp")
{
    SUBCASE("Table 4 of R8-97")
    {
        // The dielectric constant of the values for program verification of
        // R8-97, at (p, T), within half a unit of its last digit (measured:
        // 0.97 half unit at worst).
            struct
        row_t
        {
                double
            pressure, temperature;
                printed_t
            relative_permittivity;
        };
            row_t const
        table_4[] {
              { 0.101325e6, 240., { 104.34982, 8 } }
            , { 0.101325e6, 300., {  77.74735, 7 } }
            , {   10e6    , 300., {  78.11269, 7 } }
            , { 1000e6    , 300., { 103.69632, 8 } }
            , {   10e6    , 650., {   1.26715, 6 } }
            , {  100e6    , 650., {  17.71733, 7 } }
            , {  500e6    , 650., {  26.62132, 7 } }
            , {   10e6    , 870., {   1.12721, 6 } }
            , {  100e6    , 870., {   4.98281, 6 } }
            , {  500e6    , 870., {  15.09746, 7 } }
        };
        for (auto const& row: table_4)
        {
            INFO("p = ", row.pressure, ", T = ", row.temperature);
            CHECK(within_half_unit (
                  relative_permittivity_pt (row.pressure, row.temperature)
                , row.relative_permittivity.value
                , row.relative_permittivity.digits
            ));
            CHECK(within_half_unit (
                  relative_permittivity_tp (row.temperature, row.pressure)
                , row.relative_permittivity.value
                , row.relative_permittivity.digits
            ));
        }
    }
    SUBCASE("Every function")
    {
        // Each function at (p, T) is R8's at R6's density, bit for bit.
        for (auto const& [pressure, temperature]: {
              std::pair { 0.101325e6, 240. }
            , std::pair { 10e6, 300. }
            , std::pair { 1000e6, 300. }
            , std::pair { 10e6, 650. }
            , std::pair { 500e6, 870. }
        })
        {
                auto const
            density = r6_inverse::density_pt (pressure, temperature);
            INFO("p = ", pressure, ", T = ", temperature);
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                  \
            CHECK(                                                           \
                   NAME##_pt (pressure, temperature)                         \
                == r8::NAME##_dt (density, temperature)                      \
            );                                                               \
            CHECK(                                                           \
                   NAME##_tp (temperature, pressure)                         \
                == r8::NAME##_dt (density, temperature)                      \
            );
            CALCULISTO_IAPWS_TEST_FUNCTION(relative_permittivity)
            CALCULISTO_IAPWS_TEST_FUNCTION(
                d_relative_permittivity_d_density_at_temperature
            )
            CALCULISTO_IAPWS_TEST_FUNCTION(
                d2_relative_permittivity_d_density2_at_temperature
            )
            CALCULISTO_IAPWS_TEST_FUNCTION(
                d_relative_permittivity_d_temperature_at_density
            )
            CALCULISTO_IAPWS_TEST_FUNCTION(
                d2_relative_permittivity_d_temperature2_at_density
            )
            CALCULISTO_IAPWS_TEST_FUNCTION(
                d_relative_permittivity_d_density_at_temperature_d_temperature_at_density
            )
            CALCULISTO_IAPWS_TEST_FUNCTION(
                d_relative_permittivity_d_pressure_at_temperature
            )
            CALCULISTO_IAPWS_TEST_FUNCTION(
                d_relative_permittivity_d_temperature_at_pressure
            )
            CALCULISTO_IAPWS_TEST_FUNCTION(
                d2_relative_permittivity_d_temperature2_at_pressure
            )
#undef CALCULISTO_IAPWS_TEST_FUNCTION
        }
    }
    SUBCASE("Optional arguments")
    {
        // Each form passes its guess, options and info to R6's density: its
        // result is R8's at the density found with the same optional
        // arguments, with the same info. The options given stop at the
        // first convergence test and the guess differs from the default
        // one, so that each changes the density.
            auto const
        pressure = 10e6;
            auto const
        temperature = 300.;
            auto const
        guess = 1.01 * r6_inverse::initial_density_pt (pressure, temperature);
            auto const
        options = r8_optional_arguments_test::options_t {
            .converged = [] (auto const&...) { return true; }
        };
        REQUIRE(
               r6_inverse::density_pt (pressure, temperature, guess)
            != r6_inverse::density_pt (pressure, temperature)
        );
        REQUIRE(
               r6_inverse::density_pt (pressure, temperature, options)
            != r6_inverse::density_pt (pressure, temperature)
        );
            auto const
        check_form = [&] (auto const&... optional)
        {
                auto const
            density = r6_inverse::density_pt (
                  pressure
                , temperature
                , optional...
            );
                auto const
            pt = relative_permittivity_pt (pressure, temperature, optional...);
                auto const
            tp = relative_permittivity_tp (temperature, pressure, optional...);
            if constexpr (std::is_floating_point_v <decltype (density)>)
            {
                    auto const
                expected = r8::relative_permittivity_dt (density, temperature);
                CHECK(pt == expected);
                CHECK(tp == expected);
            }
            else
            {
                    auto const
                expected
                    = r8::relative_permittivity_dt (density.first, temperature);
                CHECK(pt.first == expected);
                CHECK(tp.first == expected);
                CHECK(
                       pt.second.evaluation_count
                    == density.second.evaluation_count
                );
                CHECK(
                       tp.second.evaluation_count
                    == density.second.evaluation_count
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
TEST_CASE("r8_inverse.hpp: no convergence")
{
    // In one iteration, the methods can't converge: each function says so.
    check_no_convergence ([] (auto const&... info)
    {
        return relative_permittivity_pt (1e5, 300., one_iteration, info...);
    });
    check_no_convergence ([] (auto const&... info)
    {
        return relative_permittivity_tp (300., 1e5, one_iteration, info...);
    });
}
