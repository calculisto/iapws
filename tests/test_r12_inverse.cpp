#include <doctest/doctest.h>
#include "test_tools.hpp"
#include "no_convergence.hpp"
#include "data_for_the_tests.hpp"
#include <type_traits>
#include <utility>
#include <calculisto/iapws/r12_inverse.hpp>
    using namespace calculisto::thermodynamics::h2o::iapws;
    using namespace calculisto::thermodynamics::h2o::iapws::r12_inverse;

// The common interface of the functions that find roots: after their
// arguments, a guess, the options and the info, each of which may be omitted,
// in that order (detail/root_finding.hpp).
    namespace
r12_optional_arguments_test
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
    viscosity_pt_accepts = requires (Arguments const&... arguments)
    {
        viscosity_pt (arguments...);
    };
        template <class... Arguments>
        concept
    viscosity_tp_accepts = requires (Arguments const&... arguments)
    {
        viscosity_tp (arguments...);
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
CALCULISTO_IAPWS_TEST_FORMS(viscosity_pt_accepts)
CALCULISTO_IAPWS_TEST_FORMS(viscosity_tp_accepts)
#undef CALCULISTO_IAPWS_TEST_FORMS

// Each function can still be named with the types of its arguments, the
// optional ones omitted, e.g. to be passed to central_finite_difference.
    static_assert (std::is_pointer_v <decltype (&viscosity_pt <d, d>)>);
    static_assert (std::is_pointer_v <decltype (&viscosity_tp <d, d>)>);
} // namespace r12_optional_arguments_test

// The functions that find a root throw where the method doesn't converge:
// they aren't noexcept. The initial guesses have no precondition.
    namespace
r12_inverse_noexcept_test
{
        using
    d = double;
    static_assert (not noexcept (viscosity_pt (d {}, d {})));
    static_assert (not noexcept (viscosity_tp (d {}, d {})));
} // namespace r12_inverse_noexcept_test

TEST_CASE("r12_inverse.hpp")
{
    SUBCASE("Tables 4 and 5 of R12-08")
    {
        // The viscosity (uPa s) at the pressure that R6 gives at the
        // (T, rho) of the tables, within half a unit of its last digit
        // (measured: 0.97 half unit at worst, as at (T, rho): the density
        // found is within 1.5e-13 of the table's).
            struct
        row_t
        {
                double
            temperature, density;
                printed_t
            viscosity;
        };
            row_t const
        tables_4_and_5[] {
              {  298.15,  998., {  889.735100, 9 } }
            , {  298.15, 1200., { 1437.649467, 10 } }
            , {  373.15, 1000., {  307.883622, 9 } }
            , {  433.15,    1., {   14.538324, 8 } }
            , {  433.15, 1000., {  217.685358, 9 } }
            , {  873.15,    1., {   32.619287, 8 } }
            , {  873.15,  100., {   35.802262, 8 } }
            , {  873.15,  600., {   77.430195, 8 } }
            , { 1173.15,    1., {   44.217245, 8 } }
            , { 1173.15,  100., {   47.640433, 8 } }
            , { 1173.15,  400., {   64.154608, 8 } }
            , {  647.35,  122., {   25.520677, 8 } }
            , {  647.35,  222., {   31.337589, 8 } }
            , {  647.35,  272., {   36.228143, 8 } }
            , {  647.35,  322., {   42.961579, 8 } }
            , {  647.35,  372., {   45.688204, 8 } }
            , {  647.35,  422., {   49.436256, 8 } }
        };
        for (auto const& row: tables_4_and_5)
        {
                auto const
            pressure = r6::pressure_td (row.temperature, row.density);
            INFO("T = ", row.temperature, ", rho = ", row.density);
            CHECK(within_half_unit (
                  viscosity_pt (pressure, row.temperature) * 1e6
                , row.viscosity.value
                , row.viscosity.digits
            ));
            CHECK(within_half_unit (
                  viscosity_tp (row.temperature, pressure) * 1e6
                , row.viscosity.value
                , row.viscosity.digits
            ));
        }
    }
    SUBCASE("At the density of R6")
    {
        // The viscosity at (p, T) is R12's at R6's density, bit for bit.
        for (auto const& [pressure, temperature]: {
              std::pair { 0.101325e6, 300. }
            , std::pair { 22.064e6, 647.35 }
            , std::pair { 1000e6, 373.15 }
            , std::pair { 10e6, 1173.15 }
        })
        {
                auto const
            density = r6_inverse::density_pt (pressure, temperature);
            INFO("p = ", pressure, ", T = ", temperature);
            CHECK(
                   viscosity_pt (pressure, temperature)
                == r12::viscosity_dt (density, temperature)
            );
            CHECK(
                   viscosity_tp (temperature, pressure)
                == r12::viscosity_dt (density, temperature)
            );
        }
    }
    SUBCASE("Optional arguments")
    {
        // Each form passes its guess, options and info to R6's density: its
        // result is R12's at the density found with the same optional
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
        options = r12_optional_arguments_test::options_t {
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
            pt = viscosity_pt (pressure, temperature, optional...);
                auto const
            tp = viscosity_tp (temperature, pressure, optional...);
            if constexpr (std::is_floating_point_v <decltype (density)>)
            {
                    auto const
                expected = r12::viscosity_dt (density, temperature);
                CHECK(pt == expected);
                CHECK(tp == expected);
            }
            else
            {
                    auto const
                expected = r12::viscosity_dt (density.first, temperature);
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
TEST_CASE("r12_inverse.hpp: no convergence")
{
    // In one iteration, the methods can't converge: each function says so.
    check_no_convergence ([] (auto const&... info)
    {
        return viscosity_pt (1e5, 300., one_iteration, info...);
    });
    check_no_convergence ([] (auto const&... info)
    {
        return viscosity_tp (300., 1e5, one_iteration, info...);
    });
}
