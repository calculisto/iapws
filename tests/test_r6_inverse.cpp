#include <doctest/doctest.h>
#include "test_tools.hpp"
#include "no_convergence.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <tuple>
#include <type_traits>
#include <utility>
#include <calculisto/iapws/r6_inverse.hpp>
    using namespace calculisto::thermodynamics::h2o::iapws::r6_inverse;
#include "data_for_the_tests.hpp"
    using namespace calculisto::thermodynamics::h2o::iapws::r6;
#include <calculisto/finite_difference/finite_difference.hpp>
    using calculisto::finite_difference::central_finite_difference;

// Each function computes in the type of its arguments, at least double:
// long double if one of them is a long double.
    namespace
r6_inverse_argument_types_test
{
        using
    d = double;
        using
    ld = long double;
#define CALCULISTO_IAPWS_TEST_TYPES(NAME, A, B)                              \
    static_assert (std::is_same_v <decltype (NAME##_##A##B (d {}, d {})), d>); \
    static_assert (                                                          \
        std::is_same_v <decltype (NAME##_##A##B (ld {}, ld {})), ld>         \
    );                                                                       \
    static_assert (                                                          \
        std::is_same_v <decltype (NAME##_##A##B (d {}, ld {})), ld>          \
    );                                                                       \
    static_assert (                                                          \
        std::is_same_v <decltype (NAME##_##A##B (ld {}, d {})), ld>          \
    );                                                                       \
    static_assert (std::is_same_v <decltype (NAME##_##A##B (0, 0)), d>);
CALCULISTO_IAPWS_TEST_TYPES(density, p, t)
CALCULISTO_IAPWS_TEST_TYPES(density, t, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy, t, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_entropy, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_entropy, t, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_enthalpy, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_enthalpy, t, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_isochoric_heat_capacity, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_isochoric_heat_capacity, t, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity, t, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy, t, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy, t, p)
CALCULISTO_IAPWS_TEST_TYPES(speed_of_sound, p, t)
CALCULISTO_IAPWS_TEST_TYPES(speed_of_sound, t, p)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_stress_coefficient, p, t)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_stress_coefficient, t, p)
CALCULISTO_IAPWS_TEST_TYPES(relative_pressure_coefficient, p, t)
CALCULISTO_IAPWS_TEST_TYPES(relative_pressure_coefficient, t, p)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient, p, t)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient, t, p)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility, p, t)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility, t, p)
CALCULISTO_IAPWS_TEST_TYPES(joule_thomson_coefficient, p, t)
CALCULISTO_IAPWS_TEST_TYPES(joule_thomson_coefficient, t, p)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_throttling_coefficient, p, t)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_throttling_coefficient, t, p)
CALCULISTO_IAPWS_TEST_TYPES(isentropic_temperature_pressure_coefficient, p, t)
CALCULISTO_IAPWS_TEST_TYPES(isentropic_temperature_pressure_coefficient, t, p)
CALCULISTO_IAPWS_TEST_TYPES(isentropic_compressibility, p, t)
CALCULISTO_IAPWS_TEST_TYPES(isentropic_compressibility, t, p)
CALCULISTO_IAPWS_TEST_TYPES(d_pressure_d_density_at_temperature, p, t)
CALCULISTO_IAPWS_TEST_TYPES(d_pressure_d_density_at_temperature, t, p)
CALCULISTO_IAPWS_TEST_TYPES(d_density_d_temperature_at_pressure, p, t)
CALCULISTO_IAPWS_TEST_TYPES(d_density_d_temperature_at_pressure, t, p)
CALCULISTO_IAPWS_TEST_TYPES(d2_density_d_temperature2_at_pressure, p, t)
CALCULISTO_IAPWS_TEST_TYPES(d2_density_d_temperature2_at_pressure, t, p)
CALCULISTO_IAPWS_TEST_TYPES(
      d_density_d_temperature_at_pressure_d_temperature_at_density
    , p
    , t
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_density_d_temperature_at_pressure_d_temperature_at_density
    , t
    , p
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_density_d_temperature_at_pressure_d_density_at_temperature
    , p
    , t
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_density_d_temperature_at_pressure_d_density_at_temperature
    , t
    , p
)
CALCULISTO_IAPWS_TEST_TYPES(temperature, p, d)
CALCULISTO_IAPWS_TEST_TYPES(temperature, d, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy, p, d)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy, d, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_entropy, p, d)
CALCULISTO_IAPWS_TEST_TYPES(massic_entropy, d, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_enthalpy, p, d)
CALCULISTO_IAPWS_TEST_TYPES(massic_enthalpy, d, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_isochoric_heat_capacity, p, d)
CALCULISTO_IAPWS_TEST_TYPES(massic_isochoric_heat_capacity, d, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity, p, d)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity, d, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy, p, d)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy, d, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy, p, d)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy, d, p)
CALCULISTO_IAPWS_TEST_TYPES(speed_of_sound, p, d)
CALCULISTO_IAPWS_TEST_TYPES(speed_of_sound, d, p)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_stress_coefficient, p, d)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_stress_coefficient, d, p)
CALCULISTO_IAPWS_TEST_TYPES(relative_pressure_coefficient, p, d)
CALCULISTO_IAPWS_TEST_TYPES(relative_pressure_coefficient, d, p)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient, p, d)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient, d, p)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility, p, d)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility, d, p)
CALCULISTO_IAPWS_TEST_TYPES(joule_thomson_coefficient, p, d)
CALCULISTO_IAPWS_TEST_TYPES(joule_thomson_coefficient, d, p)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_throttling_coefficient, p, d)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_throttling_coefficient, d, p)
CALCULISTO_IAPWS_TEST_TYPES(isentropic_temperature_pressure_coefficient, p, d)
CALCULISTO_IAPWS_TEST_TYPES(isentropic_temperature_pressure_coefficient, d, p)
CALCULISTO_IAPWS_TEST_TYPES(isentropic_compressibility, p, d)
CALCULISTO_IAPWS_TEST_TYPES(isentropic_compressibility, d, p)
CALCULISTO_IAPWS_TEST_TYPES(d_pressure_d_density_at_temperature, p, d)
CALCULISTO_IAPWS_TEST_TYPES(d_pressure_d_density_at_temperature, d, p)
CALCULISTO_IAPWS_TEST_TYPES(d_density_d_temperature_at_pressure, p, d)
CALCULISTO_IAPWS_TEST_TYPES(d_density_d_temperature_at_pressure, d, p)
CALCULISTO_IAPWS_TEST_TYPES(d2_density_d_temperature2_at_pressure, p, d)
CALCULISTO_IAPWS_TEST_TYPES(d2_density_d_temperature2_at_pressure, d, p)
CALCULISTO_IAPWS_TEST_TYPES(
      d_density_d_temperature_at_pressure_d_temperature_at_density
    , p
    , d
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_density_d_temperature_at_pressure_d_temperature_at_density
    , d
    , p
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_density_d_temperature_at_pressure_d_density_at_temperature
    , p
    , d
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_density_d_temperature_at_pressure_d_density_at_temperature
    , d
    , p
)
#undef CALCULISTO_IAPWS_TEST_TYPES
// The saturation functions give the pressure or the temperature, and the
// densities of the liquid and of the vapour.
#define CALCULISTO_IAPWS_TEST_TYPES(NAME)                                    \
    static_assert (std::is_same_v <                                          \
          decltype (NAME (d {}))                                             \
        , std::tuple <d, d, d>                                               \
    >);                                                                      \
    static_assert (std::is_same_v <                                          \
          decltype (NAME (ld {}))                                            \
        , std::tuple <ld, ld, ld>                                            \
    >);
CALCULISTO_IAPWS_TEST_TYPES(saturation_pressure_t)
CALCULISTO_IAPWS_TEST_TYPES(saturation_temperature_p)
#undef CALCULISTO_IAPWS_TEST_TYPES
} // namespace r6_inverse_argument_types_test

// The common interface of the functions that find roots: after their
// arguments, a guess, the options and the info, each of which may be omitted,
// in that order (detail/root_finding.hpp).
    namespace
optional_arguments_test
{
        using namespace calculisto::thermodynamics::h2o::iapws;
        using namespace calculisto::thermodynamics::h2o::iapws::r6_inverse;
        namespace
    root_finding = calculisto::root_finding;
        using
    d = double;
        using
    options_t = root_finding::newton_options_t <double, double, double>;
        using
    saturation_options_t
        = root_finding::multidimensional_newton_options_t <3, double>;
        using
    evaluations_tag_t = decltype (info::evaluations);

        template <class... Arguments>
        concept
    density_pt_accepts = requires (Arguments const&... arguments)
    {
        density_pt (arguments...);
    };
        template <class... Arguments>
        concept
    density_tp_accepts = requires (Arguments const&... arguments)
    {
        density_tp (arguments...);
    };
        template <class... Arguments>
        concept
    massic_entropy_pt_accepts = requires (Arguments const&... arguments)
    {
        massic_entropy_pt (arguments...);
    };
        template <class... Arguments>
        concept
    temperature_pd_accepts = requires (Arguments const&... arguments)
    {
        temperature_pd (arguments...);
    };
        template <class... Arguments>
        concept
    massic_entropy_pd_accepts = requires (Arguments const&... arguments)
    {
        massic_entropy_pd (arguments...);
    };
        template <class... Arguments>
        concept
    saturation_pressure_t_accepts = requires (Arguments const&... arguments)
    {
        saturation_pressure_t (arguments...);
    };
        template <class... Arguments>
        concept
    saturation_temperature_p_accepts = requires (
        Arguments const&... arguments
    ){
        saturation_temperature_p (arguments...);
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
    static_assert (not ACCEPTS <d, d, saturation_options_t>);                \
    static_assert (                                                          \
        not ACCEPTS <d, d, d, options_t, evaluations_tag_t, evaluations_tag_t> \
    );
CALCULISTO_IAPWS_TEST_FORMS(density_pt_accepts)
CALCULISTO_IAPWS_TEST_FORMS(density_tp_accepts)
CALCULISTO_IAPWS_TEST_FORMS(massic_entropy_pt_accepts)
CALCULISTO_IAPWS_TEST_FORMS(temperature_pd_accepts)
CALCULISTO_IAPWS_TEST_FORMS(massic_entropy_pd_accepts)
#undef CALCULISTO_IAPWS_TEST_FORMS

#define CALCULISTO_IAPWS_TEST_FORMS(ACCEPTS)                                 \
    static_assert (ACCEPTS <d>);                                             \
    static_assert (ACCEPTS <d, d, d, d>);                                    \
    static_assert (ACCEPTS <d, saturation_options_t>);                       \
    static_assert (ACCEPTS <d, evaluations_tag_t>);                          \
    static_assert (ACCEPTS <d, d, d, d, saturation_options_t>);              \
    static_assert (ACCEPTS <d, d, d, d, evaluations_tag_t>);                 \
    static_assert (ACCEPTS <d, saturation_options_t, evaluations_tag_t>);    \
    static_assert (                                                          \
        ACCEPTS <d, d, d, d, saturation_options_t, evaluations_tag_t>        \
    );                                                                       \
    static_assert (not ACCEPTS <d, int>);                                    \
    static_assert (not ACCEPTS <d, d>);                                      \
    static_assert (not ACCEPTS <d, d, d>);                                   \
    static_assert (not ACCEPTS <d, d, d, d, d>);                             \
    static_assert (not ACCEPTS <d, options_t>);                              \
    static_assert (                                                          \
        not ACCEPTS <d, evaluations_tag_t, saturation_options_t>             \
    );                                                                       \
    static_assert (not ACCEPTS <                                             \
        d, root_finding::multidimensional_newton_options_t <2, double>       \
    >);
CALCULISTO_IAPWS_TEST_FORMS(saturation_pressure_t_accepts)
CALCULISTO_IAPWS_TEST_FORMS(saturation_temperature_p_accepts)
#undef CALCULISTO_IAPWS_TEST_FORMS

// Each function can still be named with the types of its arguments, the
// optional ones omitted, e.g. to be passed to central_finite_difference.
    static_assert (std::is_pointer_v <decltype (&density_pt <d, d>)>);
    static_assert (std::is_pointer_v <decltype (&density_tp <d, d>)>);
    static_assert (std::is_pointer_v <decltype (&massic_entropy_pt <d, d>)>);
    static_assert (std::is_pointer_v <decltype (&massic_entropy_tp <d, d>)>);
    static_assert (std::is_pointer_v <decltype (&temperature_pd <d, d>)>);
    static_assert (std::is_pointer_v <decltype (&temperature_dp <d, d>)>);
    static_assert (std::is_pointer_v <decltype (&massic_entropy_pd <d, d>)>);
    static_assert (std::is_pointer_v <decltype (&massic_entropy_dp <d, d>)>);
    static_assert (std::is_pointer_v <decltype (&saturation_pressure_t <d>)>);
    static_assert (
        std::is_pointer_v <decltype (&saturation_temperature_p <d>)>
    );
} // namespace optional_arguments_test

// The functions that find a root throw where the method doesn't converge:
// they aren't noexcept. The initial guesses have no precondition.
    namespace
r6_inverse_noexcept_test
{
        using
    d = double;
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                 \
    static_assert (not noexcept (NAME##_dp (d {}, d {})));                   \
    static_assert (not noexcept (NAME##_pd (d {}, d {})));                   \
    static_assert (not noexcept (NAME##_pt (d {}, d {})));                   \
    static_assert (not noexcept (NAME##_tp (d {}, d {})));
CALCULISTO_IAPWS_TEST_FUNCTION(d2_density_d_temperature2_at_pressure)
CALCULISTO_IAPWS_TEST_FUNCTION(d_density_d_temperature_at_pressure)
CALCULISTO_IAPWS_TEST_FUNCTION(
    d_density_d_temperature_at_pressure_d_density_at_temperature
)
CALCULISTO_IAPWS_TEST_FUNCTION(
    d_density_d_temperature_at_pressure_d_temperature_at_density
)
CALCULISTO_IAPWS_TEST_FUNCTION(d_pressure_d_density_at_temperature)
CALCULISTO_IAPWS_TEST_FUNCTION(isentropic_compressibility)
CALCULISTO_IAPWS_TEST_FUNCTION(isentropic_temperature_pressure_coefficient)
CALCULISTO_IAPWS_TEST_FUNCTION(isobaric_cubic_expansion_coefficient)
CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_compressibility)
CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_stress_coefficient)
CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_throttling_coefficient)
CALCULISTO_IAPWS_TEST_FUNCTION(joule_thomson_coefficient)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_enthalpy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_entropy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_gibbs_free_energy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_helmholtz_free_energy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_internal_energy)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_isobaric_heat_capacity)
CALCULISTO_IAPWS_TEST_FUNCTION(massic_isochoric_heat_capacity)
CALCULISTO_IAPWS_TEST_FUNCTION(relative_pressure_coefficient)
CALCULISTO_IAPWS_TEST_FUNCTION(speed_of_sound)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
    static_assert (noexcept (initial_density_pt (d {}, d {})));
    static_assert (noexcept (initial_temperature_pd (d {}, d {})));
    static_assert (not noexcept (density_pt (d {}, d {})));
    static_assert (not noexcept (density_tp (d {}, d {})));
    static_assert (not noexcept (saturation_pressure_t (d {})));
    static_assert (not noexcept (saturation_temperature_p (d {})));
    static_assert (not noexcept (temperature_dp (d {}, d {})));
    static_assert (not noexcept (temperature_pd (d {}, d {})));
} // namespace r6_inverse_noexcept_test

TEST_CASE("r6_inverse.hpp")
{
        using namespace calculisto::thermodynamics::h2o::iapws;
    // The inversions at the states of Table 7 of R6-95(2018), with their
    // exact pressures (r6::pressure_dt; the pressures of the table are
    // rounded to 9 digits, which the inversion in the liquid amplifies),
    // against r6: within 1e-11 relative (measured: 6.3e-13 for the density,
    // 3.7e-14 for the temperature, 2.8e-12 for the properties, at 647 K).
        auto const
    close = [] (double value, double expected)
    {
        return within_relative (value, expected, 1e-11);
    };
    for (auto const& e: r6::detail::table_7)
    {
        INFO("D = ", e.D, ", T = ", e.T);
            auto const
        pressure = r6::pressure_dt (e.D, e.T);
            auto const
        guess = 1.01 * initial_density_pt (pressure, e.T);

        // Density, without and with an initial guess and info.
        CHECK(close (density_pt (pressure, e.T), e.D));
        CHECK(close (density_tp (e.T, pressure), e.D));
        CHECK(close (density_pt (pressure, e.T, guess), e.D));
        CHECK(close (density_tp (e.T, pressure, guess), e.D));
        CHECK(close (
              density_pt (pressure, e.T, guess, info::evaluations).first
            , e.D
        ));
        CHECK(close (
              density_tp (e.T, pressure, guess, info::evaluations).first
            , e.D
        ));

        // Temperature
        CHECK(close (temperature_pd (pressure, e.D), e.T));
        CHECK(close (temperature_dp (e.D, pressure), e.T));

        // Properties, in each form.
            auto const
        isochoric_heat_capacity
            = r6::massic_isochoric_heat_capacity_dt (e.D, e.T);
        CHECK(close (
              massic_isochoric_heat_capacity_pt (pressure, e.T)
            , isochoric_heat_capacity
        ));
        CHECK(close (
              massic_isochoric_heat_capacity_tp (e.T, pressure, guess)
            , isochoric_heat_capacity
        ));
        CHECK(close (
              massic_isochoric_heat_capacity_pt (
                 pressure
               , e.T
               , guess
               , info::evaluations
              ).first
            , isochoric_heat_capacity
        ));
            auto const
        speed = r6::speed_of_sound_dt (e.D, e.T);
        CHECK(close (speed_of_sound_tp (e.T, pressure), speed));
        CHECK(close (speed_of_sound_pt (pressure, e.T, guess), speed));
        CHECK(close (
              speed_of_sound_tp (e.T, pressure, guess, info::evaluations).first
            , speed
        ));
            auto const
        entropy = r6::massic_entropy_dt (e.D, e.T);
        CHECK(close (massic_entropy_pt (pressure, e.T), entropy));
        CHECK(close (massic_entropy_tp (e.T, pressure, guess), entropy));
        CHECK(close (
              massic_entropy_pt (pressure, e.T, guess, info::evaluations).first
            , entropy
        ));
        CHECK(close (
              massic_helmholtz_free_energy_pt (pressure, e.T)
            , r6::massic_helmholtz_free_energy_dt (e.D, e.T)
        ));
    }
    {
            auto const
        [ r, i ] = density_tp (300.0,  0.992418352e-1 * 1e6, info::convergence);
        CHECK(i.convergence.size () > 1);
    }
    SUBCASE("Properties at given pressure and temperature")
    {
        // The properties of the forms _pt and _tp, without and with an
        // initial guess and info, against those of r6 at the states of
        // Table 7 with their exact pressures: within 1e-10 relative
        // (measured: 6.3e-11, for d2 rho/dT2 at p near the critical point;
        // 5.4e-11 for alpha_p and beta_p of the liquid at 1 bar, which
        // divide by the pressure).
        for (auto const& e: r6::detail::table_7)
        {
            INFO("D = ", e.D, ", T = ", e.T);
                auto const
            pressure = r6::pressure_dt (e.D, e.T);
                auto const
            check = [] (
                  auto const& expected
                , auto const& pt
                , auto const& tp
                , auto const& pt_info
                , auto const& tp_guess
            ){
                CHECK(within_relative (pt, expected, 1e-10));
                CHECK(within_relative (tp, expected, 1e-10));
                CHECK(within_relative (pt_info.first, expected, 1e-10));
                CHECK(within_relative (tp_guess, expected, 1e-10));
            };
                auto const
            guess = 1.001 * e.D;
            #define CHECK_PROPERTY(NAME)                                     \
                INFO(#NAME);                                                 \
                check (                                                      \
                      r6::NAME##_dt (e.D, e.T)                               \
                    , NAME##_pt (pressure, e.T)                              \
                    , NAME##_tp (e.T, pressure)                              \
                    , NAME##_pt (pressure, e.T, info::evaluations)           \
                    , NAME##_tp (e.T, pressure, guess, info::none)           \
                );
            CHECK_PROPERTY(massic_internal_energy)
            CHECK_PROPERTY(massic_entropy)
            CHECK_PROPERTY(massic_enthalpy)
            CHECK_PROPERTY(massic_isochoric_heat_capacity)
            CHECK_PROPERTY(massic_isobaric_heat_capacity)
            CHECK_PROPERTY(massic_gibbs_free_energy)
            CHECK_PROPERTY(massic_helmholtz_free_energy)
            CHECK_PROPERTY(speed_of_sound)
            CHECK_PROPERTY(isothermal_stress_coefficient)
            CHECK_PROPERTY(relative_pressure_coefficient)
            CHECK_PROPERTY(isobaric_cubic_expansion_coefficient)
            CHECK_PROPERTY(isothermal_compressibility)
            CHECK_PROPERTY(joule_thomson_coefficient)
            CHECK_PROPERTY(isothermal_throttling_coefficient)
            CHECK_PROPERTY(isentropic_temperature_pressure_coefficient)
            CHECK_PROPERTY(isentropic_compressibility)
            CHECK_PROPERTY(d_pressure_d_density_at_temperature)
            CHECK_PROPERTY(d_density_d_temperature_at_pressure)
            CHECK_PROPERTY(d2_density_d_temperature2_at_pressure)
            CHECK_PROPERTY(
                d_density_d_temperature_at_pressure_d_temperature_at_density
            )
            CHECK_PROPERTY(
                d_density_d_temperature_at_pressure_d_density_at_temperature
            )
            #undef CHECK_PROPERTY
        }
    }
    SUBCASE("Properties at given pressure and density")
    {
        // The properties of the forms _pd and _dp, without and with an
        // initial guess and info, against those of r6 at the states of
        // Table 7 (within 1.4e-10 relative: the temperature at given
        // pressure and density of the liquid is ill-conditioned).
        for (auto const& e: r6::detail::table_7)
        {
            INFO("D = ", e.D, ", T = ", e.T);
                auto const
            pressure = r6::pressure_dt (e.D, e.T);
                auto const
            check = [] (
                  auto const& expected
                , auto const& pd
                , auto const& dp
                , auto const& pd_info
                , auto const& dp_guess
            ){
                CHECK(within_relative (pd, expected, 1e-9));
                CHECK(within_relative (dp, expected, 1e-9));
                CHECK(within_relative (pd_info.first, expected, 1e-9));
                CHECK(within_relative (dp_guess, expected, 1e-9));
            };
                auto const
            guess = 1.01 * e.T;
            #define CHECK_PROPERTY(NAME)                                     \
                INFO(#NAME);                                                 \
                check (                                                      \
                      r6::NAME##_dt (e.D, e.T)                               \
                    , NAME##_pd (pressure, e.D)                              \
                    , NAME##_dp (e.D, pressure)                              \
                    , NAME##_pd (pressure, e.D, info::evaluations)           \
                    , NAME##_dp (e.D, pressure, guess, info::none)           \
                );
            CHECK_PROPERTY(massic_internal_energy)
            CHECK_PROPERTY(massic_entropy)
            CHECK_PROPERTY(massic_enthalpy)
            CHECK_PROPERTY(massic_isochoric_heat_capacity)
            CHECK_PROPERTY(massic_isobaric_heat_capacity)
            CHECK_PROPERTY(massic_gibbs_free_energy)
            CHECK_PROPERTY(massic_helmholtz_free_energy)
            CHECK_PROPERTY(speed_of_sound)
            CHECK_PROPERTY(isothermal_stress_coefficient)
            CHECK_PROPERTY(relative_pressure_coefficient)
            CHECK_PROPERTY(isobaric_cubic_expansion_coefficient)
            CHECK_PROPERTY(isothermal_compressibility)
            CHECK_PROPERTY(joule_thomson_coefficient)
            CHECK_PROPERTY(isothermal_throttling_coefficient)
            CHECK_PROPERTY(isentropic_temperature_pressure_coefficient)
            CHECK_PROPERTY(isentropic_compressibility)
            CHECK_PROPERTY(d_pressure_d_density_at_temperature)
            CHECK_PROPERTY(d_density_d_temperature_at_pressure)
            CHECK_PROPERTY(d2_density_d_temperature2_at_pressure)
            CHECK_PROPERTY(
                d_density_d_temperature_at_pressure_d_temperature_at_density
            )
            CHECK_PROPERTY(
                d_density_d_temperature_at_pressure_d_density_at_temperature
            )
            #undef CHECK_PROPERTY
        }
    }
    SUBCASE("Saturation")
    {
            using namespace r6::detail;
        // Table 13.1 of Wagner and Pruß (2002), whose values have 3 to 6
        // significant digits: within the largest rounding of each column
        // (pressure 7.7e-4, liquid density 1.4e-5, vapour density 9.7e-4
        // relative; measured: 5.6e-4, 9.9e-6, 7.3e-4).
        for (auto i = 0u; i < table_13_1_liquid.size (); ++i)
        {
                auto const
            temperature = table_13_1_liquid.at (i).T;
            INFO("Temperature = ", temperature);
                auto const
            [ pressure, density_liquid, density_gas ]
                = saturation_pressure_t (temperature);
            CHECK(within_relative (
                  pressure
                , table_13_1_liquid[i].P * 1e6
                , 8e-4
            ));
            CHECK(within_relative (
                  density_liquid
                , table_13_1_liquid[i].D
                , 1.5e-5
            ));
            CHECK(within_relative (density_gas, table_13_1_gas.at (i).D, 1e-3));
        }
    }
    SUBCASE("Triple point")
    {
        // Eqs. (7) and (8) of R6-95(2018): the internal energy and the
        // entropy of the saturated liquid at the triple point are zero, and
        // its enthalpy is 0.611 782 J/kg (measured: u = -1.3e-8 J/kg,
        // s = -2.0e-11 J/(kg K), h = 0.611782 J/kg to 6 digits).
            auto const
        temperature = 273.16;
            auto const
        [ pressure, density_liquid, density_gas ]
            = saturation_pressure_t (temperature);
            auto const
        internal_energy
            = r6::massic_internal_energy_dt (density_liquid, temperature);
            auto const
        entropy = r6::massic_entropy_dt (density_liquid, temperature);
            auto const
        enthalpy = r6::massic_enthalpy_dt (density_liquid, temperature);
        CHECK(fabs (internal_energy) <= 1e-7);
        CHECK(fabs (entropy) <= 1e-9);
        CHECK(within_relative (enthalpy, 0.611782, 1e-6));
    }
    SUBCASE("Saturation temperature")
    {
        // Table 8 of R6-95(2018): the saturation pressure (here in Pa) and
        // densities at three temperatures, to 9 significant digits (their
        // rounding is at most 4.2e-9 relative).
            struct
        saturation_t
        {
                double
            temperature;
                double
            pressure;
                double
            density_liquid;
                double
            density_gas;
        };
            auto const
        table_8 = std::array <saturation_t, 3> {{
              { 275., 0.698451167e3, 0.999887406e3, 0.550664919e-2 }
            , { 450., 0.932203564e6, 0.890341250e3, 0.481200360e1 }
            , { 625., 0.169082693e8, 0.567090385e3, 0.118290280e3 }
        }};
        for (auto const& e: table_8)
        {
            INFO("T = ", e.temperature);
                auto const
            [ temperature, density_liquid, density_gas ]
                = saturation_temperature_p (e.pressure);
            CHECK(within_relative (temperature, e.temperature, 5e-9));
            CHECK(within_relative (density_liquid, e.density_liquid, 5e-9));
            CHECK(within_relative (density_gas, e.density_gas, 5e-9));
        }
        // The inverse of saturation_pressure_t, up to near the critical
        // point (within 1.2e-14 relative, measured on 2000 temperatures over
        // 273.16-647.09 K).
        for (auto const temperature: { 273.16, 300., 400., 500., 600., 647. })
        {
            INFO("T = ", temperature);
                auto const
            [ pressure, density_liquid, density_gas ]
                = saturation_pressure_t (temperature);
                auto const
            [ found, found_liquid, found_gas, info ]
                = saturation_temperature_p (pressure, info::evaluations);
            CHECK(info.converged);
            CHECK(within_relative (found, temperature, 1e-13));
        }
    }
    SUBCASE("Optional arguments")
    {
        // Each form of the functions finding roots (see the static
        // assertions above) against the complete form with the same guess
        // and options: the same result, bit for bit, and with info the same
        // first point evaluated. The guess omitted is the default one, the
        // options omitted the default ones. The options given stop at the
        // first convergence test, so that their result differs from that of
        // the default options; the guesses differ in their first point.
            namespace
        root_finding = calculisto::root_finding;
            auto const
        check_forms = [&] (
              auto const& solve
            , auto const& split
            , auto const& default_guess
            , auto const& guess
            , auto const& options
        ){
                using
            options_t = std::decay_t <decltype (options)>;
                auto const
            complete = [&] (auto const& initial_guess, auto const&... rest)
            {
                return std::apply (
                      [&] (auto const&... values)
                      {
                        return solve (values..., rest...);
                      }
                    , initial_guess
                );
            };
                auto const
            value = [&] (auto const& result) { return split (result).first; };
                auto const
            first_point = [&] (auto const& result)
            {
                return std::get <0> (
                    split (result).second.convergence.front ()
                );
            };
            // The complete forms, with each guess and options.
                auto const
            by_default
                = complete (default_guess, options_t {}, info::convergence);
                auto const
            by_guess = complete (guess, options_t {}, info::convergence);
                auto const
            by_options = complete (default_guess, options, info::convergence);
                auto const
            by_guess_options = complete (guess, options, info::convergence);
            REQUIRE(first_point (by_guess) != first_point (by_default));
            REQUIRE(value (by_options) != value (by_default));
            REQUIRE(value (by_guess_options) != value (by_guess));
            REQUIRE(value (by_guess_options) != value (by_options));

            // Without info
            CHECK(solve () == value (by_default));
            CHECK(complete (guess) == value (by_guess));
            CHECK(solve (options) == value (by_options));
            CHECK(complete (guess, options) == value (by_guess_options));

            // With info
                auto const
            check_info = [&] (auto const& result, auto const& expected)
            {
                CHECK(value (result) == value (expected));
                CHECK(first_point (result) == first_point (expected));
            };
            check_info (solve (info::convergence), by_default);
            check_info (complete (guess, info::convergence), by_guess);
            check_info (solve (options, info::convergence), by_options);
            check_info (
                  complete (guess, options, info::convergence)
                , by_guess_options
            );
        };
            auto const
        identity = [] (auto const& result) { return result; };
            auto const
        options = root_finding::newton_options_t <double, double, double> {
            .converged = [] (auto const&...) { return true; }
        };
            auto const
        density = 0.996556e3;
            auto const
        temperature = 300.;
            auto const
        pressure = r6::pressure_dt (density, temperature);
        {
            INFO("density_pt");
                auto const
            guess = initial_density_pt (pressure, temperature);
            check_forms (
                  [&] (auto const&... optional)
                  {
                    return density_pt (pressure, temperature, optional...);
                  }
                , identity
                , std::tuple { guess }
                , std::tuple { guess * 1.01 }
                , options
            );
        }
        {
            INFO("massic_entropy_pt");
                auto const
            guess = initial_density_pt (pressure, temperature);
            check_forms (
                  [&] (auto const&... optional)
                  {
                    return massic_entropy_pt (
                          pressure
                        , temperature
                        , optional...
                    );
                  }
                , identity
                , std::tuple { guess }
                , std::tuple { guess * 1.01 }
                , options
            );
        }
        {
            INFO("temperature_pd");
                auto const
            guess = initial_temperature_pd (pressure, density);
            check_forms (
                  [&] (auto const&... optional)
                  {
                    return temperature_pd (pressure, density, optional...);
                  }
                , identity
                , std::tuple { guess }
                , std::tuple { temperature + 10 }
                , options
            );
        }
        {
            INFO("massic_entropy_pd");
                auto const
            guess = initial_temperature_pd (pressure, density);
            check_forms (
                  [&] (auto const&... optional)
                  {
                    return massic_entropy_pd (pressure, density, optional...);
                  }
                , identity
                , std::tuple { guess }
                , std::tuple { temperature + 10 }
                , options
            );
        }
            auto const
        saturation_options
            = root_finding::multidimensional_newton_options_t <3, double> {
                .converged = [] (auto const&...) { return true; }
            };
            auto const
        split_saturation = [] (auto const& result)
        {
                auto const&
            [ first, second, third, info ] = result;
            return std::pair { std::tuple { first, second, third }, info };
        };
        {
            INFO("saturation_pressure_t");
                auto const
            saturation_pressure = r7::saturation_pressure_t (temperature);
                auto const
            guess = std::tuple {
                  saturation_pressure
                , r7::r1::density_pt (saturation_pressure, temperature)
                , r7::r2::density_pt (saturation_pressure, temperature)
            };
            check_forms (
                  [&] (auto const&... optional)
                  {
                    return saturation_pressure_t (temperature, optional...);
                  }
                , split_saturation
                , guess
                , std::tuple {
                      std::get <0> (guess) * 1.01
                    , std::get <1> (guess) * 1.01
                    , std::get <2> (guess) * 1.01
                  }
                , saturation_options
            );
        }
        {
            INFO("saturation_temperature_p");
                auto const
            saturation_pressure = 0.1e6;
                auto const
            saturation_temperature
                = r7::saturation_temperature_p (saturation_pressure);
                auto const
            guess = std::tuple {
                  saturation_temperature
                , r7::r1::density_pt (
                      saturation_pressure
                    , saturation_temperature
                  )
                , r7::r2::density_pt (
                      saturation_pressure
                    , saturation_temperature
                  )
            };
            check_forms (
                  [&] (auto const&... optional)
                  {
                    return saturation_temperature_p (
                          saturation_pressure
                        , optional...
                    );
                  }
                , split_saturation
                , guess
                , std::tuple {
                      std::get <0> (guess) * 1.01
                    , std::get <1> (guess) * 1.01
                    , std::get <2> (guess) * 1.01
                  }
                , saturation_options
            );
        }
    }
    SUBCASE("Saturation Jacobian matrices")
    {
        // Newton's method converges with a wrong Jacobian matrix too, only
        // more slowly: check the matrices of the saturation systems against
        // central finite differences of their functions, at saturation
        // states (measured: within 2.5e-8 of the largest entry of the row,
        // 7.8e-11 but for an entry that cancels to rounding noise).
        for (auto const temperature: { 300., 450., 600., 640. })
        {
            INFO("T = ", temperature);
                auto const
            [ pressure, density_liquid, density_gas ]
                = saturation_pressure_t (temperature);
                auto const
            tau = critical_temperature / temperature;
                auto const
            pi =
                  pressure
                / massic_gas_constant
                / temperature
                / critical_density
            ;
                auto const
            pi_per_tau = pi / tau;
                auto const
            delta_p = density_liquid / critical_density;
                auto const
            delta_pp = density_gas / critical_density;
            // The unknowns of the system at a given temperature, then of the
            // system at a given pressure.
            for (auto const at_pressure: { false, true })
            {
                INFO("at given pressure: ", at_pressure);
                    auto const
                x = std::array {
                      delta_p
                    , delta_pp
                    , at_pressure ? tau : pi
                };
                    auto const
                function = [&] (std::array <double, 3> const& y)
                {
                    return at_pressure
                        ? r6_inverse::detail::f_saturation_p (y, pi_per_tau)
                        : r6_inverse::detail::f_saturation (y, tau);
                };
                    auto const
                jacobian = at_pressure
                    ? r6_inverse::detail::j_saturation_p (x, pi_per_tau)
                    : r6_inverse::detail::j_saturation (x, tau);
                for (auto i = 0u; i < 3; ++i)
                {
                    // The errors relative to the largest entry of the row:
                    // some entries are differences of large terms, which
                    // nearly cancel.
                        auto const
                    scale = std::max ({
                          fabs (jacobian[i][0])
                        , fabs (jacobian[i][1])
                        , fabs (jacobian[i][2])
                    });
                    for (auto k = 0u; k < 3; ++k)
                    {
                        INFO("row ", i, ", column ", k);
                            auto const
                        component = [&] (double const& value)
                        {
                                auto
                            y = x;
                            y[k] = value;
                            return function (y)[i];
                        };
                            auto const
                        finite_difference = central_finite_difference <
                              0
                            , 1
                            , 4
                        > (component, 1e-4 * x[k], x[k]);
                        CHECK(
                               fabs (jacobian[i][k] - finite_difference)
                            <= 1e-6 * scale
                        );
                    }
                }
            }
        }
    }
    SUBCASE("R6: Derivative of density w.r.t. temperature at fixed pressure")
    {
        // Here because it needs r6_inverse. Against central differences of
        // order 4 of the density at the pressure of each state of Table 7,
        // with a relative step of 1e-4: within 1e-8 relative (measured:
        // 5.1e-9). Next to the critical point (647 K, 358 kg/m3), the
        // density varies too steeply with the temperature for that step:
        // there, a step of 1e-8 and a tolerance of 1e-6 (measured: 7.4e-8).
        for (auto const& e: r6::detail::table_7)
        {
            INFO("D= ", e.D, ", T= ", e.T);
                auto const
            near_critical = e.T == 647.;
                auto const
            temperature_step = (near_critical ? 1e-8 : 1e-4) * e.T;
                auto const
            tolerance = near_critical ? 1e-6 : 1e-8;
                auto const
            pressure = r6::pressure_dt (e.D, e.T);
                auto const
            density = [] (double const& t, double const& p)
            {
                return r6_inverse::density_tp (t, p);
            };
                auto const
            d_density_d_temperature = [] (double const& t, double const& p)
            {
                return d_density_d_temperature_at_pressure_dt (
                      r6_inverse::density_tp (t, p)
                    , t
                );
            };
            CHECK(within_relative (
                  d_density_d_temperature_at_pressure_dt (e.D, e.T)
                , central_finite_difference <0
                , 1
                , 4> (density, temperature_step, e.T, pressure)
                , tolerance
            ));
            CHECK(within_relative (
                  d2_density_d_temperature2_at_pressure_dt (e.D, e.T)
                , central_finite_difference <0
                , 1
                , 4> (d_density_d_temperature, temperature_step, e.T, pressure)
                , tolerance
            ));
        }
    }
    SUBCASE("initial density")
    {
        // R7's density, extrapolated outside its range of temperatures, and
        // 1000 kg/m3 above its pressures.
            namespace
        r7 = calculisto::thermodynamics::h2o::iapws::r7;
        CHECK(initial_density_pt (1e5, 300.) == r7::density_pt (1e5, 300.));
        CHECK(initial_density_pt (3e7, 700.) == r7::density_pt (3e7, 700.));
        CHECK(
               initial_density_pt (1e5, 240.)
            == r7::r1::density_pt (1e5, 240.)
        );
        CHECK(
               initial_density_pt (10., 240.)
            == r7::r2::density_pt (10., 240.)
        );
        CHECK(
               initial_density_pt (1e5, 3000.)
            == r7::r5::density_pt (1e5, 3000.)
        );
        CHECK(initial_density_pt (200e6, 300.) == 1000.);
        CHECK(initial_density_pt (60e6, 1500.) == 1000.);
    }
} // TEST_CASE("r6_inverse.hpp")
TEST_CASE("r6_inverse.hpp: no convergence")
{
    // In one iteration, the methods can't converge: each function says so.
    check_no_convergence ([] (auto const&... info)
    {
        return density_pt (1e5, 300., one_iteration, info...);
    });
    check_no_convergence ([] (auto const&... info)
    {
        return density_tp (300., 1e5, one_iteration, info...);
    });
    check_no_convergence ([] (auto const&... info)
    {
        return temperature_pd (1e5, 1000., one_iteration, info...);
    });
    check_no_convergence ([] (auto const&... info)
    {
        return temperature_dp (1000., 1e5, one_iteration, info...);
    });
    check_no_convergence ([] (auto const&... info)
    {
        return saturation_pressure_t (
              400.
            , one_iteration_multidimensional
            , info...
        );
    });
    check_no_convergence ([] (auto const&... info)
    {
        return saturation_temperature_p (
              1e5
            , one_iteration_multidimensional
            , info...
        );
    });
}
