#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <calculisto/iapws/r6.hpp>
#include <limits>
#include <type_traits>
#include <calculisto/iapws/r6_inverse.hpp>
    using namespace calculisto::thermodynamics::h2o::iapws;
    using namespace calculisto::thermodynamics::h2o::iapws::r6;
#include "data_for_the_tests.hpp"
#include <calculisto/finite_difference/finite_difference.hpp>
    using calculisto::finite_difference::central_finite_difference;

// Each function computes in the type of its arguments, at least double:
// long double if one of them is a long double.
    namespace
r6_argument_types_test
{
        using
    d = double;
        using
    ld = long double;
#define CALCULISTO_IAPWS_TEST_TYPES(NAME, A, B)                               \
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
    static_assert (std::is_same_v <decltype (NAME##_##A##B (0, 0)), d>);     \
    static_assert (noexcept (NAME##_##A##B (d {}, d {})));
CALCULISTO_IAPWS_TEST_TYPES(pressure, d, t)
CALCULISTO_IAPWS_TEST_TYPES(pressure, t, d)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy, d, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy, t, d)
CALCULISTO_IAPWS_TEST_TYPES(massic_entropy, d, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_entropy, t, d)
CALCULISTO_IAPWS_TEST_TYPES(massic_enthalpy, d, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_enthalpy, t, d)
CALCULISTO_IAPWS_TEST_TYPES(massic_isochoric_heat_capacity, d, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_isochoric_heat_capacity, t, d)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity, d, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity, t, d)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy, d, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy, t, d)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy, d, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy, t, d)
CALCULISTO_IAPWS_TEST_TYPES(speed_of_sound, d, t)
CALCULISTO_IAPWS_TEST_TYPES(speed_of_sound, t, d)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_stress_coefficient, d, t)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_stress_coefficient, t, d)
CALCULISTO_IAPWS_TEST_TYPES(relative_pressure_coefficient, d, t)
CALCULISTO_IAPWS_TEST_TYPES(relative_pressure_coefficient, t, d)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient, d, t)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient, t, d)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility, d, t)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility, t, d)
CALCULISTO_IAPWS_TEST_TYPES(joule_thomson_coefficient, d, t)
CALCULISTO_IAPWS_TEST_TYPES(joule_thomson_coefficient, t, d)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_throttling_coefficient, d, t)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_throttling_coefficient, t, d)
CALCULISTO_IAPWS_TEST_TYPES(isentropic_temperature_pressure_coefficient, d, t)
CALCULISTO_IAPWS_TEST_TYPES(isentropic_temperature_pressure_coefficient, t, d)
CALCULISTO_IAPWS_TEST_TYPES(d_pressure_d_density_at_temperature, d, t)
CALCULISTO_IAPWS_TEST_TYPES(d_pressure_d_density_at_temperature, t, d)
CALCULISTO_IAPWS_TEST_TYPES(isentropic_compressibility, d, t)
CALCULISTO_IAPWS_TEST_TYPES(isentropic_compressibility, t, d)
CALCULISTO_IAPWS_TEST_TYPES(d_density_d_temperature_at_pressure, d, t)
CALCULISTO_IAPWS_TEST_TYPES(d_density_d_temperature_at_pressure, t, d)
CALCULISTO_IAPWS_TEST_TYPES(d2_density_d_temperature2_at_pressure, d, t)
CALCULISTO_IAPWS_TEST_TYPES(d2_density_d_temperature2_at_pressure, t, d)
CALCULISTO_IAPWS_TEST_TYPES(
      d_density_d_temperature_at_pressure_d_temperature_at_density
    , d
    , t
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_density_d_temperature_at_pressure_d_temperature_at_density
    , t
    , d
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_density_d_temperature_at_pressure_d_density_at_temperature
    , d
    , t
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_density_d_temperature_at_pressure_d_density_at_temperature
    , t
    , d
)
#undef CALCULISTO_IAPWS_TEST_TYPES
#define CALCULISTO_IAPWS_TEST_TYPES(NAME)                                     \
    static_assert (std::is_same_v <decltype (NAME (d {})), d>);              \
    static_assert (std::is_same_v <decltype (NAME (ld {})), ld>);            \
    static_assert (std::is_same_v <decltype (NAME (0)), d>);                 \
    static_assert (noexcept (NAME (d {})));
CALCULISTO_IAPWS_TEST_TYPES(second_virial_coefficient_t)
CALCULISTO_IAPWS_TEST_TYPES(third_virial_coefficient_t)
#undef CALCULISTO_IAPWS_TEST_TYPES
} // namespace r6_argument_types_test

TEST_CASE("r6.hpp")
{
SUBCASE("base functions")
{
            using namespace r6::detail;
    // To their 9 significant digits: within 5e-9 relative.
        auto const
    table = [] (double value, double expected)
    {
        return within_relative (value, expected, 5e-9);
    };
    // Table 6 of R6-95(2018) at 500 K; at 647 K, Table 6.6 of Wagner and
    // Pruß (2002), whose phi^o comes from the coefficients n^o_1 and n^o_2 of
    // 1995, which the release of 2018 improved: their phi^o differs by less
    // than 1e-9 (at 500 K, 0.204 797 734 x 10 in 2002, 0.204 797 733 x 10 in
    // 2018).
    CHECK(table (phi_0    (838.025 / 322., 647.096 / 500.), 0.204797733e1));
    CHECK(table (phi_r    (838.025 / 322., 647.096 / 500.), -0.342693206e1));
    CHECK(table (phi_0_d  (838.025 / 322., 647.096 / 500.), 0.384236747));
    CHECK(table (phi_r_d  (838.025 / 322., 647.096 / 500.), -0.364366650));
    CHECK(table (phi_0_dd (838.025 / 322., 647.096 / 500.), -0.147637878));
    CHECK(table (phi_r_dd (838.025 / 322., 647.096 / 500.), 0.856063701));
    CHECK(table (phi_0_t  (838.025 / 322., 647.096 / 500.), 0.904611106e1));
    CHECK(table (phi_r_t  (838.025 / 322., 647.096 / 500.), -0.581403435e1));
    CHECK(table (phi_0_tt (838.025 / 322., 647.096 / 500.), -0.193249185e1));
    CHECK(table (phi_r_tt (838.025 / 322., 647.096 / 500.), -0.223440737e1));
    CHECK(table (phi_r_dt (838.025 / 322., 647.096 / 500.), -0.112176915e1));
    CHECK(table (phi_0    (358.000 / 322., 647.096 / 647.), -0.156319605e1));
    CHECK(table (phi_r    (358.000 / 322., 647.096 / 647.), -0.121202657e1));
    CHECK(table (phi_0_d  (358.000 / 322., 647.096 / 647.), 0.899441341));
    CHECK(table (phi_r_d  (358.000 / 322., 647.096 / 647.), -0.714012024));
    CHECK(table (phi_0_dd (358.000 / 322., 647.096 / 647.), -0.808994726));
    CHECK(table (phi_r_dd (358.000 / 322., 647.096 / 647.), 0.475730696));
    CHECK(table (phi_0_t  (358.000 / 322., 647.096 / 647.), 0.980343918e1));
    CHECK(table (phi_r_t  (358.000 / 322., 647.096 / 647.), -0.321722501e1));
    CHECK(table (phi_0_tt (358.000 / 322., 647.096 / 647.), -0.343316334e1));
    CHECK(table (phi_r_tt (358.000 / 322., 647.096 / 647.), -0.996029507e1));
    CHECK(table (phi_r_dt (358.000 / 322., 647.096 / 647.), -0.133214720e1));

    // The Helmholtz free energy, from the values of Table 6 (within 7.3e-9
    // relative, their rounding).
    CHECK(within_relative (
          massic_helmholtz_free_energy_dt (838.025, 500.)
        , massic_gas_constant * 500. * (0.204797733e1 - 0.342693206e1)
        , 1e-8
    ));
    CHECK(within_relative (
          massic_helmholtz_free_energy_dt (358., 647.)
        , massic_gas_constant * 647. * (-0.156319605e1 - 0.121202657e1)
        , 1e-8
    ));
} // SUBCASE("base functions")
SUBCASE("derivatives up to the third order")
{
    for (auto const& e: r6::detail::table_7)
    {
            auto const
        delta = e.D / critical_density;
            auto const
        tau = critical_temperature / e.T;
        INFO("D= ", e.D, ", T= ", e.T, ", delta= ", delta, ", tau= ", tau);

            using namespace r6::detail;
        // Against central differences of order 2: within 1e-5 relative
        // (measured: 3.7e-6, the rounding of the differences). Far from the
        // critical point, the critical terms (Psi, Delta_b, phi_4) underflow
        // to 0, as do their differences: the floor of an absolute tolerance
        // of the smallest double lets those zeros pass.
            auto const
        close = [] (double value, double expected)
        {
            return within_relative (
                  value
                , expected
                , 1e-5
                , std::numeric_limits <double>::min ()
            );
        };
        // Central differences in delta and in tau, with a given step.
            auto const
        d_delta = [&] (auto const& f, double step)
        {
            return central_finite_difference <0> (f, step, delta, tau);
        };
            auto const
        d_tau = [&] (auto const& f, double step)
        {
            return central_finite_difference <1> (f, step, delta, tau);
        };
        CHECK(close (
              phi_1_r_d (delta, tau)
            , d_delta (phi_1_r <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_1_r_dd (delta, tau)
            , d_delta (phi_1_r_d <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_1_r_ddd (delta, tau)
            , d_delta (phi_1_r_dd <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_1_r_t (delta, tau)
            , d_tau (phi_1_r <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_1_r_tt (delta, tau)
            , d_tau (phi_1_r_t <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_1_r_ttt (delta, tau)
            , d_tau (phi_1_r_tt <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_1_r_dt (delta, tau)
            , d_tau (phi_1_r_d <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_1_r_ddt (delta, tau)
            , d_tau (phi_1_r_dd <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_1_r_dtt (delta, tau)
            , d_delta (phi_1_r_tt <double, double>, 1e-6)
        ));

        CHECK(close (
              phi_2_r_d (delta, tau)
            , d_delta (phi_2_r <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_2_r_dd (delta, tau)
            , d_delta (phi_2_r_d <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_2_r_ddd (delta, tau)
            , d_delta (phi_2_r_dd <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_2_r_t (delta, tau)
            , d_tau (phi_2_r <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_2_r_tt (delta, tau)
            , d_tau (phi_2_r_t <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_2_r_ttt (delta, tau)
            , d_tau (phi_2_r_tt <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_2_r_dt (delta, tau)
            , d_tau (phi_2_r_d <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_2_r_ddt (delta, tau)
            , d_tau (phi_2_r_dd <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_2_r_dtt (delta, tau)
            , d_delta (phi_2_r_tt <double, double>, 1e-6)
        ));

        CHECK(close (
              phi_3_r_d (delta, tau)
            , d_delta (phi_3_r <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_3_r_dd (delta, tau)
            , d_delta (phi_3_r_d <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_3_r_ddd (delta, tau)
            , d_delta (phi_3_r_dd <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_3_r_t (delta, tau)
            , d_tau (phi_3_r <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_3_r_tt (delta, tau)
            , d_tau (phi_3_r_t <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_3_r_ttt (delta, tau)
            , d_tau (phi_3_r_tt <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_3_r_dt (delta, tau)
            , d_tau (phi_3_r_d <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_3_r_ddt (delta, tau)
            , d_tau (phi_3_r_dd <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_3_r_dtt (delta, tau)
            , d_delta (phi_3_r_tt <double, double>, 1e-6)
        ));

        CHECK(close (
              sum (Delta_d (delta, tau))
            , sum (d_delta (Delta <double, double>, 1e-6))
        ));
        CHECK(close (
              sum (Delta_dd (delta, tau))
            , sum (d_delta (Delta_d <double, double>, 1e-6))
        ));
        CHECK(close (
              sum (Delta_ddd (delta, tau))
            , sum (d_delta (Delta_dd <double, double>, 1e-6))
        ));
        CHECK(close (
              sum (Delta_t (delta, tau))
            , sum (d_tau (Delta <double, double>, 1e-6))
        ));
        CHECK(close (
              sum (Delta_tt (delta, tau))
            , sum (d_tau (Delta_t <double, double>, 1e-6))
        ));
        // Identically zero.
        CHECK(sum (Delta_ttt (delta, tau)) == 0.);
        CHECK(close (
              sum (Delta_dt (delta, tau))
            , sum (d_tau (Delta_d <double, double>, 1e-6))
        ));
        CHECK(close (
              sum (Delta_ddt (delta, tau))
            , sum (d_tau (Delta_dd <double, double>, 1e-6))
        ));
        // Identically zero.
        CHECK(sum (Delta_dtt (delta, tau)) == 0.);

        CHECK(close (
              sum (Psi_d (delta, tau))
            , sum (d_delta (Psi <double, double>, 1e-6))
        ));
        CHECK(close (
              sum (Psi_dd (delta, tau))
            , sum (d_delta (Psi_d <double, double>, 1e-6))
        ));
        CHECK(close (
              sum (Psi_ddd (delta, tau))
            , sum (d_delta (Psi_dd <double, double>, 1e-6))
        ));
        CHECK(close (
              sum (Psi_t (delta, tau))
            , sum (d_tau (Psi <double, double>, 1e-6))
        ));
        CHECK(close (
              sum (Psi_tt (delta, tau))
            , sum (d_tau (Psi_t <double, double>, 1e-6))
        ));
        CHECK(close (
              sum (Psi_ttt (delta, tau))
            , sum (d_tau (Psi_tt <double, double>, 1e-6))
        ));
        CHECK(close (
              sum (Psi_dt (delta, tau))
            , sum (d_tau (Psi_d <double, double>, 1e-6))
        ));
        CHECK(close (
              sum (Psi_ddt (delta, tau))
            , sum (d_tau (Psi_dd <double, double>, 1e-6))
        ));
        CHECK(close (
              sum (Psi_dtt (delta, tau))
            , sum (d_tau (Psi_dt <double, double>, 1e-6))
        ));

        CHECK(close (
              sum (Delta_b_d (delta, tau))
            , sum (d_delta (Delta_b <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_dd (delta, tau))
            , sum (d_delta (Delta_b_d <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_ddd (delta, tau))
            , sum (d_delta (Delta_b_dd <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_t (delta, tau))
            , sum (d_tau (Delta_b <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_tt (delta, tau))
            , sum (d_tau (Delta_b_t <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_ttt (delta, tau))
            , sum (d_tau (Delta_b_tt <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_dt (delta, tau))
            , sum (d_tau (Delta_b_d <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_ddt (delta, tau))
            , sum (d_tau (Delta_b_dd <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_dtt (delta, tau))
            , sum (d_tau (Delta_b_dt <double, double>, 1e-7))
        ));

        CHECK(close (
              sum (Delta_b_Psi_d (delta, tau))
            , sum (d_delta (Delta_b_Psi <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_Psi_dd (delta, tau))
            , sum (d_delta (Delta_b_Psi_d <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_Psi_ddd (delta, tau))
            , sum (d_delta (Delta_b_Psi_dd <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_Psi_t (delta, tau))
            , sum (d_tau (Delta_b_Psi <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_Psi_tt (delta, tau))
            , sum (d_tau (Delta_b_Psi_t <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_Psi_ttt (delta, tau))
            , sum (d_tau (Delta_b_Psi_tt <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_Psi_dt (delta, tau))
            , sum (d_tau (Delta_b_Psi_d <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_Psi_ddt (delta, tau))
            , sum (d_tau (Delta_b_Psi_dd <double, double>, 1e-7))
        ));
        CHECK(close (
              sum (Delta_b_Psi_dtt (delta, tau))
            , sum (d_tau (Delta_b_Psi_dt <double, double>, 1e-7))
        ));

        CHECK(close (
              phi_4_r_d (delta, tau)
            , d_delta (phi_4_r <double, double>, 1e-7)
        ));
        CHECK(close (
              phi_4_r_dd (delta, tau)
            , d_delta (phi_4_r_d <double, double>, 1e-7)
        ));
        CHECK(close (
              phi_4_r_ddd (delta, tau)
            , d_delta (phi_4_r_dd <double, double>, 1e-7)
        ));
        CHECK(close (
              phi_4_r_t (delta, tau)
            , d_tau (phi_4_r <double, double>, 1e-7)
        ));
        CHECK(close (
              phi_4_r_tt (delta, tau)
            , d_tau (phi_4_r_t <double, double>, 1e-7)
        ));
        CHECK(close (
              phi_4_r_ttt (delta, tau)
            , d_tau (phi_4_r_tt <double, double>, 1e-7)
        ));
        CHECK(close (
              phi_4_r_dt (delta, tau)
            , d_tau (phi_4_r_d <double, double>, 1e-7)
        ));
        CHECK(close (
              phi_4_r_ddt (delta, tau)
            , d_tau (phi_4_r_dd <double, double>, 1e-7)
        ));
        CHECK(close (
              phi_4_r_dtt (delta, tau)
            , d_delta (phi_4_r_tt <double, double>, 1e-7)
        ));

        CHECK(close (
              phi_r_d (delta, tau)
            , d_delta (phi_r <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_r_dd (delta, tau)
            , d_delta (phi_r_d <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_r_ddd (delta, tau)
            , d_delta (phi_r_dd <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_r_t (delta, tau)
            , d_tau (phi_r <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_r_tt (delta, tau)
            , d_tau (phi_r_t <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_r_ttt (delta, tau)
            , d_tau (phi_r_tt <double, double>, 1e-7)
        ));
        CHECK(close (
              phi_r_dt (delta, tau)
            , d_tau (phi_r_d <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_r_ddt (delta, tau)
            , d_tau (phi_r_dd <double, double>, 1e-6)
        ));
        CHECK(close (
              phi_r_dtt (delta, tau)
            , d_delta (phi_r_tt <double, double>, 1e-6)
        ));
    }

}
SUBCASE("main API")
{
    for (auto const& e: r6::detail::table_7)
    {
        INFO(
              "D= "
            , e.D
            , ", T= "
            , e.T
            , ", delta= "
            , e.D / critical_density
            , ", tau= "
            , critical_temperature / e.T
        );
        // Table 7 of R6-95(2018), to its 9 significant digits.
        CHECK(within_relative (pressure_dt (e.D, e.T), e.P, 5e-9));
        CHECK(within_relative (
              massic_isochoric_heat_capacity_dt (e.D, e.T)
            , e.Cv
            , 5e-9
        ));
        CHECK(within_relative (speed_of_sound_dt (e.D, e.T), e.W, 5e-9));
        CHECK(within_relative (massic_entropy_dt (e.D, e.T), e.S, 5e-9));
    }
} // SUBCASE("main API")
SUBCASE("mixed arguments")
{
    CHECK(pressure_dt (1e3, 300.0l));
}
SUBCASE("Derivatives needed by the Born functions")
{
    // Against central differences of order 4, with relative steps of 1e-4:
    // within 1e-8 relative (measured: 9.6e-10). Next to the critical point
    // (647 K, 358 kg/m3), the derivatives with respect to the temperature
    // vary too steeply for that step: there, a step of 1e-8 and a tolerance
    // of 1e-6 (measured: 1.9e-7).
    for (auto const& e: r6::detail::table_7)
    {
        INFO("D= ", e.D, ", T= ", e.T);
            auto const
        near_critical = e.T == 647.;
            auto const
        density_step = 1e-4 * e.D;
            auto const
        temperature_step = (near_critical ? 1e-8 : 1e-4) * e.T;
            auto const
        close = [] (double value, double expected)
        {
            return within_relative (value, expected, 1e-8);
        };
            auto const
        close_in_temperature = [near_critical] (double value, double expected)
        {
            return within_relative (
                  value
                , expected
                , near_critical ? 1e-6 : 1e-8
            );
        };
            auto const
        pressure = [] (double const& d, double const& t)
        {
            return pressure_dt (d, t);
        };
            auto const
        d_density_d_temperature = [] (double const& d, double const& t)
        {
            return d_density_d_temperature_at_pressure_dt (d, t);
        };
        CHECK(close (
              d_pressure_d_density_at_temperature_dt (e.D, e.T)
            , central_finite_difference <0
            , 1
            , 4> (pressure, density_step, e.D, e.T)
        ));
        // d_density_d_temperature_at_pressure_dt and
        // d2_density_d_temperature2_at_pressure_dt are tested in
        // test_r6_inverse.cpp.
        CHECK(close_in_temperature (
              d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
                 e.D
               , e.T
              )
            , central_finite_difference <1
            , 1
            , 4> (d_density_d_temperature, temperature_step, e.D, e.T)
        ));
        CHECK(close (
              d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
                 e.D
               , e.T
              )
            , central_finite_difference <0
            , 1
            , 4> (d_density_d_temperature, density_step, e.D, e.T)
        ));
            using namespace r6::detail;
            auto const
        delta = e.D / critical_density;
            auto const
        tau = critical_temperature / e.T;
            auto const
        numerator = [] (double const& d, double const& t)
        {
            return d_density_d_temperature_at_pressure_numerator (d, t);
        };
            auto const
        denominator = [] (double const& d, double const& t)
        {
            return d_density_d_temperature_at_pressure_denominator (d, t);
        };
        CHECK(close (
              d_density_d_temperature_at_pressure_numerator_d_delta (delta, tau)
            , central_finite_difference <0
            , 1
            , 4> (numerator, 1e-4 * delta, delta, tau)
        ));
        CHECK(close (
              d_density_d_temperature_at_pressure_denominator_d_delta (
                 delta
               , tau
              )
            , central_finite_difference <0
            , 1
            , 4> (denominator, 1e-4 * delta, delta, tau)
        ));
    }
}
SUBCASE("definitions")
{
    // The properties against their definitions (Table 3 of R6-95(2018)),
    // by central differences of the Helmholtz free energy f and of the
    // pressure p: within 1e-8 relative (measured: 2.5e-9 for c_v, 7.2e-10
    // otherwise; the pressure relative to rho R T, 9.3e-11, since in the
    // liquid it is a small difference of large terms). Not next to the
    // critical point (647 K, 358 kg/m3), where the derivatives vary too
    // steeply for central differences.
    for (auto const& e: r6::detail::table_7)
    {
        if (e.T == 647.)
        {
            continue;
        }
        INFO("D = ", e.D, ", T = ", e.T);
            auto const
        density = e.D;
            auto const
        temperature = e.T;
            auto const
        f = [] (double const& d, double const& t)
        {
            return massic_helmholtz_free_energy_dt (d, t);
        };
            auto const
        p = [] (double const& d, double const& t)
        {
            return pressure_dt (d, t);
        };
            auto const
        density_step = 1e-4 * density;
            auto const
        temperature_step = 1e-4 * temperature;
            auto const
        f_d = central_finite_difference <0, 1, 4> (
              f
            , density_step
            , density
            , temperature
        );
            auto const
        f_t = central_finite_difference <1, 1, 4> (
              f
            , temperature_step
            , density
            , temperature
        );
            auto const
        f_tt = central_finite_difference <1, 2, 4> (
              f
            , 10 * temperature_step
            , density
            , temperature
        );
            auto const
        p_d = central_finite_difference <0, 1, 4> (
              p
            , density_step
            , density
            , temperature
        );
            auto const
        p_t = central_finite_difference <1, 1, 4> (
              p
            , temperature_step
            , density
            , temperature
        );
            auto const
        helmholtz = massic_helmholtz_free_energy_dt (density, temperature);
            auto const
        pressure = pressure_dt (density, temperature);
            auto const
        isochoric_heat_capacity
            = massic_isochoric_heat_capacity_dt (density, temperature);
            auto const
        close = [] (double value, double expected)
        {
            return within_relative (value, expected, 1e-8);
        };
        CHECK(within_relative (
              pressure
            , density * density * f_d
            , 1e-8
            , 1e-8 * density * massic_gas_constant * temperature
        ));
        CHECK(close (massic_entropy_dt (density, temperature), -f_t));
        CHECK(close (
              massic_internal_energy_dt (density, temperature)
            , helmholtz - temperature * f_t
        ));
        CHECK(close (
              massic_enthalpy_dt (density, temperature)
            , helmholtz - temperature * f_t + density * f_d
        ));
        CHECK(close (
              massic_gibbs_free_energy_dt (density, temperature)
            , helmholtz + density * f_d
        ));
        CHECK(close (isochoric_heat_capacity, -temperature * f_tt));
        CHECK(close (
              d_pressure_d_density_at_temperature_dt (density, temperature)
            , p_d
        ));
        CHECK(close (
              relative_pressure_coefficient_dt (density, temperature)
            , p_t / pressure
        ));
        CHECK(close (
              isothermal_stress_coefficient_dt (density, temperature)
            , density * density * p_d / pressure
        ));
        CHECK(close (
              isobaric_cubic_expansion_coefficient_dt (density, temperature)
            , p_t / (density * p_d)
        ));
        CHECK(close (
              isothermal_compressibility_dt (density, temperature)
            , 1 / (density * p_d)
        ));
        CHECK(close (
              speed_of_sound_dt (density, temperature)
            , sqrt (
             p_d
           + temperature * p_t * p_t
           / (density * density * isochoric_heat_capacity)
       )
        ));
    }
}
SUBCASE("Joule-Thomson and isentropic coefficients")
{
    // Against their definitions (Table 3 of R6-95(2018)): the
    // Joule-Thomson coefficient (dT/dp)_h, the isothermal throttling
    // coefficient (dh/dp)_T, the isentropic temperature-pressure coefficient
    // (dT/dp)_s, and the isentropic compressibility (d rho/dp)_s / rho, with
    // the partial derivatives of h, s and p in (rho, T) by central
    // differences of order 4: within 1e-8 relative (measured: 4.8e-10, and
    // 3.4e-9 at 647 K, 358 kg/m3, where the derivatives in the temperature
    // need a relative step of 1e-6 instead of 1e-4).
    for (auto const& e: r6::detail::table_7)
    {
        INFO("D = ", e.D, ", T = ", e.T);
            auto const
        density_step = 1e-4 * e.D;
            auto const
        temperature_step = (e.T == 647. ? 1e-6 : 1e-4) * e.T;
            auto const
        d_density = [&] (auto const& f)
        {
            return central_finite_difference <0, 1, 4> (
                  f
                , density_step
                , e.D
                , e.T
            );
        };
            auto const
        d_temperature = [&] (auto const& f)
        {
            return central_finite_difference <1, 1, 4> (
                  f
                , temperature_step
                , e.D
                , e.T
            );
        };
            auto const
        h = [] (double const& d, double const& t)
        {
            return massic_enthalpy_dt (d, t);
        };
            auto const
        s = [] (double const& d, double const& t)
        {
            return massic_entropy_dt (d, t);
        };
            auto const
        p = [] (double const& d, double const& t)
        {
            return pressure_dt (d, t);
        };
            auto const
        h_d = d_density (h);
            auto const
        h_t = d_temperature (h);
            auto const
        s_d = d_density (s);
            auto const
        s_t = d_temperature (s);
            auto const
        p_d = d_density (p);
            auto const
        p_t = d_temperature (p);
            auto const
        d_enthalpy_d_pressure_at_temperature = h_d / p_d;
            auto const
        d_enthalpy_d_temperature_at_pressure = h_t - h_d * p_t / p_d;
            auto const
        d_entropy_d_pressure_at_temperature = s_d / p_d;
            auto const
        d_entropy_d_temperature_at_pressure = s_t - s_d * p_t / p_d;
            auto const
        close = [] (double value, double expected)
        {
            return within_relative (value, expected, 1e-8);
        };
        CHECK(close (
              joule_thomson_coefficient_dt (e.D, e.T)
            , - d_enthalpy_d_pressure_at_temperature
              / d_enthalpy_d_temperature_at_pressure
        ));
        CHECK(close (
              isothermal_throttling_coefficient_dt (e.D, e.T)
            , d_enthalpy_d_pressure_at_temperature
        ));
        CHECK(close (
              isentropic_temperature_pressure_coefficient_dt (e.D, e.T)
            , - d_entropy_d_pressure_at_temperature
              / d_entropy_d_temperature_at_pressure
        ));
        CHECK(close (
              isentropic_compressibility_dt (e.D, e.T)
            , 1 / (e.D * (p_d - p_t * s_d / s_t))
        ));
    }
}
SUBCASE("virial coefficients")
{
    // The values of Table 3 of R6-95(2018) at 600 K, to their 9 digits.
    CHECK(within_relative (
          second_virial_coefficient_t (600.)
        , -0.555366808e-2
        , 5e-9
    ));
    CHECK(within_relative (
          third_virial_coefficient_t (600.)
        , -0.669015050e-5
        , 5e-9
    ));
    // Their definitions, B rho_c = lim phi^r_delta and C rho_c^2 =
    // lim phi^r_delta delta at zero density, by the extrapolation
    // 2 L (delta) - L (2 delta) of the limits, which converge linearly, at
    // delta = 1e-10: within 1e-10 relative (measured: 4.9e-12 for B, at
    // 273.16 K, where the higher terms are largest; 5.1e-15 for C).
    for (auto const temperature: {
          273.16, 300., 400., 500., 600., 640., 647.096, 655., 700., 900.
        , 1273.
    }){
        INFO("T = ", temperature);
            using namespace r6::detail;
            auto const
        tau = critical_temperature / temperature;
            auto const
        delta = 1e-10;
            auto const
        limit_d = 2 * phi_r_d (delta, tau) - phi_r_d (2 * delta, tau);
            auto const
        limit_dd = 2 * phi_r_dd (delta, tau) - phi_r_dd (2 * delta, tau);
        CHECK(within_relative (
              second_virial_coefficient_t (temperature)
            , limit_d / critical_density
            , 1e-10
        ));
        CHECK(within_relative (
              third_virial_coefficient_t (temperature)
            , limit_dd / critical_density / critical_density
            , 1e-10
        ));
        // The parts of the non-analytical terms, less than exp (-28) of the
        // others, on their own (measured: 5.6e-14). Far from the critical
        // temperature, they underflow to 0, as do their limits: the floor of
        // an absolute tolerance of the smallest double lets those zeros pass.
            auto const
        underflow = std::numeric_limits <double>::min ();
        CHECK(within_relative (
              virial_b_non_analytical (tau)
            , 2 * phi_4_r_d (delta, tau) - phi_4_r_d (2 * delta, tau)
            , 1e-10
            , underflow
        ));
        CHECK(within_relative (
              virial_c_non_analytical (tau)
            , 2 * phi_4_r_dd (delta, tau) - phi_4_r_dd (2 * delta, tau)
            , 1e-10
            , underflow
        ));
    }
}
SUBCASE("isobaric heat capacity")
{
    // Its definition, c_p = (dh/dT)_p, by central differences (within
    // 6.7e-10 relative at the states of Table 7). Not next to the critical
    // point (647 K, 358 kg/m3), where c_p varies too steeply for them.
    for (auto const& e: r6::detail::table_7)
    {
        if (e.T == 647.)
        {
            continue;
        }
        INFO("D = ", e.D, ", T = ", e.T);
            auto const
        pressure = pressure_dt (e.D, e.T);
            auto const
        d_enthalpy_d_temperature_at_pressure = central_finite_difference <
              1
            , 1
            , 4
        > (
              [] (double const& p, double const& t)
              {
                  return r6_inverse::massic_enthalpy_pt (p, t);
              }
            , 1e-2
            , pressure
            , e.T
        );
        CHECK(within_relative (
              massic_isobaric_heat_capacity_dt (e.D, e.T)
            , d_enthalpy_d_temperature_at_pressure
            , 1e-8
        ));
    }
}
SUBCASE("functions of (T rho)")
{
    // The functions of (T, rho) are those of (rho, T).
    for (auto const& e: r6::detail::table_7)
    {
        INFO("D = ", e.D, ", T = ", e.T);
            auto const
        d = opaque <double> (e.D);
            auto const
        t = opaque <double> (e.T);
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                 \
        CHECK(NAME##_td (t, d) == NAME##_dt (d, t));
        CALCULISTO_IAPWS_TEST_FUNCTION(pressure)
        CALCULISTO_IAPWS_TEST_FUNCTION(massic_internal_energy)
        CALCULISTO_IAPWS_TEST_FUNCTION(massic_entropy)
        CALCULISTO_IAPWS_TEST_FUNCTION(massic_enthalpy)
        CALCULISTO_IAPWS_TEST_FUNCTION(massic_isochoric_heat_capacity)
        CALCULISTO_IAPWS_TEST_FUNCTION(massic_isobaric_heat_capacity)
        CALCULISTO_IAPWS_TEST_FUNCTION(massic_gibbs_free_energy)
        CALCULISTO_IAPWS_TEST_FUNCTION(massic_helmholtz_free_energy)
        CALCULISTO_IAPWS_TEST_FUNCTION(speed_of_sound)
        CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_stress_coefficient)
        CALCULISTO_IAPWS_TEST_FUNCTION(relative_pressure_coefficient)
        CALCULISTO_IAPWS_TEST_FUNCTION(isobaric_cubic_expansion_coefficient)
        CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_compressibility)
        CALCULISTO_IAPWS_TEST_FUNCTION(isentropic_compressibility)
        CALCULISTO_IAPWS_TEST_FUNCTION(joule_thomson_coefficient)
        CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_throttling_coefficient)
        CALCULISTO_IAPWS_TEST_FUNCTION(
            isentropic_temperature_pressure_coefficient
        )
        CALCULISTO_IAPWS_TEST_FUNCTION(d_pressure_d_density_at_temperature)
        CALCULISTO_IAPWS_TEST_FUNCTION(d_density_d_temperature_at_pressure)
        CALCULISTO_IAPWS_TEST_FUNCTION(d2_density_d_temperature2_at_pressure)
        CALCULISTO_IAPWS_TEST_FUNCTION(
            d_density_d_temperature_at_pressure_d_temperature_at_density
        )
        CALCULISTO_IAPWS_TEST_FUNCTION(
            d_density_d_temperature_at_pressure_d_density_at_temperature
        )
#undef CALCULISTO_IAPWS_TEST_FUNCTION
    }
}
} // TEST_CASE("r6.hpp")
