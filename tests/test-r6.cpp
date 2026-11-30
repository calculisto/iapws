#include <doctest/doctest.h>
#include "test_tools.hpp"
    using doctest::Approx;
#include <calculisto/iapws/r6.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
    using namespace calculisto::thermodynamics::iapws;
    using namespace calculisto::thermodynamics::iapws::r6;
#include <calculisto/iapws/detail/data_for_the_tests.hpp>
#include <calculisto/finite_difference/finite_difference.hpp>
    using calculisto::finite_difference::central_finite_difference;

TEST_CASE("r6.hpp")
{
SUBCASE("base functions")
{
            using namespace r6::detail;
    // Table 6 of R6-95(2018) at 500 K; at 647 K, Table 6.6 of Wagner and
    // Pruß (2002), whose phi^o comes from the coefficients n^o_1 and n^o_2 of
    // 1995, which the release of 2018 improved: their phi^o differs by less
    // than 1e-9 (at 500 K, 0.204 797 734 x 10 in 2002, 0.204 797 733 x 10 in
    // 2018).
    CHECK(phi_0    (838.025 / 322., 647.096 / 500.) == Approx {  0.204797733e1 });
    CHECK(phi_r    (838.025 / 322., 647.096 / 500.) == Approx { -0.342693206e1 });
    CHECK(phi_0_d  (838.025 / 322., 647.096 / 500.) == Approx {  0.384236747   });
    CHECK(phi_r_d  (838.025 / 322., 647.096 / 500.) == Approx { -0.364366650   });
    CHECK(phi_0_dd (838.025 / 322., 647.096 / 500.) == Approx { -0.147637878   });
    CHECK(phi_r_dd (838.025 / 322., 647.096 / 500.) == Approx {  0.856063701   });
    CHECK(phi_0_t  (838.025 / 322., 647.096 / 500.) == Approx {  0.904611106e1 });
    CHECK(phi_r_t  (838.025 / 322., 647.096 / 500.) == Approx { -0.581403435e1 });
    CHECK(phi_0_tt (838.025 / 322., 647.096 / 500.) == Approx { -0.193249185e1 });
    CHECK(phi_r_tt (838.025 / 322., 647.096 / 500.) == Approx { -0.223440737e1 });
    //CHECK(phi_0_dt (838.025 / 322., 647.096 / 500.) == Approx {  0.           8));
    CHECK(phi_r_dt (838.025 / 322., 647.096 / 500.) == Approx { -0.112176915e1 });
    CHECK(phi_0    (358.000 / 322., 647.096 / 647.) == Approx { -0.156319605e1 });
    CHECK(phi_r    (358.000 / 322., 647.096 / 647.) == Approx { -0.121202657e1 });
    CHECK(phi_0_d  (358.000 / 322., 647.096 / 647.) == Approx {  0.899441341   });
    CHECK(phi_r_d  (358.000 / 322., 647.096 / 647.) == Approx { -0.714012024   });
    CHECK(phi_0_dd (358.000 / 322., 647.096 / 647.) == Approx { -0.808994726   });
    CHECK(phi_r_dd (358.000 / 322., 647.096 / 647.) == Approx {  0.475730696   });
    CHECK(phi_0_t  (358.000 / 322., 647.096 / 647.) == Approx {  0.980343918e1 });
    CHECK(phi_r_t  (358.000 / 322., 647.096 / 647.) == Approx { -0.321722501e1 });
    CHECK(phi_0_tt (358.000 / 322., 647.096 / 647.) == Approx { -0.343316334e1 });
    CHECK(phi_r_tt (358.000 / 322., 647.096 / 647.) == Approx { -0.996029507e1 });
    //CHECK(phi_0_dt (358.000 / 322., 647.096 / 647.) == Approx {  0.            });
    CHECK(phi_r_dt (358.000 / 322., 647.096 / 647.) == Approx { -0.133214720e1 });

    // The Helmholtz free energy, from the values of Table 6 (within 7.3e-9
    // relative, their rounding).
    CHECK(
           massic_helmholtz_free_energy_dt (838.025, 500.)
        == relative_approx (
                 massic_gas_constant * 500. * (0.204797733e1 - 0.342693206e1)
               , 1e-8
           )
    );
    CHECK(
           massic_helmholtz_free_energy_dt (358., 647.)
        == relative_approx (
                 massic_gas_constant * 647. * (-0.156319605e1 - 0.121202657e1)
               , 1e-8
           )
    );
} // SUBCASE("base functions")
SUBCASE("derivatives, including the third-orders")
{
    for(const auto& e: r6::detail::table_7)
    {
            const auto
        delta = e.D / critical_density;
            const auto
        tau = critical_temperature / e.T;
        INFO("D= ", e.D, ", T= ", e.T, ", delta= ", delta, ", tau= ", tau);

            using namespace r6::detail;
        CHECK(phi_1_r_d   (delta, tau) == Approx { central_finite_difference <0> (phi_1_r    <double, double>, 1e-6, delta, tau) });
        CHECK(phi_1_r_dd  (delta, tau) == Approx { central_finite_difference <0> (phi_1_r_d  <double, double>, 1e-6, delta, tau) });
        CHECK(phi_1_r_ddd (delta, tau) == Approx { central_finite_difference <0> (phi_1_r_dd <double, double>, 1e-6, delta, tau) });
        CHECK(phi_1_r_t   (delta, tau) == Approx { central_finite_difference <1> (phi_1_r    <double, double>, 1e-6, delta, tau) });
        CHECK(phi_1_r_tt  (delta, tau) == Approx { central_finite_difference <1> (phi_1_r_t  <double, double>, 1e-6, delta, tau) });
        CHECK(phi_1_r_ttt (delta, tau) == Approx { central_finite_difference <1> (phi_1_r_tt <double, double>, 1e-6, delta, tau) });
        CHECK(phi_1_r_dt  (delta, tau) == Approx { central_finite_difference <1> (phi_1_r_d  <double, double>, 1e-6, delta, tau) });
        CHECK(phi_1_r_ddt (delta, tau) == Approx { central_finite_difference <1> (phi_1_r_dd <double, double>, 1e-6, delta, tau) });
        CHECK(phi_1_r_dtt (delta, tau) == Approx { central_finite_difference <0> (phi_1_r_tt <double, double>, 1e-6, delta, tau) });

        CHECK(phi_2_r_d   (delta, tau) == Approx { central_finite_difference <0> (phi_2_r    <double, double>, 1e-6, delta, tau) });
        CHECK(phi_2_r_dd  (delta, tau) == Approx { central_finite_difference <0> (phi_2_r_d  <double, double>, 1e-6, delta, tau) });
        CHECK(phi_2_r_ddd (delta, tau) == Approx { central_finite_difference <0> (phi_2_r_dd <double, double>, 1e-6, delta, tau) });
        CHECK(phi_2_r_t   (delta, tau) == Approx { central_finite_difference <1> (phi_2_r    <double, double>, 1e-6, delta, tau) });
        CHECK(phi_2_r_tt  (delta, tau) == Approx { central_finite_difference <1> (phi_2_r_t  <double, double>, 1e-6, delta, tau) });
        CHECK(phi_2_r_ttt (delta, tau) == Approx { central_finite_difference <1> (phi_2_r_tt <double, double>, 1e-6, delta, tau) });
        CHECK(phi_2_r_dt  (delta, tau) == Approx { central_finite_difference <1> (phi_2_r_d  <double, double>, 1e-6, delta, tau) });
        CHECK(phi_2_r_ddt (delta, tau) == Approx { central_finite_difference <1> (phi_2_r_dd <double, double>, 1e-6, delta, tau) });
        CHECK(phi_2_r_dtt (delta, tau) == Approx { central_finite_difference <0> (phi_2_r_tt <double, double>, 1e-6, delta, tau) });

        CHECK(phi_3_r_d   (delta, tau) == Approx { central_finite_difference <0> (phi_3_r    <double, double>, 1e-6, delta, tau) });
        CHECK(phi_3_r_dd  (delta, tau) == Approx { central_finite_difference <0> (phi_3_r_d  <double, double>, 1e-6, delta, tau) });
        CHECK(phi_3_r_ddd (delta, tau) == Approx { central_finite_difference <0> (phi_3_r_dd <double, double>, 1e-6, delta, tau) });
        CHECK(phi_3_r_t   (delta, tau) == Approx { central_finite_difference <1> (phi_3_r    <double, double>, 1e-6, delta, tau) });
        CHECK(phi_3_r_tt  (delta, tau) == Approx { central_finite_difference <1> (phi_3_r_t  <double, double>, 1e-6, delta, tau) });
        CHECK(phi_3_r_ttt (delta, tau) == Approx { central_finite_difference <1> (phi_3_r_tt <double, double>, 1e-6, delta, tau) });
        CHECK(phi_3_r_dt  (delta, tau) == Approx { central_finite_difference <1> (phi_3_r_d  <double, double>, 1e-6, delta, tau) });
        CHECK(phi_3_r_ddt (delta, tau) == Approx { central_finite_difference <1> (phi_3_r_dd <double, double>, 1e-6, delta, tau) });
        CHECK(phi_3_r_dtt (delta, tau) == Approx { central_finite_difference <0> (phi_3_r_tt <double, double>, 1e-6, delta, tau) });

        CHECK(sum(Delta_d   (delta, tau)) == Approx { sum(central_finite_difference <0> (Delta    <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Delta_dd  (delta, tau)) == Approx { sum(central_finite_difference <0> (Delta_d  <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Delta_ddd (delta, tau)) == Approx { sum(central_finite_difference <0> (Delta_dd <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Delta_t   (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta    <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Delta_tt  (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_t  <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Delta_ttt (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_tt <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Delta_dt  (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_d  <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Delta_ddt (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_dd <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Delta_dtt (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_dt <double, double>, 1e-6, delta, tau)) });

        CHECK(sum(Psi_d   (delta, tau)) == Approx { sum(central_finite_difference <0> (Psi    <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Psi_dd  (delta, tau)) == Approx { sum(central_finite_difference <0> (Psi_d  <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Psi_ddd (delta, tau)) == Approx { sum(central_finite_difference <0> (Psi_dd <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Psi_t   (delta, tau)) == Approx { sum(central_finite_difference <1> (Psi    <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Psi_tt  (delta, tau)) == Approx { sum(central_finite_difference <1> (Psi_t  <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Psi_ttt (delta, tau)) == Approx { sum(central_finite_difference <1> (Psi_tt <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Psi_dt  (delta, tau)) == Approx { sum(central_finite_difference <1> (Psi_d  <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Psi_ddt (delta, tau)) == Approx { sum(central_finite_difference <1> (Psi_dd <double, double>, 1e-6, delta, tau)) });
        CHECK(sum(Psi_dtt (delta, tau)) == Approx { sum(central_finite_difference <1> (Psi_dt <double, double>, 1e-6, delta, tau)) });

        CHECK(sum(Delta_b_d   (delta, tau)) == Approx { sum(central_finite_difference <0> (Delta_b    <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_dd  (delta, tau)) == Approx { sum(central_finite_difference <0> (Delta_b_d  <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_ddd (delta, tau)) == Approx { sum(central_finite_difference <0> (Delta_b_dd <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_t   (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_b    <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_tt  (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_b_t  <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_ttt (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_b_tt <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_dt  (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_b_d  <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_ddt (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_b_dd <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_dtt (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_b_dt <double, double>, 1e-7, delta, tau)) });

        CHECK(sum(Delta_b_Psi_d   (delta, tau)) == Approx { sum(central_finite_difference <0> (Delta_b_Psi    <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_Psi_dd  (delta, tau)) == Approx { sum(central_finite_difference <0> (Delta_b_Psi_d  <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_Psi_ddd (delta, tau)) == Approx { sum(central_finite_difference <0> (Delta_b_Psi_dd <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_Psi_t   (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_b_Psi    <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_Psi_tt  (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_b_Psi_t  <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_Psi_ttt (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_b_Psi_tt <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_Psi_dt  (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_b_Psi_d  <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_Psi_ddt (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_b_Psi_dd <double, double>, 1e-7, delta, tau)) });
        CHECK(sum(Delta_b_Psi_dtt (delta, tau)) == Approx { sum(central_finite_difference <1> (Delta_b_Psi_dt <double, double>, 1e-7, delta, tau)) });

        CHECK(phi_4_r_d   (delta, tau) == Approx { central_finite_difference <0> (phi_4_r    <double, double>, 1e-7, delta, tau) });
        CHECK(phi_4_r_dd  (delta, tau) == Approx { central_finite_difference <0> (phi_4_r_d  <double, double>, 1e-7, delta, tau) });
        CHECK(phi_4_r_ddd (delta, tau) == Approx { central_finite_difference <0> (phi_4_r_dd <double, double>, 1e-7, delta, tau) });
        CHECK(phi_4_r_t   (delta, tau) == Approx { central_finite_difference <1> (phi_4_r    <double, double>, 1e-7, delta, tau) });
        CHECK(phi_4_r_tt  (delta, tau) == Approx { central_finite_difference <1> (phi_4_r_t  <double, double>, 1e-7, delta, tau) });
        CHECK(phi_4_r_ttt (delta, tau) == Approx { central_finite_difference <1> (phi_4_r_tt <double, double>, 1e-7, delta, tau) });
        CHECK(phi_4_r_dt  (delta, tau) == Approx { central_finite_difference <1> (phi_4_r_d  <double, double>, 1e-7, delta, tau) });
        CHECK(phi_4_r_ddt (delta, tau) == Approx { central_finite_difference <1> (phi_4_r_dd <double, double>, 1e-7, delta, tau) });
        CHECK(phi_4_r_dtt (delta, tau) == Approx { central_finite_difference <0> (phi_4_r_tt <double, double>, 1e-7, delta, tau) });

        CHECK(phi_r_d   (delta, tau) == Approx { central_finite_difference <0> (phi_r    <double, double>, 1e-6, delta, tau) });
        CHECK(phi_r_dd  (delta, tau) == Approx { central_finite_difference <0> (phi_r_d  <double, double>, 1e-6, delta, tau) });
        CHECK(phi_r_ddd (delta, tau) == Approx { central_finite_difference <0> (phi_r_dd <double, double>, 1e-6, delta, tau) });
        CHECK(phi_r_t   (delta, tau) == Approx { central_finite_difference <1> (phi_r    <double, double>, 1e-6, delta, tau) });
        CHECK(phi_r_tt  (delta, tau) == Approx { central_finite_difference <1> (phi_r_t  <double, double>, 1e-6, delta, tau) });
        CHECK(phi_r_ttt (delta, tau) == Approx { central_finite_difference <1> (phi_r_tt <double, double>, 1e-7, delta, tau) });
        CHECK(phi_r_dt  (delta, tau) == Approx { central_finite_difference <1> (phi_r_d  <double, double>, 1e-6, delta, tau) });
        CHECK(phi_r_ddt (delta, tau) == Approx { central_finite_difference <1> (phi_r_dd <double, double>, 1e-6, delta, tau) });
        CHECK(phi_r_dtt (delta, tau) == Approx { central_finite_difference <0> (phi_r_tt <double, double>, 1e-6, delta, tau) });
    }

}
SUBCASE("main API")
{
    for(const auto& e: r6::detail::table_7)
    {
        INFO("D= ", e.D, ", T= ", e.T, ", delta= ", e.D / critical_density, ", tau= ", critical_temperature / e.T);
        CHECK(pressure_dt (e.D, e.T) == Approx { e.P });
        CHECK(massic_isochoric_heat_capacity_dt (e.D, e.T) == Approx { e.Cv });
        CHECK(speed_of_sound_dt (e.D, e.T) == Approx { e.W });
        CHECK(massic_entropy_dt (e.D, e.T) == Approx { e.S });
    }
} // SUBCASE("main API")
SUBCASE("mixed arguments")
{
    CHECK(pressure_dt (1e3, 300.0l));
}
SUBCASE("Derivatives needed by the Born functions")
{
    for(const auto& e: r6::detail::table_7)
    {
        INFO("D= ", e.D, ", T= ", e.T, ", P= ", e.P);
            const auto
        d_P_d_D_at_T = d_pressure_d_density_at_temperature_dt (e.D, e.T);
            const auto
        d_P_d_D_at_T_fd = central_finite_difference (
              r6::pressure_dt <double, double>
            , 1e-5
            , e.D
            , e.T
        );
        CHECK(d_P_d_D_at_T == Approx { d_P_d_D_at_T_fd  });

        // NOTE: d_density_d_temperature_at_pressure_dt is tested in r6_inverse.cpp
        // NOTE: d2_density_d2_temperature_at_pressure_dt is tested in r6_inverse.cpp
        
            const auto
        d_D_d_TT_at_PD = d_density_d2_temperature_at_pressure_density_dt (e.D, e.T);
            const auto
        d_D_d_TT_at_PD_fd = central_finite_difference <1> (
              d_density_d_temperature_at_pressure_dt <double, double>
            , 1e-6
            , e.D
            , e.T
        );
        CHECK(d_D_d_TT_at_PD == Approx { d_D_d_TT_at_PD_fd });
        {
                const auto
            delta = e.D / critical_density;
                const auto
            tau = critical_temperature / e.T;
            CHECK(r6::detail::d_dddt_numerator_d_d (delta, tau) == Approx { central_finite_difference <0> (
                  r6::detail::dddt_numerator <double, double>
                , 1e-6
                , delta
                , tau
            ) });
            CHECK(r6::detail::d_dddt_denominator_d_d (delta, tau) == Approx { central_finite_difference <0> (
                  r6::detail::dddt_denominator <double, double>
                , 1e-6
                , delta
                , tau
            ) });
        }

            const auto
        d_D_d_TD_at_PT = d_density_d_temperature_density_at_pressure_temperature_dt (e.D, e.T);
            const auto
        d_D_d_TD_at_PT_fd = central_finite_difference <0> (
              r6::d_density_d_temperature_at_pressure_dt <double, double>
            , 1e-4
            , e.D
            , e.T
        );
        CHECK(d_D_d_TD_at_PT ==Approx { d_D_d_TD_at_PT_fd  });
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
    for (const auto& e: r6::detail::table_7)
    {
        if (e.T == 647.)
        {
            continue;
        }
        INFO ("D = ", e.D, ", T = ", e.T);
            const auto
        density = e.D;
            const auto
        temperature = e.T;
            const auto
        f = [] (double const& d, double const& t)
        {
            return massic_helmholtz_free_energy_dt (d, t);
        };
            const auto
        p = [] (double const& d, double const& t)
        {
            return pressure_dt (d, t);
        };
            const auto
        density_step = 1e-4 * density;
            const auto
        temperature_step = 1e-4 * temperature;
            const auto
        f_d = central_finite_difference <0, 1, 4> (
              f
            , density_step
            , density
            , temperature
        );
            const auto
        f_t = central_finite_difference <1, 1, 4> (
              f
            , temperature_step
            , density
            , temperature
        );
            const auto
        f_tt = central_finite_difference <1, 2, 4> (
              f
            , 10 * temperature_step
            , density
            , temperature
        );
            const auto
        p_d = central_finite_difference <0, 1, 4> (
              p
            , density_step
            , density
            , temperature
        );
            const auto
        p_t = central_finite_difference <1, 1, 4> (
              p
            , temperature_step
            , density
            , temperature
        );
            const auto
        helmholtz = massic_helmholtz_free_energy_dt (density, temperature);
            const auto
        pressure = pressure_dt (density, temperature);
            const auto
        isochoric_heat_capacity
            = massic_isochoric_heat_capacity_dt (density, temperature);
            const auto
        close = [] (double const& expected)
        {
            return relative_approx (expected, 1e-8);
        };
        CHECK (
               pressure
            == close (density * density * f_d)
                   .scale (density * massic_gas_constant * temperature)
        );
        CHECK (massic_entropy_dt (density, temperature) == close (-f_t));
        CHECK (
               massic_internal_energy_dt (density, temperature)
            == close (helmholtz - temperature * f_t)
        );
        CHECK (
               massic_enthalpy_dt (density, temperature)
            == close (helmholtz - temperature * f_t + density * f_d)
        );
        CHECK (
               massic_gibbs_free_energy_dt (density, temperature)
            == close (helmholtz + density * f_d)
        );
        CHECK (isochoric_heat_capacity == close (-temperature * f_tt));
        CHECK (
               d_pressure_d_density_at_temperature_dt (density, temperature)
            == close (p_d)
        );
        CHECK (
               relative_pressure_coefficient_dt (density, temperature)
            == close (p_t / pressure)
        );
        CHECK (
               isothermal_stress_coefficient_dt (density, temperature)
            == close (density * density * p_d / pressure)
        );
        CHECK (
               isobaric_cubic_expansion_coefficient_dt (density, temperature)
            == close (p_t / (density * p_d))
        );
        CHECK (
               isothermal_compressibility_dt (density, temperature)
            == close (1 / (density * p_d))
        );
        CHECK (
               speed_of_sound_dt (density, temperature)
            == close (sqrt (
                     p_d
                   + temperature * p_t * p_t
                   / (density * density * isochoric_heat_capacity)
               ))
        );
    }
}
SUBCASE("isobaric heat capacity")
{
    // Its definition, c_p = (dh/dT)_p, by central differences (within
    // 6.7e-10 relative at the states of Table 7). Not next to the critical
    // point (647 K, 358 kg/m3), where c_p varies too steeply for them.
    for (const auto& e: r6::detail::table_7)
    {
        if (e.T == 647.)
        {
            continue;
        }
        INFO ("D = ", e.D, ", T = ", e.T);
            const auto
        pressure = pressure_dt (e.D, e.T);
            const auto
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
        CHECK (
               massic_isobaric_heat_capacity_dt (e.D, e.T)
            == relative_approx (d_enthalpy_d_temperature_at_pressure, 1e-8)
        );
    }
}
} // TEST_CASE("r6.hpp")
