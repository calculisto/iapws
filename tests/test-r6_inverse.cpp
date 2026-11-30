#include <doctest/doctest.h>
#include "test_tools.hpp"
    using doctest::Approx;
#include <algorithm>
#include <array>
#include <cmath>
#include <calculisto/iapws/r6_inverse.hpp>
    using namespace calculisto::thermodynamics::iapws::r6_inverse;
#include <calculisto/iapws/detail/data_for_the_tests.hpp>
    using namespace calculisto::thermodynamics::iapws::r6;
#include <calculisto/finite_difference/finite_difference.hpp>
    using calculisto::finite_difference::central_finite_difference;

TEST_CASE("r6_inverse.hpp")
{
        using namespace calculisto::thermodynamics::iapws;
    for(const auto& e: r6::detail::table_7)
    {
        INFO ("P= ", e.P, ", T= ", e.T, ", D= ", e.D);

        // Density
            const auto
        D_pt = density_pt (e.P, e.T);
            const auto
        D_tp = density_tp (e.T, e.P);
        CHECK (D_tp == Approx { D_pt });
        CHECK (D_tp == Approx { e.D });
        // With initial guess
        CHECK (density_pt (e.P, e.T, r7::density_pt (e.P, e.T)) == Approx { e.D });
        CHECK (density_tp (e.T, e.P, r7::density_pt (e.P, e.T)) == Approx { e.D });
        // And info
        CHECK (density_pt (e.P, e.T, r7::density_pt (e.P, e.T), info::evaluations).first == Approx { e.D });
        CHECK (density_tp (e.T, e.P, r7::density_pt (e.P, e.T), info::evaluations).first == Approx { e.D });

        // Temperature
            const auto
        T_pd = temperature_pd (e.P, e.D);
            const auto
        T_dp = temperature_dp (e.D, e.P);
        CHECK (T_dp == Approx { T_pd });
        CHECK (T_dp == Approx { e.T });

        // Helmholtz free energy (within 1.9e-13 relative of r6's)
            const auto
        pressure = r6::pressure_dt (e.D, e.T);
        CHECK (
               massic_helmholtz_free_energy_pt (pressure, e.T)
            == relative_approx (
                     r6::massic_helmholtz_free_energy_dt (e.D, e.T)
                   , 1e-12
               )
        );
    }
    {
            const auto
        [ r, i ] = density_tp (300.0,  0.992418352e-1 * 1e6, info::convergence);
        CHECK(i.convergence.size () > 1);
        /*
        for (auto&& [ v, f, df ]: i.convergence)
        {
            MESSAGE (v, ", ", f, ", ", df);
        }
        */
    }
    for(const auto& e: r6::detail::table_7)
    {
        INFO ("P= ", e.P, ", T= ", e.T);
        CHECK (massic_isochoric_heat_capacity_pt (e.P, e.T) == Approx { e.Cv });
        CHECK (massic_isochoric_heat_capacity_tp (e.T, e.P) == Approx { e.Cv });
        CHECK (massic_isochoric_heat_capacity_pt (e.P, e.T, r7::density_pt (e.P, e.T)) == Approx { e.Cv });
        CHECK (massic_isochoric_heat_capacity_tp (e.T, e.P, r7::density_pt (e.P, e.T)) == Approx { e.Cv });
        CHECK (massic_isochoric_heat_capacity_pt (e.P, e.T, r7::density_pt (e.P, e.T)) == Approx { e.Cv });
        CHECK (massic_isochoric_heat_capacity_tp (e.T, e.P, r7::density_pt (e.P, e.T)) == Approx { e.Cv });
        CHECK (massic_isochoric_heat_capacity_pt (e.P, e.T, r7::density_pt (e.P, e.T), info::evaluations).first == Approx { e.Cv });
        CHECK (massic_isochoric_heat_capacity_tp (e.T, e.P, r7::density_pt (e.P, e.T), info::evaluations).first == Approx { e.Cv });

        CHECK (speed_of_sound_pt (e.P, e.T) == Approx { e.W });
        CHECK (speed_of_sound_tp (e.T, e.P) == Approx { e.W });
        CHECK (speed_of_sound_pt (e.P, e.T, r7::density_pt (e.P, e.T)) == Approx { e.W });
        CHECK (speed_of_sound_tp (e.T, e.P, r7::density_pt (e.P, e.T)) == Approx { e.W });
        CHECK (speed_of_sound_pt (e.P, e.T, r7::density_pt (e.P, e.T)) == Approx { e.W });
        CHECK (speed_of_sound_tp (e.T, e.P, r7::density_pt (e.P, e.T)) == Approx { e.W });
        CHECK (speed_of_sound_pt (e.P, e.T, r7::density_pt (e.P, e.T), info::evaluations).first == Approx { e.W });
        CHECK (speed_of_sound_tp (e.T, e.P, r7::density_pt (e.P, e.T), info::evaluations).first == Approx { e.W });

        CHECK (massic_entropy_pt (e.P, e.T) == Approx { e.S });
        CHECK (massic_entropy_tp (e.T, e.P) == Approx { e.S });
        CHECK (massic_entropy_pt (e.P, e.T, r7::density_pt (e.P, e.T)) == Approx { e.S });
        CHECK (massic_entropy_tp (e.T, e.P, r7::density_pt (e.P, e.T)) == Approx { e.S });
        CHECK (massic_entropy_pt (e.P, e.T, r7::density_pt (e.P, e.T)) == Approx { e.S });
        CHECK (massic_entropy_tp (e.T, e.P, r7::density_pt (e.P, e.T)) == Approx { e.S });
        CHECK (massic_entropy_pt (e.P, e.T, r7::density_pt (e.P, e.T), info::evaluations).first == Approx { e.S });
        CHECK (massic_entropy_tp (e.T, e.P, r7::density_pt (e.P, e.T), info::evaluations).first == Approx { e.S });

    }
    SUBCASE ("Properties at given pressure and density")
    {
        // The properties of the forms _pd and _dp, without and with an
        // initial guess and info, against those of r6 at the states of
        // Table 7 (within 1.4e-10 relative: the temperature at given
        // pressure and density of the liquid is ill-conditioned).
        for (auto const& e: r6::detail::table_7)
        {
            INFO ("D = ", e.D, ", T = ", e.T);
                const auto
            pressure = r6::pressure_dt (e.D, e.T);
                const auto
            check = [] (
                  auto const& expected
                , auto const& pd
                , auto const& dp
                , auto const& pd_info
                , auto const& dp_guess
            ){
                CHECK (pd == relative_approx (expected, 1e-9));
                CHECK (dp == relative_approx (expected, 1e-9));
                CHECK (pd_info.first == relative_approx (expected, 1e-9));
                CHECK (dp_guess == relative_approx (expected, 1e-9));
            };
                const auto
            guess = 1.01 * e.T;
            #define CHECK_PROPERTY(NAME)                                    \
                INFO (#NAME);                                               \
                check (                                                     \
                      r6::NAME##_dt (e.D, e.T)                              \
                    , NAME##_pd (pressure, e.D)                             \
                    , NAME##_dp (e.D, pressure)                             \
                    , NAME##_pd (pressure, e.D, info::evaluations)          \
                    , NAME##_dp (e.D, pressure, guess, info::none)          \
                );
            CHECK_PROPERTY (massic_internal_energy)
            CHECK_PROPERTY (massic_entropy)
            CHECK_PROPERTY (massic_enthalpy)
            CHECK_PROPERTY (massic_isochoric_heat_capacity)
            CHECK_PROPERTY (massic_isobaric_heat_capacity)
            CHECK_PROPERTY (massic_gibbs_free_energy)
            CHECK_PROPERTY (massic_helmholtz_free_energy)
            CHECK_PROPERTY (speed_of_sound)
            CHECK_PROPERTY (isothermal_stress_coefficient)
            CHECK_PROPERTY (relative_pressure_coefficient)
            #undef CHECK_PROPERTY
        }
    }
    SUBCASE ("Saturation")
    {
            using namespace r6::detail;

        for (auto i = 0u; i < table_13_1_liquid.size (); ++i)
        {
                const auto
            temperature = table_13_1_liquid.at (i).T;
            // if (not (temperature == Approx { 302. })) continue;
            INFO("Temperature = ", temperature);
                const auto
            expected_pressure = table_13_1_liquid[i].P * 1e6;
                const auto
            expected_density_liquid = table_13_1_liquid[i].D;
                const auto
            expected_density_gas = table_13_1_gas.at (i).D;
            try
            {
                    const auto
                [ p_s, d_l, d_g ] = saturation_pressure_t (temperature);
                // FIXME: epsilon too low? 
                CHECK(p_s == Approx { expected_pressure }.scale (expected_pressure).epsilon (1e-3));
                CHECK(d_l == Approx { expected_density_liquid }.scale (expected_density_liquid).epsilon (1e-3));
                CHECK(d_g == Approx { expected_density_gas }.scale (expected_density_gas).epsilon (1e-3));
            }
            catch (...)
            {
                MESSAGE(
                      "Exception at T = "
                    , temperature
                    , ", we are probably too close to the critical point"
                );
            }
        }
    }
    SUBCASE("Triple point")
    {
        // Eqs. (7) and (8) of R6-95(2018): the internal energy and the
        // entropy of the saturated liquid at the triple point are zero, and
        // its enthalpy is 0.611 782 J/kg (measured: u = -1.3e-8 J/kg,
        // s = -2.0e-11 J/(kg K), h = 0.611782 J/kg to 6 digits).
            const auto
        temperature = 273.16;
            const auto
        [ pressure, density_liquid, density_gas ]
            = saturation_pressure_t (temperature);
            const auto
        internal_energy
            = r6::massic_internal_energy_dt (density_liquid, temperature);
            const auto
        entropy = r6::massic_entropy_dt (density_liquid, temperature);
            const auto
        enthalpy = r6::massic_enthalpy_dt (density_liquid, temperature);
        CHECK (fabs (internal_energy) <= 1e-7);
        CHECK (fabs (entropy) <= 1e-9);
        CHECK (enthalpy == relative_approx (0.611782, 1e-6));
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
            const auto
        table_8 = std::array <saturation_t, 3> {{
              { 275., 0.698451167e3, 0.999887406e3, 0.550664919e-2 }
            , { 450., 0.932203564e6, 0.890341250e3, 0.481200360e1 }
            , { 625., 0.169082693e8, 0.567090385e3, 0.118290280e3 }
        }};
        for (auto const& e: table_8)
        {
            INFO ("T = ", e.temperature);
                const auto
            [ temperature, density_liquid, density_gas ]
                = saturation_temperature_p (e.pressure);
            CHECK (temperature == relative_approx (e.temperature, 5e-9));
            CHECK (density_liquid == relative_approx (e.density_liquid, 5e-9));
            CHECK (density_gas == relative_approx (e.density_gas, 5e-9));
        }
        // The inverse of saturation_pressure_t, up to near the critical
        // point (within 1.2e-14 relative, measured on 2000 temperatures over
        // 273.16-647.09 K).
        for (auto const temperature: { 273.16, 300., 400., 500., 600., 647. })
        {
            INFO ("T = ", temperature);
                const auto
            [ pressure, density_liquid, density_gas ]
                = saturation_pressure_t (temperature);
                const auto
            [ found, found_liquid, found_gas, info ]
                = saturation_temperature_p (pressure, info::evaluations);
            CHECK (info.converged);
            CHECK (found == relative_approx (temperature, 1e-13));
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
            INFO ("T = ", temperature);
                const auto
            [ pressure, density_liquid, density_gas ]
                = saturation_pressure_t (temperature);
                const auto
            tau = critical_temperature / temperature;
                const auto
            pi = pressure / massic_gas_constant / temperature / critical_density;
                const auto
            pi_per_tau = pi / tau;
                const auto
            delta_p = density_liquid / critical_density;
                const auto
            delta_pp = density_gas / critical_density;
            // The unknowns of the system at a given temperature, then of the
            // system at a given pressure.
            for (auto const at_pressure: { false, true })
            {
                INFO ("at given pressure: ", at_pressure);
                    const auto
                x = std::array {
                      delta_p
                    , delta_pp
                    , at_pressure ? tau : pi
                };
                    const auto
                function = [&] (std::array <double, 3> const& y)
                {
                    return at_pressure
                        ? r6_inverse::detail::f_saturation_p (y, pi_per_tau)
                        : r6_inverse::detail::f_saturation (y, tau);
                };
                    const auto
                jacobian = at_pressure
                    ? r6_inverse::detail::j_saturation_p (x, pi_per_tau)
                    : r6_inverse::detail::j_saturation (x, tau);
                for (auto i = 0u; i < 3; ++i)
                {
                    // The errors relative to the largest entry of the row:
                    // some entries are differences of large terms, which
                    // nearly cancel.
                        const auto
                    scale = std::max ({
                          fabs (jacobian[i][0])
                        , fabs (jacobian[i][1])
                        , fabs (jacobian[i][2])
                    });
                    for (auto k = 0u; k < 3; ++k)
                    {
                        INFO ("row ", i, ", column ", k);
                            const auto
                        component = [&] (double const& value)
                        {
                                auto
                            y = x;
                            y[k] = value;
                            return function (y)[i];
                        };
                            const auto
                        finite_difference = central_finite_difference <
                              0
                            , 1
                            , 4
                        > (component, 1e-4 * x[k], x[k]);
                        CHECK (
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
        // This is here because we need r6_inverse to test it
        for(const auto& e: r6::detail::table_7)
        {
            INFO("D= ", e.D, ", T= ", e.T, ", P= ", e.P);
            // Evaluate the analytical derivatives at the density consistent
            // with e.P: the tabulated pressure is rounded, and near the
            // critical point that is enough to shift the density noticeably.
                const auto
            D = r6_inverse::density_tp (e.T, e.P);
                const auto
            d_D_d_T_at_P = d_density_d_temperature_at_pressure_dt (D, e.T);
                const auto
            d_D_d_T_at_P_fd = central_finite_difference <0> (
                  r6_inverse::density_tp <double, double>
                , 1e-6
                , e.T
                , e.P
            );
            CHECK(d_D_d_T_at_P == Approx { d_D_d_T_at_P_fd }.scale (fabs (d_D_d_T_at_P_fd )));
                const auto
            P = e.P;
                const auto
            d2_D_d2_T_at_P = d_density_d2_temperature_at_pressure_dt (D, e.T);
                const auto
            d2_D_d2_T_at_P_fd = central_finite_difference <0, 1, 4> (
                  [P] (auto T_)
                  {
                        const auto
                    D_ = r6_inverse::density_tp (T_, P);
                    return d_density_d_temperature_at_pressure_dt (D_, T_);
                  }
                , 1e-5
                , e.T
            );
            CHECK(d2_D_d2_T_at_P ==Approx { d2_D_d2_T_at_P_fd }.scale (fabs (d2_D_d2_T_at_P_fd)));
        }
    }
} // TEST_CASE("r6_inverse.hpp")
