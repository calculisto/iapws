#include <doctest/doctest.h>
#include "test_tools.hpp"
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
    // The inversions at the states of Table 7 of R6-95(2018), with their
    // exact pressures (r6::pressure_dt; the pressures of the table are
    // rounded to 9 digits, which the inversion in the liquid amplifies),
    // against r6: within 1e-11 relative (measured: 6.3e-13 for the density,
    // 3.7e-14 for the temperature, 2.8e-12 for the properties, at 647 K).
        const auto
    close = [] (double const& expected)
    {
        return relative_approx (expected, 1e-11);
    };
    for(const auto& e: r6::detail::table_7)
    {
        INFO ("D = ", e.D, ", T = ", e.T);
            const auto
        pressure = r6::pressure_dt (e.D, e.T);
            const auto
        guess = r7::density_pt (pressure, e.T);

        // Density, without and with an initial guess and info.
        CHECK (density_pt (pressure, e.T) == close (e.D));
        CHECK (density_tp (e.T, pressure) == close (e.D));
        CHECK (density_pt (pressure, e.T, guess) == close (e.D));
        CHECK (density_tp (e.T, pressure, guess) == close (e.D));
        CHECK (
               density_pt (pressure, e.T, guess, info::evaluations).first
            == close (e.D)
        );
        CHECK (
               density_tp (e.T, pressure, guess, info::evaluations).first
            == close (e.D)
        );

        // Temperature
        CHECK (temperature_pd (pressure, e.D) == close (e.T));
        CHECK (temperature_dp (e.D, pressure) == close (e.T));

        // Properties, in each form.
            const auto
        isochoric_heat_capacity
            = r6::massic_isochoric_heat_capacity_dt (e.D, e.T);
        CHECK (
               massic_isochoric_heat_capacity_pt (pressure, e.T)
            == close (isochoric_heat_capacity)
        );
        CHECK (
               massic_isochoric_heat_capacity_tp (e.T, pressure, guess)
            == close (isochoric_heat_capacity)
        );
        CHECK (
               massic_isochoric_heat_capacity_pt (
                  pressure
                , e.T
                , guess
                , info::evaluations
               ).first
            == close (isochoric_heat_capacity)
        );
            const auto
        speed = r6::speed_of_sound_dt (e.D, e.T);
        CHECK (speed_of_sound_tp (e.T, pressure) == close (speed));
        CHECK (speed_of_sound_pt (pressure, e.T, guess) == close (speed));
        CHECK (
               speed_of_sound_tp (e.T, pressure, guess, info::evaluations).first
            == close (speed)
        );
            const auto
        entropy = r6::massic_entropy_dt (e.D, e.T);
        CHECK (massic_entropy_pt (pressure, e.T) == close (entropy));
        CHECK (massic_entropy_tp (e.T, pressure, guess) == close (entropy));
        CHECK (
               massic_entropy_pt (pressure, e.T, guess, info::evaluations).first
            == close (entropy)
        );
        CHECK (
               massic_helmholtz_free_energy_pt (pressure, e.T)
            == close (r6::massic_helmholtz_free_energy_dt (e.D, e.T))
        );
    }
    {
            const auto
        [ r, i ] = density_tp (300.0,  0.992418352e-1 * 1e6, info::convergence);
        CHECK(i.convergence.size () > 1);
    }
    SUBCASE ("Properties at given pressure and temperature")
    {
        // The properties of the forms _pt and _tp, without and with an
        // initial guess and info, against those of r6 at the states of
        // Table 7 with their exact pressures: within 1e-10 relative
        // (measured: 5.4e-11, for alpha_p and beta_p of the liquid at 1 bar,
        // which divide by the pressure).
        for (auto const& e: r6::detail::table_7)
        {
            INFO ("D = ", e.D, ", T = ", e.T);
                const auto
            pressure = r6::pressure_dt (e.D, e.T);
                const auto
            check = [] (
                  auto const& expected
                , auto const& pt
                , auto const& tp
                , auto const& pt_info
                , auto const& tp_guess
            ){
                CHECK (pt == relative_approx (expected, 1e-10));
                CHECK (tp == relative_approx (expected, 1e-10));
                CHECK (pt_info.first == relative_approx (expected, 1e-10));
                CHECK (tp_guess == relative_approx (expected, 1e-10));
            };
                const auto
            guess = 1.001 * e.D;
            #define CHECK_PROPERTY(NAME)                                    \
                INFO (#NAME);                                               \
                check (                                                     \
                      r6::NAME##_dt (e.D, e.T)                              \
                    , NAME##_pt (pressure, e.T)                             \
                    , NAME##_tp (e.T, pressure)                             \
                    , NAME##_pt (pressure, e.T, info::evaluations)          \
                    , NAME##_tp (e.T, pressure, guess, info::none)          \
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
            CHECK_PROPERTY (isobaric_cubic_expansion_coefficient)
            CHECK_PROPERTY (isothermal_compressibility)
            CHECK_PROPERTY (joule_thomson_coefficient)
            CHECK_PROPERTY (isothermal_throttling_coefficient)
            CHECK_PROPERTY (isentropic_temperature_pressure_coefficient)
            CHECK_PROPERTY (isentropic_compressibility)
            CHECK_PROPERTY (d_pressure_d_density_at_temperature)
            #undef CHECK_PROPERTY
        }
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
            CHECK_PROPERTY (isobaric_cubic_expansion_coefficient)
            CHECK_PROPERTY (isothermal_compressibility)
            CHECK_PROPERTY (joule_thomson_coefficient)
            CHECK_PROPERTY (isothermal_throttling_coefficient)
            CHECK_PROPERTY (isentropic_temperature_pressure_coefficient)
            CHECK_PROPERTY (isentropic_compressibility)
            CHECK_PROPERTY (d_pressure_d_density_at_temperature)
            #undef CHECK_PROPERTY
        }
    }
    SUBCASE ("Saturation")
    {
            using namespace r6::detail;
        // Table 13.1 of Wagner and Pruß (2002), whose values have 3 to 6
        // significant digits: within the largest rounding of each column
        // (pressure 7.7e-4, liquid density 1.4e-5, vapour density 9.7e-4
        // relative; measured: 5.6e-4, 9.9e-6, 7.3e-4).
        for (auto i = 0u; i < table_13_1_liquid.size (); ++i)
        {
                const auto
            temperature = table_13_1_liquid.at (i).T;
            INFO("Temperature = ", temperature);
                const auto
            [ pressure, density_liquid, density_gas ]
                = saturation_pressure_t (temperature);
            CHECK (
                   pressure
                == relative_approx (table_13_1_liquid[i].P * 1e6, 8e-4)
            );
            CHECK (
                   density_liquid
                == relative_approx (table_13_1_liquid[i].D, 1.5e-5)
            );
            CHECK (
                   density_gas
                == relative_approx (table_13_1_gas.at (i).D, 1e-3)
            );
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
            pi =
                  pressure
                / massic_gas_constant
                / temperature
                / critical_density
            ;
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
        // Here because it needs r6_inverse. Against central differences of
        // order 4 of the density at the pressure of each state of Table 7,
        // with a relative step of 1e-4: within 1e-8 relative (measured:
        // 5.1e-9). Next to the critical point (647 K, 358 kg/m3), the
        // density varies too steeply with the temperature for that step:
        // there, a step of 1e-8 and a tolerance of 1e-6 (measured: 7.4e-8).
        for(const auto& e: r6::detail::table_7)
        {
            INFO("D= ", e.D, ", T= ", e.T);
                const auto
            near_critical = e.T == 647.;
                const auto
            temperature_step = (near_critical ? 1e-8 : 1e-4) * e.T;
                const auto
            tolerance = near_critical ? 1e-6 : 1e-8;
                const auto
            pressure = r6::pressure_dt (e.D, e.T);
                const auto
            density = [] (double const& t, double const& p)
            {
                return r6_inverse::density_tp (t, p);
            };
                const auto
            d_density_d_temperature = [] (double const& t, double const& p)
            {
                return d_density_d_temperature_at_pressure_dt (
                      r6_inverse::density_tp (t, p)
                    , t
                );
            };
            CHECK (
                   d_density_d_temperature_at_pressure_dt (e.D, e.T)
                == relative_approx (
                         central_finite_difference <0, 1, 4> (
                              density
                            , temperature_step
                            , e.T
                            , pressure
                         )
                       , tolerance
                   )
            );
            CHECK (
                   d2_density_d_temperature2_at_pressure_dt (e.D, e.T)
                == relative_approx (
                         central_finite_difference <0, 1, 4> (
                              d_density_d_temperature
                            , temperature_step
                            , e.T
                            , pressure
                         )
                       , tolerance
                   )
            );
        }
    }
} // TEST_CASE("r6_inverse.hpp")
