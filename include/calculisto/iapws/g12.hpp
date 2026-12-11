#pragma once
#include "detail/common.hpp"
#include "detail/root_finding.hpp"
#include <cmath>
#include <limits>

    namespace
calculisto::thermodynamics::h2o::iapws::g12
{
    inline namespace
g12_15
{
    namespace
detail
{
        inline constexpr auto
    omega_0 = 0.5212269;
        inline constexpr auto
    L_0 = 0.76317954;
        inline constexpr auto
    k_0 = 0.072158686;
        inline constexpr auto
    k_1 = -0.31569232;
        inline constexpr auto
    k_2 = 5.2992608;
        inline constexpr auto
    T_LL = 228.2;
        inline constexpr auto
    rho_0 = 1081.6482;
        inline constexpr auto
    R = 461.523087;
        inline constexpr auto
    pi_0 = 300e6 / rho_0 / R / T_LL;

        inline constexpr auto
    c = array_t
    {
          -8.1570681381655
        ,  1.2875032
        ,  7.0901673598012
        , -3.2779161e-2
        ,  7.3703949e-1
        , -2.1628622e-1
        , -5.1782479
        ,  4.2293517e-4
        ,  2.3592109e-2
        ,  4.3773754
        , -2.9967770e-3
        , -9.6558018e-1
        ,  3.7595286
        ,  1.2632441
        ,  2.8542697e-1
        , -8.5994947e-1
        , -3.2916153e-1
        ,  9.0019616e-2
        ,  8.1149726e-2
        , -3.2788213
    };

        inline constexpr auto
    a = array_t
    {
           0.
        ,  0.
        ,  1.
        , -0.2555
        ,  1.5762
        ,  1.6400
        ,  3.6385
        , -0.3828
        ,  1.6219
        ,  4.3287
        ,  3.4763
        ,  5.1556
        , -0.3593
        ,  5.0361
        ,  2.9786
        ,  6.2373
        ,  4.0460
        ,  5.3558
        ,  9.0157
        ,  1.2194
    };

        inline constexpr auto
    b = array_t
    {
           0.
        ,  1.
        ,  0.
        ,  2.1051
        ,  1.1422
        ,  0.9510
        ,  0.
        ,  3.6402
        ,  2.0760
        , -0.0016
        ,  2.2769
        ,  0.0008
        ,  0.3706
        , -0.3975
        ,  2.9730
        , -0.3180
        ,  2.9805
        ,  2.9265
        ,  0.4456
        ,  0.1298
    };

        inline constexpr auto
    d = array_t
    {
           0.
        ,  0.
        ,  0.
        , -0.0016
        ,  0.6894
        ,  0.0130
        ,  0.0002
        ,  0.0435
        ,  0.0500
        ,  0.0004
        ,  0.0528
        ,  0.0147
        ,  0.8584
        ,  0.9924
        ,  1.0041
        ,  1.0961
        ,  1.0228
        ,  1.0303
        ,  1.6180
        ,  0.5213
    };

        constexpr auto
    omega (auto const& pi) noexcept
    {
        return 2. + omega_0 * pi;
    }

// K_2 of Eq. (5), in the type of the computation: std::sqrt isn't constexpr.
        template <class T>
        constexpr auto
    K_2 () noexcept
    {
            using std::sqrt;
        return sqrt (1. + T (k_2) * k_2);
    }

        constexpr auto
    K_1 (auto const& tau, auto const& pi) noexcept
    {
            using std::pow, std::sqrt;
        return sqrt (
              pow (1. + k_0 * k_2 + k_1 * (pi - k_2 * tau), 2.)
            - 4. * k_0 * k_1 * k_2 * (pi - k_2 * tau)
        );
    }

        constexpr auto
    L (auto const& tau, auto const& pi) noexcept
    {
        return L_0 * K_2 <decltype (tau + pi)> () / 2. / k_1 / k_2 * (
              1. + k_0 * k_2
            + k_1 * (pi + k_2 * tau) - K_1 (tau, pi)
        );
    }

        constexpr auto
    L_t (auto const& tau, auto const& pi) noexcept
    {
        return (L_0 * K_2 <decltype (tau + pi)> ()) / 2. * (1.
            + (1. - k_0 * k_2 + k_1 * (pi - k_2 * tau)) / K_1 (tau, pi)
        );
    }

        constexpr auto
    L_p (auto const& tau, auto const& pi) noexcept
    {
        return (L_0 * K_2 <decltype (tau + pi)> ()
            * (K_1 (tau, pi) + k_0 * k_2 - k_1 * pi + k_1 * k_2 * tau - 1.)
        ) / (2. * k_2 * K_1 (tau, pi));
    }

        constexpr auto
    L_tt (auto const& tau, auto const& pi) noexcept
    {
            using std::pow;
        return -2. * L_0 * K_2 <decltype (tau + pi)> () * k_0 * k_1 * k_2 * k_2
            / pow (K_1 (tau, pi), 3.);
    }

        constexpr auto
    L_tp (auto const& tau, auto const& pi) noexcept
    {
            using std::pow;
        return 2. * L_0 * K_2 <decltype (tau + pi)> () * k_0 * k_1 * k_2
            / pow (K_1 (tau, pi), 3.);
    }

        constexpr auto
    L_pp (auto const& tau, auto const& pi) noexcept
    {
            using std::pow;
        return -2. * L_0 * K_2 <decltype (tau + pi)> () * k_0 * k_1
            / pow (K_1 (tau, pi), 3.);
    }

// Psi_r of Eq. (3), and its derivatives of Table 3.
        constexpr auto
    Psi_r (auto const& tau, auto const& pi) noexcept
    {
            auto const
        tau_ = tau + 1.;
            auto const
        pi_ = pi + pi_0;
        return sum (c * pow (tau_, a) * pow (pi_, b) * exp (-d * pi_));
    }

        constexpr auto
    Psi_r_t (auto const& tau, auto const& pi) noexcept
    {
            auto const
        tau_ = tau + 1.;
            auto const
        pi_ = pi + pi_0;
        return sum (
            c * a * pow (tau_, a - 1.) * pow (pi_, b) * exp (-d * pi_)
        );
    }

        constexpr auto
    Psi_r_p (auto const& tau, auto const& pi) noexcept
    {
            auto const
        tau_ = tau + 1.;
            auto const
        pi_ = pi + pi_0;
        return sum (
              c * pow (tau_, a) * pow (pi_, b - 1.) * (b - d * pi_)
            * exp (-d * pi_)
        );
    }

        constexpr auto
    Psi_r_tt (auto const& tau, auto const& pi) noexcept
    {
            auto const
        tau_ = tau + 1.;
            auto const
        pi_ = pi + pi_0;
        return sum (
              c * a * (a - 1.) * pow (tau_, a - 2.) * pow (pi_, b)
            * exp (-d * pi_)
        );
    }

        constexpr auto
    Psi_r_tp (auto const& tau, auto const& pi) noexcept
    {
            auto const
        tau_ = tau + 1.;
            auto const
        pi_ = pi + pi_0;
        return sum (
              c * a * pow (tau_, a - 1.) * pow (pi_, b - 1.) * (b - d * pi_)
            * exp (-d * pi_)
        );
    }

        constexpr auto
    Psi_r_pp (auto const& tau, auto const& pi) noexcept
    {
            auto const
        tau_ = tau + 1.;
            auto const
        pi_ = pi + pi_0;
        return sum (
              c * pow (tau_, a) * pow (pi_, b - 2.)
            * (pow (d * pi_ - b, 2.) - b) * exp (-d * pi_)
        );
    }

// The root x of Eq. (8), found by Brent's method in the intervals of
// Table 4, or NaN where they don't contain it (below the homogeneous ice
// nucleation curve).
        template <class T>
        constexpr auto
    get_x (T const& tau, T const& pi) noexcept
    {
            using std::log, std::exp, std::fmin;
            auto
        f = [&] (auto const x)
        {
                using std::log;
            return
                  L (tau, pi)
                + log (x / (1. - x))
                + omega (pi) * (1. - 2. * x)
            ;
        };
            auto const
        L_ = L (tau, pi);
            auto const
        omega_ = omega (pi);
            T
        low;
            T
        hig;
            auto const
        a_ = (10. / 9.) * (log (19.) - L_);
            auto const
        b_ = (50. / 49.) * (log (99.) - L_);
        if (omega_ < a_)
        {
            low = 0.049;
            hig = 0.5;
        }
        else if (a_ <= omega_ and omega_ < b_)
        {
            low = 0.0099;
            hig = 0.051;
        }
        else
        {
            low = 0.99 * exp (-(50. / 49.) * L_ - omega_);
            hig = fmin (1.1 * exp (-L_ - omega_), 0.0101);
        }
        // Written so that NaN values of f, from NaN or infinite arguments,
        // give NaN too: root_finding::brent would take them for a sign
        // change, and iterate on them.
        if (not (f (low) * f (hig) <= 0.))
        {
            return std::numeric_limits <T>::quiet_NaN ();
        }
        // With a sign change, Brent's method converges and doesn't throw
        // (measured: at most 89 evaluations of f, on 823794 random arguments
        // up to 1e30).
        return root_finding::brent (f, low, hig);
    }

// The homogeneous ice nucleation curve, the lower limit in temperature of
// the range of validity of the equation of state (Sec. 4): the pressure on
// it, Eq. (18), from 235.15 K at 0.1 MPa down to the intersection, and its
// derivative; the temperature on it, Eq. (19), from the intersection to
// 1500 MPa. The curve is V-shaped: the temperature decreases with the
// pressure along Eq. (18), and increases along Eq. (19).
        constexpr auto
    homogeneous_ice_nucleation_pressure_t (auto const& temperature) noexcept
    {
            using std::pow;
            auto const
        theta = temperature / 235.15;
        return (
              0.1
            + 228.27 * (1. - pow (theta, 6.243))
            + 15.724 * (1. - pow (theta, 79.81))
        ) * 1e6;
    }

        constexpr auto
    d_homogeneous_ice_nucleation_pressure_d_temperature_t (
        auto const& temperature
    ) noexcept {
            using std::pow;
            auto const
        theta = temperature / 235.15;
        return -(
              228.27 * 6.243 * pow (theta, 6.243 - 1.)
            + 15.724 * 79.81 * pow (theta, 79.81 - 1.)
        ) * 1e6 / 235.15;
    }

        constexpr auto
    homogeneous_ice_nucleation_temperature_p (auto const& pressure) noexcept
    {
            auto const
        p = pressure / 1e6;
        return
              172.82
            + 0.03718 * p
            + 3.403e-5 * p * p
            - 1.573e-8 * p * p * p
        ;
    }

// The pressure where Eqs. (18) and (19) intersect, about 198.9 MPa and
// 181.4 K (Sec. 4): Eq. (18) applies below it, Eq. (19) above it. Computed
// as the root of Eq. (18) at the temperature of Eq. (19), in long double,
// and rounded to double.
        inline constexpr auto
    homogeneous_ice_nucleation_intersection_pressure = 198871388.77680943;

// The state at a temperature and a pressure: those, the reduced temperature
// and pressure, Eq. (2), the fraction x of the low-density structure, the
// root of Eq. (8), and the order parameter phi and the susceptibility chi,
// Eq. (12). Each property computes it once.
        template <class T>
        struct
    state_t
    {
            T
        temperature, pressure, tau, pi, x, phi, chi;
    };

        constexpr auto
    state_tp (auto const& temperature, auto const& pressure) noexcept
    {
        // The type of the computation: that of the arguments, at least
        // double.
            using
        value_t = decltype (temperature * pressure * 1.);
            auto const
        tau = value_t (temperature) / T_LL - 1.;
            auto const
        pi = value_t (pressure) / rho_0 / R / T_LL;
            auto const
        x = get_x (tau, pi);
            auto const
        phi = 2. * x - 1.;
            auto const
        chi = 1. / (2. / (1. - phi * phi) - omega (pi));
        return state_t <value_t> {
              value_t (temperature)
            , value_t (pressure)
            , tau
            , pi
            , x
            , phi
            , chi
        };
    }

// The properties at a state: the massic Gibbs free energy, Eq. (1), the
// properties of Eqs. (13) to (17), and those that follow from them by the
// thermodynamic relations.
        template <class T>
        constexpr auto
    massic_gibbs_free_energy (state_t <T> const& state) noexcept
    {
            using std::log;
            auto const
        [temperature, pressure, tau, pi, x, phi, chi] = state;
        return R * T_LL * ((tau + 1.) * (
              x * L (tau, pi)
            + x * log (x)
            + (1. - x) * log (1. - x)
            + omega (pi) * x * (1. - x)
        ) + Psi_r (tau, pi));
    }

        template <class T>
        constexpr auto
    massic_volume (state_t <T> const& state) noexcept
    {
            auto const
        [temperature, pressure, tau, pi, x, phi, chi] = state;
        return (
              (tau + 1) / 2.
              * (omega_0 / 2. * (1 - phi * phi) + L_p (tau, pi) * (phi + 1.))
            + Psi_r_p (tau, pi)
        ) / rho_0;
    }

        template <class T>
        constexpr auto
    density (state_t <T> const& state) noexcept
    {
        return 1. / massic_volume (state);
    }

        template <class T>
        constexpr auto
    massic_entropy (state_t <T> const& state) noexcept
    {
            using std::log;
            auto const
        [temperature, pressure, tau, pi, x, phi, chi] = state;
        return - R * ((tau + 1.) * L_t (tau, pi) / 2. * (phi + 1.) + (
              x * L (tau, pi)
            + x * log (x)
            + (1. - x) * log (1. - x)
            + omega (pi) * x * (1. - x)
        ) + Psi_r_t (tau, pi));
    }

        template <class T>
        constexpr auto
    isothermal_compressibility (state_t <T> const& state) noexcept
    {
            using std::pow;
            auto const
        [temperature, pressure, tau, pi, x, phi, chi] = state;
        return density (state) / rho_0 / rho_0 / R / T_LL * (
            (tau + 1.) / 2. * (
                  chi * pow (L_p (tau, pi) - omega_0 * phi, 2.)
                  - (phi + 1.) * L_pp (tau, pi)
            )
        - Psi_r_pp (tau, pi));
    }

        template <class T>
        constexpr auto
    isobaric_cubic_expansion_coefficient (state_t <T> const& state) noexcept
    {
            auto const
        [temperature, pressure, tau, pi, x, phi, chi] = state;
        return density (state) / rho_0 / T_LL * (
              L_tp (tau, pi) / 2. * (tau + 1.) * (phi + 1.)
            + 0.5 * (
                  omega_0 * (1. - phi * phi) / 2.
                + L_p (tau, pi) * (phi + 1.)
              )
            - (tau + 1.) * L_t (tau, pi) / 2. * chi
                * (L_p (tau, pi) - omega_0 * phi)
            + Psi_r_tp (tau, pi)
        );
    }

        template <class T>
        constexpr auto
    massic_isobaric_heat_capacity (state_t <T> const& state) noexcept
    {
            using std::pow;
            auto const
        [temperature, pressure, tau, pi, x, phi, chi] = state;
        return -R * (tau + 1.) * (
              L_t (tau, pi) * (phi + 1)
            + 0.5 * (tau + 1.) * (
                  L_tt (tau, pi) * (phi + 1)
                - pow (L_t (tau, pi), 2.) * chi
              )
            + Psi_r_tt (tau, pi)
        );
    }

        template <class T>
        constexpr auto
    massic_isochoric_heat_capacity (state_t <T> const& state) noexcept
    {
            using std::pow;
        return massic_isobaric_heat_capacity (state)
            - state.temperature
            * pow (isobaric_cubic_expansion_coefficient (state), 2)
            / density (state)
            / isothermal_compressibility (state)
        ;
    }

        template <class T>
        constexpr auto
    massic_enthalpy (state_t <T> const& state) noexcept
    {
        return massic_gibbs_free_energy (state)
            + state.temperature * massic_entropy (state)
        ;
    }

        template <class T>
        constexpr auto
    massic_internal_energy (state_t <T> const& state) noexcept
    {
        return massic_gibbs_free_energy (state)
            + state.temperature * massic_entropy (state)
            - state.pressure * massic_volume (state)
        ;
    }

        template <class T>
        constexpr auto
    massic_helmholtz_free_energy (state_t <T> const& state) noexcept
    {
        return massic_gibbs_free_energy (state)
            - state.pressure * massic_volume (state)
        ;
    }

        template <class T>
        constexpr auto
    isentropic_compressibility (state_t <T> const& state) noexcept
    {
            using std::pow;
        return isothermal_compressibility (state)
            - state.temperature * massic_volume (state)
            * pow (isobaric_cubic_expansion_coefficient (state), 2)
            / massic_isobaric_heat_capacity (state)
        ;
    }

        template <class T>
        constexpr auto
    speed_of_sound (state_t <T> const& state) noexcept
    {
            using std::pow;
        return pow (
              density (state)
            * isothermal_compressibility (state)
            * massic_isochoric_heat_capacity (state)
            / massic_isobaric_heat_capacity (state)
            , - 0.5
        );
    }
} // namespace detail

#define CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS(NAME)                        \
    constexpr auto                                                           \
NAME##_tp (                                                                  \
      auto const& temperature                                                \
    , auto const& pressure                                                   \
) noexcept {                                                                 \
    return detail::NAME (detail::state_tp (temperature, pressure));          \
}                                                                            \
    constexpr auto                                                           \
NAME##_pt (                                                                  \
      auto const& pressure                                                   \
    , auto const& temperature                                                \
) noexcept {                                                                 \
    return NAME##_tp (temperature, pressure);                                \
}
CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS(massic_volume)
CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS(density)
CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS(massic_entropy)
CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS(isothermal_compressibility)
CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS(isobaric_cubic_expansion_coefficient)
CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS(massic_isobaric_heat_capacity)
CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS(massic_isochoric_heat_capacity)
CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS(speed_of_sound)
CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS(massic_gibbs_free_energy)
CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS(massic_enthalpy)
CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS(massic_internal_energy)
CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS(massic_helmholtz_free_energy)
CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS(isentropic_compressibility)
#undef CALCULISTO_IAPWS_G12_GENERATE_FUNCTIONS

} // namespace g12_15
} // namespace calculisto::thermodynamics::h2o::iapws::g12
