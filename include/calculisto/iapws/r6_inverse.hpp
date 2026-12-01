#pragma once
#include "r6.hpp"
#include "r7.hpp"
#include "detail/root_finding.hpp"
#include <array>
#include <cmath>

    namespace
calculisto::thermodynamics::iapws::r6_inverse
{
    inline namespace
r6_95_2016
{
    auto
initial_density_pt (
      auto const& pressure
    , auto const& temperature
){
    return (
            pressure > 100e6
        || (
               temperature > 1073.15
            && pressure > 50e6
        ))
    ? 1000.
    : r7::density_pt (pressure, temperature)
;
}

    template <info_tag_t InfoTag = info::tag::none>
    auto
density_pt (
      auto const& pressure
    , auto const& temperature
    , auto const& initial_guess
    , info_t <InfoTag> info = info::none
){
        using namespace r6;
        using namespace r6::detail;
        auto
    tau = critical_temperature / temperature;
    return root_finding::newton (
          [=](auto density)
          {
            return r6::pressure_dt (density, temperature) - pressure;
          }
        , [=](auto density)
          {
                using namespace detail;
                auto
            delta = density / critical_density;
            return (
                  1
                + 2 * delta * phi_r_d (delta, tau)
                + delta * delta * phi_r_dd (delta, tau)
            ) * massic_gas_constant * temperature;
          }
        , initial_guess
        , {}
        , info
    );
}
    template <info_tag_t InfoTag>
    auto
density_pt (
      auto const& pressure
    , auto const& temperature
    , info_t <InfoTag> info
){
    return density_pt (
          pressure
        , temperature
        , initial_density_pt (pressure, temperature)
        , info
    );
}
    auto
density_pt (
      auto const& pressure
    , auto const& temperature
){
    return density_pt (
          pressure
        , temperature
        , initial_density_pt (pressure, temperature)
        , info::none
    );
}
    template <info_tag_t InfoTag = info::tag::none>
    auto
density_tp (
      auto const& temperature
    , auto const& pressure
    , auto const& initial_guess
    , info_t <InfoTag> info = info::none
){
    return density_pt (pressure, temperature, initial_guess, info);
}
    template <info_tag_t InfoTag>
    auto
density_tp (
      auto const& temperature
    , auto const& pressure
    , info_t <InfoTag> info
){
    return density_pt (pressure, temperature, info);
}
    auto
density_tp (
      auto const& temperature
    , auto const& pressure
){
    return density_pt (pressure, temperature, info::none);
}

#define CALCULISTO_IAPWS_R6_INVERSE_GEN(NAME)                                \
    template <info_tag_t InfoTag = info::tag::none>                          \
    auto                                                                     \
NAME##_pt (                                                                  \
      auto const& pressure                                                   \
    , auto const& temperature                                                \
    , auto const& density_initial_guess                                      \
    , info_t <InfoTag> info = info::none                                     \
){                                                                           \
        const auto                                                           \
    d = density_pt (pressure, temperature, density_initial_guess, info);     \
    if constexpr (InfoTag != info::tag::none)                                \
    {                                                                        \
        return std::pair { r6::NAME##_dt (d.first, temperature), d.second }; \
    }                                                                        \
    else                                                                     \
    {                                                                        \
        return r6::NAME##_dt (d, temperature);                               \
    }                                                                        \
}                                                                            \
                                                                             \
    template <info_tag_t InfoTag>                                            \
    auto                                                                     \
NAME##_pt (                                                                  \
      auto const& pressure                                                   \
    , auto const& temperature                                                \
    , info_t <InfoTag> info                                                  \
){                                                                           \
    return NAME##_pt (                                                       \
          pressure                                                           \
        , temperature                                                        \
        , initial_density_pt (pressure, temperature)                         \
        , info                                                               \
    );                                                                       \
}                                                                            \
                                                                             \
    auto                                                                     \
NAME##_pt (                                                                  \
      auto const& pressure                                                   \
    , auto const& temperature                                                \
){                                                                           \
    return NAME##_pt (                                                       \
          pressure                                                           \
        , temperature                                                        \
        , initial_density_pt (pressure, temperature)                         \
        , info::none                                                         \
    );                                                                       \
}                                                                            \
                                                                             \
    template <info_tag_t InfoTag = info::tag::none>                          \
    auto                                                                     \
NAME##_tp (                                                                  \
      auto const& temperature                                                \
    , auto const& pressure                                                   \
    , auto const& density_initial_guess                                      \
    , info_t <InfoTag> info = info::none                                     \
){                                                                           \
    return NAME##_pt (                                                       \
          pressure                                                           \
        , temperature                                                        \
        , density_initial_guess                                              \
        , info                                                               \
    );                                                                       \
}                                                                            \
                                                                             \
    template <info_tag_t InfoTag>                                            \
    auto                                                                     \
NAME##_tp (                                                                  \
      auto const& temperature                                                \
    , auto const& pressure                                                   \
    , info_t <InfoTag> info                                                  \
){                                                                           \
    return NAME##_pt (                                                       \
          pressure                                                           \
        , temperature                                                        \
        , info                                                               \
    );                                                                       \
}                                                                            \
                                                                             \
    auto                                                                     \
NAME##_tp (                                                                  \
      auto const& temperature                                                \
    , auto const& pressure                                                   \
){                                                                           \
    return NAME##_pt (                                                       \
          pressure                                                           \
        , temperature                                                        \
        , info::none                                                         \
    );                                                                       \
}

CALCULISTO_IAPWS_R6_INVERSE_GEN(massic_internal_energy)
CALCULISTO_IAPWS_R6_INVERSE_GEN(massic_entropy)
CALCULISTO_IAPWS_R6_INVERSE_GEN(massic_enthalpy)
CALCULISTO_IAPWS_R6_INVERSE_GEN(massic_isochoric_heat_capacity)
CALCULISTO_IAPWS_R6_INVERSE_GEN(massic_isobaric_heat_capacity)
CALCULISTO_IAPWS_R6_INVERSE_GEN(massic_gibbs_free_energy)
CALCULISTO_IAPWS_R6_INVERSE_GEN(massic_helmholtz_free_energy)
CALCULISTO_IAPWS_R6_INVERSE_GEN(speed_of_sound)
CALCULISTO_IAPWS_R6_INVERSE_GEN(isothermal_stress_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GEN(relative_pressure_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GEN(isobaric_cubic_expansion_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GEN(isothermal_compressibility)
CALCULISTO_IAPWS_R6_INVERSE_GEN(joule_thomson_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GEN(isothermal_throttling_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GEN(isentropic_temperature_pressure_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GEN(isentropic_compressibility)
CALCULISTO_IAPWS_R6_INVERSE_GEN(d_pressure_d_density_at_temperature)
#undef CALCULISTO_IAPWS_R6_INVERSE_GEN

// Saturation line
    namespace
detail
{
        template <class T>
        auto
    f_saturation (std::array <T, 3> const& x, auto const tau)
    {
            using namespace r6::detail;
            auto
        r = std::array <T, 3> {};
            const auto&
        delta_p = x[0];
            const auto&
        delta_pp = x[1];
            const auto&
        pi = x[2];
        r[0] = delta_p + pow (delta_p,  2) * phi_r_d (delta_p,  tau) - pi;
        r[1] = delta_pp + pow (delta_pp, 2) * phi_r_d (delta_pp, tau) - pi;
        r[2] =
              phi_r (delta_p, tau)
            - phi_r (delta_pp, tau)
            - pi * (1 / delta_pp - 1 / delta_p)
            + log (delta_p)
            - log (delta_pp)
        ;
        return r;
    }
        template <class T>
        auto
    j_saturation (std::array <T, 3> const& x, auto const tau)
    {
            using namespace r6::detail;
            auto
        r = root_finding::jacobian_t <T, 3> {};
            const auto&
        delta_p = x[0];
            const auto&
        delta_pp = x[1];
            const auto&
        pi = x[2];
        r[0][0] =
              1
            + 2 * delta_p * phi_r_d (delta_p, tau)
            + pow (delta_p, 2) * phi_r_dd (delta_p, tau)
        ;
        r[0][1] =  0;
        r[0][2] = -1;
        r[1][0] =  0;
        r[1][1] =
              1
            + 2 * delta_pp * phi_r_d (delta_pp, tau)
            + pow (delta_pp, 2) * phi_r_dd (delta_pp, tau)
        ;
        r[1][2] = -1;
        r[2][0] =  phi_r_d (delta_p, tau) - pi / pow (delta_p, 2) + 1 / delta_p;
        r[2][1] =
            - phi_r_d (delta_pp, tau)
            + pi / pow (delta_pp, 2)
            - 1 / delta_pp
        ;
        r[2][2] =  1 / delta_p - 1 / delta_pp;
        return r;
    }
    // The same conditions at a given pressure, with the unknowns
    // (delta', delta'', tau): pi is proportional to tau,
    // pi = pi_per_tau * tau, with pi_per_tau = p / (R T_c rho_c).
        template <class T>
        auto
    f_saturation_p (std::array <T, 3> const& x, auto const pi_per_tau)
    {
            using namespace r6::detail;
            auto
        r = std::array <T, 3> {};
            const auto&
        delta_p = x[0];
            const auto&
        delta_pp = x[1];
            const auto&
        tau = x[2];
            const auto
        pi = pi_per_tau * tau;
        r[0] = delta_p + pow (delta_p, 2) * phi_r_d (delta_p, tau) - pi;
        r[1] = delta_pp + pow (delta_pp, 2) * phi_r_d (delta_pp, tau) - pi;
        r[2] =
              phi_r (delta_p, tau)
            - phi_r (delta_pp, tau)
            - pi * (1 / delta_pp - 1 / delta_p)
            + log (delta_p)
            - log (delta_pp)
        ;
        return r;
    }
        template <class T>
        auto
    j_saturation_p (std::array <T, 3> const& x, auto const pi_per_tau)
    {
            using namespace r6::detail;
            auto
        r = root_finding::jacobian_t <T, 3> {};
            const auto&
        delta_p = x[0];
            const auto&
        delta_pp = x[1];
            const auto&
        tau = x[2];
            const auto
        pi = pi_per_tau * tau;
        r[0][0] =
              1
            + 2 * delta_p * phi_r_d (delta_p, tau)
            + pow (delta_p, 2) * phi_r_dd (delta_p, tau)
        ;
        r[0][1] = 0;
        r[0][2] = pow (delta_p, 2) * phi_r_dt (delta_p, tau) - pi_per_tau;
        r[1][0] = 0;
        r[1][1] =
              1
            + 2 * delta_pp * phi_r_d (delta_pp, tau)
            + pow (delta_pp, 2) * phi_r_dd (delta_pp, tau)
        ;
        r[1][2] = pow (delta_pp, 2) * phi_r_dt (delta_pp, tau) - pi_per_tau;
        r[2][0] = phi_r_d (delta_p, tau) - pi / pow (delta_p, 2) + 1 / delta_p;
        r[2][1] =
            - phi_r_d (delta_pp, tau)
            + pi / pow (delta_pp, 2)
            - 1 / delta_pp
        ;
        r[2][2] =
              phi_r_t (delta_p, tau)
            - phi_r_t (delta_pp, tau)
            - pi_per_tau * (1 / delta_pp - 1 / delta_p)
        ;
        return r;
    }
} // namespace detail

    template <
          class T
        , info_tag_t InfoTag
    >
    auto
saturation_pressure_t (
      T const& temperature
    , T const& pressure_initial_guess
    , T const& density_liquid_initial_guess
    , T const& density_gas_initial_guess
    , root_finding::multidimensional_newton_options_t <3, T> const& options
    , info_t <InfoTag> info
){
        const auto
    delta_p_0 = density_liquid_initial_guess / critical_density;
        const auto
    delta_pp_0 = density_gas_initial_guess / critical_density;
        const auto
    pi_0 =
          pressure_initial_guess
        / massic_gas_constant
        / temperature
        / critical_density
    ;
        const auto
    x_0 = std::array <T, 3> {
          delta_p_0
        , delta_pp_0
        , pi_0
    };
        const auto
    tau = critical_temperature / temperature;
        const auto
    f = [tau](auto const& x){ return detail::f_saturation (x, tau); };
        const auto
    j = [tau](auto const& x){ return detail::j_saturation (x, tau); };
    if constexpr (InfoTag == info::tag::none)
    {
            const auto
        r = root_finding::newton <3> (
              f
            , j
            , x_0
            , options
            , info
        );
        return std::tuple {
              r[2] * massic_gas_constant * temperature * critical_density
            , r[0] * critical_density
            , r[1] * critical_density
        };
    }
    else
    {
            const auto
        [r, info_data] = root_finding::newton <3> (
              f
            , j
            , x_0
            , options
            , info
        );
        return std::tuple {
              r[2] * massic_gas_constant * temperature * critical_density
            , r[0] * critical_density
            , r[1] * critical_density
            , info_data
        };
    }
}
    template <
          class T
        , info_tag_t InfoTag
    >
    auto
saturation_pressure_t (
      T const& temperature
    , root_finding::multidimensional_newton_options_t <3, T> const& options
    , info_t <InfoTag> info
){
        const auto
    pressure_inital_guess = r7::saturation_pressure_t (temperature);
    return saturation_pressure_t (
          temperature
        , pressure_inital_guess
        , r7::r1::density_pt (pressure_inital_guess, temperature)
        , r7::r2::density_pt (pressure_inital_guess, temperature)
        , options
        , info
    );
}
    template <
          class T
        , info_tag_t InfoTag = info::tag::none
    >
    auto
saturation_pressure_t (
      T const& temperature
    , int max_iter = 100
    , info_t <InfoTag> info = info::none
){
        const auto
    pressure_inital_guess = r7::saturation_pressure_t (temperature);
    return saturation_pressure_t (
          temperature
        , pressure_inital_guess
        , r7::r1::density_pt (pressure_inital_guess, temperature)
        , r7::r2::density_pt (pressure_inital_guess, temperature)
        , { .max_iter = max_iter }
        , info
    );
}
    template <
          class T
        , info_tag_t InfoTag
    >
    auto
saturation_pressure_t (
      T const& temperature
    , info_t <InfoTag> info
){
    return saturation_pressure_t (temperature, 100, info);
}

    template <
          class T
        , info_tag_t InfoTag
    >
    auto
saturation_temperature_p (
      T const& pressure
    , T const& temperature_initial_guess
    , T const& density_liquid_initial_guess
    , T const& density_gas_initial_guess
    , root_finding::multidimensional_newton_options_t <3, T> const& options
    , info_t <InfoTag> info
){
        const auto
    delta_p_0 = density_liquid_initial_guess / critical_density;
        const auto
    delta_pp_0 = density_gas_initial_guess / critical_density;
        const auto
    tau_0 = critical_temperature / temperature_initial_guess;
        const auto
    x_0 = std::array <T, 3> {
          delta_p_0
        , delta_pp_0
        , tau_0
    };
        const auto
    pi_per_tau =
          pressure
        / massic_gas_constant
        / critical_temperature
        / critical_density
    ;
        const auto
    f = [pi_per_tau](auto const& x)
    {
        return detail::f_saturation_p (x, pi_per_tau);
    };
        const auto
    j = [pi_per_tau](auto const& x)
    {
        return detail::j_saturation_p (x, pi_per_tau);
    };
    if constexpr (InfoTag == info::tag::none)
    {
            const auto
        r = root_finding::newton <3> (
              f
            , j
            , x_0
            , options
            , info
        );
        return std::tuple {
              critical_temperature / r[2]
            , r[0] * critical_density
            , r[1] * critical_density
        };
    }
    else
    {
            const auto
        [r, info_data] = root_finding::newton <3> (
              f
            , j
            , x_0
            , options
            , info
        );
        return std::tuple {
              critical_temperature / r[2]
            , r[0] * critical_density
            , r[1] * critical_density
            , info_data
        };
    }
}
    template <
          class T
        , info_tag_t InfoTag
    >
    auto
saturation_temperature_p (
      T const& pressure
    , root_finding::multidimensional_newton_options_t <3, T> const& options
    , info_t <InfoTag> info
){
        const auto
    temperature_initial_guess = r7::saturation_temperature_p (pressure);
    return saturation_temperature_p (
          pressure
        , temperature_initial_guess
        , r7::r1::density_pt (pressure, temperature_initial_guess)
        , r7::r2::density_pt (pressure, temperature_initial_guess)
        , options
        , info
    );
}
    template <
          class T
        , info_tag_t InfoTag = info::tag::none
    >
    auto
saturation_temperature_p (
      T const& pressure
    , int max_iter = 100
    , info_t <InfoTag> info = info::none
){
        const auto
    temperature_initial_guess = r7::saturation_temperature_p (pressure);
    return saturation_temperature_p (
          pressure
        , temperature_initial_guess
        , r7::r1::density_pt (pressure, temperature_initial_guess)
        , r7::r2::density_pt (pressure, temperature_initial_guess)
        , { .max_iter = max_iter }
        , info
    );
}
    template <
          class T
        , info_tag_t InfoTag
    >
    auto
saturation_temperature_p (
      T const& pressure
    , info_t <InfoTag> info
){
    return saturation_temperature_p (pressure, 100, info);
}

// Temperature
    auto
initial_temperature_pd (
      auto const& pressure [[maybe_unused]]
    , auto const& density  [[maybe_unused]]
){
    return critical_temperature;
}
    template <info_tag_t InfoTag = info::tag::none>
    auto
temperature_pd (
      auto const& pressure
    , auto const& density
    , auto const& initial_guess
    , info_t <InfoTag> info = info::none
){
        using namespace r6;
        using namespace r6::detail;
        auto
    delta = density / critical_density;
    return root_finding::newton (
          [=](auto temperature)
          {
            return r6::pressure_dt (density, temperature) - pressure;
          }
        , [=](auto temperature)
          {
                using namespace detail;
                auto
            tau = critical_temperature / temperature;
            return -tau * density * massic_gas_constant * (
                - 1 / tau
                - delta / tau * phi_r_d (delta, tau)
                + delta * phi_r_dt (delta, tau)
            );
          }
        , initial_guess
        , {}
        , info
    );
}
    template <info_tag_t InfoTag>
    auto
temperature_pd (
      auto const& pressure
    , auto const& density
    , info_t <InfoTag> info
){
    return temperature_pd (
          pressure
        , density
        , initial_temperature_pd (pressure, density)
        , info
    );
}
    auto
temperature_pd (
      auto const& pressure
    , auto const& density
){
    return temperature_pd (
          pressure
        , density
        , initial_temperature_pd (pressure, density)
        , info::none
    );
}
    template <info_tag_t InfoTag = info::tag::none>
    auto
temperature_dp (
      auto const& density
    , auto const& pressure
    , auto const& initial_guess
    , info_t <InfoTag> info = info::none
){
    return temperature_pd (pressure, density, initial_guess, info);
}
    template <info_tag_t InfoTag>
    auto
temperature_dp (
      auto const& density
    , auto const& pressure
    , info_t <InfoTag> info
){
    return temperature_pd (pressure, density, info);
}
    auto
temperature_dp (
      auto const& density
    , auto const& pressure
){
    return temperature_pd (pressure, density, info::none);
}

#define CALCULISTO_IAPWS_R6_INVERSE_GEN(NAME)                                \
    template <info_tag_t InfoTag = info::tag::none>                          \
    auto                                                                     \
NAME##_pd (                                                                  \
      auto const& pressure                                                   \
    , auto const& density                                                    \
    , auto const& temperature_initial_guess                                  \
    , info_t <InfoTag> info = info::none                                     \
){                                                                           \
        const auto                                                           \
    t = temperature_pd (pressure, density, temperature_initial_guess, info); \
    if constexpr (InfoTag != info::tag::none)                                \
    {                                                                        \
        return std::pair { r6::NAME##_dt (density, t.first), t.second };     \
    }                                                                        \
    else                                                                     \
    {                                                                        \
        return r6::NAME##_dt (density, t);                                   \
    }                                                                        \
}                                                                            \
                                                                             \
    template <info_tag_t InfoTag>                                            \
    auto                                                                     \
NAME##_pd (                                                                  \
      auto const& pressure                                                   \
    , auto const& density                                                    \
    , info_t <InfoTag> info                                                  \
){                                                                           \
    return NAME##_pd (                                                       \
          pressure                                                           \
        , density                                                            \
        , initial_temperature_pd (pressure, density)                         \
        , info                                                               \
    );                                                                       \
}                                                                            \
                                                                             \
    auto                                                                     \
NAME##_pd (                                                                  \
      auto const& pressure                                                   \
    , auto const& density                                                    \
){                                                                           \
    return NAME##_pd (                                                       \
          pressure                                                           \
        , density                                                            \
        , initial_temperature_pd (pressure, density)                         \
        , info::none                                                         \
    );                                                                       \
}                                                                            \
                                                                             \
    template <info_tag_t InfoTag = info::tag::none>                          \
    auto                                                                     \
NAME##_dp (                                                                  \
      auto const& density                                                    \
    , auto const& pressure                                                   \
    , auto const& temperature_initial_guess                                  \
    , info_t <InfoTag> info = info::none                                     \
){                                                                           \
    return NAME##_pd (                                                       \
          pressure                                                           \
        , density                                                            \
        , temperature_initial_guess                                          \
        , info                                                               \
    );                                                                       \
}                                                                            \
                                                                             \
    template <info_tag_t InfoTag>                                            \
    auto                                                                     \
NAME##_dp (                                                                  \
      auto const& density                                                    \
    , auto const& pressure                                                   \
    , info_t <InfoTag> info                                                  \
){                                                                           \
    return NAME##_pd (                                                       \
          pressure                                                           \
        , density                                                            \
        , info                                                               \
    );                                                                       \
}                                                                            \
                                                                             \
    auto                                                                     \
NAME##_dp (                                                                  \
      auto const& density                                                    \
    , auto const& pressure                                                   \
){                                                                           \
    return NAME##_pd (                                                       \
          pressure                                                           \
        , density                                                            \
        , info::none                                                         \
    );                                                                       \
}

CALCULISTO_IAPWS_R6_INVERSE_GEN(massic_internal_energy)
CALCULISTO_IAPWS_R6_INVERSE_GEN(massic_entropy)
CALCULISTO_IAPWS_R6_INVERSE_GEN(massic_enthalpy)
CALCULISTO_IAPWS_R6_INVERSE_GEN(massic_isochoric_heat_capacity)
CALCULISTO_IAPWS_R6_INVERSE_GEN(massic_isobaric_heat_capacity)
CALCULISTO_IAPWS_R6_INVERSE_GEN(massic_gibbs_free_energy)
CALCULISTO_IAPWS_R6_INVERSE_GEN(massic_helmholtz_free_energy)
CALCULISTO_IAPWS_R6_INVERSE_GEN(speed_of_sound)
CALCULISTO_IAPWS_R6_INVERSE_GEN(isothermal_stress_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GEN(relative_pressure_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GEN(isobaric_cubic_expansion_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GEN(isothermal_compressibility)
CALCULISTO_IAPWS_R6_INVERSE_GEN(joule_thomson_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GEN(isothermal_throttling_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GEN(isentropic_temperature_pressure_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GEN(isentropic_compressibility)
CALCULISTO_IAPWS_R6_INVERSE_GEN(d_pressure_d_density_at_temperature)
#undef CALCULISTO_IAPWS_R6_INVERSE_GEN

} // inline namespace r6_95_2016
} // namespace calculisto::thermodynamics::iapws::r6_inverse
