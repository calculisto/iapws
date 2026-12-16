#pragma once
#include "r6.hpp"
#include "r7.hpp"
#include "detail/root_finding.hpp"
#include <array>
#include <cmath>
#include <tuple>
#include <utility>

// The functions that find roots follow the common interface described in
// detail/root_finding.hpp: after their arguments, an initial guess, the
// options of the method and the info to return, each of which may be omitted.
// The options are root_finding::newton_options_t, and
// root_finding::multidimensional_newton_options_t <3, T> for the saturation
// line.
    namespace
calculisto::thermodynamics::h2o::iapws::r6_inverse
{
    inline namespace
r6_95_2018
{
// The initial guess of the density at (p, T): that of IF97 (R7), from the
// region of (p, T), extrapolated outside its range (e.g. supercooled water),
// or 1000 kg/m3 above its pressures.
    constexpr auto
initial_density_pt (
      auto const& pressure
    , auto const& temperature
) noexcept {
        using
    value_t = decltype (r7::r1::density_pt (pressure, temperature));
    if (pressure > 100e6 or (temperature > 1073.15 and pressure > 50e6))
    {
        return value_t (1000.);
    }
    if (temperature <= 623.15)
    {
        if (pressure >= r7::saturation_pressure_t (temperature))
        {
            return r7::r1::density_pt (pressure, temperature);
        }
        return r7::r2::density_pt (pressure, temperature);
    }
    if (temperature <= 1073.15)
    {
        if (pressure <= r7::boundary_23_pressure_t (temperature))
        {
            return r7::r2::density_pt (pressure, temperature);
        }
        return r7::r3::density_pt (pressure, temperature);
    }
    return r7::r5::density_pt (pressure, temperature);
}

    namespace
detail
{
        template <class Options, info_tag_t InfoTag>
        auto
    density_pt (
          auto const& pressure
        , auto const& temperature
        , auto const& density_initial_guess
        , Options const& options
        , info_t <InfoTag> info
    ){
            using namespace r6;
            using namespace r6::detail;
            auto
        tau = critical_temperature / temperature;
        return iapws::detail::newton (
              [=] (auto density)
              {
                return r6::pressure_dt (density, temperature) - pressure;
              }
            , [=] (auto density)
              {
                    auto
                delta = density / critical_density;
                return (
                      1
                    + 2 * delta * phi_r_d (delta, tau)
                    + delta * delta * phi_r_dd (delta, tau)
                ) * massic_gas_constant * temperature;
              }
            , density_initial_guess
            , options
            , info
        );
    }
} // namespace detail

    template <class Pressure, class Temperature, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
density_pt (
      Pressure const& pressure
    , Temperature const& temperature
    , Optional const&... optional
){
    return iapws::detail::with_newton_arguments (
          [&] (auto const&... arguments)
          {
            return detail::density_pt (pressure, temperature, arguments...);
          }
        , [&]
          {
            return std::tuple { initial_density_pt (pressure, temperature) };
          }
        , optional...
    );
}
    template <class Temperature, class Pressure, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
density_tp (
      Temperature const& temperature
    , Pressure const& pressure
    , Optional const&... optional
){
    return density_pt (pressure, temperature, optional...);
}

#define CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(NAME)                 \
    template <class Pressure, class Temperature, class... Optional>          \
    requires iapws::detail::newton_arguments <Optional...>                   \
    auto                                                                     \
NAME##_pt (                                                                  \
      Pressure const& pressure                                               \
    , Temperature const& temperature                                         \
    , Optional const&... optional                                            \
){                                                                           \
        auto const                                                           \
    density = density_pt (pressure, temperature, optional...);               \
    if constexpr (                                                           \
        root_finding::optional_info_tag <Optional...> == info::tag::none     \
    ){                                                                       \
        return r6::NAME##_dt (density, temperature);                         \
    }                                                                        \
    else                                                                     \
    {                                                                        \
        return std::pair {                                                   \
              r6::NAME##_dt (density.first, temperature)                     \
            , density.second                                                 \
        };                                                                   \
    }                                                                        \
}                                                                            \
                                                                             \
    template <class Temperature, class Pressure, class... Optional>          \
    requires iapws::detail::newton_arguments <Optional...>                   \
    auto                                                                     \
NAME##_tp (                                                                  \
      Temperature const& temperature                                         \
    , Pressure const& pressure                                               \
    , Optional const&... optional                                            \
){                                                                           \
    return NAME##_pt (pressure, temperature, optional...);                   \
}

CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(massic_internal_energy)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(massic_entropy)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(massic_enthalpy)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(massic_isochoric_heat_capacity)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(massic_isobaric_heat_capacity)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(massic_gibbs_free_energy)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(massic_helmholtz_free_energy)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(speed_of_sound)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(isothermal_stress_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(relative_pressure_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
      isobaric_cubic_expansion_coefficient
)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(isothermal_compressibility)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(joule_thomson_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
      isothermal_throttling_coefficient
)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
      isentropic_temperature_pressure_coefficient
)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(isentropic_compressibility)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
      d_pressure_d_density_at_temperature
)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
      d_density_d_temperature_at_pressure
)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
      d2_density_d_temperature2_at_pressure
)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
    d_density_d_temperature_at_pressure_d_temperature_at_density
)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
    d_density_d_temperature_at_pressure_d_density_at_temperature
)
#undef CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS

// Saturation line
    namespace
detail
{
        template <class T>
        struct
    is_saturation_options
        : std::false_type
    {};
        template <class Value>
        struct
    is_saturation_options <
        root_finding::multidimensional_newton_options_t <3, Value>
    >
        : std::true_type
    {};

    // The optional arguments of the functions of the saturation line: the
    // guess has three values, e.g. the pressure and the densities of the
    // liquid and of the gas.
        template <class... Optional>
        concept
    saturation_arguments = root_finding::optional_arguments <
          3
        , is_saturation_options
        , Optional...
    >;

        template <class T>
        auto
    f_saturation (std::array <T, 3> const& x, auto const tau)
    {
            using std::log, std::pow;
            using namespace r6::detail;
            auto
        r = std::array <T, 3> {};
            auto const&
        delta_p = x[0];
            auto const&
        delta_pp = x[1];
            auto const&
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
            using std::pow;
            using namespace r6::detail;
            auto
        r = root_finding::jacobian_t <T, 3> {};
            auto const&
        delta_p = x[0];
            auto const&
        delta_pp = x[1];
            auto const&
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
            using std::log, std::pow;
            using namespace r6::detail;
            auto
        r = std::array <T, 3> {};
            auto const&
        delta_p = x[0];
            auto const&
        delta_pp = x[1];
            auto const&
        tau = x[2];
            auto const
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
            using std::pow;
            using namespace r6::detail;
            auto
        r = root_finding::jacobian_t <T, 3> {};
            auto const&
        delta_p = x[0];
            auto const&
        delta_pp = x[1];
            auto const&
        tau = x[2];
            auto const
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

        template <
              class T
            , class Options
            , info_tag_t InfoTag
        >
        auto
    saturation_pressure_t (
          T const& temperature
        , T const& pressure_initial_guess
        , T const& density_liquid_initial_guess
        , T const& density_gas_initial_guess
        , Options const& options
        , info_t <InfoTag> info
    ){
            auto const
        x_0 = std::array <T, 3> {
              density_liquid_initial_guess / critical_density
            , density_gas_initial_guess / critical_density
            , pressure_initial_guess
                / massic_gas_constant
                / temperature
                / critical_density
        };
            auto const
        tau = critical_temperature / temperature;
            auto const
        solution = iapws::detail::newton (
              [=] (auto const& x){ return f_saturation (x, tau); }
            , [=] (auto const& x){ return j_saturation (x, tau); }
            , x_0
            , options
            , info
        );
            auto const
        result = [&] (auto const& x)
        {
            return std::tuple {
                  x[2] * massic_gas_constant * temperature * critical_density
                , x[0] * critical_density
                , x[1] * critical_density
            };
        };
        if constexpr (InfoTag == info::tag::none)
        {
            return result (solution);
        }
        else
        {
            return std::tuple_cat (
                  result (std::get <0> (solution))
                , std::tuple { std::get <1> (solution) }
            );
        }
    }

        template <
              class T
            , class Options
            , info_tag_t InfoTag
        >
        auto
    saturation_temperature_p (
          T const& pressure
        , T const& temperature_initial_guess
        , T const& density_liquid_initial_guess
        , T const& density_gas_initial_guess
        , Options const& options
        , info_t <InfoTag> info
    ){
            auto const
        x_0 = std::array <T, 3> {
              density_liquid_initial_guess / critical_density
            , density_gas_initial_guess / critical_density
            , critical_temperature / temperature_initial_guess
        };
            auto const
        pi_per_tau =
              pressure
            / massic_gas_constant
            / critical_temperature
            / critical_density
        ;
            auto const
        solution = iapws::detail::newton (
              [=] (auto const& x){ return f_saturation_p (x, pi_per_tau); }
            , [=] (auto const& x){ return j_saturation_p (x, pi_per_tau); }
            , x_0
            , options
            , info
        );
            auto const
        result = [&] (auto const& x)
        {
            return std::tuple {
                  critical_temperature / x[2]
                , x[0] * critical_density
                , x[1] * critical_density
            };
        };
        if constexpr (InfoTag == info::tag::none)
        {
            return result (solution);
        }
        else
        {
            return std::tuple_cat (
                  result (std::get <0> (solution))
                , std::tuple { std::get <1> (solution) }
            );
        }
    }
} // namespace detail

    template <class Temperature, class... Optional>
    requires detail::saturation_arguments <Optional...>
    auto
saturation_pressure_t (
      Temperature const& temperature
    , Optional const&... optional
){
    return root_finding::with_optional_arguments <
          3
        , detail::is_saturation_options
    > (
          [&] (auto const&... arguments)
          {
            return detail::saturation_pressure_t (temperature, arguments...);
          }
        , [&]
          {
                auto const
            pressure = r7::saturation_pressure_t (temperature);
            return std::tuple {
                  pressure
                , r7::r1::density_pt (pressure, temperature)
                , r7::r2::density_pt (pressure, temperature)
            };
          }
        , optional...
    );
}

    template <class Pressure, class... Optional>
    requires detail::saturation_arguments <Optional...>
    auto
saturation_temperature_p (
      Pressure const& pressure
    , Optional const&... optional
){
    return root_finding::with_optional_arguments <
          3
        , detail::is_saturation_options
    > (
          [&] (auto const&... arguments)
          {
            return detail::saturation_temperature_p (pressure, arguments...);
          }
        , [&]
          {
                auto const
            temperature = r7::saturation_temperature_p (pressure);
            return std::tuple {
                  temperature
                , r7::r1::density_pt (pressure, temperature)
                , r7::r2::density_pt (pressure, temperature)
            };
          }
        , optional...
    );
}

// Temperature
    constexpr auto
initial_temperature_pd (
      auto const& pressure
    , auto const& density
) noexcept {
    // In the type of the arguments, at least double, in which the
    // temperature is computed.
        using
    value_t = decltype (pressure * density * 1.);
    return value_t (critical_temperature);
}

    namespace
detail
{
        template <class Options, info_tag_t InfoTag>
        auto
    temperature_pd (
          auto const& pressure
        , auto const& density
        , auto const& temperature_initial_guess
        , Options const& options
        , info_t <InfoTag> info
    ){
            using namespace r6;
            using namespace r6::detail;
            auto
        delta = density / critical_density;
        return iapws::detail::newton (
              [=] (auto temperature)
              {
                return r6::pressure_dt (density, temperature) - pressure;
              }
            , [=] (auto temperature)
              {
                    auto
                tau = critical_temperature / temperature;
                return -tau * density * massic_gas_constant * (
                    - 1 / tau
                    - delta / tau * phi_r_d (delta, tau)
                    + delta * phi_r_dt (delta, tau)
                );
              }
            , temperature_initial_guess
            , options
            , info
        );
    }
} // namespace detail

    template <class Pressure, class Density, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
temperature_pd (
      Pressure const& pressure
    , Density const& density
    , Optional const&... optional
){
    return iapws::detail::with_newton_arguments (
          [&] (auto const&... arguments)
          {
            return detail::temperature_pd (pressure, density, arguments...);
          }
        , [&]
          {
            return std::tuple { initial_temperature_pd (pressure, density) };
          }
        , optional...
    );
}
    template <class Density, class Pressure, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
temperature_dp (
      Density const& density
    , Pressure const& pressure
    , Optional const&... optional
){
    return temperature_pd (pressure, density, optional...);
}

#define CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(NAME)                 \
    template <class Pressure, class Density, class... Optional>              \
    requires iapws::detail::newton_arguments <Optional...>                   \
    auto                                                                     \
NAME##_pd (                                                                  \
      Pressure const& pressure                                               \
    , Density const& density                                                 \
    , Optional const&... optional                                            \
){                                                                           \
        auto const                                                           \
    temperature = temperature_pd (pressure, density, optional...);           \
    if constexpr (                                                           \
        root_finding::optional_info_tag <Optional...> == info::tag::none     \
    ){                                                                       \
        return r6::NAME##_dt (density, temperature);                         \
    }                                                                        \
    else                                                                     \
    {                                                                        \
        return std::pair {                                                   \
              r6::NAME##_dt (density, temperature.first)                     \
            , temperature.second                                             \
        };                                                                   \
    }                                                                        \
}                                                                            \
                                                                             \
    template <class Density, class Pressure, class... Optional>              \
    requires iapws::detail::newton_arguments <Optional...>                   \
    auto                                                                     \
NAME##_dp (                                                                  \
      Density const& density                                                 \
    , Pressure const& pressure                                               \
    , Optional const&... optional                                            \
){                                                                           \
    return NAME##_pd (pressure, density, optional...);                       \
}

CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(massic_internal_energy)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(massic_entropy)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(massic_enthalpy)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(massic_isochoric_heat_capacity)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(massic_isobaric_heat_capacity)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(massic_gibbs_free_energy)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(massic_helmholtz_free_energy)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(speed_of_sound)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(isothermal_stress_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(relative_pressure_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
      isobaric_cubic_expansion_coefficient
)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(isothermal_compressibility)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(joule_thomson_coefficient)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
      isothermal_throttling_coefficient
)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
      isentropic_temperature_pressure_coefficient
)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(isentropic_compressibility)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
      d_pressure_d_density_at_temperature
)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
      d_density_d_temperature_at_pressure
)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
      d2_density_d_temperature2_at_pressure
)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
    d_density_d_temperature_at_pressure_d_temperature_at_density
)
CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS(
    d_density_d_temperature_at_pressure_d_density_at_temperature
)
#undef CALCULISTO_IAPWS_R6_INVERSE_GENERATE_FUNCTIONS

} // inline namespace r6_95_2018
} // namespace calculisto::thermodynamics::h2o::iapws::r6_inverse
