#pragma once
#include "r10.hpp"
#include "detail/root_finding.hpp"
#include <tuple>
#include <utility>

// The functions of R10 at (v, T) and (rho, T), the pressure found by Newton's
// method, and at (p, v) and (p, rho), the temperature found by Newton's
// method. They follow the common interface described in
// detail/root_finding.hpp: after their arguments, an initial guess of the
// pressure or the temperature, the options of the method
// (root_finding::newton_options_t) and the info to return, each of which may
// be omitted.
// Without options, the pressure is found with the default ones, but with a
// scale of 0.1 MPa: the convergence test is absolute below it, so that it is
// met near 0 Pa, where the noise of the pressure exceeds the relative one.
    namespace
calculisto::thermodynamics::h2o::iapws::r10_inverse
{
    inline namespace
r10_06_2009
{
// Pressure
    constexpr auto
initial_pressure_vt (
      auto const& massic_volume
    , auto const& temperature
) noexcept {
        using
    value_t = r10::detail::value_t <
          decltype (massic_volume)
        , decltype (temperature)
    >;
    return value_t (1e5);
}

    namespace
detail
{
        template <class Options, info_tag_t InfoTag>
        auto
    pressure_vt (
          auto const& massic_volume
        , auto const& temperature
        , auto const& pressure_initial_guess
        , Options const& options
        , info_t <InfoTag> info
    ){
        return iapws::detail::newton (
              [=] (auto pressure)
              {
                return r10::detail::g_p (pressure, temperature) - massic_volume;
              }
            , [=] (auto pressure)
              {
                return r10::detail::g_pp (pressure, temperature);
              }
            , pressure_initial_guess
            , options
            , info
            , iapws::detail::pressure_scale
        );
    }
} // namespace detail

    template <class MassicVolume, class Temperature, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
pressure_vt (
      MassicVolume const& massic_volume
    , Temperature const& temperature
    , Optional const&... optional
){
    return iapws::detail::with_newton_arguments (
          [&] (auto const&... arguments)
          {
            return detail::pressure_vt (
                  massic_volume
                , temperature
                , arguments...
            );
          }
        , [&]
          {
            return std::tuple {
                initial_pressure_vt (massic_volume, temperature)
            };
          }
        , optional...
    );
}
    template <class Temperature, class MassicVolume, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
pressure_tv (
      Temperature const& temperature
    , MassicVolume const& massic_volume
    , Optional const&... optional
){
    return pressure_vt (massic_volume, temperature, optional...);
}
    template <class Density, class Temperature, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
pressure_dt (
      Density const& density
    , Temperature const& temperature
    , Optional const&... optional
){
    return pressure_vt (1. / density, temperature, optional...);
}
    template <class Temperature, class Density, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
pressure_td (
      Temperature const& temperature
    , Density const& density
    , Optional const&... optional
){
    return pressure_vt (1. / density, temperature, optional...);
}

#define CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(NAME)                \
    template <class MassicVolume, class Temperature, class... Optional>      \
    requires iapws::detail::newton_arguments <Optional...>                   \
    auto                                                                     \
NAME##_vt (                                                                  \
      MassicVolume const& massic_volume                                      \
    , Temperature const& temperature                                         \
    , Optional const&... optional                                            \
){                                                                           \
        auto const                                                           \
    pressure = pressure_vt (massic_volume, temperature, optional...);        \
    if constexpr (                                                           \
        root_finding::optional_info_tag <Optional...> == info::tag::none     \
    ){                                                                       \
        return r10::NAME##_pt (pressure, temperature);                       \
    }                                                                        \
    else                                                                     \
    {                                                                        \
        return std::pair {                                                   \
              r10::NAME##_pt (pressure.first, temperature)                   \
            , pressure.second                                                \
        };                                                                   \
    }                                                                        \
}                                                                            \
                                                                             \
    template <class Temperature, class MassicVolume, class... Optional>      \
    requires iapws::detail::newton_arguments <Optional...>                   \
    auto                                                                     \
NAME##_tv (                                                                  \
      Temperature const& temperature                                         \
    , MassicVolume const& massic_volume                                      \
    , Optional const&... optional                                            \
){                                                                           \
    return NAME##_vt (massic_volume, temperature, optional...);              \
}                                                                            \
                                                                             \
    template <class Density, class Temperature, class... Optional>           \
    requires iapws::detail::newton_arguments <Optional...>                   \
    auto                                                                     \
NAME##_dt (                                                                  \
      Density const& density                                                 \
    , Temperature const& temperature                                         \
    , Optional const&... optional                                            \
){                                                                           \
    return NAME##_vt (1. / density, temperature, optional...);               \
}                                                                            \
                                                                             \
    template <class Temperature, class Density, class... Optional>           \
    requires iapws::detail::newton_arguments <Optional...>                   \
    auto                                                                     \
NAME##_td (                                                                  \
      Temperature const& temperature                                         \
    , Density const& density                                                 \
    , Optional const&... optional                                            \
){                                                                           \
    return NAME##_vt (1. / density, temperature, optional...);               \
}

CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(massic_gibbs_free_energy)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(massic_entropy)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(massic_isobaric_heat_capacity)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(massic_enthalpy)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(massic_internal_energy)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(massic_helmholtz_free_energy)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(
      isobaric_cubic_expansion_coefficient
)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(pressure_coefficient)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(isothermal_compressibility)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(isentropic_compressibility)
#undef CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS

// Temperature. The massic volume increases with the temperature (alpha > 0
// over the whole domain of R10), so there is one temperature at most. Newton's
// method slows down near 0 K, where the massic volume varies as T^4 (25
// evaluations at 0.5 K), and below about 0.1 K the massic volume no longer
// determines the temperature in double: any such temperature gives about
// 0.05 K. Where no temperature gives the massic volume, the method doesn't
// converge: it throws root_finding's exception, or notes it in the info.
    constexpr auto
initial_temperature_pv (
      auto const& pressure
    , auto const& massic_volume
) noexcept {
        using
    value_t = r10::detail::value_t <
          decltype (pressure)
        , decltype (massic_volume)
    >;
    return value_t (r10::detail::triple_point_temperature);
}

    namespace
detail
{
        template <class Options, info_tag_t InfoTag>
        auto
    temperature_pv (
          auto const& pressure
        , auto const& massic_volume
        , auto const& temperature_initial_guess
        , Options const& options
        , info_t <InfoTag> info
    ){
        return iapws::detail::newton (
              [=] (auto temperature)
              {
                return r10::detail::g_p (pressure, temperature) - massic_volume;
              }
            , [=] (auto temperature)
              {
                return r10::detail::g_tp (pressure, temperature);
              }
            , temperature_initial_guess
            , options
            , info
        );
    }
} // namespace detail

    template <class Pressure, class MassicVolume, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
temperature_pv (
      Pressure const& pressure
    , MassicVolume const& massic_volume
    , Optional const&... optional
){
    return iapws::detail::with_newton_arguments (
          [&] (auto const&... arguments)
          {
            return detail::temperature_pv (
                  pressure
                , massic_volume
                , arguments...
            );
          }
        , [&]
          {
            return std::tuple {
                initial_temperature_pv (pressure, massic_volume)
            };
          }
        , optional...
    );
}
    template <class MassicVolume, class Pressure, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
temperature_vp (
      MassicVolume const& massic_volume
    , Pressure const& pressure
    , Optional const&... optional
){
    return temperature_pv (pressure, massic_volume, optional...);
}
    template <class Pressure, class Density, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
temperature_pd (
      Pressure const& pressure
    , Density const& density
    , Optional const&... optional
){
    return temperature_pv (pressure, 1. / density, optional...);
}
    template <class Density, class Pressure, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
temperature_dp (
      Density const& density
    , Pressure const& pressure
    , Optional const&... optional
){
    return temperature_pv (pressure, 1. / density, optional...);
}

#define CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(NAME)                \
    template <class Pressure, class MassicVolume, class... Optional>         \
    requires iapws::detail::newton_arguments <Optional...>                   \
    auto                                                                     \
NAME##_pv (                                                                  \
      Pressure const& pressure                                               \
    , MassicVolume const& massic_volume                                      \
    , Optional const&... optional                                            \
){                                                                           \
        auto const                                                           \
    temperature = temperature_pv (pressure, massic_volume, optional...);     \
    if constexpr (                                                           \
        root_finding::optional_info_tag <Optional...> == info::tag::none     \
    ){                                                                       \
        return r10::NAME##_pt (pressure, temperature);                       \
    }                                                                        \
    else                                                                     \
    {                                                                        \
        return std::pair {                                                   \
              r10::NAME##_pt (pressure, temperature.first)                   \
            , temperature.second                                             \
        };                                                                   \
    }                                                                        \
}                                                                            \
                                                                             \
    template <class MassicVolume, class Pressure, class... Optional>         \
    requires iapws::detail::newton_arguments <Optional...>                   \
    auto                                                                     \
NAME##_vp (                                                                  \
      MassicVolume const& massic_volume                                      \
    , Pressure const& pressure                                               \
    , Optional const&... optional                                            \
){                                                                           \
    return NAME##_pv (pressure, massic_volume, optional...);                 \
}                                                                            \
                                                                             \
    template <class Pressure, class Density, class... Optional>              \
    requires iapws::detail::newton_arguments <Optional...>                   \
    auto                                                                     \
NAME##_pd (                                                                  \
      Pressure const& pressure                                               \
    , Density const& density                                                 \
    , Optional const&... optional                                            \
){                                                                           \
    return NAME##_pv (pressure, 1. / density, optional...);                  \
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
    return NAME##_pv (pressure, 1. / density, optional...);                  \
}

CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(massic_gibbs_free_energy)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(massic_entropy)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(massic_isobaric_heat_capacity)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(massic_enthalpy)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(massic_internal_energy)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(massic_helmholtz_free_energy)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(
      isobaric_cubic_expansion_coefficient
)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(pressure_coefficient)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(isothermal_compressibility)
CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS(isentropic_compressibility)
#undef CALCULISTO_IAPWS_R10_INVERSE_GENERATE_FUNCTIONS
} // namespace r10_06_2009
} // namespace calculisto::thermodynamics::h2o::iapws::r10_inverse
