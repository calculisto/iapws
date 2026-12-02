#pragma once
#include "r10.hpp"
#include "detail/root_finding.hpp"
#include <tuple>
#include <utility>

// The functions of R10 at (v, T) and (rho, T), the pressure found by Newton's
// method. They follow the common interface described in
// detail/root_finding.hpp: after their arguments, an initial guess of the
// pressure, the options of the method (root_finding::newton_options_t) and
// the info to return, each of which may be omitted.
    namespace
calculisto::thermodynamics::iapws::r10_inverse
{
    inline namespace
r10_06_2009
{
// Pressure
    auto
initial_pressure_vt (
      auto const& massic_volume
    , auto const& temperature
) noexcept
{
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
              [=](auto pressure)
              {
                return r10::detail::g_p (pressure, temperature) - massic_volume;
              }
            , [=](auto pressure)
              {
                return r10::detail::g_pp (pressure, temperature);
              }
            , pressure_initial_guess
            , options
            , info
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
          [&](auto const&... arguments)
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

#define CALCULISTO_IAPWS_R10_INVERSE_GEN(NAME)                               \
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
        iapws::detail::optional_info_tag <Optional...> == info::tag::none    \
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

CALCULISTO_IAPWS_R10_INVERSE_GEN(massic_gibbs_free_energy)
CALCULISTO_IAPWS_R10_INVERSE_GEN(massic_entropy)
CALCULISTO_IAPWS_R10_INVERSE_GEN(massic_isobaric_heat_capacity)
CALCULISTO_IAPWS_R10_INVERSE_GEN(massic_enthalpy)
CALCULISTO_IAPWS_R10_INVERSE_GEN(massic_internal_energy)
CALCULISTO_IAPWS_R10_INVERSE_GEN(massic_helmholtz_free_energy)
CALCULISTO_IAPWS_R10_INVERSE_GEN(isobaric_cubic_expansion_coefficient)
CALCULISTO_IAPWS_R10_INVERSE_GEN(pressure_coefficient)
CALCULISTO_IAPWS_R10_INVERSE_GEN(isothermal_compressibility)
CALCULISTO_IAPWS_R10_INVERSE_GEN(isentropic_compressibility)
#undef CALCULISTO_IAPWS_R10_INVERSE_GEN
} // namespace r10_06_2009
} // namespace calculisto::thermodynamics::iapws::r10_inverse
