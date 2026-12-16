#pragma once
#include "g12.hpp"
#include "detail/root_finding.hpp"
#include <cmath>
#include <tuple>
#include <utility>

// The functions of G12 at (v, T) and (rho, T), the pressure found by Newton's
// method, and the homogeneous ice nucleation temperature at a pressure. They
// follow the common interface described in detail/root_finding.hpp: after
// their arguments, an initial guess of the pressure or the temperature, the
// options of the method (root_finding::newton_options_t) and the info to
// return, each of which may be omitted.
// Without options, the pressure is found with the default ones, but with a
// scale of 0.1 MPa: the convergence test is absolute below it, so that it is
// met near 0 Pa, where the noise of the pressure exceeds the relative one.
//
// There are no functions at (p, v) or (p, rho): the density has a maximum in
// temperature, from 277.1 K at 0.1 MPa down to the homogeneous ice
// nucleation curve near 143 MPa and 206 K, so that below this pressure a
// massic volume is that of two temperatures, one on each side of the
// maximum, or of none.
    namespace
calculisto::thermodynamics::h2o::iapws::g12_inverse
{
    inline namespace
g12_15
{
// Pressure. Where no pressure gives the massic volume, or where the iterates
// reach states at which G12 is NaN (below the homogeneous ice nucleation
// curve, e.g. at 170 K, where the intervals of Table 4 don't contain the
// root), the method doesn't converge: it throws root_finding's exception, or
// notes it in the info.

// The guess: a linear fit of the density in the temperature and the
// pressure.
    constexpr auto
initial_pressure_vt (
      auto const& massic_volume
    , auto const& temperature
) noexcept {
        using
    value_t = decltype (massic_volume * temperature * 1.);
        auto const
    density = 1. / value_t (massic_volume);
    return (density - 0.18884 * value_t (temperature) - 944.073) / 5.01387e-07;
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
                return g12::massic_volume_tp (temperature, pressure)
                    - massic_volume;
              }
            , [=] (auto pressure)
              {
                    auto const
                state = g12::detail::state_tp (temperature, pressure);
                return - g12::detail::massic_volume (state)
                    * g12::detail::isothermal_compressibility (state);
              }
            , pressure_initial_guess
            , options
            , info
            , iapws::detail::pressure_scale
        );
    }

        template <class Options, info_tag_t InfoTag>
        auto
    homogeneous_ice_nucleation_temperature_p (
          auto const& pressure
        , auto const& temperature_initial_guess
        , Options const& options
        , info_t <InfoTag> info
    ){
        return iapws::detail::newton (
              [=] (auto temperature)
              {
                return g12::detail::homogeneous_ice_nucleation_pressure_t (
                    temperature
                ) - pressure;
              }
            , [=] (auto temperature)
              {
                return g12::detail
                    ::d_homogeneous_ice_nucleation_pressure_d_temperature_t (
                        temperature
                    );
              }
            , temperature_initial_guess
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

#define CALCULISTO_IAPWS_G12_INVERSE_GENERATE_FUNCTIONS(NAME)                \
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
        return g12::NAME##_pt (pressure, temperature);                       \
    }                                                                        \
    else                                                                     \
    {                                                                        \
        return std::pair {                                                   \
              g12::NAME##_pt (pressure.first, temperature)                   \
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

CALCULISTO_IAPWS_G12_INVERSE_GENERATE_FUNCTIONS(massic_gibbs_free_energy)
CALCULISTO_IAPWS_G12_INVERSE_GENERATE_FUNCTIONS(massic_entropy)
CALCULISTO_IAPWS_G12_INVERSE_GENERATE_FUNCTIONS(massic_isobaric_heat_capacity)
CALCULISTO_IAPWS_G12_INVERSE_GENERATE_FUNCTIONS(massic_isochoric_heat_capacity)
CALCULISTO_IAPWS_G12_INVERSE_GENERATE_FUNCTIONS(massic_enthalpy)
CALCULISTO_IAPWS_G12_INVERSE_GENERATE_FUNCTIONS(massic_internal_energy)
CALCULISTO_IAPWS_G12_INVERSE_GENERATE_FUNCTIONS(massic_helmholtz_free_energy)
CALCULISTO_IAPWS_G12_INVERSE_GENERATE_FUNCTIONS(
      isobaric_cubic_expansion_coefficient
)
CALCULISTO_IAPWS_G12_INVERSE_GENERATE_FUNCTIONS(isothermal_compressibility)
CALCULISTO_IAPWS_G12_INVERSE_GENERATE_FUNCTIONS(isentropic_compressibility)
CALCULISTO_IAPWS_G12_INVERSE_GENERATE_FUNCTIONS(speed_of_sound)
#undef CALCULISTO_IAPWS_G12_INVERSE_GENERATE_FUNCTIONS

// Homogeneous ice nucleation temperature.
// The guess of the homogeneous ice nucleation temperature below the
// intersection: Eq. (18) without its second term, solved for theta. The
// term in theta^79.81 is nearly constant, 15.724, below 225 K, and small
// near 235.15 K, where the first term is too.
    constexpr auto
initial_homogeneous_ice_nucleation_temperature_p (
    auto const& pressure
) noexcept {
        using std::pow;
        using
    value_t = decltype (pressure * 1.);
    return 235.15 * pow (
          1. - (value_t (pressure) / 1e6 - 0.1 - 15.724) / 228.27
        , 1. / 6.243
    );
}

// The homogeneous ice nucleation temperature, the lower limit in temperature
// of the range of validity of G12 at the pressure: Eq. (18) solved for it by
// Newton's method up to the intersection with Eq. (19), at 198.9 MPa and
// 181.4 K, and Eq. (19) above it. The curve is V-shaped: the temperature
// decreases with the pressure up to the intersection, then increases, so the
// pressure at a temperature isn't a function. The function follows the common
// interface described in detail/root_finding.hpp: after the pressure, an
// initial guess of the temperature, the options of the method
// (root_finding::newton_options_t) and the info to return, each of which may
// be omitted. Above the intersection, no root is searched for: a guess and
// options given are unused, and the info notes 0 evaluations.
    template <class Pressure, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
homogeneous_ice_nucleation_temperature_p (
      Pressure const& pressure
    , Optional const&... optional
){
        auto const
    below_intersection = [&]
    {
        return iapws::detail::with_newton_arguments (
              [&] (auto const&... arguments)
              {
                return detail::homogeneous_ice_nucleation_temperature_p (
                      pressure
                    , arguments...
                );
              }
            , [&]
              {
                return std::tuple {
                    initial_homogeneous_ice_nucleation_temperature_p (pressure)
                };
              }
            , optional...
        );
    };
        using
    result_t = decltype (below_intersection ());
        auto const
    intersection
        = g12::detail::homogeneous_ice_nucleation_intersection_pressure;
    if (pressure <= intersection)
    {
        return below_intersection ();
    }
        auto const
    temperature = g12::detail::homogeneous_ice_nucleation_temperature_p (
        pressure * 1.
    );
    if constexpr (
        root_finding::optional_info_tag <Optional...> == info::tag::none
    ){
        return result_t (temperature);
    }
    else
    {
        return result_t { temperature, {} };
    }
}
} // inline namespace g12_15
} // namespace calculisto::thermodynamics::h2o::iapws::g12_inverse
