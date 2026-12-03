#pragma once
#include "g12.hpp"
#include "detail/root_finding.hpp"
#include <cmath>
#include <tuple>

    namespace
calculisto::thermodynamics::iapws::g12_inverse
{
    namespace
detail
{
    constexpr auto
dvdp_tp (auto const& temperature, auto const& pressure)
{
        using namespace g12::detail;
        const auto
    tau = temperature / T_LL - 1.;
        const auto
    pi = pressure / rho_0 / R / T_LL;
        const auto
    x = get_x (tau, pi);
        const auto
    phi = 2. * x - 1.;
        const auto
    omega = 2 + omega_0 * pi;
        const auto
    chi = 1. / (2. / (1 - pow (phi, 2)) - omega);
    return -(
          (tau + 1.) / 2. 
          * (chi * pow (L_p (tau, pi) - omega_0 * phi, 2.) - L_pp (tau, pi) * (phi + 1.))
        - Psi_r_pp (tau, pi)
    ) / rho_0 / rho_0 / R / T_LL;
}

    template <class T>
    constexpr auto
initial_pressure_vt (
      [[maybe_unused]] T const& massic_volume
    , [[maybe_unused]] T const& temperature
){
        const auto
    d = 1. / massic_volume;
    // Use a linear fit for the initial guess.
        const auto
    r = (d - 0.18884 * temperature - 944.073) / 5.01387e-07;
    return r;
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
              [=](auto temperature)
              {
                return g12::detail::homogeneous_ice_nucleation_pressure_t (
                    temperature
                ) - pressure;
              }
            , [=](auto temperature)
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
    inline namespace
g12_15
{
    template <info_tag_t InfoTag = info::tag::none>
    constexpr auto
pressure_vt (
      auto const& massic_volume
    , auto const& temperature
    , auto const& initial_guess
    , info_t <InfoTag> info = info::none
){
    return root_finding::newton (
          [=](auto pressure)
          { 
                return g12::massic_volume_tp (temperature, pressure) - massic_volume; 
          }
        , [=](auto pressure)
          {
            return detail::dvdp_tp (temperature, pressure) ;
          }
        , initial_guess
        , {}
        , info
    );
}
    template <info_tag_t InfoTag>
    constexpr auto
pressure_vt (
      auto const& massic_volume
    , auto const& temperature
    , info_t <InfoTag> info = info::none
){
    return pressure_vt (
          massic_volume
        , temperature
        , detail::initial_pressure_vt (massic_volume, temperature)
        , info
    );
}
    constexpr auto
pressure_vt (
      auto const& massic_volume
    , auto const& temperature
){
    return pressure_vt (
          massic_volume
        , temperature
        , detail::initial_pressure_vt (massic_volume, temperature)
        , info::none
    );
}
    template <info_tag_t InfoTag = info::tag::none>
    constexpr auto
pressure_dt (
      auto const& density
    , auto const& temperature
    , auto const& initial_guess
    , info_t <InfoTag> info = info::none
){
    return pressure_vt (1. / density, temperature, initial_guess, info);
}
    template <info_tag_t InfoTag>
    constexpr auto
pressure_dt (
      auto const& density
    , auto const& temperature
    , info_t <InfoTag> info = info::none
){
    return pressure_vt (1. / density, temperature, info);
}
    constexpr auto
pressure_dt (
      auto const& density
    , auto const& temperature
){
    return pressure_vt (1. / density, temperature);
}
    template <info_tag_t InfoTag = info::tag::none>
    constexpr auto
pressure_tv (
      auto const& temperature
    , auto const& massic_volume
    , auto const& initial_guess
    , info_t <InfoTag> info = info::none
){
    return pressure_vt (massic_volume, temperature, initial_guess, info);
}
    template <info_tag_t InfoTag>
    constexpr auto
pressure_tv (
      auto const& temperature
    , auto const& massic_volume
    , info_t <InfoTag> info = info::none
){
    return pressure_vt (massic_volume, temperature, info);
}
    constexpr auto
pressure_tv (
      auto const& temperature
    , auto const& massic_volume
){
    return pressure_vt (massic_volume, temperature);
}
    template <info_tag_t InfoTag = info::tag::none>
    constexpr auto
pressure_td (
      auto const& temperature
    , auto const& density
    , auto const& initial_guess
    , info_t <InfoTag> info = info::none
){
    return pressure_dt (density, temperature, initial_guess, info);
}
    template <info_tag_t InfoTag>
    constexpr auto
pressure_td (
      auto const& temperature
    , auto const& density
    , info_t <InfoTag> info = info::none
){
    return pressure_dt (density, temperature, info);
}
    constexpr auto
pressure_td (
      auto const& temperature
    , auto const& density
){
    return pressure_dt (density, temperature);
}


#define ISTO_IAPWS_G12_INVERSE_GEN(NAME)                                         \
    template <info_tag_t InfoTag = info::tag::none>                              \
    constexpr auto                                                               \
NAME##_vt (                                                                      \
      auto const& massic_volume                                                  \
    , auto const& temperature                                                    \
    , auto const& pressure_initial_guess                                         \
    , info_t <InfoTag> info = info::none                                         \
){                                                                               \
        const auto                                                               \
    p = pressure_vt (massic_volume, temperature, pressure_initial_guess, info);; \
    if constexpr (InfoTag != info::tag::none)                                    \
    {                                                                            \
        return std::pair { g12::NAME##_pt (p.first, temperature), p.second };    \
    }                                                                            \
    else                                                                         \
    {                                                                            \
        return g12::NAME##_pt (p, temperature);                                  \
    }                                                                            \
}                                                                                \
    template <info_tag_t InfoTag>                                                \
    constexpr auto                                                               \
NAME##_vt (                                                                      \
      auto const& massic_volume                                                  \
    , auto const& temperature                                                    \
    , info_t <InfoTag> info = info::none                                         \
){                                                                               \
    return NAME##_vt (                                                           \
          massic_volume                                                          \
        , temperature                                                            \
        , detail::initial_pressure_vt (massic_volume, temperature)               \
        , info                                                                   \
    );                                                                           \
}                                                                                \
    constexpr auto                                                               \
NAME##_vt (                                                                      \
      auto const& massic_volume                                                  \
    , auto const& temperature                                                    \
){                                                                               \
    return NAME##_vt (massic_volume, temperature, info::none);                   \
}                                                                                \
    template <info_tag_t InfoTag = info::tag::none>                              \
    constexpr auto                                                               \
NAME##_dt (                                                                      \
      auto const& density                                                        \
    , auto const& temperature                                                    \
    , auto const& initial_guess                                                  \
    , info_t <InfoTag> info = info::none                                         \
){                                                                               \
    return NAME##_vt (1. / density, temperature, initial_guess, info);           \
}                                                                                \
    template <info_tag_t InfoTag>                                                \
    constexpr auto                                                               \
NAME##_dt (                                                                      \
      auto const& density                                                        \
    , auto const& temperature                                                    \
    , info_t <InfoTag> info = info::none                                         \
){                                                                               \
    return NAME##_vt (1. / density, temperature, info);                          \
}                                                                                \
    constexpr auto                                                               \
NAME##_dt (                                                                      \
      auto const& density                                                        \
    , auto const& temperature                                                    \
){                                                                               \
    return NAME##_dt (density, temperature, info::none);                         \
}                                                                                \
    template <info_tag_t InfoTag = info::tag::none>                              \
    constexpr auto                                                               \
NAME##_tv (                                                                      \
      auto const& temperature                                                    \
    , auto const& massic_volume                                                  \
    , auto const& initial_guess                                                  \
    , info_t <InfoTag> info = info::none                                         \
){                                                                               \
    return NAME##_vt (massic_volume, temperature, initial_guess, info);          \
}                                                                                \
    template <info_tag_t InfoTag>                                                \
    constexpr auto                                                               \
NAME##_tv (                                                                      \
      auto const& temperature                                                    \
    , auto const& massic_volume                                                  \
    , info_t <InfoTag> info = info::none                                         \
){                                                                               \
    return NAME##_vt (massic_volume, temperature, info);                         \
}                                                                                \
    constexpr auto                                                               \
NAME##_tv (                                                                      \
      auto const& temperature                                                    \
    , auto const& massic_volume                                                  \
){                                                                               \
    return NAME##_vt (massic_volume, temperature);                               \
}                                                                                \
    template <info_tag_t InfoTag = info::tag::none>                              \
    constexpr auto                                                               \
NAME##_td (                                                                      \
      auto const& temperature                                                    \
    , auto const& density                                                        \
    , auto const& initial_guess                                                  \
    , info_t <InfoTag> info = info::none                                         \
){                                                                               \
    return NAME##_dt (density, temperature, initial_guess, info);                \
}                                                                                \
    template <info_tag_t InfoTag>                                                \
    constexpr auto                                                               \
NAME##_td (                                                                      \
      auto const& temperature                                                    \
    , auto const& density                                                        \
    , info_t <InfoTag> info = info::none                                         \
){                                                                               \
    return NAME##_dt (density, temperature, info);                               \
}                                                                                \
    constexpr auto                                                               \
NAME##_td (                                                                      \
      auto const& temperature                                                    \
    , auto const& density                                                        \
){                                                                               \
    return NAME##_dt (density, temperature);                                     \
}                                                                                \

ISTO_IAPWS_G12_INVERSE_GEN(massic_entropy)
ISTO_IAPWS_G12_INVERSE_GEN(isothermal_compressibility)
ISTO_IAPWS_G12_INVERSE_GEN(isobaric_cubic_expansion_coefficient)
ISTO_IAPWS_G12_INVERSE_GEN(massic_isobaric_heat_capacity)
ISTO_IAPWS_G12_INVERSE_GEN(massic_isochoric_heat_capacity)
ISTO_IAPWS_G12_INVERSE_GEN(speed_of_sound)

// The guess of the homogeneous ice nucleation temperature below the
// intersection: Eq. (18) without its second term, solved for theta. The
// term in theta^79.81 is nearly constant, 15.724, below 225 K, and small
// near 235.15 K, where the first term is too.
    auto
initial_homogeneous_ice_nucleation_temperature_p (
    auto const& pressure
) noexcept
{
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
              [&](auto const&... arguments)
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
        iapws::detail::optional_info_tag <Optional...> == info::tag::none
    ){
        return result_t (temperature);
    }
    else
    {
        return result_t { temperature, {} };
    }
}
} // inline namespace g12_15
} // namespace calculisto::thermodynamics::iapws::g12_inverse
