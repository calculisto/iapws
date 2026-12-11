#pragma once
#include "r14.hpp"
#include "detail/root_finding.hpp"
#include <cmath>
#include <tuple>

// The temperatures of R14 at a pressure, where its equations can't be solved
// for them: the melting temperatures of ices Ih and VII, and the sublimation
// temperature, found by Newton's method. Each curve is monotonic over its
// range, so there is one temperature at most. Outside the ranges, the equations
// are extrapolated; where no temperature gives the pressure (e.g. ice VII above
// the maximum of Eq. (5), 20.7 GPa at 720.3 K), the method doesn't converge,
// and throws root_finding's exception or notes it in the info, or converges to
// a root of the equation without physical meaning (e.g. -533 K for ice VII at
// 25 GPa). They follow the common interface described in
// detail/root_finding.hpp: after the pressure, an initial guess of the
// temperature, the options of the method (root_finding::newton_options_t) and
// the info to return, each of which may be omitted. The melting temperatures of
// ices III, V and VI are in r14.hpp; melting_temperature_p gives that of the
// ice in equilibrium with the liquid at any pressure.
    namespace
calculisto::thermodynamics::h2o::iapws::r14_inverse
{
    inline namespace
r14_08_2011
{
    namespace
ice_ih
{
// The guess of the melting temperature: the linear interpolation in the
// reduced pressure between the ends of the curve, the triple points
// solid-liquid-gas and ice Ih-ice III-liquid.
    constexpr auto
initial_melting_temperature_p (auto const& pressure) noexcept
{
        using
    value_t = decltype (pressure * 1.);
        auto const
    pi = value_t (pressure) / r14::detail::triple_point_pressure;
        auto const
    pi_end = r14::ice_ih_ice_iii_liquid_triple_point_pressure
        / r14::detail::triple_point_pressure;
    return r14::detail::triple_point_temperature
        + (pi - 1.) / (pi_end - 1.)
        * (
              r14::ice_ih_ice_iii_liquid_triple_point_temperature
            - r14::detail::triple_point_temperature
          );
}

// The guess of the sublimation temperature: Eq. (6) to first order in
// 1 / theta - 1 at the triple point, ln pi = -c (1 / theta - 1), with c the
// derivative of ln pi in theta there, sum a_i (b_i - 1).
    constexpr auto
initial_sublimation_temperature_p (auto const& pressure) noexcept
{
        using std::log;
        using
    value_t = decltype (pressure * 1.);
        namespace
    coefficients = r14::ice_ih::detail;
        constexpr auto
    c =
          coefficients::sublimation_a1 * (coefficients::sublimation_b1 - 1.)
        + coefficients::sublimation_a2 * (coefficients::sublimation_b2 - 1.)
        + coefficients::sublimation_a3 * (coefficients::sublimation_b3 - 1.)
    ;
        auto const
    log_pi = log (value_t (pressure) / r14::detail::triple_point_pressure);
    return r14::detail::triple_point_temperature / (1. - log_pi / c);
}

    namespace
detail
{
        template <class Options, info_tag_t InfoTag>
        auto
    melting_temperature_p (
          auto const& pressure
        , auto const& temperature_initial_guess
        , Options const& options
        , info_t <InfoTag> info
    ){
            auto const
        pi = pressure / r14::detail::triple_point_pressure;
        return iapws::detail::newton (
              [=] (auto temperature)
              {
                return r14::ice_ih::detail::reduced_melting_pressure_t (
                    temperature
                ) - pi;
              }
            , [=] (auto temperature)
              {
                return r14::ice_ih::detail
                    ::d_reduced_melting_pressure_d_temperature_t (temperature);
              }
            , temperature_initial_guess
            , options
            , info
        );
    }

        template <class Options, info_tag_t InfoTag>
        auto
    sublimation_temperature_p (
          auto const& pressure
        , auto const& temperature_initial_guess
        , Options const& options
        , info_t <InfoTag> info
    ){
            using std::log;
            auto const
        log_pi = log (pressure / r14::detail::triple_point_pressure);
        return iapws::detail::newton (
              [=] (auto temperature)
              {
                return r14::ice_ih::detail::log_reduced_sublimation_pressure_t (
                    temperature
                ) - log_pi;
              }
            , [=] (auto temperature)
              {
                return r14::ice_ih::detail
                    ::d_log_reduced_sublimation_pressure_d_temperature_t (
                        temperature
                    );
              }
            , temperature_initial_guess
            , options
            , info
        );
    }
} // namespace detail

// The melting temperature of ice Ih, from 611.657 Pa to 208.566 MPa.
    template <class Pressure, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
melting_temperature_p (
      Pressure const& pressure
    , Optional const&... optional
){
    return iapws::detail::with_newton_arguments (
          [&] (auto const&... arguments)
          {
            return detail::melting_temperature_p (pressure, arguments...);
          }
        , [&]
          {
            return std::tuple { initial_melting_temperature_p (pressure) };
          }
        , optional...
    );
}

// The sublimation temperature of ice Ih, from the pressure at 50 K to
// 611.657 Pa.
    template <class Pressure, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
sublimation_temperature_p (
      Pressure const& pressure
    , Optional const&... optional
){
    return iapws::detail::with_newton_arguments (
          [&] (auto const&... arguments)
          {
            return detail::sublimation_temperature_p (pressure, arguments...);
          }
        , [&]
          {
            return std::tuple {
                initial_sublimation_temperature_p (pressure)
            };
          }
        , optional...
    );
}
} // namespace ice_ih

    namespace
ice_vii
{
// The guess of the melting temperature: Eq. (5) to first order in theta - 1
// at the triple point ice VI-ice VII-liquid, ln pi = c (theta - 1), with c
// the derivative of ln pi in theta there, -sum a_i b_i, and at most 715 K,
// the end of the range of Eq. (5). The guess is above the temperature, the
// slope of ln pi being above c up to about 700 K, and Eq. (5) has a maximum
// at 720.3 K: from beyond it, Newton's method goes the wrong way.
    constexpr auto
initial_melting_temperature_p (auto const& pressure) noexcept
{
        using std::log;
        using
    value_t = decltype (pressure * 1.);
        namespace
    coefficients = r14::ice_vii::detail;
        constexpr auto
    c = -(
          coefficients::a1 * coefficients::b1
        + coefficients::a2 * coefficients::b2
        + coefficients::a3 * coefficients::b3
    );
        auto const
    log_pi = log (
        value_t (pressure) / r14::ice_vi_ice_vii_liquid_triple_point_pressure
    );
        auto const
    guess = r14::ice_vi_ice_vii_liquid_triple_point_temperature
        * (1. + log_pi / c);
    return guess < 715. ? guess : value_t (715.);
}

    namespace
detail
{
        template <class Options, info_tag_t InfoTag>
        auto
    melting_temperature_p (
          auto const& pressure
        , auto const& temperature_initial_guess
        , Options const& options
        , info_t <InfoTag> info
    ){
            using std::log;
            auto const
        log_pi = log (
            pressure / r14::ice_vi_ice_vii_liquid_triple_point_pressure
        );
        return iapws::detail::newton (
              [=] (auto temperature)
              {
                return r14::ice_vii::detail::log_reduced_melting_pressure_t (
                    temperature
                ) - log_pi;
              }
            , [=] (auto temperature)
              {
                return r14::ice_vii::detail
                    ::d_log_reduced_melting_pressure_d_temperature_t (
                        temperature
                    );
              }
            , temperature_initial_guess
            , options
            , info
        );
    }
} // namespace detail

// The melting temperature of ice VII, from 2216 MPa to its pressure at
// 715 K.
    template <class Pressure, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
melting_temperature_p (
      Pressure const& pressure
    , Optional const&... optional
){
    return iapws::detail::with_newton_arguments (
          [&] (auto const&... arguments)
          {
            return detail::melting_temperature_p (pressure, arguments...);
          }
        , [&]
          {
            return std::tuple { initial_melting_temperature_p (pressure) };
          }
        , optional...
    );
}
} // namespace ice_vii

// The melting temperature, that of the ice in equilibrium with the liquid
// at the pressure: ice Ih up to the triple point ice Ih-ice III-liquid
// (208.566 MPa), then ices III, V and VI up to the triple points of Table 1,
// then ice VII; each curve includes the triple point at its upper end. Unlike
// the melting pressure, it is a function: the melting temperatures of the
// ices don't overlap in pressure. Below the triple point solid-liquid-gas
// (611.657 Pa), the curve of ice Ih is extrapolated. Where the temperature
// has a closed form (ices III, V and VI), no root is searched for: a guess
// and options given are unused, and the info notes 0 evaluations.
    template <class Pressure, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
melting_temperature_p (
      Pressure const& pressure
    , Optional const&... optional
){
        using
    result_t = decltype (ice_ih::melting_temperature_p (pressure, optional...));
        auto const
    closed_form = [] (auto const& temperature) -> result_t
    {
        if constexpr (
            root_finding::optional_info_tag <Optional...> == info::tag::none
        ){
            return temperature;
        }
        else
        {
            return { temperature, {} };
        }
    };
    if (pressure <= r14::ice_ih_ice_iii_liquid_triple_point_pressure)
    {
        return ice_ih::melting_temperature_p (pressure, optional...);
    }
    if (pressure <= r14::ice_iii_ice_v_liquid_triple_point_pressure)
    {
        return closed_form (r14::ice_iii::melting_temperature_p (pressure));
    }
    if (pressure <= r14::ice_v_ice_vi_liquid_triple_point_pressure)
    {
        return closed_form (r14::ice_v::melting_temperature_p (pressure));
    }
    if (pressure <= r14::ice_vi_ice_vii_liquid_triple_point_pressure)
    {
        return closed_form (r14::ice_vi::melting_temperature_p (pressure));
    }
    return ice_vii::melting_temperature_p (pressure, optional...);
}

// The sublimation temperature, that of ice Ih.
    template <class Pressure, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
sublimation_temperature_p (
      Pressure const& pressure
    , Optional const&... optional
){
    return ice_ih::sublimation_temperature_p (pressure, optional...);
}
} // namespace r14_08_2011
} // namespace calculisto::thermodynamics::h2o::iapws::r14_inverse
