#pragma once
#include <cmath>

// The pressure along the melting and sublimation curves of R14-08(2011),
// "Revised Release on the Pressure along the Melting and Sublimation Curves
// of Ordinary Water Substance": the melting pressure of each ice in
// equilibrium with the liquid, Eqs. (1) to (5), its temperature where the
// equation can be solved for it, and the sublimation pressure of ice Ih,
// Eq. (6). The melting curves overlap in temperature (e.g. at 260 K, ice Ih
// melts at 138 MPa and ice V at 480 MPa), so each is in the namespace of its
// ice.
    namespace
calculisto::thermodynamics::h2o::iapws::r14
{
    inline namespace
r14_08_2011
{
// The triple points of the ices that coexist with the liquid (Table 1), in K
// and Pa: the ends of the melting curves.
    inline constexpr auto
ice_ih_ice_iii_liquid_triple_point_temperature = 251.165;
    inline constexpr auto
ice_ih_ice_iii_liquid_triple_point_pressure = 208.566e6;
    inline constexpr auto
ice_iii_ice_v_liquid_triple_point_temperature = 256.164;
    inline constexpr auto
ice_iii_ice_v_liquid_triple_point_pressure = 350.1e6;
    inline constexpr auto
ice_v_ice_vi_liquid_triple_point_temperature = 273.31;
    inline constexpr auto
ice_v_ice_vi_liquid_triple_point_pressure = 632.4e6;
    inline constexpr auto
ice_vi_ice_vii_liquid_triple_point_temperature = 355.;
    inline constexpr auto
ice_vi_ice_vii_liquid_triple_point_pressure = 2216e6;

    namespace
detail
{
// The triple point solid-liquid-gas, the reducing point of Eqs. (1) and (6).
    inline constexpr auto
triple_point_temperature = 273.16;
    inline constexpr auto
triple_point_pressure = 611.657;
} // namespace detail

    namespace
ice_ih
{
    namespace
detail
{
// The coefficients and exponents of Eq. (1).
    inline constexpr auto
melting_a1 = 0.119539337e7;
    inline constexpr auto
melting_a2 = 0.808183159e5;
    inline constexpr auto
melting_a3 = 0.333826860e4;
    inline constexpr auto
melting_b1 = 0.300000e1;
    inline constexpr auto
melting_b2 = 0.257500e2;
    inline constexpr auto
melting_b3 = 0.103750e3;

// The coefficients and exponents of Eq. (6).
    inline constexpr auto
sublimation_a1 = -0.212144006e2;
    inline constexpr auto
sublimation_a2 = 0.273203819e2;
    inline constexpr auto
sublimation_a3 = -0.610598130e1;
    inline constexpr auto
sublimation_b1 = 0.333333333e-2;
    inline constexpr auto
sublimation_b2 = 0.120666667e1;
    inline constexpr auto
sublimation_b3 = 0.170333333e1;

// The reduced melting pressure pi of Eq. (1), and its derivative in
// temperature, in 1/K.
    constexpr auto
reduced_melting_pressure_t (auto const& temperature) noexcept
{
        using std::pow;
        auto const
    theta = temperature / r14::detail::triple_point_temperature;
    return
          1.
        + melting_a1 * (1. - pow (theta, melting_b1))
        + melting_a2 * (1. - pow (theta, melting_b2))
        + melting_a3 * (1. - pow (theta, melting_b3))
    ;
}
    constexpr auto
d_reduced_melting_pressure_d_temperature_t (
    auto const& temperature
) noexcept {
        using std::pow;
        auto const
    theta = temperature / r14::detail::triple_point_temperature;
    return -(
          melting_a1 * melting_b1 * pow (theta, melting_b1 - 1.)
        + melting_a2 * melting_b2 * pow (theta, melting_b2 - 1.)
        + melting_a3 * melting_b3 * pow (theta, melting_b3 - 1.)
    ) / r14::detail::triple_point_temperature;
}

// The logarithm of the reduced sublimation pressure, ln pi of Eq. (6), and
// its derivative in temperature, in 1/K.
    constexpr auto
log_reduced_sublimation_pressure_t (auto const& temperature) noexcept
{
        using std::pow;
        auto const
    theta = temperature / r14::detail::triple_point_temperature;
    return (1. / theta) * (
          sublimation_a1 * pow (theta, sublimation_b1)
        + sublimation_a2 * pow (theta, sublimation_b2)
        + sublimation_a3 * pow (theta, sublimation_b3)
    );
}
    constexpr auto
d_log_reduced_sublimation_pressure_d_temperature_t (
    auto const& temperature
) noexcept {
        using std::pow;
        auto const
    theta = temperature / r14::detail::triple_point_temperature;
    return (
          sublimation_a1 * (sublimation_b1 - 1.)
            * pow (theta, sublimation_b1 - 2.)
        + sublimation_a2 * (sublimation_b2 - 1.)
            * pow (theta, sublimation_b2 - 2.)
        + sublimation_a3 * (sublimation_b3 - 1.)
            * pow (theta, sublimation_b3 - 2.)
    ) / r14::detail::triple_point_temperature;
}
} // namespace detail

// The melting pressure of ice Ih, Eq. (1), from 251.165 K to 273.16 K.
    constexpr auto
melting_pressure_t (auto const& temperature) noexcept
{
    return detail::reduced_melting_pressure_t (temperature)
        * r14::detail::triple_point_pressure;
}

// The sublimation pressure of ice Ih, Eq. (6), from 50 K to 273.16 K.
    constexpr auto
sublimation_pressure_t (auto const& temperature) noexcept
{
        using std::exp;
    return exp (detail::log_reduced_sublimation_pressure_t (temperature))
        * r14::detail::triple_point_pressure;
}
} // namespace ice_ih

    namespace
ice_iii
{
    namespace
detail
{
// The coefficient and exponent of Eq. (2).
    inline constexpr auto
a = 0.299948;
    inline constexpr auto
b = 60.;
} // namespace detail

// The melting pressure of ice III, Eq. (2), from 251.165 K to 256.164 K.
    constexpr auto
melting_pressure_t (auto const& temperature) noexcept
{
        using std::pow;
        auto const
    theta = temperature / ice_ih_ice_iii_liquid_triple_point_temperature;
    return (1. - detail::a * (1. - pow (theta, detail::b)))
        * ice_ih_ice_iii_liquid_triple_point_pressure;
}

// The melting temperature of ice III, Eq. (2) solved for it, with the
// exponent 1 / b in the type of the computation.
    constexpr auto
melting_temperature_p (auto const& pressure) noexcept
{
        using std::pow;
        auto const
    pi = pressure / ice_ih_ice_iii_liquid_triple_point_pressure;
        using
    value_t = decltype (pi);
    return pow ((pi - 1. + detail::a) / detail::a, value_t (1) / detail::b)
        * ice_ih_ice_iii_liquid_triple_point_temperature;
}
} // namespace ice_iii

    namespace
ice_v
{
    namespace
detail
{
// The coefficient and exponent of Eq. (3).
    inline constexpr auto
a = 1.18721;
    inline constexpr auto
b = 8.;
} // namespace detail

// The melting pressure of ice V, Eq. (3), from 256.164 K to 273.31 K.
    constexpr auto
melting_pressure_t (auto const& temperature) noexcept
{
        using std::pow;
        auto const
    theta = temperature / ice_iii_ice_v_liquid_triple_point_temperature;
    return (1. - detail::a * (1. - pow (theta, detail::b)))
        * ice_iii_ice_v_liquid_triple_point_pressure;
}

// The melting temperature of ice V, Eq. (3) solved for it, with the
// exponent 1 / b in the type of the computation.
    constexpr auto
melting_temperature_p (auto const& pressure) noexcept
{
        using std::pow;
        auto const
    pi = pressure / ice_iii_ice_v_liquid_triple_point_pressure;
        using
    value_t = decltype (pi);
    return pow ((pi - 1. + detail::a) / detail::a, value_t (1) / detail::b)
        * ice_iii_ice_v_liquid_triple_point_temperature;
}
} // namespace ice_v

    namespace
ice_vi
{
    namespace
detail
{
// The coefficient and exponent of Eq. (4).
    inline constexpr auto
a = 1.07476;
    inline constexpr auto
b = 4.6;
} // namespace detail

// The melting pressure of ice VI, Eq. (4), from 273.31 K to 355 K.
    constexpr auto
melting_pressure_t (auto const& temperature) noexcept
{
        using std::pow;
        auto const
    theta = temperature / ice_v_ice_vi_liquid_triple_point_temperature;
    return (1. - detail::a * (1. - pow (theta, detail::b)))
        * ice_v_ice_vi_liquid_triple_point_pressure;
}

// The melting temperature of ice VI, Eq. (4) solved for it, with the
// exponent 1 / b in the type of the computation.
    constexpr auto
melting_temperature_p (auto const& pressure) noexcept
{
        using std::pow;
        auto const
    pi = pressure / ice_v_ice_vi_liquid_triple_point_pressure;
        using
    value_t = decltype (pi);
    return pow ((pi - 1. + detail::a) / detail::a, value_t (1) / detail::b)
        * ice_v_ice_vi_liquid_triple_point_temperature;
}
} // namespace ice_vi

    namespace
ice_vii
{
    namespace
detail
{
// The coefficients and exponents of Eq. (5).
    inline constexpr auto
a1 = 0.173683e1;
    inline constexpr auto
a2 = -0.544606e-1;
    inline constexpr auto
a3 = 0.806106e-7;
    inline constexpr auto
b1 = -1.;
    inline constexpr auto
b2 = 5.;
    inline constexpr auto
b3 = 22.;

// The logarithm of the reduced melting pressure, ln pi of Eq. (5), and its
// derivative in temperature, in 1/K.
    constexpr auto
log_reduced_melting_pressure_t (auto const& temperature) noexcept
{
        using std::pow;
        auto const
    theta = temperature / ice_vi_ice_vii_liquid_triple_point_temperature;
    return
          a1 * (1. - pow (theta, b1))
        + a2 * (1. - pow (theta, b2))
        + a3 * (1. - pow (theta, b3))
    ;
}
    constexpr auto
d_log_reduced_melting_pressure_d_temperature_t (
    auto const& temperature
) noexcept {
        using std::pow;
        auto const
    theta = temperature / ice_vi_ice_vii_liquid_triple_point_temperature;
    return -(
          a1 * b1 * pow (theta, b1 - 1.)
        + a2 * b2 * pow (theta, b2 - 1.)
        + a3 * b3 * pow (theta, b3 - 1.)
    ) / ice_vi_ice_vii_liquid_triple_point_temperature;
}
} // namespace detail

// The melting pressure of ice VII, Eq. (5), from 355 K to 715 K, the highest
// temperature measured, not the end of the curve.
    constexpr auto
melting_pressure_t (auto const& temperature) noexcept
{
        using std::exp;
    return exp (detail::log_reduced_melting_pressure_t (temperature))
        * ice_vi_ice_vii_liquid_triple_point_pressure;
}
} // namespace ice_vii

// The sublimation pressure, that of ice Ih, the only ice in equilibrium with
// the gas.
    constexpr auto
sublimation_pressure_t (auto const& temperature) noexcept
{
    return ice_ih::sublimation_pressure_t (temperature);
}
} // namespace r14_08_2011
} // namespace calculisto::thermodynamics::h2o::iapws::r14
