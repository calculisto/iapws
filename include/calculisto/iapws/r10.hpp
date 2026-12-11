#pragma once
#include <cmath>
#include <complex>
#include <utility>

// The equation of state of ice Ih of R10-06(2009), "Revised Release on the
// Equation of State 2006 for H2O Ice Ih": the Gibbs energy g (T, p), Eq. (1),
// valid for 0 K <= T <= 273.16 K and 0 <= p <= 210 MPa, and the properties
// derived from it (Table 3).
    namespace
calculisto::thermodynamics::h2o::iapws::r10
{
    inline namespace
r10_06_2009
{
    namespace
detail
{
// Table 1.
    inline constexpr auto
triple_point_pressure = 611.657;
    inline constexpr auto
normal_pressure = 101325.;
    inline constexpr auto
triple_point_temperature = 273.16;

// Table 2.
    inline constexpr auto
g00 = -0.632020233335886e6;
    inline constexpr auto
g01 =  0.655022213658955;
    inline constexpr auto
g02 = -0.189369929326131e-7;
    inline constexpr auto
g03 =  0.339746123271053e-14;
    inline constexpr auto
g04 = -0.556464869058991e-21;

// The residual entropy: its absolute value, and the value consistent with
// IAPWS-95 (R6), which the functions use, as the check values of Table 6 do.
    inline constexpr auto
s0_abs = 0.18913e3;
    inline constexpr auto
s0 = -0.332733756492168e4;

// The complex coefficients of Table 2, in the type of the computation: a
// std::complex of double doesn't combine with a long double.
    template <class T>
    inline constexpr auto
t1 = std::complex <T> { 0.368017112855051e-1, 0.510878114959572e-1 };
    template <class T>
    inline constexpr auto
r1 = std::complex <T> { 0.447050716285388e2, 0.656876847463481e2 };
    template <class T>
    inline constexpr auto
t2 = std::complex <T> { 0.337315741065416, 0.335449415919309 };
    template <class T>
    inline constexpr auto
r20 = std::complex <T> { -0.725974574329220e2, -0.781008427112870e2 };
    template <class T>
    inline constexpr auto
r21 = std::complex <T> { -0.557107698030123e-4, 0.464578634580806e-4 };
    template <class T>
    inline constexpr auto
r22 = std::complex <T> { 0.234801409215913e-10, -0.285651142904972e-10 };

// The reduced normal pressure p0 / pt, and g0 (p) of Eq. (1) and its
// derivatives in pressure (Table 4).
    inline constexpr auto
pi0 = 101325. / 611.657;

    constexpr auto
g0 (auto const& pi) noexcept
{
        using std::pow;
    return
          g00
        + g01 * pow (pi - pi0, 1)
        + g02 * pow (pi - pi0, 2)
        + g03 * pow (pi - pi0, 3)
        + g04 * pow (pi - pi0, 4)
    ;
}

    constexpr auto
g0_p (auto const& pi) noexcept
{
        using std::pow;
    return
          g01 * 1 / triple_point_pressure
        + g02 * 2 / triple_point_pressure * pow (pi - pi0, 1)
        + g03 * 3 / triple_point_pressure * pow (pi - pi0, 2)
        + g04 * 4 / triple_point_pressure * pow (pi - pi0, 3)
    ;
}

    constexpr auto
g0_pp (auto const& pi) noexcept
{
        using std::pow;
    return
        + g02 * 2 * 1 / triple_point_pressure / triple_point_pressure
        + g03 * 3 * 2 / triple_point_pressure / triple_point_pressure
            * pow (pi - pi0, 1)
        + g04 * 4 * 3 / triple_point_pressure / triple_point_pressure
            * pow (pi - pi0, 2)
    ;
}

// r2 (p) of Eq. (1) and its derivatives in pressure (Table 4).
    template <class T>
    constexpr auto
r2 (T const& pi) noexcept
{
        using std::pow;
    return
          r20 <T>
        + r21 <T> * pow (pi - pi0, 1)
        + r22 <T> * pow (pi - pi0, 2)
    ;
}

    template <class T>
    constexpr auto
r2_p (T const& pi) noexcept
{
        using std::pow;
        auto const
    p_t = T (triple_point_pressure);
    return
          r21 <T> * T (1.) / p_t * pow (pi - pi0, 0)
        + r22 <T> * T (2.) / p_t * pow (pi - pi0, 1)
    ;
}

// r22 * 2. / triple_point_pressure / triple_point_pressure, component by
// component: clang can't evaluate the compound assignments by which
// libstdc++ multiplies and divides a complex number by a real one at compile
// time.
    template <class T>
    inline constexpr auto
r2_pp = std::complex <T> {
      r22 <T>.real () * 2. / triple_point_pressure / triple_point_pressure
    , r22 <T>.imag () * 2. / triple_point_pressure / triple_point_pressure
};

// The type in which the functions of (p, T) compute: that of their
// arguments, at least double, the type of the coefficients.
    template <class Pressure, class Temperature>
    using
value_t = decltype (
    std::declval <Pressure> () * std::declval <Temperature> () * 1.
);

// The bracket of Eq. (1) for t_k, and its derivatives in tau (Table 4).
    template <class T>
    constexpr auto
bracket (std::complex <T> const& t, T const& tau) noexcept
{
        using std::log;
    return
          (t - tau) * log (t - tau)
        + (t + tau) * log (t + tau)
        - T (2.) * t * log (t)
        - tau * tau / t
    ;
}

    template <class T>
    constexpr auto
d_bracket_d_tau (std::complex <T> const& t, T const& tau) noexcept
{
        using std::log;
    return -log (t - tau) + log (t + tau) - T (2.) * tau / t;
}

    template <class T>
    constexpr auto
d2_bracket_d_tau2 (std::complex <T> const& t, T const& tau) noexcept
{
    return T (1.) / (t - tau) + T (1.) / (t + tau) - T (2.) / t;
}

// The Gibbs energy, Eq. (1), and its derivatives (Table 4).
    constexpr auto
g (auto const& pressure, auto const& temperature) noexcept
{
        using
    value_t = detail::value_t <decltype (pressure), decltype (temperature)>;
        auto const
    tau = value_t (temperature) / triple_point_temperature;
        auto const
    pi = value_t (pressure) / triple_point_pressure;
        using std::real;
    return g0 (pi) - s0 * temperature + triple_point_temperature * real (
          r1 <value_t> * bracket (t1 <value_t>, tau)
        + r2 (pi) * bracket (t2 <value_t>, tau)
    );
}

    constexpr auto
g_t (auto const& pressure, auto const& temperature) noexcept
{
        using
    value_t = detail::value_t <decltype (pressure), decltype (temperature)>;
        auto const
    tau = value_t (temperature) / triple_point_temperature;
        auto const
    pi = value_t (pressure) / triple_point_pressure;
        using std::real;
    return - s0 + real (
          r1 <value_t> * d_bracket_d_tau (t1 <value_t>, tau)
        + r2 (pi) * d_bracket_d_tau (t2 <value_t>, tau)
    );
}

    constexpr auto
g_p (auto const& pressure, auto const& temperature) noexcept
{
        using
    value_t = detail::value_t <decltype (pressure), decltype (temperature)>;
        auto const
    tau = value_t (temperature) / triple_point_temperature;
        auto const
    pi = value_t (pressure) / triple_point_pressure;
        using std::real;
    return g0_p (pi) + triple_point_temperature * real (
        r2_p (pi) * bracket (t2 <value_t>, tau)
    );
}

    constexpr auto
g_tt (auto const& pressure, auto const& temperature) noexcept
{
        using
    value_t = detail::value_t <decltype (pressure), decltype (temperature)>;
        auto const
    tau = value_t (temperature) / triple_point_temperature;
        auto const
    pi = value_t (pressure) / triple_point_pressure;
        using std::real;
    return 1. / triple_point_temperature * real (
          r1 <value_t> * d2_bracket_d_tau2 (t1 <value_t>, tau)
        + r2 (pi) * d2_bracket_d_tau2 (t2 <value_t>, tau)
    );
}

    constexpr auto
g_tp (auto const& pressure, auto const& temperature) noexcept
{
        using
    value_t = detail::value_t <decltype (pressure), decltype (temperature)>;
        auto const
    tau = value_t (temperature) / triple_point_temperature;
        auto const
    pi = value_t (pressure) / triple_point_pressure;
        using std::real;
    return real (r2_p (pi) * d_bracket_d_tau (t2 <value_t>, tau));
}

    constexpr auto
g_pp (auto const& pressure, auto const& temperature) noexcept
{
        using
    value_t = detail::value_t <decltype (pressure), decltype (temperature)>;
        auto const
    tau = value_t (temperature) / triple_point_temperature;
        auto const
    pi = value_t (pressure) / triple_point_pressure;
        using std::real;
    return g0_pp (pi) + triple_point_temperature * real (
        r2_pp <value_t> * bracket (t2 <value_t>, tau)
    );
}
} // namespace detail

// The properties (Table 3), in (p, T) and in (T, p).

    constexpr auto
massic_volume_pt (auto const& pressure, auto const& temperature) noexcept
{
    return detail::g_p (pressure, temperature);
}
    constexpr auto
massic_volume_tp (auto const& temperature, auto const& pressure) noexcept
{
    return massic_volume_pt (pressure, temperature);
}
    constexpr auto
density_pt (auto const& pressure, auto const& temperature) noexcept
{
    return 1 / massic_volume_pt (pressure, temperature);
}
    constexpr auto
density_tp (auto const& temperature, auto const& pressure) noexcept
{
    return density_pt (pressure, temperature);
}
    constexpr auto
massic_gibbs_free_energy_pt (
      auto const& pressure
    , auto const& temperature
) noexcept {
    return detail::g (pressure, temperature);
}
    constexpr auto
massic_gibbs_free_energy_tp (
      auto const& temperature
    , auto const& pressure
) noexcept {
    return massic_gibbs_free_energy_pt (pressure, temperature);
}
    constexpr auto
massic_entropy_pt (auto const& pressure, auto const& temperature) noexcept
{
    return -detail::g_t (pressure, temperature);
}
    constexpr auto
massic_entropy_tp (auto const& temperature, auto const& pressure) noexcept
{
    return massic_entropy_pt (pressure, temperature);
}
    constexpr auto
massic_isobaric_heat_capacity_pt (
      auto const& pressure
    , auto const& temperature
) noexcept {
    return -detail::g_tt (pressure, temperature) * temperature;
}
    constexpr auto
massic_isobaric_heat_capacity_tp (
      auto const& temperature
    , auto const& pressure
) noexcept {
    return massic_isobaric_heat_capacity_pt (pressure, temperature);
}
    constexpr auto
massic_enthalpy_pt (auto const& pressure, auto const& temperature) noexcept
{
    return detail::g (pressure, temperature)
        - temperature * detail::g_t (pressure, temperature)
    ;
}
    constexpr auto
massic_enthalpy_tp (auto const& temperature, auto const& pressure) noexcept
{
    return massic_enthalpy_pt (pressure, temperature);
}
    constexpr auto
massic_internal_energy_pt (
      auto const& pressure
    , auto const& temperature
) noexcept {
    return detail::g (pressure, temperature)
        - temperature * detail::g_t (pressure, temperature)
        - pressure * detail::g_p (pressure, temperature)
    ;
}
    constexpr auto
massic_internal_energy_tp (
      auto const& temperature
    , auto const& pressure
) noexcept {
    return massic_internal_energy_pt (pressure, temperature);
}
    constexpr auto
massic_helmholtz_free_energy_pt (
      auto const& pressure
    , auto const& temperature
) noexcept {
    return detail::g (pressure, temperature)
        - pressure * detail::g_p (pressure, temperature)
    ;
}
    constexpr auto
massic_helmholtz_free_energy_tp (
      auto const& temperature
    , auto const& pressure
) noexcept {
    return massic_helmholtz_free_energy_pt (pressure, temperature);
}
    constexpr auto
isobaric_cubic_expansion_coefficient_pt (
      auto const& pressure
    , auto const& temperature
) noexcept {
    return detail::g_tp (pressure, temperature)
        / detail::g_p (pressure, temperature)
    ;
}
    constexpr auto
isobaric_cubic_expansion_coefficient_tp (
      auto const& temperature
    , auto const& pressure
) noexcept {
    return isobaric_cubic_expansion_coefficient_pt (pressure, temperature);
}
    constexpr auto
pressure_coefficient_pt (auto const& pressure, auto const& temperature) noexcept
{
    return -detail::g_tp (pressure, temperature)
        / detail::g_pp (pressure, temperature)
    ;
}
    constexpr auto
pressure_coefficient_tp (auto const& temperature, auto const& pressure) noexcept
{
    return pressure_coefficient_pt (pressure, temperature);
}
    constexpr auto
isothermal_compressibility_pt (
      auto const& pressure
    , auto const& temperature
) noexcept {
    return -detail::g_pp (pressure, temperature)
        / detail::g_p (pressure, temperature)
    ;
}
    constexpr auto
isothermal_compressibility_tp (
      auto const& temperature
    , auto const& pressure
) noexcept {
    return isothermal_compressibility_pt (pressure, temperature);
}
    constexpr auto
isentropic_compressibility_pt (
      auto const& pressure
    , auto const& temperature
) noexcept {
        using std::pow;
    return (
          pow (detail::g_tp (pressure, temperature), 2)
        - detail::g_tt (pressure, temperature)
        * detail::g_pp (pressure, temperature)
    ) / (
          detail::g_p (pressure, temperature)
        * detail::g_tt (pressure, temperature)
    );
}
    constexpr auto
isentropic_compressibility_tp (
      auto const& temperature
    , auto const& pressure
) noexcept {
    return isentropic_compressibility_pt (pressure, temperature);
}
} // namespace r10_06_2009
} // namespace calculisto::thermodynamics::h2o::iapws::r10
