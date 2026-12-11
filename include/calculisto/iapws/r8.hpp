#pragma once
#include <cmath>
#include <numbers>
#include "detail/common.hpp"
#include "r6.hpp"

    namespace
calculisto::thermodynamics::h2o::iapws::r8
{
    inline namespace
r8_97
{
    namespace
detail
{
        inline constexpr auto
    N = array_t
    {
           0.978224486826
        , -0.957771379375
        ,  0.237511794148
        ,  0.714692244396
        , -0.298217036956
        , -0.108863472196
        ,  0.949327488264e-1
        , -0.980469816509e-2
        ,  0.165167634970e-4
        ,  0.937359795772e-4
        , -0.123179218720e-9
    };

        inline constexpr auto
    N_12 = 0.196096504426e-2;

        inline constexpr auto
    i = array_t
    {
          1.
        , 1.
        , 1.
        , 2.
        , 3.
        , 3.
        , 4.
        , 5.
        , 6.
        , 7.
        , 10.
    };

        inline constexpr auto
    j = array_t
    {
          0.25
        , 1.
        , 2.5
        , 1.5
        , 1.5
        , 2.5
        , 2.
        , 2.
        , 5.
        , 0.5
        , 10.
    };

        inline constexpr auto
    permittivity_of_free_space =
        1. / (4e-7 * std::numbers::pi * 299792458 * 299792458);

        inline constexpr auto
    mean_molecular_polarizability = 1.636e-40;

        inline constexpr auto
    molecular_dipole_moment = 6.138e-30;

    // As Table 1 of R8-97 gives them: the CODATA 1986 values, not the
    // current ones.
        inline constexpr auto
    boltzmann_constant = 1.380658e-23;

        inline constexpr auto
    avogadro_number = 6.0221367e23;

    // The reducing density of g (Table 2 of R8-97), mol/m3.
        inline constexpr auto
    critical_molar_density = 322 / molar_mass;

        constexpr auto
    g (auto const& molar_density, auto const& temperature) noexcept
    {
            using std::pow;
            auto const
        rho = molar_density / critical_molar_density;
            auto const
        tau = critical_temperature / temperature;
        return
              1
            + sum (N * pow (rho, i) * pow (tau, j))
            + N_12 * rho * pow (temperature / 228 - 1, -1.2)
        ;
    }
        constexpr auto
    dgdt (auto const& molar_density, auto const& temperature) noexcept
    {
            using std::pow;
            auto const
        rho = molar_density / critical_molar_density;
            auto const
        tau = critical_temperature / temperature;
        return
              sum (
                -j / critical_temperature * N * pow (rho, i) * pow (tau, j + 1)
              )
            - 1.2 / 228 * N_12 * rho * pow (temperature / 228 - 1, -2.2)
        ;
    }
        constexpr auto
    dgdtt (auto const& molar_density, auto const& temperature) noexcept
    {
            using std::pow;
            auto const
        rho = molar_density / critical_molar_density;
            auto const
        tau = critical_temperature / temperature;
        return
              sum (
                  j * (j + 1) / critical_temperature / critical_temperature
                * N * pow (rho, i) * pow (tau, j + 2)
              )
            + 2.64 / 51984 * N_12 * rho * pow (temperature / 228 - 1, -3.2)
        ;
    }
        constexpr auto
    dgdr (auto const& molar_density, auto const& temperature) noexcept
    {
            using std::pow;
            auto const
        rho = molar_density / critical_molar_density;
            auto const
        tau = critical_temperature / temperature;
        return
              sum (
                i * N / critical_molar_density * pow (rho, i - 1) * pow (tau, j)
              )
            + N_12 / critical_molar_density * pow (temperature / 228 - 1, -1.2)
        ;
    }
        constexpr auto
    dgdrr (auto const& molar_density, auto const& temperature) noexcept
    {
            using std::pow;
            auto const
        rho = molar_density / critical_molar_density;
            auto const
        tau = critical_temperature / temperature;
        return
              sum (
                  i * (i - 1) * N
                / critical_molar_density / critical_molar_density
                * pow (rho, i - 2) * pow (tau, j)
              )
        ;
    }
        constexpr auto
    dgdtr (auto const& molar_density, auto const& temperature) noexcept
    {
            using std::pow;
            auto const
        rho = molar_density / critical_molar_density;
            auto const
        tau = critical_temperature / temperature;
        return
              sum (
                -j * i / critical_temperature / critical_molar_density * N
                * pow (rho, i - 1) * pow (tau, j + 1)
              )
            - 1.2 / 228 * N_12 / critical_molar_density
              * pow (temperature / 228 - 1, -2.2)
        ;
    }
        constexpr auto
    a (
          auto const& molar_density
        , auto const& temperature
        , auto const& g
    ) noexcept {
        return
              avogadro_number
            * molecular_dipole_moment
            * molecular_dipole_moment
            / permittivity_of_free_space
            / boltzmann_constant
            * molar_density
            / temperature
            * g
        ;
    }
        constexpr auto
    dadt (
          auto const& molar_density
        , auto const& temperature
        , auto const& g
        , auto const& dgdt
    ) noexcept {
        return
              avogadro_number
            * molecular_dipole_moment
            * molecular_dipole_moment
            / permittivity_of_free_space
            / boltzmann_constant
            * molar_density
            / temperature
            * (dgdt - g / temperature)
        ;
    }
        constexpr auto
    dadtt (
          auto const& molar_density
        , auto const& temperature
        , auto const& g
        , auto const& dgdt
        , auto const& dgdtt
    ) noexcept {
        return
              avogadro_number
            * molecular_dipole_moment
            * molecular_dipole_moment
            / permittivity_of_free_space
            / boltzmann_constant
            * molar_density
            / temperature
            * (
                  dgdtt
                - 2 * dgdt / temperature
                + 2 * g / temperature / temperature
              )
        ;
    }
        constexpr auto
    dadr (
          auto const& molar_density
        , auto const& temperature
        , auto const& g
        , auto const& dgdr
    ) noexcept {
        return
              avogadro_number
            * molecular_dipole_moment
            * molecular_dipole_moment
            / permittivity_of_free_space
            / boltzmann_constant
            / temperature
            * (dgdr * molar_density + g)
        ;
    }
        constexpr auto
    dadrr (
          auto const& molar_density
        , auto const& temperature
        , auto const& dgdr
        , auto const& dgdrr
    ) noexcept {
        return
              avogadro_number
            * molecular_dipole_moment
            * molecular_dipole_moment
            / permittivity_of_free_space
            / boltzmann_constant
            / temperature
            * (dgdrr * molar_density + 2 * dgdr)
        ;
    }
        constexpr auto
    dadtr (
          auto const& molar_density
        , auto const& temperature
        , auto const& g
        , auto const& dgdt
        , auto const& dgdr
        , auto const& dgdtr
    ) noexcept {
        return
              avogadro_number
            * molecular_dipole_moment
            * molecular_dipole_moment
            / permittivity_of_free_space
            / boltzmann_constant
            / temperature
            * (
                  molar_density * dgdtr
                + dgdt
                - (g + molar_density * dgdr) / temperature
              )
        ;
    }
        constexpr auto
    b (auto const& molar_density) noexcept
    {
        return
              avogadro_number
            * mean_molecular_polarizability
            * molar_density
            / 3
            / permittivity_of_free_space
        ;
    }
        constexpr auto
    dbdr () noexcept
    {
        return
              avogadro_number
            * mean_molecular_polarizability
            / 3
            / permittivity_of_free_space
        ;
    }
        constexpr auto
    c (auto const& A, auto const& B) noexcept
    {
        return 9 + 2 * A + 18 * B + A * A + 10 * A * B + 9 * B * B;
    }
        constexpr auto
    half_dcdt (auto const& A, auto const& B, auto const& dAdt) noexcept
    {
        return dAdt * (1 + A + 5 * B);
    }
        constexpr auto
    half_dcdtt (
          auto const& A
        , auto const& B
        , auto const& dAdt
        , auto const& dAdtt
    ) noexcept {
        return dAdtt * (1 + A + 5 * B) + dAdt * dAdt;
    }
        constexpr auto
    half_dcdr (
          auto const& A
        , auto const& B
        , auto const& dAdr
        , auto const& dBdr
    ) noexcept {
        return dAdr * (1 + A + 5 * B) + dBdr * (9 + 5 * A + 9 * B);
    }
        constexpr auto
    half_dcdrr (
          auto const& A
        , auto const& B
        , auto const& dAdr
        , auto const& dAdrr
        , auto const& dBdr
    ) noexcept {
        return dAdrr * (1 + A + 5 * B)
            + dAdr * dAdr
            + 10 * dAdr * dBdr
            + 9 * dBdr * dBdr
        ;
    }
        constexpr auto
    half_dcdtr (
          auto const& A
        , auto const& B
        , auto const& dAdt
        , auto const& dAdr
        , auto const& dBdr
        , auto const& dAdtr
    ) noexcept {
        return dAdtr * (1 + A + 5 * B) + dAdt * (dAdr + 5 * dBdr);
    }
        constexpr auto
    d (auto const& A, auto const& B, auto const& sqrtC) noexcept
    {
        return 1 + A + 5 * B + sqrtC;
    }
        constexpr auto
    dddt (
          auto const& dAdt
        , auto const& half_dCdt
        , auto const& sqrtC
    ) noexcept {
        return dAdt + half_dCdt / sqrtC;
    }
        constexpr auto
    dddtt (
          auto const& dAdtt
        , auto const& half_dCdt
        , auto const& half_dCdtt
        , auto const& C
        , auto const& sqrtC
    ) noexcept {
        return dAdtt + half_dCdtt / sqrtC - half_dCdt * half_dCdt / C / sqrtC;
    }
        constexpr auto
    dddr (
          auto const& dAdr
        , auto const& dBdr
        , auto const& half_dCdr
        , auto const& sqrtC
    ) noexcept {
        return dAdr + 5 * dBdr + half_dCdr / sqrtC;
    }
        constexpr auto
    dddrr (
          auto const& dAdrr
        , auto const& half_dCdr
        , auto const& half_dCdrr
        , auto const& C
        , auto const& sqrtC
    ) noexcept {
        return dAdrr + half_dCdrr / sqrtC - half_dCdr * half_dCdr / C / sqrtC
        ;
    }
        constexpr auto
    dddtr (
          auto const& dAdtr
        , auto const& half_dCdt
        , auto const& half_dCdr
        , auto const& half_dCdtr
        , auto const& C
        , auto const& sqrtC
    ) noexcept {
        return dAdtr + half_dCdtr / sqrtC - half_dCdt * half_dCdr / C / sqrtC;
    }
        constexpr auto
    e (auto const& molar_density, auto const& temperature) noexcept
    {
            auto const
        G = g (molar_density, temperature);
            auto const
        A = a (molar_density, temperature, G);
            auto const
        B = b (molar_density);
            using std::sqrt;
            auto const
        sqrtC = sqrt (c (A, B));
            auto const
        D = d (A, B, sqrtC);
        return D / 4 / (1 - B);
    }
        constexpr auto
    dedt (auto const& molar_density, auto const& temperature) noexcept
    {
            auto const
        G = g (molar_density, temperature);
            auto const
        A = a (molar_density, temperature, G);
            auto const
        B = b (molar_density);
            using std::sqrt;
            auto const
        sqrtC = sqrt (c (A, B));
            auto const
        dGdt = dgdt (molar_density, temperature);
            auto const
        dAdt = dadt (molar_density, temperature, G, dGdt);
            auto const
        half_dCdt = half_dcdt (A, B, dAdt);
            auto const
        dDdt = dddt (dAdt, half_dCdt, sqrtC);
        return dDdt / 4 / (1 - B);
    }
        constexpr auto
    dedr (auto const& molar_density, auto const& temperature) noexcept
    {
            auto const
        G = g (molar_density, temperature);
            auto const
        A = a (molar_density, temperature, G);
            auto const
        B = b (molar_density);
            using std::sqrt;
            auto const
        sqrtC = sqrt (c (A, B));
            auto const
        D = d (A, B, sqrtC);
            auto const
        dGdr = dgdr (molar_density, temperature);
            auto const
        dAdr = dadr (molar_density, temperature, G, dGdr);
            auto const
        dBdr = dbdr ();
            auto const
        half_dCdr = half_dcdr (A, B, dAdr, dBdr);
            auto const
        dDdr = dddr (dAdr, dBdr, half_dCdr, sqrtC);
        return (dDdr + D * dBdr / (1 - B)) / 4 / (1 - B);
    }
        constexpr auto
    dedtt (auto const& molar_density, auto const& temperature) noexcept
    {
            auto const
        G = g (molar_density, temperature);
            auto const
        A = a (molar_density, temperature, G);
            auto const
        B = b (molar_density);
            auto const
        C = c (A, B);
            using std::sqrt;
            auto const
        sqrtC = sqrt (C);
            auto const
        dGdt = dgdt (molar_density, temperature);
            auto const
        dGdtt = dgdtt (molar_density, temperature);
            auto const
        dAdt = dadt (molar_density, temperature, G, dGdt);
            auto const
        dAdtt = dadtt (molar_density, temperature, G, dGdt, dGdtt);
            auto const
        half_dCdt = half_dcdt (A, B, dAdt);
            auto const
        half_dCdtt = half_dcdtt (A, B, dAdt, dAdtt);
            auto const
        dDdtt = dddtt (dAdtt, half_dCdt, half_dCdtt, C, sqrtC);
        return dDdtt / 4 / (1 - B);
    }
        constexpr auto
    dedtr (auto const& molar_density, auto const& temperature) noexcept
    {
            auto const
        G = g (molar_density, temperature);
            auto const
        A = a (molar_density, temperature, G);
            auto const
        B = b (molar_density);
            auto const
        C = c (A, B);
            using std::sqrt;
            auto const
        sqrtC = sqrt (C);
            auto const
        dGdt = dgdt (molar_density, temperature);
            auto const
        dGdr = dgdr (molar_density, temperature);
            auto const
        dGdtr = dgdtr (molar_density, temperature);
            auto const
        dAdt = dadt (molar_density, temperature, G, dGdt);
            auto const
        dAdr = dadr (molar_density, temperature, G, dGdr);
            auto const
        dBdr = dbdr ();
            auto const
        dAdtr = dadtr (molar_density, temperature, G, dGdt, dGdr, dGdtr);
            auto const
        half_dCdtr = half_dcdtr (A, B, dAdt, dAdr, dBdr, dAdtr);
            auto const
        half_dCdt = half_dcdt (A, B, dAdt);
            auto const
        half_dCdr = half_dcdr (A, B, dAdr, dBdr);
            auto const
        dDdt = dddt (dAdt, half_dCdt, sqrtC);
            auto const
        dDdtr = dddtr (dAdtr, half_dCdt, half_dCdr, half_dCdtr, C, sqrtC);
        return (dDdtr + dBdr * dDdt / (1 - B)) / 4 / (1 - B);
    }
        constexpr auto
    dedrr (auto const& molar_density, auto const& temperature) noexcept
    {
            auto const
        G = g (molar_density, temperature);
            auto const
        A = a (molar_density, temperature, G);
            auto const
        B = b (molar_density);
            auto const
        C = c (A, B);
            using std::pow, std::sqrt;
            auto const
        sqrtC = sqrt (C);
            auto const
        dGdr = dgdr (molar_density, temperature);
            auto const
        dGdrr = dgdrr (molar_density, temperature);
            auto const
        dAdr = dadr (molar_density, temperature, G, dGdr);
            auto const
        dAdrr = dadrr (molar_density, temperature, dGdr, dGdrr);
            auto const
        dBdr = dbdr ();
            auto const
        D = d (A, B, sqrtC);
            auto const
        half_dCdr = half_dcdr (A, B, dAdr, dBdr);
            auto const
        half_dCdrr = half_dcdrr (A, B, dAdr, dAdrr, dBdr);
            auto const
        dDdr = dddr (dAdr, dBdr, half_dCdr, sqrtC);
            auto const
        dDdrr = dddrr (dAdrr, half_dCdr, half_dCdrr, C, sqrtC);
        return (
              pow (1 - B, 2) * dDdrr
            + 2 * (1 - B) * dDdr * dBdr
            + 2 * D * pow (dBdr, 2)
        ) / (
            4 * pow (1 - B, 3)
        );
    }
} // namespace detail

    constexpr auto
relative_permittivity_dt (auto const& density, auto const& temperature) noexcept
{
        auto const
    molar_density = density / molar_mass;
    return detail::e (molar_density, temperature);
}
    constexpr auto
relative_permittivity_td (
      auto const& temperature
    , auto const& density
) noexcept {
    return relative_permittivity_dt (density, temperature);
}

    constexpr auto
d_relative_permittivity_d_density_at_temperature_dt (
      auto const& density
    , auto const& temperature
) noexcept {
        auto const
    molar_density = density / molar_mass;
    return detail::dedr (molar_density, temperature) / molar_mass;
}
    constexpr auto
d_relative_permittivity_d_density_at_temperature_td (
      auto const& temperature
    , auto const& density
) noexcept {
    return d_relative_permittivity_d_density_at_temperature_dt (
          density
        , temperature
    );
}
    constexpr auto
d2_relative_permittivity_d_density2_at_temperature_dt (
      auto const& density
    , auto const& temperature
) noexcept {
        auto const
    molar_density = density / molar_mass;
    return detail::dedrr (molar_density, temperature) / molar_mass / molar_mass;
}
    constexpr auto
d2_relative_permittivity_d_density2_at_temperature_td (
      auto const& temperature
    , auto const& density
) noexcept {
    return d2_relative_permittivity_d_density2_at_temperature_dt (
          density
        , temperature
    );
}
    constexpr auto
d_relative_permittivity_d_temperature_at_density_dt (
      auto const& density
    , auto const& temperature
) noexcept {
        auto const
    molar_density = density / molar_mass;
    return detail::dedt (molar_density, temperature);
}
    constexpr auto
d_relative_permittivity_d_temperature_at_density_td (
      auto const& temperature
    , auto const& density
) noexcept {
    return d_relative_permittivity_d_temperature_at_density_dt (
          density
        , temperature
    );
}
    constexpr auto
d2_relative_permittivity_d_temperature2_at_density_dt (
      auto const& density
    , auto const& temperature
) noexcept {
        auto const
    molar_density = density / molar_mass;
    return detail::dedtt (molar_density, temperature);
}
    constexpr auto
d2_relative_permittivity_d_temperature2_at_density_td (
      auto const& temperature
    , auto const& density
) noexcept {
    return d2_relative_permittivity_d_temperature2_at_density_dt (
          density
        , temperature
    );
}
    constexpr auto
d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_dt (
      auto const& density
    , auto const& temperature
) noexcept {
        auto const
    molar_density = density / molar_mass;
    return detail::dedtr (molar_density, temperature) / molar_mass;
}
    constexpr auto
d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_td (
      auto const& temperature
    , auto const& density
) noexcept {
    return d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_dt (
          density
        , temperature
    );
}
    constexpr auto
d_relative_permittivity_d_pressure_at_temperature_dt (
      auto const& density
    , auto const& temperature
    , auto const& d_density_d_pressure_at_temperature
) noexcept {
    return
          d_density_d_pressure_at_temperature
        * d_relative_permittivity_d_density_at_temperature_dt (
              density
            , temperature
          )
    ;
}
    constexpr auto
d_relative_permittivity_d_pressure_at_temperature_td (
      auto const& temperature
    , auto const& density
    , auto const& d_density_d_pressure_at_temperature
) noexcept {
    return d_relative_permittivity_d_pressure_at_temperature_dt (
          density
        , temperature
        , d_density_d_pressure_at_temperature
    );
}
    constexpr auto
d_relative_permittivity_d_temperature_at_pressure_dt (
      auto const& density
    , auto const& temperature
    , auto const& d_density_d_temperature_at_pressure
) noexcept {
    return
          d_relative_permittivity_d_temperature_at_density_dt (
              density
            , temperature
          )
        + d_relative_permittivity_d_density_at_temperature_dt (
              density
            , temperature
          )
        * d_density_d_temperature_at_pressure
    ;
}
    constexpr auto
d_relative_permittivity_d_temperature_at_pressure_td (
      auto const& temperature
    , auto const& density
    , auto const& d_density_d_temperature_at_pressure
) noexcept {
    return d_relative_permittivity_d_temperature_at_pressure_dt (
          density
        , temperature
        , d_density_d_temperature_at_pressure
    );
}
    constexpr auto
d2_relative_permittivity_d_temperature2_at_pressure_dt (
      auto const& density
    , auto const& temperature
    , auto const& d_density_d_temperature_at_pressure
    , auto const& d_density_d_temperature_at_pressure_d_temperature_at_density
    , auto const& d_density_d_temperature_at_pressure_d_density_at_temperature
) noexcept {
        using std::pow;
    // The derivatives of the dielectric constant at (rho, T).
        auto const
    d_relative_permittivity_d_density
        = d_relative_permittivity_d_density_at_temperature_dt (
              density
            , temperature
          );
        auto const
    d2_relative_permittivity_d_density2
        = d2_relative_permittivity_d_density2_at_temperature_dt (
              density
            , temperature
          );
        auto const
    d2_relative_permittivity_d_temperature2
        = d2_relative_permittivity_d_temperature2_at_density_dt (
              density
            , temperature
          );
        auto const
    d2_relative_permittivity_d_density_d_temperature
        = d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_dt (
              density
            , temperature
          );
    return
          d2_relative_permittivity_d_temperature2
        + 2
        * d_density_d_temperature_at_pressure
        * d2_relative_permittivity_d_density_d_temperature
        + d_relative_permittivity_d_density
        * d_density_d_temperature_at_pressure_d_temperature_at_density
        + pow (d_density_d_temperature_at_pressure, 2)
        * d2_relative_permittivity_d_density2
        + d_density_d_temperature_at_pressure
        * d_relative_permittivity_d_density
        * d_density_d_temperature_at_pressure_d_density_at_temperature
    ;
}
    constexpr auto
d2_relative_permittivity_d_temperature2_at_pressure_td (
      auto const& temperature
    , auto const& density
    , auto const& d_density_d_temperature_at_pressure
    , auto const& d_density_d_temperature_at_pressure_d_temperature_at_density
    , auto const& d_density_d_temperature_at_pressure_d_density_at_temperature
) noexcept {
    return d2_relative_permittivity_d_temperature2_at_pressure_dt (
          density
        , temperature
        , d_density_d_temperature_at_pressure
        , d_density_d_temperature_at_pressure_d_temperature_at_density
        , d_density_d_temperature_at_pressure_d_density_at_temperature
    );
}

// The derivatives at constant pressure, with the derivatives of the density
// from R6 (IAPWS-95), as R8-97 prescribes for the density.
    constexpr auto
d_relative_permittivity_d_pressure_at_temperature_dt (
      auto const& density
    , auto const& temperature
) noexcept {
    return d_relative_permittivity_d_pressure_at_temperature_dt (
          density
        , temperature
        , 1 / r6::d_pressure_d_density_at_temperature_dt (density, temperature)
    );
}
    constexpr auto
d_relative_permittivity_d_pressure_at_temperature_td (
      auto const& temperature
    , auto const& density
) noexcept {
    return d_relative_permittivity_d_pressure_at_temperature_dt (
          density
        , temperature
    );
}
    constexpr auto
d_relative_permittivity_d_temperature_at_pressure_dt (
      auto const& density
    , auto const& temperature
) noexcept {
    return d_relative_permittivity_d_temperature_at_pressure_dt (
          density
        , temperature
        , r6::d_density_d_temperature_at_pressure_dt (density, temperature)
    );
}
    constexpr auto
d_relative_permittivity_d_temperature_at_pressure_td (
      auto const& temperature
    , auto const& density
) noexcept {
    return d_relative_permittivity_d_temperature_at_pressure_dt (
          density
        , temperature
    );
}
    constexpr auto
d2_relative_permittivity_d_temperature2_at_pressure_dt (
      auto const& density
    , auto const& temperature
) noexcept {
    return d2_relative_permittivity_d_temperature2_at_pressure_dt (
          density
        , temperature
        , r6::d_density_d_temperature_at_pressure_dt (density, temperature)
        , r6::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
              density
            , temperature
          )
        , r6::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
              density
            , temperature
          )
    );
}
    constexpr auto
d2_relative_permittivity_d_temperature2_at_pressure_td (
      auto const& temperature
    , auto const& density
) noexcept {
    return d2_relative_permittivity_d_temperature2_at_pressure_dt (
          density
        , temperature
    );
}
} // namespace r8_97
} // namespace calculisto::thermodynamics::h2o::iapws::r8
