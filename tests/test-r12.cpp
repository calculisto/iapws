#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <utility>
#include <calculisto/iapws/r12.hpp>
    using namespace calculisto::thermodynamics::iapws::r12;

TEST_CASE("r12.hpp")
{
    SUBCASE("Table 4 of R12-08")
    {
        // The viscosity (uPa s) at (T, rho), within half a unit of its last
        // digit (measured: 0.97 half unit at worst). Table 4 is computed
        // without the critical enhancement (mu2 = 1), which differs from 1
        // by less than 1e-9 at these points.
            struct
        row_t
        {
                double
            temperature, density;
                printed_t
            viscosity;
        };
            row_t const
        table_4[] {
              {  298.15,  998., {  889.735100, 5e-7 } }
            , {  298.15, 1200., { 1437.649467, 5e-7 } }
            , {  373.15, 1000., {  307.883622, 5e-7 } }
            , {  433.15,    1., {   14.538324, 5e-7 } }
            , {  433.15, 1000., {  217.685358, 5e-7 } }
            , {  873.15,    1., {   32.619287, 5e-7 } }
            , {  873.15,  100., {   35.802262, 5e-7 } }
            , {  873.15,  600., {   77.430195, 5e-7 } }
            , { 1173.15,    1., {   44.217245, 5e-7 } }
            , { 1173.15,  100., {   47.640433, 5e-7 } }
            , { 1173.15,  400., {   64.154608, 5e-7 } }
        };
        for (auto const& row: table_4)
        {
            INFO ("T = ", row.temperature, ", rho = ", row.density);
            CHECK (
                   viscosity_td (row.temperature, row.density) * 1e6
                == within_half_unit (row.viscosity)
            );
        }
    }
    SUBCASE("Table 5 of R12-08")
    {
        // The correlation length (nm), the critical enhancement and the
        // viscosity (uPa s) near the critical point, within half a unit of
        // their last digit (measured: 0.87, 0.81 and 0.95 half unit at
        // worst).
            struct
        row_t
        {
                double
            temperature, density;
                printed_t
            correlation_length, critical_enhancement, viscosity;
        };
            row_t const
        table_5[] {
              { 647.35, 122.
              , {  0.309247, 5e-7 }, { 1.00000289, 5e-9 }, { 25.520677, 5e-7 } }
            , { 647.35, 222.
              , {  1.571405, 5e-7 }, { 1.00375120, 5e-9 }, { 31.337589, 5e-7 } }
            , { 647.35, 272.
              , {  5.266522, 5e-7 }, { 1.03416789, 5e-9 }, { 36.228143, 5e-7 } }
            , { 647.35, 322.
              , { 16.590209, 5e-7 }, { 1.09190440, 5e-9 }, { 42.961579, 5e-7 } }
            , { 647.35, 372.
              , {  5.603768, 5e-7 }, { 1.03665871, 5e-9 }, { 45.688204, 5e-7 } }
            , { 647.35, 422.
              , {  1.876244, 5e-7 }, { 1.00596332, 5e-9 }, { 49.436256, 5e-7 } }
        };
        for (auto const& row: table_5)
        {
                auto const
            t = row.temperature;
                auto const
            rho = row.density;
            INFO ("T = ", t, ", rho = ", rho);
            CHECK (
                   detail::xi (t, rho) * 1e9
                == within_half_unit (row.correlation_length)
            );
            CHECK (
                   detail::mu_2 (t, rho)
                == within_half_unit (row.critical_enhancement)
            );
            CHECK (
                   viscosity_td (t, rho) * 1e6
                == within_half_unit (row.viscosity)
            );
        }
    }
    SUBCASE("Continuity of the critical enhancement")
    {
        // Y is given by Eq. (15) up to a correlation length of
        // 0.3817016416 nm, by Eq. (16) above: the two agree there, and the
        // critical enhancement is continuous across, within 1e-12
        // (measured: 4.4e-16, between the two densities that surround that
        // length at 647.35 K; 5e-9 with 765 / 505 for 765 / 504 in
        // Eq. (15), which Table 5 doesn't detect).
            auto const
        threshold = 0.3817016416e-9;
            auto const
        temperature = 647.35;
            auto
        below = 122.;
            auto
        above = 222.;
        REQUIRE (detail::xi (temperature, below) <= threshold);
        REQUIRE (detail::xi (temperature, above) > threshold);
        for (;;)
        {
                auto const
            middle = below + (above - below) / 2;
            if (middle == below or middle == above)
            {
                break;
            }
            (detail::xi (temperature, middle) > threshold ? above : below)
                = middle;
        }
        CHECK (
               detail::mu_2 (temperature, above)
            == relative_approx (detail::mu_2 (temperature, below), 1e-12)
        );
    }
    SUBCASE("Arguments in density and temperature")
    {
        // The function in (rho, T) gives the value of the function in
        // (T, rho), bit for bit.
        for (auto const& [temperature, density]: {
              std::pair { 298.15, 998. }
            , std::pair { 647.35, 322. }
            , std::pair { 1173.15, 1. }
        })
        {
            INFO ("T = ", temperature, ", rho = ", density);
            CHECK (
                   viscosity_dt (density, temperature)
                == viscosity_td (temperature, density)
            );
        }
    }
}
