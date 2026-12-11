#include <doctest/doctest.h>
#include "test_tools.hpp"
#include "data_for_the_tests.hpp"
#include <type_traits>
#include <utility>
#include <calculisto/iapws/r12.hpp>
    using namespace calculisto::thermodynamics::h2o::iapws::r12;

// Each function computes in the type of its arguments, at least double:
// long double if one of them is a long double.
    namespace
r12_argument_types_test
{
        using
    d = double;
        using
    ld = long double;
#define CALCULISTO_IAPWS_TEST_TYPES(NAME, A, B)                               \
    static_assert (std::is_same_v <decltype (NAME##_##A##B (d {}, d {})), d>); \
    static_assert (                                                          \
        std::is_same_v <decltype (NAME##_##A##B (ld {}, ld {})), ld>         \
    );                                                                       \
    static_assert (                                                          \
        std::is_same_v <decltype (NAME##_##A##B (d {}, ld {})), ld>          \
    );                                                                       \
    static_assert (                                                          \
        std::is_same_v <decltype (NAME##_##A##B (ld {}, d {})), ld>          \
    );                                                                       \
    static_assert (std::is_same_v <decltype (NAME##_##A##B (0, 0)), d>);     \
    static_assert (noexcept (NAME##_##A##B (d {}, d {})));
CALCULISTO_IAPWS_TEST_TYPES(viscosity, t, d)
CALCULISTO_IAPWS_TEST_TYPES(viscosity, d, t)
CALCULISTO_IAPWS_TEST_TYPES(industrial::viscosity, t, d)
CALCULISTO_IAPWS_TEST_TYPES(industrial::viscosity, d, t)
CALCULISTO_IAPWS_TEST_TYPES(industrial::viscosity, p, t)
CALCULISTO_IAPWS_TEST_TYPES(industrial::viscosity, t, p)
#undef CALCULISTO_IAPWS_TEST_TYPES
} // namespace r12_argument_types_test

TEST_CASE("r12.hpp")
{
    SUBCASE("Table 4 of R12-08")
    {
        // The viscosity (uPa s) at (T, rho), within half a unit of its last
        // digit, in double and in long double (measured: 0.97 half unit at
        // worst in both). Table 4 is computed without the critical
        // enhancement (mu2 = 1), as Section 3 recommends for industrial use:
        // it differs from 1 by less than 1e-9 at these points, so the
        // viscosity with it and the industrial one both give the table.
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
              {  298.15,  998., {  889.735100, 9 } }
            , {  298.15, 1200., { 1437.649467, 10 } }
            , {  373.15, 1000., {  307.883622, 9 } }
            , {  433.15,    1., {   14.538324, 8 } }
            , {  433.15, 1000., {  217.685358, 9 } }
            , {  873.15,    1., {   32.619287, 8 } }
            , {  873.15,  100., {   35.802262, 8 } }
            , {  873.15,  600., {   77.430195, 8 } }
            , { 1173.15,    1., {   44.217245, 8 } }
            , { 1173.15,  100., {   47.640433, 8 } }
            , { 1173.15,  400., {   64.154608, 8 } }
        };
            auto const
        check_row = [] <class T> (std::type_identity <T>, row_t const& row)
        {
                auto const
            t = T (row.temperature);
                auto const
            rho = T (row.density);
                auto const
            d = [] (T value) { return static_cast <double> (value); };
            INFO("T = ", row.temperature, ", rho = ", row.density);
            INFO("sizeof (T) = ", sizeof (T));
            CHECK(within_half_unit (
                  d (viscosity_td (t, rho) * 1e6)
                , row.viscosity.value
                , row.viscosity.digits
            ));
            CHECK(within_half_unit (
                  d (industrial::viscosity_td (t, rho) * 1e6)
                , row.viscosity.value
                , row.viscosity.digits
            ));
        };
        for (auto const& row: table_4)
        {
            check_row (std::type_identity <double> {}, row);
            check_row (std::type_identity <long double> {}, row);
        }
    }
    SUBCASE("Table 5 of R12-08")
    {
        // The correlation length (nm), the critical enhancement and the
        // viscosity (uPa s) near the critical point, within half a unit of
        // their last digit, in double and in long double (measured: 0.87,
        // 0.81 and 0.95 half unit at worst in both).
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
              , {  0.309247, 6 }, { 1.00000289, 9 }, { 25.520677, 8 } }
            , { 647.35, 222.
              , {  1.571405, 7 }, { 1.00375120, 9 }, { 31.337589, 8 } }
            , { 647.35, 272.
              , {  5.266522, 7 }, { 1.03416789, 9 }, { 36.228143, 8 } }
            , { 647.35, 322.
              , { 16.590209, 8 }, { 1.09190440, 9 }, { 42.961579, 8 } }
            , { 647.35, 372.
              , {  5.603768, 7 }, { 1.03665871, 9 }, { 45.688204, 8 } }
            , { 647.35, 422.
              , {  1.876244, 7 }, { 1.00596332, 9 }, { 49.436256, 8 } }
        };
            auto const
        check_row = [] <class T> (std::type_identity <T>, row_t const& row)
        {
                auto const
            t = T (row.temperature);
                auto const
            rho = T (row.density);
                auto const
            d = [] (T value) { return static_cast <double> (value); };
            INFO("T = ", row.temperature, ", rho = ", row.density);
            INFO("sizeof (T) = ", sizeof (T));
            CHECK(within_half_unit (
                  d (detail::xi (t, rho) * 1e9)
                , row.correlation_length.value
                , row.correlation_length.digits
            ));
            CHECK(within_half_unit (
                  d (detail::mu_2 (t, rho))
                , row.critical_enhancement.value
                , row.critical_enhancement.digits
            ));
            CHECK(within_half_unit (
                  d (viscosity_td (t, rho) * 1e6)
                , row.viscosity.value
                , row.viscosity.digits
            ));
        };
        for (auto const& row: table_5)
        {
            check_row (std::type_identity <double> {}, row);
            check_row (std::type_identity <long double> {}, row);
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
        REQUIRE(detail::xi (temperature, below) <= threshold);
        REQUIRE(detail::xi (temperature, above) > threshold);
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
        CHECK(within_relative (
              detail::mu_2 (temperature, above)
            , detail::mu_2 (temperature, below)
            , 1e-12
        ));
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
            INFO("T = ", temperature, ", rho = ", density);
            CHECK(
                   viscosity_dt (density, temperature)
                == viscosity_td (temperature, density)
            );
        }
    }
    SUBCASE("Industrial use: without the critical enhancement")
    {
        // At the critical density, 0.25 K above the critical temperature,
        // the critical enhancement is 1.09 (Table 5): the industrial
        // viscosity is the viscosity divided by it, within 1e-15 (measured:
        // 1.7e-16).
            auto const
        temperature = 647.35;
            auto const
        density = 322.;
        CHECK(within_relative (
              industrial::viscosity_td (temperature, density)
            , viscosity_td (temperature, density)
            / detail::mu_2 (temperature, density)
            , 1e-15
        ));
    }
    SUBCASE("Industrial use: arguments in pressure and temperature")
    {
        // The function in (p, T) is the function in (T, rho) at the density
        // of IAPWS-IF97 (R7), bit for bit, and the functions in (rho, T) and
        // (T, p) give the values of those in (T, rho) and (p, T).
        for (auto const& [pressure, temperature]: {
              std::pair { 0.1e6, 300. }
            , std::pair { 10e6, 650. }
            , std::pair { 50e6, 1073.15 }
        })
        {
            INFO("p = ", pressure, ", T = ", temperature);
                auto const
            density = calculisto::thermodynamics::h2o::iapws::r7::density_pt (
                  pressure
                , temperature
            );
            CHECK(
                   industrial::viscosity_pt (pressure, temperature)
                == industrial::viscosity_td (temperature, density)
            );
            CHECK(
                   industrial::viscosity_tp (temperature, pressure)
                == industrial::viscosity_pt (pressure, temperature)
            );
            CHECK(
                   industrial::viscosity_dt (density, temperature)
                == industrial::viscosity_td (temperature, density)
            );
        }
    }
}
