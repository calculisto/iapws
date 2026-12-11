#include <doctest/doctest.h>
#include "test_tools.hpp"
#include "data_for_the_tests.hpp"
#include <array>
#include <cmath>
#include <type_traits>
#include <calculisto/finite_difference/finite_difference.hpp>
#include <calculisto/iapws/r8.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
    using namespace calculisto::thermodynamics::h2o::iapws;
    using namespace calculisto::thermodynamics::h2o::iapws::r8;
    using namespace calculisto::thermodynamics::h2o::iapws::r6;
    using calculisto::finite_difference::central_finite_difference;

// Each function computes in the type of its arguments, at least double:
// long double if one of them is a long double. The functions have no
// precondition: they don't throw.
    namespace
r8_argument_types_test
{
        using
    d = double;
        using
    ld = long double;
#define CALCULISTO_IAPWS_TEST_TYPES(NAME, A, B)                              \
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
CALCULISTO_IAPWS_TEST_TYPES(relative_permittivity, d, t)
CALCULISTO_IAPWS_TEST_TYPES(relative_permittivity, t, d)
CALCULISTO_IAPWS_TEST_TYPES(
      d_relative_permittivity_d_density_at_temperature
    , d
    , t
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_relative_permittivity_d_density_at_temperature
    , t
    , d
)
CALCULISTO_IAPWS_TEST_TYPES(
      d2_relative_permittivity_d_density2_at_temperature
    , d
    , t
)
CALCULISTO_IAPWS_TEST_TYPES(
      d2_relative_permittivity_d_density2_at_temperature
    , t
    , d
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_relative_permittivity_d_temperature_at_density
    , d
    , t
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_relative_permittivity_d_temperature_at_density
    , t
    , d
)
CALCULISTO_IAPWS_TEST_TYPES(
      d2_relative_permittivity_d_temperature2_at_density
    , d
    , t
)
CALCULISTO_IAPWS_TEST_TYPES(
      d2_relative_permittivity_d_temperature2_at_density
    , t
    , d
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_relative_permittivity_d_density_at_temperature_d_temperature_at_density
    , d
    , t
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_relative_permittivity_d_density_at_temperature_d_temperature_at_density
    , t
    , d
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_relative_permittivity_d_pressure_at_temperature
    , d
    , t
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_relative_permittivity_d_pressure_at_temperature
    , t
    , d
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_relative_permittivity_d_temperature_at_pressure
    , d
    , t
)
CALCULISTO_IAPWS_TEST_TYPES(
      d_relative_permittivity_d_temperature_at_pressure
    , t
    , d
)
CALCULISTO_IAPWS_TEST_TYPES(
      d2_relative_permittivity_d_temperature2_at_pressure
    , d
    , t
)
CALCULISTO_IAPWS_TEST_TYPES(
      d2_relative_permittivity_d_temperature2_at_pressure
    , t
    , d
)
#undef CALCULISTO_IAPWS_TEST_TYPES
} // namespace r8_argument_types_test

TEST_CASE("r8.hpp")
{
    SUBCASE("Table 4 of R8-97")
    {
        // The values for program verification of R8-97: the molar density
        // (from R6, as R8-97 prescribes) and the dielectric constant at
        // (p, T), within half a unit of their last digit (measured: 0.97
        // and 0.97 half unit at worst).
            struct
        row_t
        {
                double
            pressure, temperature;
                printed_t
            molar_density, relative_permittivity;
        };
            row_t const
        table_4[] {
              { 0.101325e6, 240., { 54.33701, 7 }, { 104.34982, 8 } }
            , { 0.101325e6, 300., { 55.31735, 7 }, {  77.74735, 7 } }
            , {   10e6    , 300., { 55.56148, 7 }, {  78.11269, 7 } }
            , { 1000e6    , 300., { 68.69265, 7 }, { 103.69632, 8 } }
            , {   10e6    , 650., {  2.24692, 6 }, {   1.26715, 6 } }
            , {  100e6    , 650., { 40.31090, 7 }, {  17.71733, 7 } }
            , {  500e6    , 650., { 52.58636, 7 }, {  26.62132, 7 } }
            , {   10e6    , 870., {  1.45275, 6 }, {   1.12721, 6 } }
            , {  100e6    , 870., { 20.98927, 7 }, {   4.98281, 6 } }
            , {  500e6    , 870., { 45.01376, 7 }, {  15.09746, 7 } }
        };
        for (auto const& row: table_4)
        {
                auto const
            density = r6_inverse::density_pt (row.pressure, row.temperature);
            INFO("p = ", row.pressure, ", T = ", row.temperature);
            CHECK(within_half_unit (
                  density / molar_mass / 1e3
                , row.molar_density.value
                , row.molar_density.digits
            ));
            CHECK(within_half_unit (
                  relative_permittivity_dt (density, row.temperature)
                , row.relative_permittivity.value
                , row.relative_permittivity.digits
            ));
        }
    }
    SUBCASE("Table 12 of Fernandez et al. (1997)")
    {
        // The values of the article behind R8-97 (J. Phys. Chem. Ref. Data
        // 26, 1125, Table 12): the molar density (mol/dm3), the dielectric
        // constant and its derivatives (deps/dp)_T (1/MPa), (deps/dT)_p
        // (1/K) and (d2eps/dT2)_p (1/K2) at (T, p) (K, MPa), within half a
        // unit of their last digit (measured: 0.98 half unit at worst). The
        // derivatives of the density they need are R6's.
            struct
        row_t
        {
                double
            temperature, pressure;
                printed_t
            molar_density, relative_permittivity
          , d_relative_permittivity_d_pressure_at_temperature
          , d_relative_permittivity_d_temperature_at_pressure
          , d2_relative_permittivity_d_temperature2_at_pressure;
        };
            row_t const
        table_12[] {
           { 270, 0.101325, { 55.4827, 6 }, { 89.1821, 6 }
            , { 0.0426805, 6 }, { -0.409375, 6 }, { 0.22655e-2, 5 } }
        ,  { 300, 0.101325, { 55.3174, 6 }, { 77.7474, 6 }
            , { 0.0371860, 6 }, { -0.355908, 6 }, { 0.15732e-2, 5 } }
        ,  { 300, 10.0, { 55.5615, 6 }, { 78.1127, 6 }
            , { 0.0366343, 6 }, { -0.357011, 6 }, { 0.16084e-2, 5 } }
        ,  { 300, 100.0, { 57.5729, 6 }, { 81.2159, 6 }
            , { 0.0325748, 6 }, { -0.367852, 6 }, { 0.19041e-2, 5 } }
        ,  { 300, 1000.0, { 68.6927, 6 }, { 103.696, 6 }
            , { 0.0212872, 6 }, { -0.481815, 6 }, { 0.35760e-2, 5 } }
        ,  { 350, 0.101325, { 54.0502, 6 }, { 61.7889, 6 }
            , { 0.0348273, 6 }, { -0.284834, 6 }, { 0.12805e-2, 5 } }
        ,  { 350, 10.0, { 54.2922, 6 }, { 62.1299, 6 }
            , { 0.0340834, 6 }, { -0.284884, 6 }, { 0.12933e-2, 5 } }
        ,  { 350, 100.0, { 56.2620, 6 }, { 64.9510, 6 }
            , { 0.0290383, 6 }, { -0.286956, 6 }, { 0.13909e-2, 5 } }
        ,  { 350, 1000.0, { 67.2951, 6 }, { 83.6084, 6 }
            , { 0.0168932, 6 }, { -0.334865, 6 }, { 0.21576e-2, 5 } }
        ,  { 400, 10.0, { 52.3122, 6 }, { 49.3850, 6 }
            , { 0.0350839, 6 }, { -0.227249, 6 }, { 0.10124e-2, 5 } }
        ,  { 400, 100.0, { 54.4995, 6 }, { 52.2009, 6 }
            , { 0.0282478, 6 }, { -0.225663, 6 }, { 0.10752e-2, 5 } }
        ,  { 400, 1000.0, { 65.9422, 6 }, { 69.1249, 6 }
            , { 0.0147872, 6 }, { -0.251380, 6 }, { 0.13147e-2, 5 } }
        ,  { 450, 10.0, { 49.7447, 6 }, { 39.1716, 6 }
            , { 0.0389336, 6 }, { -0.183607, 6 }, { 0.73430e-3, 5 } }
        ,  { 450, 100.0, { 52.3729, 6 }, { 42.1495, 6 }
            , { 0.0287410, 6 }, { -0.178549, 6 }, { 0.81662e-3, 5 } }
        ,  { 450, 1000.0, { 64.5983, 6 }, { 58.0200, 6 }
            , { 0.0134011, 6 }, { -0.195865, 6 }, { 0.94387e-3, 5 } }
        ,  { 500, 10.0, { 46.5175, 6 }, { 30.7941, 6 }
            , { 0.0476630, 6 }, { -0.153818, 6 }, { 0.45362e-3, 5 } }
        ,  { 500, 100.0, { 49.9140, 6 }, { 34.1490, 6 }
            , { 0.0304254, 6 }, { -0.143247, 6 }, { 0.60342e-3, 5 } }
        ,  { 500, 1000.0, { 63.2530, 6 }, { 49.3017, 6 }
            , { 0.0122648, 6 }, { -0.154787, 6 }, { 0.71269e-3, 5 } }
        ,  { 550, 10.0, { 42.2875, 6 }, { 23.5308, 6 }
            , { 0.0695410, 6 }, { -0.139993, 6 }, { 0.48765e-4, 5 } }
        ,  { 550, 100.0, { 47.1146, 6 }, { 27.6672, 6 }
            , { 0.0335966, 6 }, { -0.117403, 6 }, { 0.43823e-3, 5 } }
        ,  { 550, 1000.0, { 61.9090, 6 }, { 42.3775, 6 }
            , { 0.0112878, 6 }, { -0.123594, 6 }, { 0.54304e-3, 5 } }
        ,  { 600, 100.0, { 43.9346, 6 }, { 22.2903, 6 }
            , { 0.0387450, 6 }, { -0.0986724, 6 }, { 0.31810e-3, 5 } }
        ,  { 600, 1000.0, { 60.5715, 6 }, { 36.8195, 6 }
            , { 0.0104519, 6 }, { -0.0997915, 6 }, { 0.41510e-3, 5 } }
        ,  { 650, 100.0, { 40.3109, 6 }, { 17.7173, 6 }
            , { 0.0464881, 6 }, { -0.0848987, 6 }, { 0.23996e-3, 5 } }
        ,  { 650, 1000.0, { 59.2461, 6 }, { 32.3058, 6 }
            , { 0.00974377, 6 }, { -0.0815521, 6 }, { 0.31914e-3, 5 } }
        ,  { 700, 100.0, { 36.1790, 6 }, { 13.7544, 6 }
            , { 0.0571346, 6 }, { -0.0738557, 6 }, { 0.21178e-3, 5 } }
        ,  { 700, 1000.0, { 57.9372, 6 }, { 28.5951, 6 }
            , { 0.00914626, 6 }, { -0.0674716, 6 }, { 0.24759e-3, 5 } }
        ,  { 750, 100.0, { 31.5575, 6 }, { 10.3360, 6 }
            , { 0.0686834, 6 }, { -0.0625236, 6 }, { 0.25447e-3, 5 } }
        ,  { 750, 1000.0, { 56.6489, 6 }, { 25.5072, 6 }
            , { 0.00864069, 6 }, { -0.0564897, 6 }, { 0.19428e-3, 5 } }
        ,  { 800, 100.0, { 26.7676, 6 }, { 7.56225, 6 }
            , { 0.0734450, 6 }, { -0.0478270, 6 }, { 0.32280e-3, 5 } }
        ,  { 800, 1000.0, { 55.3842, 6 }, { 22.9077, 6 }
            , { 0.00820919, 6 }, { -0.0478210, 6 }, { 0.15437e-3, 5 } }
        ,  { 273.150, 0.101325, { 55.4998, 6 }, { 87.9035, 6 }
            , { 0.0418297, 6 }, { -0.402570, 6 }, { 0.20674e-2, 5 } }
        ,  { 273.150, 100.0, { 58.0218, 6 }, { 91.8380, 6 }
            , { 0.0371765, 6 }, { -0.426331, 6 }, { 0.26183e-2, 5 } }
        ,  { 298.144, 0.101325, { 55.3447, 6 }, { 78.4106, 6 }
            , { 0.0373966, 6 }, { -0.358840, 6 }, { 0.15870e-2, 5 } }
        ,  { 298.144, 50.0, { 56.5321, 6 }, { 80.2114, 6 }
            , { 0.0348736, 6 }, { -0.364953, 6 }, { 0.17668e-2, 5 } }
        ,  { 298.144, 200.0, { 59.5001, 6 }, { 85.0175, 6 }
            , { 0.0296950, 6 }, { -0.384517, 6 }, { 0.22195e-2, 5 } }
        ,  { 373.124, 0.101325, { 53.1975, 6 }, { 55.5333, 6 }
            , { 0.0350994, 6 }, { -0.256700, 6 }, { 0.11525e-2, 5 } }
        ,  { 373.124, 100.0, { 55.4962, 6 }, { 58.6727, 6 }
            , { 0.0284747, 6 }, { -0.256655, 6 }, { 0.12341e-2, 5 } }
        ,  { 473.110, 100.0, { 51.2774, 6 }, { 38.2317, 6 }
            , { 0.0293588, 6 }, { -0.160903, 6 }, { 0.71214e-3, 5 } }
        ,  { 673.102, 100.0, { 38.4676, 6 }, { 15.8180, 6 }
            , { 0.0510736, 6 }, { -0.0796130, 6 }, { 0.21952e-3, 5 } }
        ,  { 773.071, 100.0, { 29.3314, 6 }, { 8.96472, 6 }
            , { 0.0723386, 6 }, { -0.0562017, 6 }, { 0.29368e-3, 5 } }
        };
        for (auto const& row: table_12)
        {
                auto const
            pressure = row.pressure * 1e6;
                auto const&
            temperature = row.temperature;
                auto const
            density = r6_inverse::density_pt (pressure, temperature);
            INFO("T = ", temperature, ", p = ", pressure);
            CHECK(within_half_unit (
                  density / molar_mass / 1e3
                , row.molar_density.value
                , row.molar_density.digits
            ));
            CHECK(within_half_unit (
                  relative_permittivity_dt (density, temperature)
                , row.relative_permittivity.value
                , row.relative_permittivity.digits
            ));
            CHECK(within_half_unit (
                  d_relative_permittivity_d_pressure_at_temperature_dt (
                        density
                      , temperature
                  ) * 1e6
                , row.d_relative_permittivity_d_pressure_at_temperature.value
                , row.d_relative_permittivity_d_pressure_at_temperature.digits
            ));
            CHECK(within_half_unit (
                  d_relative_permittivity_d_temperature_at_pressure_dt (
                        density
                      , temperature
                  )
                , row.d_relative_permittivity_d_temperature_at_pressure.value
                , row.d_relative_permittivity_d_temperature_at_pressure.digits
            ));
            CHECK(within_half_unit (
                  d2_relative_permittivity_d_temperature2_at_pressure_dt (
                        density
                      , temperature
                  )
                , row.d2_relative_permittivity_d_temperature2_at_pressure.value
                , row.d2_relative_permittivity_d_temperature2_at_pressure.digits
            ));
        }
    }
    SUBCASE("Derivatives in density and temperature")
    {
        // Against central differences of accuracy 4, with steps of 1e-3
        // relative, at the states of Table 12 of Fernandez et al. (1997):
        // within 1e-7 relative (measured: 1.2e-8 at worst, at 270 K, near
        // the singularity of g at 228 K).
        for (auto const& [pressure, temperature]: {
              std::array { 0.101325e6, 270. }
            , std::array { 0.101325e6, 300. }
            , std::array { 1000e6, 300. }
            , std::array { 10e6, 400. }
            , std::array { 10e6, 550. }
            , std::array { 100e6, 650. }
            , std::array { 1000e6, 800. }
            , std::array { 0.101325e6, 273.15 }
            , std::array { 100e6, 773.071 }
        })
        {
                auto const
            density = r6_inverse::density_pt (pressure, temperature);
            // Central differences in density and in temperature.
                auto const
            d_density = [&] (auto const& function)
            {
                return central_finite_difference <0, 1, 4> (
                      function
                    , 1e-3 * density
                    , density
                    , temperature
                );
            };
                auto const
            d_temperature = [&] (auto const& function)
            {
                return central_finite_difference <1, 1, 4> (
                      function
                    , 1e-3 * temperature
                    , density
                    , temperature
                );
            };
            // The functions differentiated.
                auto const
            epsilon = relative_permittivity_dt <double, double>;
                auto const
            d_epsilon_d_density
                = d_relative_permittivity_d_density_at_temperature_dt <
                      double
                    , double
                  >;
                auto const
            d_epsilon_d_temperature
                = d_relative_permittivity_d_temperature_at_density_dt <
                      double
                    , double
                  >;
            INFO("p = ", pressure, ", T = ", temperature);
            CHECK(within_relative (
                  d_relative_permittivity_d_density_at_temperature_dt (
                        density
                      , temperature
                  )
                , d_density (epsilon)
                , 1e-7
            ));
            CHECK(within_relative (
                  d_relative_permittivity_d_temperature_at_density_dt (
                        density
                      , temperature
                  )
                , d_temperature (epsilon)
                , 1e-7
            ));
            CHECK(within_relative (
                  d2_relative_permittivity_d_density2_at_temperature_dt (
                        density
                      , temperature
                  )
                , d_density (d_epsilon_d_density)
                , 1e-7
            ));
            CHECK(within_relative (
                  d2_relative_permittivity_d_temperature2_at_density_dt (
                        density
                      , temperature
                  )
                , d_temperature (d_epsilon_d_temperature)
                , 1e-7
            ));
            CHECK(within_relative (
                  d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_dt (
                        density
                      , temperature
                  )
                , d_temperature (d_epsilon_d_density)
                , 1e-7
            ));
        }
    }
    SUBCASE("Arguments in temperature and density")
    {
        // The _td forms are the _dt forms with their arguments in the other
        // order; the derivatives of the density given as arguments differ,
        // so that exchanging them changes the results.
            auto const
        density = 600.;
            auto const
        temperature = 500.;
            auto const
        d_density_d_pressure_at_temperature = 2e-6;
            auto const
        d_density_d_temperature_at_pressure = -1.5;
            auto const
        d_density_d_temperature_at_pressure_d_temperature_at_density = -3e-3;
            auto const
        d_density_d_temperature_at_pressure_d_density_at_temperature = 4e-3;
        CHECK(
               relative_permittivity_td (temperature, density)
            == relative_permittivity_dt (density, temperature)
        );
        CHECK(
               d_relative_permittivity_d_density_at_temperature_td (
                     temperature
                   , density
               )
            == d_relative_permittivity_d_density_at_temperature_dt (
                     density
                   , temperature
               )
        );
        CHECK(
               d2_relative_permittivity_d_density2_at_temperature_td (
                     temperature
                   , density
               )
            == d2_relative_permittivity_d_density2_at_temperature_dt (
                     density
                   , temperature
               )
        );
        CHECK(
               d_relative_permittivity_d_temperature_at_density_td (
                     temperature
                   , density
               )
            == d_relative_permittivity_d_temperature_at_density_dt (
                     density
                   , temperature
               )
        );
        CHECK(
               d2_relative_permittivity_d_temperature2_at_density_td (
                     temperature
                   , density
               )
            == d2_relative_permittivity_d_temperature2_at_density_dt (
                     density
                   , temperature
               )
        );
        CHECK(
               d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_td (
                     temperature
                   , density
               )
            == d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_dt (
                     density
                   , temperature
               )
        );
        CHECK(
               d_relative_permittivity_d_pressure_at_temperature_td (
                     temperature
                   , density
                   , d_density_d_pressure_at_temperature
               )
            == d_relative_permittivity_d_pressure_at_temperature_dt (
                     density
                   , temperature
                   , d_density_d_pressure_at_temperature
               )
        );
        CHECK(
               d_relative_permittivity_d_temperature_at_pressure_td (
                     temperature
                   , density
                   , d_density_d_temperature_at_pressure
               )
            == d_relative_permittivity_d_temperature_at_pressure_dt (
                     density
                   , temperature
                   , d_density_d_temperature_at_pressure
               )
        );
        CHECK(
               d2_relative_permittivity_d_temperature2_at_pressure_td (
                     temperature
                   , density
                   , d_density_d_temperature_at_pressure
                   , d_density_d_temperature_at_pressure_d_temperature_at_density
                   , d_density_d_temperature_at_pressure_d_density_at_temperature
               )
            == d2_relative_permittivity_d_temperature2_at_pressure_dt (
                     density
                   , temperature
                   , d_density_d_temperature_at_pressure
                   , d_density_d_temperature_at_pressure_d_temperature_at_density
                   , d_density_d_temperature_at_pressure_d_density_at_temperature
               )
        );
        CHECK(
               d_relative_permittivity_d_pressure_at_temperature_td (
                     temperature
                   , density
               )
            == d_relative_permittivity_d_pressure_at_temperature_dt (
                     density
                   , temperature
               )
        );
        CHECK(
               d_relative_permittivity_d_temperature_at_pressure_td (
                     temperature
                   , density
               )
            == d_relative_permittivity_d_temperature_at_pressure_dt (
                     density
                   , temperature
               )
        );
        CHECK(
               d2_relative_permittivity_d_temperature2_at_pressure_td (
                     temperature
                   , density
               )
            == d2_relative_permittivity_d_temperature2_at_pressure_dt (
                     density
                   , temperature
               )
        );
    }
}
