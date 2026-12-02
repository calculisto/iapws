#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <array>
#include <cmath>
#include <calculisto/finite_difference/finite_difference.hpp>
#include <calculisto/iapws/r8.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
    using namespace calculisto::thermodynamics::iapws;
    using namespace calculisto::thermodynamics::iapws::r8;
    using namespace calculisto::thermodynamics::iapws::r6;
    using calculisto::finite_difference::central_finite_difference;

// R8's derivatives at constant pressure at (rho, T), from R6's derivatives
// of the density.
    auto
d_relative_permittivity_d_pressure_at_temperature (
      double density
    , double temperature
){
    return d_relative_permittivity_d_pressure_at_temperature_dt (
          density
        , temperature
        , 1 / d_pressure_d_density_at_temperature_dt (density, temperature)
    );
}
    auto
d_relative_permittivity_d_temperature_at_pressure (
      double density
    , double temperature
){
    return d_relative_permittivity_d_temperature_at_pressure_dt (
          density
        , temperature
        , d_density_d_temperature_at_pressure_dt (density, temperature)
    );
}
    auto
d2_relative_permittivity_d_temperature2_at_pressure (
      double density
    , double temperature
){
    return d2_relative_permittivity_d_temperature2_at_pressure_dt (
          density
        , temperature
        , d_density_d_temperature_at_pressure_dt (density, temperature)
        , d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
              density
            , temperature
          )
        , d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
              density
            , temperature
          )
    );
}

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
              { 0.101325e6, 240., { 54.33701, 5e-6 }, { 104.34982, 5e-6 } }
            , { 0.101325e6, 300., { 55.31735, 5e-6 }, {  77.74735, 5e-6 } }
            , {   10e6    , 300., { 55.56148, 5e-6 }, {  78.11269, 5e-6 } }
            , { 1000e6    , 300., { 68.69265, 5e-6 }, { 103.69632, 5e-6 } }
            , {   10e6    , 650., {  2.24692, 5e-6 }, {   1.26715, 5e-6 } }
            , {  100e6    , 650., { 40.31090, 5e-6 }, {  17.71733, 5e-6 } }
            , {  500e6    , 650., { 52.58636, 5e-6 }, {  26.62132, 5e-6 } }
            , {   10e6    , 870., {  1.45275, 5e-6 }, {   1.12721, 5e-6 } }
            , {  100e6    , 870., { 20.98927, 5e-6 }, {   4.98281, 5e-6 } }
            , {  500e6    , 870., { 45.01376, 5e-6 }, {  15.09746, 5e-6 } }
        };
        for (auto const& row: table_4)
        {
                auto const
            density = r6_inverse::density_pt (row.pressure, row.temperature);
            INFO ("p = ", row.pressure, ", T = ", row.temperature);
            CHECK (
                   density / molar_mass / 1e3
                == within_half_unit (row.molar_density)
            );
            CHECK (
                   relative_permittivity_dt (density, row.temperature)
                == within_half_unit (row.relative_permittivity)
            );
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
           { 270, 0.101325, { 55.4827, 5e-5 }, { 89.1821, 5e-5 }
            , { 0.0426805, 5e-8 }, { -0.409375, 5e-7 }, { 0.22655e-2, 5e-8 } }
        ,  { 300, 0.101325, { 55.3174, 5e-5 }, { 77.7474, 5e-5 }
            , { 0.0371860, 5e-8 }, { -0.355908, 5e-7 }, { 0.15732e-2, 5e-8 } }
        ,  { 300, 10.0, { 55.5615, 5e-5 }, { 78.1127, 5e-5 }
            , { 0.0366343, 5e-8 }, { -0.357011, 5e-7 }, { 0.16084e-2, 5e-8 } }
        ,  { 300, 100.0, { 57.5729, 5e-5 }, { 81.2159, 5e-5 }
            , { 0.0325748, 5e-8 }, { -0.367852, 5e-7 }, { 0.19041e-2, 5e-8 } }
        ,  { 300, 1000.0, { 68.6927, 5e-5 }, { 103.696, 5e-4 }
            , { 0.0212872, 5e-8 }, { -0.481815, 5e-7 }, { 0.35760e-2, 5e-8 } }
        ,  { 350, 0.101325, { 54.0502, 5e-5 }, { 61.7889, 5e-5 }
            , { 0.0348273, 5e-8 }, { -0.284834, 5e-7 }, { 0.12805e-2, 5e-8 } }
        ,  { 350, 10.0, { 54.2922, 5e-5 }, { 62.1299, 5e-5 }
            , { 0.0340834, 5e-8 }, { -0.284884, 5e-7 }, { 0.12933e-2, 5e-8 } }
        ,  { 350, 100.0, { 56.2620, 5e-5 }, { 64.9510, 5e-5 }
            , { 0.0290383, 5e-8 }, { -0.286956, 5e-7 }, { 0.13909e-2, 5e-8 } }
        ,  { 350, 1000.0, { 67.2951, 5e-5 }, { 83.6084, 5e-5 }
            , { 0.0168932, 5e-8 }, { -0.334865, 5e-7 }, { 0.21576e-2, 5e-8 } }
        ,  { 400, 10.0, { 52.3122, 5e-5 }, { 49.3850, 5e-5 }
            , { 0.0350839, 5e-8 }, { -0.227249, 5e-7 }, { 0.10124e-2, 5e-8 } }
        ,  { 400, 100.0, { 54.4995, 5e-5 }, { 52.2009, 5e-5 }
            , { 0.0282478, 5e-8 }, { -0.225663, 5e-7 }, { 0.10752e-2, 5e-8 } }
        ,  { 400, 1000.0, { 65.9422, 5e-5 }, { 69.1249, 5e-5 }
            , { 0.0147872, 5e-8 }, { -0.251380, 5e-7 }, { 0.13147e-2, 5e-8 } }
        ,  { 450, 10.0, { 49.7447, 5e-5 }, { 39.1716, 5e-5 }
            , { 0.0389336, 5e-8 }, { -0.183607, 5e-7 }, { 0.73430e-3, 5e-9 } }
        ,  { 450, 100.0, { 52.3729, 5e-5 }, { 42.1495, 5e-5 }
            , { 0.0287410, 5e-8 }, { -0.178549, 5e-7 }, { 0.81662e-3, 5e-9 } }
        ,  { 450, 1000.0, { 64.5983, 5e-5 }, { 58.0200, 5e-5 }
            , { 0.0134011, 5e-8 }, { -0.195865, 5e-7 }, { 0.94387e-3, 5e-9 } }
        ,  { 500, 10.0, { 46.5175, 5e-5 }, { 30.7941, 5e-5 }
            , { 0.0476630, 5e-8 }, { -0.153818, 5e-7 }, { 0.45362e-3, 5e-9 } }
        ,  { 500, 100.0, { 49.9140, 5e-5 }, { 34.1490, 5e-5 }
            , { 0.0304254, 5e-8 }, { -0.143247, 5e-7 }, { 0.60342e-3, 5e-9 } }
        ,  { 500, 1000.0, { 63.2530, 5e-5 }, { 49.3017, 5e-5 }
            , { 0.0122648, 5e-8 }, { -0.154787, 5e-7 }, { 0.71269e-3, 5e-9 } }
        ,  { 550, 10.0, { 42.2875, 5e-5 }, { 23.5308, 5e-5 }
            , { 0.0695410, 5e-8 }, { -0.139993, 5e-7 }, { 0.48765e-4, 5e-10 } }
        ,  { 550, 100.0, { 47.1146, 5e-5 }, { 27.6672, 5e-5 }
            , { 0.0335966, 5e-8 }, { -0.117403, 5e-7 }, { 0.43823e-3, 5e-9 } }
        ,  { 550, 1000.0, { 61.9090, 5e-5 }, { 42.3775, 5e-5 }
            , { 0.0112878, 5e-8 }, { -0.123594, 5e-7 }, { 0.54304e-3, 5e-9 } }
        ,  { 600, 100.0, { 43.9346, 5e-5 }, { 22.2903, 5e-5 }
            , { 0.0387450, 5e-8 }, { -0.0986724, 5e-8 }, { 0.31810e-3, 5e-9 } }
        ,  { 600, 1000.0, { 60.5715, 5e-5 }, { 36.8195, 5e-5 }
            , { 0.0104519, 5e-8 }, { -0.0997915, 5e-8 }, { 0.41510e-3, 5e-9 } }
        ,  { 650, 100.0, { 40.3109, 5e-5 }, { 17.7173, 5e-5 }
            , { 0.0464881, 5e-8 }, { -0.0848987, 5e-8 }, { 0.23996e-3, 5e-9 } }
        ,  { 650, 1000.0, { 59.2461, 5e-5 }, { 32.3058, 5e-5 }
            , { 0.00974377, 5e-9 }, { -0.0815521, 5e-8 }, { 0.31914e-3, 5e-9 } }
        ,  { 700, 100.0, { 36.1790, 5e-5 }, { 13.7544, 5e-5 }
            , { 0.0571346, 5e-8 }, { -0.0738557, 5e-8 }, { 0.21178e-3, 5e-9 } }
        ,  { 700, 1000.0, { 57.9372, 5e-5 }, { 28.5951, 5e-5 }
            , { 0.00914626, 5e-9 }, { -0.0674716, 5e-8 }, { 0.24759e-3, 5e-9 } }
        ,  { 750, 100.0, { 31.5575, 5e-5 }, { 10.3360, 5e-5 }
            , { 0.0686834, 5e-8 }, { -0.0625236, 5e-8 }, { 0.25447e-3, 5e-9 } }
        ,  { 750, 1000.0, { 56.6489, 5e-5 }, { 25.5072, 5e-5 }
            , { 0.00864069, 5e-9 }, { -0.0564897, 5e-8 }, { 0.19428e-3, 5e-9 } }
        ,  { 800, 100.0, { 26.7676, 5e-5 }, { 7.56225, 5e-6 }
            , { 0.0734450, 5e-8 }, { -0.0478270, 5e-8 }, { 0.32280e-3, 5e-9 } }
        ,  { 800, 1000.0, { 55.3842, 5e-5 }, { 22.9077, 5e-5 }
            , { 0.00820919, 5e-9 }, { -0.0478210, 5e-8 }, { 0.15437e-3, 5e-9 } }
        ,  { 273.150, 0.101325, { 55.4998, 5e-5 }, { 87.9035, 5e-5 }
            , { 0.0418297, 5e-8 }, { -0.402570, 5e-7 }, { 0.20674e-2, 5e-8 } }
        ,  { 273.150, 100.0, { 58.0218, 5e-5 }, { 91.8380, 5e-5 }
            , { 0.0371765, 5e-8 }, { -0.426331, 5e-7 }, { 0.26183e-2, 5e-8 } }
        ,  { 298.144, 0.101325, { 55.3447, 5e-5 }, { 78.4106, 5e-5 }
            , { 0.0373966, 5e-8 }, { -0.358840, 5e-7 }, { 0.15870e-2, 5e-8 } }
        ,  { 298.144, 50.0, { 56.5321, 5e-5 }, { 80.2114, 5e-5 }
            , { 0.0348736, 5e-8 }, { -0.364953, 5e-7 }, { 0.17668e-2, 5e-8 } }
        ,  { 298.144, 200.0, { 59.5001, 5e-5 }, { 85.0175, 5e-5 }
            , { 0.0296950, 5e-8 }, { -0.384517, 5e-7 }, { 0.22195e-2, 5e-8 } }
        ,  { 373.124, 0.101325, { 53.1975, 5e-5 }, { 55.5333, 5e-5 }
            , { 0.0350994, 5e-8 }, { -0.256700, 5e-7 }, { 0.11525e-2, 5e-8 } }
        ,  { 373.124, 100.0, { 55.4962, 5e-5 }, { 58.6727, 5e-5 }
            , { 0.0284747, 5e-8 }, { -0.256655, 5e-7 }, { 0.12341e-2, 5e-8 } }
        ,  { 473.110, 100.0, { 51.2774, 5e-5 }, { 38.2317, 5e-5 }
            , { 0.0293588, 5e-8 }, { -0.160903, 5e-7 }, { 0.71214e-3, 5e-9 } }
        ,  { 673.102, 100.0, { 38.4676, 5e-5 }, { 15.8180, 5e-5 }
            , { 0.0510736, 5e-8 }, { -0.0796130, 5e-8 }, { 0.21952e-3, 5e-9 } }
        ,  { 773.071, 100.0, { 29.3314, 5e-5 }, { 8.96472, 5e-6 }
            , { 0.0723386, 5e-8 }, { -0.0562017, 5e-8 }, { 0.29368e-3, 5e-9 } }
        };
        for (auto const& row: table_12)
        {
                auto const
            pressure = row.pressure * 1e6;
                auto const&
            temperature = row.temperature;
                auto const
            density = r6_inverse::density_pt (pressure, temperature);
            INFO ("T = ", temperature, ", p = ", pressure);
            CHECK (
                   density / molar_mass / 1e3
                == within_half_unit (row.molar_density)
            );
            CHECK (
                   relative_permittivity_dt (density, temperature)
                == within_half_unit (row.relative_permittivity)
            );
            CHECK (
                   d_relative_permittivity_d_pressure_at_temperature (
                         density
                       , temperature
                   ) * 1e6
                == within_half_unit (
                       row.d_relative_permittivity_d_pressure_at_temperature
                   )
            );
            CHECK (
                   d_relative_permittivity_d_temperature_at_pressure (
                         density
                       , temperature
                   )
                == within_half_unit (
                       row.d_relative_permittivity_d_temperature_at_pressure
                   )
            );
            CHECK (
                   d2_relative_permittivity_d_temperature2_at_pressure (
                         density
                       , temperature
                   )
                == within_half_unit (
                       row.d2_relative_permittivity_d_temperature2_at_pressure
                   )
            );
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
            INFO ("p = ", pressure, ", T = ", temperature);
            CHECK (
                   d_relative_permittivity_d_density_at_temperature_dt (
                         density
                       , temperature
                   )
                == relative_approx (
                         d_density (epsilon)
                       , 1e-7
                   )
            );
            CHECK (
                   d_relative_permittivity_d_temperature_at_density_dt (
                         density
                       , temperature
                   )
                == relative_approx (
                         d_temperature (epsilon)
                       , 1e-7
                   )
            );
            CHECK (
                   d2_relative_permittivity_d_density2_at_temperature_dt (
                         density
                       , temperature
                   )
                == relative_approx (
                         d_density (d_epsilon_d_density)
                       , 1e-7
                   )
            );
            CHECK (
                   d2_relative_permittivity_d_temperature2_at_density_dt (
                         density
                       , temperature
                   )
                == relative_approx (
                         d_temperature (d_epsilon_d_temperature)
                       , 1e-7
                   )
            );
            CHECK (
                   d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_dt (
                         density
                       , temperature
                   )
                == relative_approx (
                         d_temperature (d_epsilon_d_density)
                       , 1e-7
                   )
            );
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
        CHECK (
               relative_permittivity_td (temperature, density)
            == relative_permittivity_dt (density, temperature)
        );
        CHECK (
               d_relative_permittivity_d_density_at_temperature_td (
                     temperature
                   , density
               )
            == d_relative_permittivity_d_density_at_temperature_dt (
                     density
                   , temperature
               )
        );
        CHECK (
               d2_relative_permittivity_d_density2_at_temperature_td (
                     temperature
                   , density
               )
            == d2_relative_permittivity_d_density2_at_temperature_dt (
                     density
                   , temperature
               )
        );
        CHECK (
               d_relative_permittivity_d_temperature_at_density_td (
                     temperature
                   , density
               )
            == d_relative_permittivity_d_temperature_at_density_dt (
                     density
                   , temperature
               )
        );
        CHECK (
               d2_relative_permittivity_d_temperature2_at_density_td (
                     temperature
                   , density
               )
            == d2_relative_permittivity_d_temperature2_at_density_dt (
                     density
                   , temperature
               )
        );
        CHECK (
               d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_td (
                     temperature
                   , density
               )
            == d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_dt (
                     density
                   , temperature
               )
        );
        CHECK (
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
        CHECK (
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
        CHECK (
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
    }
}
