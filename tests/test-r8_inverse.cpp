#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <calculisto/iapws/r8_inverse.hpp>
    using namespace calculisto::thermodynamics::iapws::r8_inverse;

TEST_CASE("r8_inverse.hpp")
{
    // The dielectric constant of the values for program verification of
    // R8-97, at (p, T), within half a unit of its last digit (measured: 0.97
    // half unit at worst).
        struct
    row_t
    {
            double
        pressure, temperature;
            printed_t
        relative_permittivity;
    };
        row_t const
    table_4[] {
          { 0.101325e6, 240., { 104.34982, 5e-6 } }
        , { 0.101325e6, 300., {  77.74735, 5e-6 } }
        , {   10e6    , 300., {  78.11269, 5e-6 } }
        , { 1000e6    , 300., { 103.69632, 5e-6 } }
        , {   10e6    , 650., {   1.26715, 5e-6 } }
        , {  100e6    , 650., {  17.71733, 5e-6 } }
        , {  500e6    , 650., {  26.62132, 5e-6 } }
        , {   10e6    , 870., {   1.12721, 5e-6 } }
        , {  100e6    , 870., {   4.98281, 5e-6 } }
        , {  500e6    , 870., {  15.09746, 5e-6 } }
    };
    for (auto const& row: table_4)
    {
        INFO ("p = ", row.pressure, ", T = ", row.temperature);
        CHECK (
               relative_permittivity_pt (row.pressure, row.temperature)
            == within_half_unit (row.relative_permittivity)
        );
        CHECK (
               relative_permittivity_tp (row.temperature, row.pressure)
            == within_half_unit (row.relative_permittivity)
        );
    }
}
