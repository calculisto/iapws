#include <doctest/doctest.h>
#include "test_tools.hpp"
    using doctest::Approx;
#include <utility>
#include <calculisto/iapws/g12_inverse.hpp>
    using namespace calculisto::thermodynamics::iapws::g12_inverse;

TEST_CASE("g12.hpp")
{
    CHECK(pressure_td                      ( 273.15 , 999.84229144720587 ) == Approx {  0.101325e6    }.scale (fabs ( 0.101325e6   )));
    CHECK(pressure_td                      ( 235.15 , 968.09998689675638 ) == Approx {  0.101325e6    }.scale (fabs ( 0.101325e6   )));
    CHECK(pressure_td                      ( 250.   , 1090.45677) == Approx {  200e6         }.scale (fabs ( 200e6        )));
    CHECK(pressure_td                      ( 200.   , 1185.02800) == Approx {  400e6         }.scale (fabs ( 400e6        )));
    CHECK(pressure_td                      ( 250.   , 1151.71517) == Approx {  400e6         }.scale (fabs ( 400e6        )));
    CHECK(isobaric_cubic_expansion_coefficient_td ( 273.15 , 999.84229144720587 ) == Approx {  -0.683042e-4  }.scale (fabs ( -0.683042e-4 )));
    CHECK(isobaric_cubic_expansion_coefficient_td ( 235.15 , 968.09998689675638 ) == Approx {  -29.63381e-4  }.scale (fabs ( -29.63381e-4 )));
    CHECK(isobaric_cubic_expansion_coefficient_td ( 250.   , 1090.45677) == Approx {  3.267768e-4   }.scale (fabs ( 3.267768e-4  )));
    CHECK(isobaric_cubic_expansion_coefficient_td ( 200.   , 1185.02800) == Approx {  6.716009e-4   }.scale (fabs ( 6.716009e-4  )));
    CHECK(isobaric_cubic_expansion_coefficient_td ( 250.   , 1151.71517) == Approx {  4.929927e-4   }.scale (fabs ( 4.929927e-4  )));
    CHECK(isothermal_compressibility_td    ( 273.15 , 999.84229144720587 ) == Approx {  5.088499e-10  }.scale (fabs ( 5.088499e-10 )));
    CHECK(isothermal_compressibility_td    ( 235.15 , 968.09998689675638 ) == Approx {  11.580785e-10 }.scale (fabs ( 11.580785e-10)));
    CHECK(isothermal_compressibility_td    ( 250.   , 1090.45677) == Approx {  3.361311e-10  }.scale (fabs ( 3.361311e-10 )));
    CHECK(isothermal_compressibility_td    ( 200.   , 1185.02800) == Approx {  2.567237e-10  }.scale (fabs ( 2.567237e-10 )));
    CHECK(isothermal_compressibility_td    ( 250.   , 1151.71517) == Approx {  2.277029e-10  }.scale (fabs ( 2.277029e-10 )));
    CHECK(massic_isobaric_heat_capacity_td ( 273.15 , 999.84229144720587 ) == Approx {  4218.3002     }.scale (fabs ( 4218.3002    )));
    CHECK(massic_isobaric_heat_capacity_td ( 235.15 , 968.09998689675638 ) == Approx {  5997.5632     }.scale (fabs ( 5997.5632    )));
    CHECK(massic_isobaric_heat_capacity_td ( 250.   , 1090.45677) == Approx {  3708.3902     }.scale (fabs ( 3708.3902    )));
    CHECK(massic_isobaric_heat_capacity_td ( 200.   , 1185.02800) == Approx {  3338.5250     }.scale (fabs ( 3338.5250    )));
    CHECK(massic_isobaric_heat_capacity_td ( 250.   , 1151.71517) == Approx {  3757.2144     }.scale (fabs ( 3757.2144    )));
    CHECK(speed_of_sound_td                ( 273.15 , 999.84229144720587 ) == Approx {  1402.3886     }.scale (fabs ( 1402.3886    )));
    CHECK(speed_of_sound_td                ( 235.15 , 968.09998689675638 ) == Approx {  1134.5855     }.scale (fabs ( 1134.5855    )));
    CHECK(speed_of_sound_td                ( 250.   , 1090.45677) == Approx {  1668.2020     }.scale (fabs ( 1668.2020    )));
    CHECK(speed_of_sound_td                ( 200.   , 1185.02800) == Approx {  1899.3294     }.scale (fabs ( 1899.3294    )));
    CHECK(speed_of_sound_td                ( 250.   , 1151.71517) == Approx {  2015.8782     }.scale (fabs ( 2015.8782    )));

    CHECK(pressure_dt                      ( 999.84229144720587  , 273.15 ) == Approx {  0.101325e6    }.scale (fabs ( 0.101325e6   )));
    CHECK(pressure_dt                      ( 968.09998689675638  , 235.15 ) == Approx {  0.101325e6    }.scale (fabs ( 0.101325e6   )));
    CHECK(pressure_dt                      ( 1090.45677 , 250.   ) == Approx {  200e6         }.scale (fabs ( 200e6        )));
    CHECK(pressure_dt                      ( 1185.02800 , 200.   ) == Approx {  400e6         }.scale (fabs ( 400e6        )));
    CHECK(pressure_dt                      ( 1151.71517 , 250.   ) == Approx {  400e6         }.scale (fabs ( 400e6        )));
    CHECK(isobaric_cubic_expansion_coefficient_dt ( 999.84229144720587  , 273.15 ) == Approx {  -0.683042e-4  }.scale (fabs ( -0.683042e-4 )));
    CHECK(isobaric_cubic_expansion_coefficient_dt ( 968.09998689675638  , 235.15 ) == Approx {  -29.63381e-4  }.scale (fabs ( -29.63381e-4 )));
    CHECK(isobaric_cubic_expansion_coefficient_dt ( 1090.45677 , 250.   ) == Approx {  3.267768e-4   }.scale (fabs ( 3.267768e-4  )));
    CHECK(isobaric_cubic_expansion_coefficient_dt ( 1185.02800 , 200.   ) == Approx {  6.716009e-4   }.scale (fabs ( 6.716009e-4  )));
    CHECK(isobaric_cubic_expansion_coefficient_dt ( 1151.71517 , 250.   ) == Approx {  4.929927e-4   }.scale (fabs ( 4.929927e-4  )));
    CHECK(isothermal_compressibility_dt    ( 999.84229144720587  , 273.15 ) == Approx {  5.088499e-10  }.scale (fabs ( 5.088499e-10 )));
    CHECK(isothermal_compressibility_dt    ( 968.09998689675638  , 235.15 ) == Approx {  11.580785e-10 }.scale (fabs ( 11.580785e-10)));
    CHECK(isothermal_compressibility_dt    ( 1090.45677 , 250.   ) == Approx {  3.361311e-10  }.scale (fabs ( 3.361311e-10 )));
    CHECK(isothermal_compressibility_dt    ( 1185.02800 , 200.   ) == Approx {  2.567237e-10  }.scale (fabs ( 2.567237e-10 )));
    CHECK(isothermal_compressibility_dt    ( 1151.71517 , 250.   ) == Approx {  2.277029e-10  }.scale (fabs ( 2.277029e-10 )));
    CHECK(massic_isobaric_heat_capacity_dt ( 999.84229144720587  , 273.15 ) == Approx {  4218.3002     }.scale (fabs ( 4218.3002    )));
    CHECK(massic_isobaric_heat_capacity_dt ( 968.09998689675638  , 235.15 ) == Approx {  5997.5632     }.scale (fabs ( 5997.5632    )));
    CHECK(massic_isobaric_heat_capacity_dt ( 1090.45677 , 250.   ) == Approx {  3708.3902     }.scale (fabs ( 3708.3902    )));
    CHECK(massic_isobaric_heat_capacity_dt ( 1185.02800 , 200.   ) == Approx {  3338.5250     }.scale (fabs ( 3338.5250    )));
    CHECK(massic_isobaric_heat_capacity_dt ( 1151.71517 , 250.   ) == Approx {  3757.2144     }.scale (fabs ( 3757.2144    )));
    CHECK(speed_of_sound_dt                ( 999.84229144720587  , 273.15 ) == Approx {  1402.3886     }.scale (fabs ( 1402.3886    )));
    CHECK(speed_of_sound_dt                ( 968.09998689675638  , 235.15 ) == Approx {  1134.5855     }.scale (fabs ( 1134.5855    )));
    CHECK(speed_of_sound_dt                ( 1090.45677 , 250.   ) == Approx {  1668.2020     }.scale (fabs ( 1668.2020    )));
    CHECK(speed_of_sound_dt                ( 1185.02800 , 200.   ) == Approx {  1899.3294     }.scale (fabs ( 1899.3294    )));
    CHECK(speed_of_sound_dt                ( 1151.71517 , 250.   ) == Approx {  2015.8782     }.scale (fabs ( 2015.8782    )));

    // The inversion is as accurate as the rounding allows: the massic volume
    // at the pressure found gives back the massic volume (within 6.2e-16
    // relative, measured on 1569 points over 200-300 K, 0.1-400 MPa).
    for (auto const [temperature, pressure]: {
          std::pair { 200., 200e6 }
        , std::pair { 200., 400e6 }
        , std::pair { 225., 100e6 }
        , std::pair { 250., 0.1e6 }
        , std::pair { 250., 400e6 }
        , std::pair { 275., 200e6 }
        , std::pair { 300., 0.1e6 }
        , std::pair { 300., 400e6 }
    })
    {
        INFO ("T = ", temperature, ", P = ", pressure);
            namespace
        g12 = calculisto::thermodynamics::iapws::g12;
            const auto
        massic_volume = g12::massic_volume_tp (temperature, pressure);
            const auto
        found = pressure_vt (massic_volume, temperature);
        CHECK (
               g12::massic_volume_tp (temperature, found)
            == relative_approx (massic_volume, 1e-14)
        );
    }

    // Each function in (T, v) gives the value of the function in (v, T), bit
    // for bit.
    for (auto const [temperature, pressure]: {
          std::pair { 273.15, 0.101325e6 }
        , std::pair { 200., 400e6 }
    })
    {
        INFO ("T = ", temperature, ", P = ", pressure);
            namespace
        g12 = calculisto::thermodynamics::iapws::g12;
            auto const
        massic_volume = g12::massic_volume_tp (temperature, pressure);
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                  \
        CHECK (                                                              \
               NAME##_tv (temperature, massic_volume)                        \
            == NAME##_vt (massic_volume, temperature)                        \
        );
        CALCULISTO_IAPWS_TEST_FUNCTION(pressure)
        CALCULISTO_IAPWS_TEST_FUNCTION(massic_entropy)
        CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_compressibility)
        CALCULISTO_IAPWS_TEST_FUNCTION(isobaric_cubic_expansion_coefficient)
        CALCULISTO_IAPWS_TEST_FUNCTION(massic_isobaric_heat_capacity)
        CALCULISTO_IAPWS_TEST_FUNCTION(massic_isochoric_heat_capacity)
        CALCULISTO_IAPWS_TEST_FUNCTION(speed_of_sound)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
    }
}
