#include <doctest/doctest.h>
#include "test_tools.hpp"
    using doctest::Approx;
#include <cmath>
#include <limits>
#include <type_traits>
#include <utility>
#include <calculisto/iapws/g12_inverse.hpp>
    using namespace calculisto::thermodynamics::iapws::g12_inverse;

// The common interface of the functions that find roots: after their
// arguments, a guess, the options and the info, each of which may be omitted,
// in that order (detail/root_finding.hpp).
    namespace
g12_optional_arguments_test
{
        namespace
    iapws = calculisto::thermodynamics::iapws;
        namespace
    root_finding = calculisto::root_finding;
        using
    d = double;
        using
    ld = long double;
        using
    options_t = root_finding::newton_options_t <double, double, double>;
        using
    info_e = decltype (iapws::info::evaluations);

        template <class... Arguments>
        concept
    temperature_accepts = requires (Arguments const&... arguments)
    {
        homogeneous_ice_nucleation_temperature_p (arguments...);
    };
static_assert (temperature_accepts <d>);
static_assert (temperature_accepts <d, d>);
static_assert (temperature_accepts <d, options_t>);
static_assert (temperature_accepts <d, info_e>);
static_assert (temperature_accepts <d, d, options_t>);
static_assert (temperature_accepts <d, d, info_e>);
static_assert (temperature_accepts <d, options_t, info_e>);
static_assert (temperature_accepts <d, d, options_t, info_e>);
static_assert (not temperature_accepts <d, info_e, d>);
static_assert (not temperature_accepts <d, options_t, d>);
static_assert (not temperature_accepts <d, info_e, options_t>);
static_assert (not temperature_accepts <d, d, d>);
static_assert (not temperature_accepts <d, int>);
static_assert (not temperature_accepts <d, d, options_t, info_e, info_e>);
static_assert (std::is_same_v <
      decltype (homogeneous_ice_nucleation_temperature_p (d {}))
    , d
>);
static_assert (std::is_same_v <
      decltype (homogeneous_ice_nucleation_temperature_p (ld {}))
    , ld
>);
static_assert (std::is_same_v <
      decltype (homogeneous_ice_nucleation_temperature_p (0))
    , d
>);
} // namespace g12_optional_arguments_test

TEST_CASE("g12_inverse.hpp: homogeneous ice nucleation temperature")
{
        namespace
    iapws = calculisto::thermodynamics::iapws;
        namespace
    g12 = iapws::g12;
        auto const
    intersection
        = g12::detail::homogeneous_ice_nucleation_intersection_pressure;
    SUBCASE("Round trip")
    {
        // Below the intersection, the temperature found at the pressure of
        // Eq. (18) at a temperature is that temperature, within 2 epsilons,
        // in double and in long double, in at most 6 evaluations (measured:
        // 1.33 and 1.39 epsilons, and 6 evaluations, on 20001 temperatures
        // from 181.5 K to 235.15 K).
            auto const
        check = [] <class T> (std::type_identity <T>)
        {
            for (auto temperature: { 181.5, 190., 200., 220., 230., 235.15 })
            {
                    auto const
                t = T (temperature);
                    auto const
                [found, found_info] = homogeneous_ice_nucleation_temperature_p (
                      g12::detail::homogeneous_ice_nucleation_pressure_t (t)
                    , iapws::info::evaluations
                );
                    using std::abs;
                    auto const
                error = abs (found - t) / t;
                INFO ("T = ", temperature, ", sizeof (T) = ", sizeof (T));
                INFO ("error = ", static_cast <double> (error));
                CHECK (error <= 2 * std::numeric_limits <T>::epsilon ());
                CHECK (found_info.evaluation_count <= 6);
            }
        };
        check (std::type_identity <double> {});
        check (std::type_identity <long double> {});
    }
    SUBCASE("Above the intersection")
    {
        // Above the intersection, the temperature is that of Eq. (19), bit
        // for bit, without evaluation.
        for (auto pressure: {
              std::nextafter (intersection, 2 * intersection)
            , 300e6
            , 1500e6
        })
        {
            INFO ("p = ", pressure);
                auto const
            expected = g12::detail::homogeneous_ice_nucleation_temperature_p (
                pressure
            );
            CHECK (
                   homogeneous_ice_nucleation_temperature_p (pressure)
                == expected
            );
                auto const
            [found, found_info] = homogeneous_ice_nucleation_temperature_p (
                  pressure
                , iapws::info::evaluations
            );
            CHECK (found == expected);
            CHECK (found_info.converged);
            CHECK (found_info.evaluation_count == 0);
        }
    }
    SUBCASE("Intersection")
    {
        // Eqs. (18) and (19) intersect at about 181.4 K and 198.9 MPa
        // (Sec. 4): the temperature is continuous there, within 2 epsilons
        // (measured: 0.7).
            auto const
        temperature = homogeneous_ice_nucleation_temperature_p (intersection);
        CHECK (temperature == within_half_unit ({ 181.4, 0.05 }));
        CHECK (intersection / 1e6 == within_half_unit ({ 198.9, 0.05 }));
        CHECK (
               homogeneous_ice_nucleation_temperature_p (
                   std::nextafter (intersection, 2 * intersection)
               )
            == relative_approx (
                  temperature
                , 2 * std::numeric_limits <double>::epsilon ()
               )
        );
    }
    SUBCASE("Optional arguments")
    {
        // Below the intersection, the guess is the default one when omitted,
        // and a guess, options and info given are used: the guess, the
        // temperature itself, takes fewer evaluations, the options given,
        // which stop at the first convergence test, change the temperature,
        // and the info doesn't change it. Above it, they are unused.
            auto const
        pressure = 100e6;
            auto const
        default_guess = initial_homogeneous_ice_nucleation_temperature_p (
            pressure
        );
            auto const
        options = g12_optional_arguments_test::options_t {
            .converged = [] (auto const&...) { return true; }
        };
            auto const
        [found, found_info] = homogeneous_ice_nucleation_temperature_p (
              pressure
            , iapws::info::evaluations
        );
            auto const
        guess = found;
        CHECK (homogeneous_ice_nucleation_temperature_p (pressure) == found);
        CHECK (
               homogeneous_ice_nucleation_temperature_p (
                    pressure
                  , default_guess
               )
            == found
        );
        CHECK (
               homogeneous_ice_nucleation_temperature_p (
                    pressure
                  , guess
                  , iapws::info::evaluations
               ).second.evaluation_count
            < found_info.evaluation_count
        );
        CHECK (
               homogeneous_ice_nucleation_temperature_p (pressure, options)
            != found
        );
            auto const
        check_form = [&] (auto const&... optional)
        {
            CHECK (
                   homogeneous_ice_nucleation_temperature_p (
                      pressure
                    , optional...
                   )
                == homogeneous_ice_nucleation_temperature_p (
                      pressure
                    , optional...
                    , iapws::info::evaluations
                   ).first
            );
        };
        check_form ();
        check_form (guess);
        check_form (options);
        check_form (guess, options);
            auto const
        [above, above_info] = homogeneous_ice_nucleation_temperature_p (
              300e6
            , guess
            , options
            , iapws::info::evaluations
        );
        CHECK (above == homogeneous_ice_nucleation_temperature_p (300e6));
        CHECK (above_info.evaluation_count == 0);
    }
}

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
