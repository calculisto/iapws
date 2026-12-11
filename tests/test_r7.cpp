#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <calculisto/finite_difference/finite_difference.hpp>
#include <calculisto/root_finding/root_finding.hpp>
#include <calculisto/iapws/r7.hpp>
    using namespace calculisto::thermodynamics::h2o::iapws::r7;
#include "data_for_the_tests.hpp"

// Each function computes in the type of its arguments, at least double:
// long double if one of them is a long double. The general functions throw
// nothing: they give NaN outside their range.
    namespace
r7_argument_types_test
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
CALCULISTO_IAPWS_TEST_TYPES(saturation_temperature, h, s)
CALCULISTO_IAPWS_TEST_TYPES(massic_volume, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_volume, t, p)
CALCULISTO_IAPWS_TEST_TYPES(density, p, t)
CALCULISTO_IAPWS_TEST_TYPES(density, t, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_enthalpy, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_enthalpy, t, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy, t, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_entropy, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_entropy, t, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity, t, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_isochoric_heat_capacity, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_isochoric_heat_capacity, t, p)
CALCULISTO_IAPWS_TEST_TYPES(speed_of_sound, p, t)
CALCULISTO_IAPWS_TEST_TYPES(speed_of_sound, t, p)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient, p, t)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient, t, p)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility, p, t)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility, t, p)
CALCULISTO_IAPWS_TEST_TYPES(relative_pressure_coefficient, p, t)
CALCULISTO_IAPWS_TEST_TYPES(relative_pressure_coefficient, t, p)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_stress_coefficient, p, t)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_stress_coefficient, t, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy, t, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy, p, t)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy, t, p)
CALCULISTO_IAPWS_TEST_TYPES(pressure, h, s)
CALCULISTO_IAPWS_TEST_TYPES(pressure, s, h)
CALCULISTO_IAPWS_TEST_TYPES(temperature, h, s)
CALCULISTO_IAPWS_TEST_TYPES(temperature, s, h)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy, h, s)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy, s, h)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity, h, s)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity, s, h)
CALCULISTO_IAPWS_TEST_TYPES(massic_isochoric_heat_capacity, h, s)
CALCULISTO_IAPWS_TEST_TYPES(massic_isochoric_heat_capacity, s, h)
CALCULISTO_IAPWS_TEST_TYPES(speed_of_sound, h, s)
CALCULISTO_IAPWS_TEST_TYPES(speed_of_sound, s, h)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient, h, s)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient, s, h)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility, h, s)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility, s, h)
CALCULISTO_IAPWS_TEST_TYPES(relative_pressure_coefficient, h, s)
CALCULISTO_IAPWS_TEST_TYPES(relative_pressure_coefficient, s, h)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_stress_coefficient, h, s)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_stress_coefficient, s, h)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy, h, s)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy, s, h)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy, h, s)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy, s, h)
CALCULISTO_IAPWS_TEST_TYPES(massic_volume, h, s)
CALCULISTO_IAPWS_TEST_TYPES(massic_volume, s, h)
CALCULISTO_IAPWS_TEST_TYPES(density, h, s)
CALCULISTO_IAPWS_TEST_TYPES(density, s, h)
CALCULISTO_IAPWS_TEST_TYPES(temperature, p, h)
CALCULISTO_IAPWS_TEST_TYPES(temperature, h, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy, p, h)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy, h, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_entropy, p, h)
CALCULISTO_IAPWS_TEST_TYPES(massic_entropy, h, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity, p, h)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity, h, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_isochoric_heat_capacity, p, h)
CALCULISTO_IAPWS_TEST_TYPES(massic_isochoric_heat_capacity, h, p)
CALCULISTO_IAPWS_TEST_TYPES(speed_of_sound, p, h)
CALCULISTO_IAPWS_TEST_TYPES(speed_of_sound, h, p)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient, p, h)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient, h, p)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility, p, h)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility, h, p)
CALCULISTO_IAPWS_TEST_TYPES(relative_pressure_coefficient, p, h)
CALCULISTO_IAPWS_TEST_TYPES(relative_pressure_coefficient, h, p)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_stress_coefficient, p, h)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_stress_coefficient, h, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy, p, h)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy, h, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy, p, h)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy, h, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_volume, p, h)
CALCULISTO_IAPWS_TEST_TYPES(massic_volume, h, p)
CALCULISTO_IAPWS_TEST_TYPES(density, p, h)
CALCULISTO_IAPWS_TEST_TYPES(density, h, p)
CALCULISTO_IAPWS_TEST_TYPES(temperature, p, s)
CALCULISTO_IAPWS_TEST_TYPES(temperature, s, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy, p, s)
CALCULISTO_IAPWS_TEST_TYPES(massic_internal_energy, s, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_enthalpy, p, s)
CALCULISTO_IAPWS_TEST_TYPES(massic_enthalpy, s, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity, p, s)
CALCULISTO_IAPWS_TEST_TYPES(massic_isobaric_heat_capacity, s, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_isochoric_heat_capacity, p, s)
CALCULISTO_IAPWS_TEST_TYPES(massic_isochoric_heat_capacity, s, p)
CALCULISTO_IAPWS_TEST_TYPES(speed_of_sound, p, s)
CALCULISTO_IAPWS_TEST_TYPES(speed_of_sound, s, p)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient, p, s)
CALCULISTO_IAPWS_TEST_TYPES(isobaric_cubic_expansion_coefficient, s, p)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility, p, s)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_compressibility, s, p)
CALCULISTO_IAPWS_TEST_TYPES(relative_pressure_coefficient, p, s)
CALCULISTO_IAPWS_TEST_TYPES(relative_pressure_coefficient, s, p)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_stress_coefficient, p, s)
CALCULISTO_IAPWS_TEST_TYPES(isothermal_stress_coefficient, s, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy, p, s)
CALCULISTO_IAPWS_TEST_TYPES(massic_gibbs_free_energy, s, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy, p, s)
CALCULISTO_IAPWS_TEST_TYPES(massic_helmholtz_free_energy, s, p)
CALCULISTO_IAPWS_TEST_TYPES(massic_volume, p, s)
CALCULISTO_IAPWS_TEST_TYPES(massic_volume, s, p)
CALCULISTO_IAPWS_TEST_TYPES(density, p, s)
CALCULISTO_IAPWS_TEST_TYPES(density, s, p)
#undef CALCULISTO_IAPWS_TEST_TYPES
#define CALCULISTO_IAPWS_TEST_TYPES(NAME)                                    \
    static_assert (std::is_same_v <decltype (NAME (d {})), d>);              \
    static_assert (std::is_same_v <decltype (NAME (ld {})), ld>);            \
    static_assert (std::is_same_v <decltype (NAME (0)), d>);                 \
    static_assert (noexcept (NAME (d {})));
CALCULISTO_IAPWS_TEST_TYPES(saturation_pressure_t)
CALCULISTO_IAPWS_TEST_TYPES(saturation_temperature_p)
CALCULISTO_IAPWS_TEST_TYPES(saturation_pressure_h)
CALCULISTO_IAPWS_TEST_TYPES(saturation_pressure_s)
CALCULISTO_IAPWS_TEST_TYPES(boundary_23_pressure_t)
CALCULISTO_IAPWS_TEST_TYPES(boundary_23_temperature_p)
#undef CALCULISTO_IAPWS_TEST_TYPES
// The regions are numbers.
#define CALCULISTO_IAPWS_TEST_TYPES(NAME)                                    \
    static_assert (std::is_same_v <decltype (NAME (d {}, d {})), int>);      \
    static_assert (noexcept (NAME (d {}, d {})));
CALCULISTO_IAPWS_TEST_TYPES(region_pt)
CALCULISTO_IAPWS_TEST_TYPES(region_ph)
CALCULISTO_IAPWS_TEST_TYPES(region_ps)
CALCULISTO_IAPWS_TEST_TYPES(region_hs)
#undef CALCULISTO_IAPWS_TEST_TYPES
} // namespace r7_argument_types_test

// The check values of the releases (R7-97(2012) and its supplementary
// releases) are given to 9 or 10 significant digits: the results are checked
// within half a unit of the last digit, 5e-9 or 5e-10 relative.
TEST_CASE("r7.hpp")
{
    SUBCASE("saturation line")
    {
        CHECK(within_relative (
              saturation_pressure_t (300.)
            , 0.353658941e-2 * 1e6
            , 5e-9
        ));
        CHECK(within_relative (
              saturation_pressure_t (500.)
            , 0.263889776e1 * 1e6
            , 5e-9
        ));
        CHECK(within_relative (
              saturation_pressure_t (600.)
            , 0.123443146e2 * 1e6
            , 5e-9
        ));
        CHECK(within_relative (
              saturation_temperature_p (0.1 * 1e6)
            , 0.372755919e3
            , 5e-9
        ));
        CHECK(within_relative (
              saturation_temperature_p (1. * 1e6)
            , 0.453035632e3
            , 5e-9
        ));
        CHECK(within_relative (
              saturation_temperature_p (10. * 1e6)
            , 0.584149488e3
            , 5e-9
        ));
        CHECK(within_relative (
              saturation_pressure_h (1700e3)
            , 1.724175718e7
            , 5e-10
        ));
        CHECK(within_relative (
              saturation_pressure_h (2000e3)
            , 2.193442957e7
            , 5e-10
        ));
        CHECK(within_relative (
              saturation_pressure_h (2400e3)
            , 2.018090839e7
            , 5e-10
        ));
        CHECK(within_relative (
              saturation_pressure_s (3.8e3)
            , 1.687755057e7
            , 5e-10
        ));
        CHECK(within_relative (
              saturation_pressure_s (4.2e3)
            , 2.164451789e7
            , 5e-10
        ));
        CHECK(within_relative (
              saturation_pressure_s (5.2e3)
            , 1.668968482e7
            , 5e-10
        ));
        CHECK(within_relative (
              saturation_temperature_hs (1800e3, 5.3e3)
            , 3.468475498e2
            , 5e-10
        ));
        CHECK(within_relative (
              saturation_temperature_hs (2400e3, 6.0e3)
            , 4.251373305e2
            , 5e-10
        ));
        CHECK(within_relative (
              saturation_temperature_hs (2500e3, 5.5e3)
            , 5.225579013e2
            , 5e-10
        ));
    }
    SUBCASE("iapws-r7-region-1")
    {
        CHECK(within_relative (
              r1::massic_volume_pt (3. * 1e6, 300.)
            , 0.100215168e-2
            , 5e-9
        ));
        CHECK(within_relative (
              r1::massic_volume_pt (80. * 1e6, 300.)
            , 0.971180894e-3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::massic_volume_pt (3. * 1e6, 500.)
            , 0.120241800e-2
            , 5e-9
        ));
        CHECK(within_relative (
              r1::massic_enthalpy_pt (3. * 1e6, 300.)
            , 0.115331273e3 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::massic_enthalpy_pt (80. * 1e6, 300.)
            , 0.184142828e3 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::massic_enthalpy_pt (3. * 1e6, 500.)
            , 0.975542239e3 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::massic_internal_energy_pt (3. * 1e6, 300.)
            , 0.112324818e3 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::massic_internal_energy_pt (80. * 1e6, 300.)
            , 0.106448356e3 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::massic_internal_energy_pt (3. * 1e6, 500.)
            , 0.971934985e3 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::massic_entropy_pt (3. * 1e6, 300.)
            , 0.392294792 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::massic_entropy_pt (80. * 1e6, 300.)
            , 0.368563852 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::massic_entropy_pt (3. * 1e6, 500.)
            , 0.258041912e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::massic_isobaric_heat_capacity_pt (3. * 1e6, 300.)
            , 0.417301218e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::massic_isobaric_heat_capacity_pt (80. * 1e6, 300.)
            , 0.401008987e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::massic_isobaric_heat_capacity_pt (3. * 1e6, 500.)
            , 0.465580682e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::speed_of_sound_pt (3. * 1e6, 300.)
            , 0.150773921e4
            , 5e-9
        ));
        CHECK(within_relative (
              r1::speed_of_sound_pt (80. * 1e6, 300.)
            , 0.163469054e4
            , 5e-9
        ));
        CHECK(within_relative (
              r1::speed_of_sound_pt (3. * 1e6, 500.)
            , 0.124071337e4
            , 5e-9
        ));
        CHECK(within_relative (
              r1::temperature_ph (3e6, 500e3)
            , 0.391798509e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::temperature_ph (80e6, 500e3)
            , 0.378108626e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::temperature_ph (80e6, 1500e3)
            , 0.611041229e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::temperature_ps (3e6, 0.5e3)
            , 0.307842258e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::temperature_ps (80e6, 0.5e3)
            , 0.309979785e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::temperature_ps (80e6, 3.0e3)
            , 0.565899909e3
            , 5e-9
        ));
        CHECK(within_relative (
              r1::pressure_hs (0.001e3, 0.)
            , 9.800980612e2
            , 5e-10
        ));
        CHECK(within_relative (
              r1::pressure_hs (90e3, 0.)
            , 9.192954727e7
            , 5e-10
        ));
        CHECK(within_relative (
              r1::pressure_hs (1500e3, 3.4e3)
            , 5.868294423e7
            , 5e-10
        ));
        // T(h, s) is T(p(h, s), h): at the states of the check values of
        // p(h, s), it is T(p, h) at their pressures, within the effect of
        // their rounding (measured: 2.8e-12 relative).
        for (auto const& [ h, s, p ]: {
              std::array { 0.001e3,    0., 9.800980612e2 }
            , std::array {    90e3,    0., 9.192954727e7 }
            , std::array {  1500e3, 3.4e3, 5.868294423e7 }
        }){
            INFO("h = ", h, ", s = ", s);
            CHECK(within_relative (
                  r1::temperature_hs (h, s)
                , r1::temperature_ph (p, h)
                , 1e-11
            ));
            CHECK(within_relative (
                  temperature_hs (h, s)
                , r1::temperature_ph (p, h)
                , 1e-11
            ));
        }
    };
    SUBCASE("iapws-r7-region-2")
    {
        CHECK(within_relative (
              r2::massic_volume_pt (0.0035e6, 300.)
            , 0.394913866e2
            , 5e-9
        ));
        CHECK(within_relative (
              r2::massic_volume_pt (0.0035e6, 700.)
            , 0.923015898e2
            , 5e-9
        ));
        CHECK(within_relative (
              r2::massic_volume_pt (30e6, 700.)
            , 0.542946619e-2
            , 5e-9
        ));
        CHECK(within_relative (
              r2::massic_enthalpy_pt (0.0035e6, 300.)
            , 0.254991145e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::massic_enthalpy_pt (0.0035e6, 700.)
            , 0.333568375e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::massic_enthalpy_pt (30e6, 700.)
            , 0.263149474e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::massic_internal_energy_pt (0.0035e6, 300.)
            , 0.241169160e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::massic_internal_energy_pt (0.0035e6, 700.)
            , 0.301262819e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::massic_internal_energy_pt (30e6, 700.)
            , 0.246861076e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::massic_entropy_pt (0.0035e6, 300.)
            , 0.852238967e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::massic_entropy_pt (0.0035e6, 700.)
            , 0.101749996e2 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::massic_entropy_pt (30e6, 700.)
            , 0.517540298e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::massic_isobaric_heat_capacity_pt (0.0035e6, 300.)
            , 0.191300162e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::massic_isobaric_heat_capacity_pt (0.0035e6, 700.)
            , 0.208141274e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::massic_isobaric_heat_capacity_pt (30e6, 700.)
            , 0.103505092e2 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::speed_of_sound_pt (0.0035e6, 300.)
            , 0.427920172e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::speed_of_sound_pt (0.0035e6, 700.)
            , 0.644289068e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::speed_of_sound_pt (30e6, 700.)
            , 0.480386523e3
            , 5e-9
        ));

        CHECK(within_relative (
              r2::detail::b2bc_p (0.100000000e9)
            , 0.3516004323e7
            , 5e-10
        ));
        CHECK(within_relative (
              r2::detail::b2bc_h (0.3516004323e7)
            , 0.100000000e9
            , 5e-9
        ));

        CHECK(r2::detail::subregion_ph (0.001e6, 3000e3) == 1);
        CHECK(r2::detail::subregion_ph (    3e6, 3000e3) == 1);
        CHECK(r2::detail::subregion_ph (    3e6, 4000e3) == 1);
        CHECK(r2::detail::subregion_ph (    5e6, 3500e3) == 2);
        CHECK(r2::detail::subregion_ph (    5e6, 4000e3) == 2);
        CHECK(r2::detail::subregion_ph (   25e6, 3500e3) == 2);
        CHECK(r2::detail::subregion_ph (   40e6, 2700e3) == 3);
        CHECK(r2::detail::subregion_ph (   60e6, 2700e3) == 3);
        CHECK(r2::detail::subregion_ph (   60e6, 3200e3) == 3);

        CHECK(r2::detail::subregion_ps (  0.1e6,  7.5e3) == 1);
        CHECK(r2::detail::subregion_ps (  0.1e6,    8e3) == 1);
        CHECK(r2::detail::subregion_ps (  2.5e6,    8e3) == 1);
        CHECK(r2::detail::subregion_ps (    8e6,    6e3) == 2);
        CHECK(r2::detail::subregion_ps (    8e6,  7.5e3) == 2);
        CHECK(r2::detail::subregion_ps (   90e6,    6e3) == 2);
        CHECK(r2::detail::subregion_ps (   20e6, 5.75e3) == 3);
        CHECK(r2::detail::subregion_ps (   80e6, 5.25e3) == 3);
        CHECK(r2::detail::subregion_ps (   80e6, 5.75e3) == 3);

        CHECK(within_relative (
              r2::temperature_ph (0.001e6, 3000e3)
            , 0.534433241e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ph (3e6, 3000e3)
            , 0.575373370e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ph (3e6, 4000e3)
            , 0.101077577e4
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ph (5e6, 3500e3)
            , 0.801299102e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ph (5e6, 4000e3)
            , 0.101531583e4
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ph (25e6, 3500e3)
            , 0.875279054e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ph (40e6, 2700e3)
            , 0.743056411e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ph (60e6, 2700e3)
            , 0.791137067e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ph (60e6, 3200e3)
            , 0.882756860e3
            , 5e-9
        ));

        CHECK(within_relative (
              r2::temperature_ps (0.1e6, 7.5e3)
            , 0.399517097e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ps (0.1e6, 8e3)
            , 0.514127081e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ps (2.5e6, 8e3)
            , 0.103984917e4
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ps (8e6, 6e3)
            , 0.600484040e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ps (8e6, 7.5e3)
            , 0.106495556e4
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ps (90e6, 6e3)
            , 0.103801126e4
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ps (20e6, 5.75e3)
            , 0.697992849e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ps (80e6, 5.25e3)
            , 0.854011484e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2::temperature_ps (80e6, 5.75e3)
            , 0.949017998e3
            , 5e-9
        ));

        CHECK(within_relative (r2::detail::b2ab_s (7e3), 3376.437884e3, 5e-10));
        CHECK(r2::detail::subregion_hs (2800e3, 6.5e3) == 1);
        CHECK(r2::detail::subregion_hs (2800e3, 9.5e3) == 1);
        CHECK(r2::detail::subregion_hs (4100e3, 9.5e3) == 1);
        CHECK(r2::detail::subregion_hs (2800e3, 6.0e3) == 2);
        CHECK(r2::detail::subregion_hs (3600e3, 6.0e3) == 2);
        CHECK(r2::detail::subregion_hs (3600e3, 7.0e3) == 2);
        CHECK(r2::detail::subregion_hs (2800e3, 5.1e3) == 3);
        CHECK(r2::detail::subregion_hs (2800e3, 5.8e3) == 3);
        CHECK(r2::detail::subregion_hs (3400e3, 5.8e3) == 3);
        CHECK(within_relative (
              r2::pressure_hs (2800e3, 6.5e3)
            , 1.371012767e6
            , 5e-10
        ));
        CHECK(within_relative (
              r2::pressure_hs (2800e3, 9.5e3)
            , 1.879743844e3
            , 5e-10
        ));
        CHECK(within_relative (
              r2::pressure_hs (4100e3, 9.5e3)
            , 1.024788997e5
            , 5e-10
        ));
        CHECK(within_relative (
              r2::pressure_hs (2800e3, 6.0e3)
            , 4.793911442e6
            , 5e-10
        ));
        CHECK(within_relative (
              r2::pressure_hs (3600e3, 6.0e3)
            , 8.395519209e7
            , 5e-10
        ));
        CHECK(within_relative (
              r2::pressure_hs (3600e3, 7.0e3)
            , 7.527161441e6
            , 5e-10
        ));
        CHECK(within_relative (
              r2::pressure_hs (2800e3, 5.1e3)
            , 9.439202060e7
            , 5e-10
        ));
        CHECK(within_relative (
              r2::pressure_hs (2800e3, 5.8e3)
            , 8.414574124e6
            , 5e-10
        ));
        CHECK(within_relative (
              r2::pressure_hs (3400e3, 5.8e3)
            , 8.376903879e7
            , 5e-10
        ));
        // temperature_hs ?
    };
    SUBCASE("iapws-r7-region-2-metastable-vapor")
    {
        CHECK(within_relative (
              r2_metastable_vapor::massic_volume_pt (1.0e6, 450.)
            , 0.192516540
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::massic_volume_pt (1.0e6, 440.)
            , 0.186212297
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::massic_volume_pt (1.5e6, 450.)
            , 0.121685206
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::massic_enthalpy_pt (1.0e6, 450.)
            , 0.276881115e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::massic_enthalpy_pt (1.0e6, 440.)
            , 0.274015123e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::massic_enthalpy_pt (1.5e6, 450.)
            , 0.272134539e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::massic_internal_energy_pt (1.0e6, 450.)
            , 0.257629461e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::massic_internal_energy_pt (1.0e6, 440.)
            , 0.255393894e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::massic_internal_energy_pt (1.5e6, 450.)
            , 0.253881758e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::massic_entropy_pt (1.0e6, 450.)
            , 0.656660377e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::massic_entropy_pt (1.0e6, 440.)
            , 0.650218759e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::massic_entropy_pt (1.5e6, 450.)
            , 0.629170440e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::massic_isobaric_heat_capacity_pt (
                    1.0e6
                  , 450.
              )
            , 0.276349265e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::massic_isobaric_heat_capacity_pt (
                    1.0e6
                  , 440.
              )
            , 0.298166443e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::massic_isobaric_heat_capacity_pt (
                    1.5e6
                  , 450.
              )
            , 0.362795578e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::speed_of_sound_pt (1.0e6, 450.)
            , 0.498408101e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::speed_of_sound_pt (1.0e6, 440.)
            , 0.489363295e3
            , 5e-9
        ));
        CHECK(within_relative (
              r2_metastable_vapor::speed_of_sound_pt (1.5e6, 450.)
            , 0.481941819e3
            , 5e-9
        ));
        // The properties without check values, against their definitions
        // at the same states: alpha_v = (dv/dT)_p / v and kappa_T =
        // -(dv/dp)_T / v against central differences, within the noise of
        // both (check_derivative); beta_p = (dp/dT)_v / p = -(dv/dT)_p /
        // (dv/dp)_T / p and the isothermal stress coefficient -(dp/dv)_T / p,
        // combinations of derivatives, against those of central differences
        // (of accuracy 4) of steps 100 Pa and 0.01 K: within 1e-10 (measured:
        // 4.7e-12; the rounding reaches 4.7e-10 with steps of 1e-4 K);
        // f = g - p v within 1.1e-15.
        for (auto [p, t]: { std::array { 1.0e6, 450. }
                          , std::array { 1.0e6, 440. }
                          , std::array { 1.5e6, 450. } })
        {
                using calculisto::finite_difference::central_finite_difference;
                using calculisto::finite_difference::check_derivative;
                namespace m = r2_metastable_vapor;
                auto const
            volume = [] (double pressure, double temperature)
            {
                return m::massic_volume_pt (pressure, temperature);
            };
                auto const
            v = volume (p, t);
                auto const
            d_v_d_t = central_finite_difference <1, 1, 4> (volume, 0.01, p, t);
                auto const
            d_v_d_p = central_finite_difference <0, 1, 4> (volume, 100., p, t);
            INFO("p = ", p, ", T = ", t);
            CHECK(m::density_pt (p, t) == 1 / v);
            CHECK(check_derivative <1> (
                  volume
                , [] (double pressure, double temperature)
                  {
                      return
                            m::isobaric_cubic_expansion_coefficient_pt (
                                  pressure
                                , temperature
                            )
                          * m::massic_volume_pt (pressure, temperature);
                  }
                , p
                , t
            ));
            CHECK(check_derivative <0> (
                  volume
                , [] (double pressure, double temperature)
                  {
                      return
                          - m::isothermal_compressibility_pt (
                                  pressure
                                , temperature
                            )
                          * m::massic_volume_pt (pressure, temperature);
                  }
                , p
                , t
            ));
            CHECK(within_relative (
                  m::relative_pressure_coefficient_pt (p, t)
                , -d_v_d_t / d_v_d_p / p
                , 1e-10
            ));
            CHECK(within_relative (
                  m::isothermal_stress_coefficient_pt (p, t)
                , -1 / (d_v_d_p * p)
                , 1e-10
            ));
            CHECK(within_relative (
                  m::massic_helmholtz_free_energy_pt (p, t)
                , m::massic_gibbs_free_energy_pt (p, t) - p * v
                , 1e-14
            ));
        }
    };
    SUBCASE("iapws-r7-region-3")
    {
        CHECK(within_relative (
              r3::pressure_dt (500., 650.)
            , 0.255837018e2 * 1e6
            , 5e-9
        ));
        CHECK(within_relative (
              r3::pressure_dt (200., 650.)
            , 0.222930643e2 * 1e6
            , 5e-9
        ));
        CHECK(within_relative (
              r3::pressure_dt (500., 750.)
            , 0.783095639e2 * 1e6
            , 5e-9
        ));
        CHECK(within_relative (
              r3::massic_enthalpy_dt (500., 650.)
            , 0.186343019e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r3::massic_enthalpy_dt (200., 650.)
            , 0.237512401e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r3::massic_enthalpy_dt (500., 750.)
            , 0.225868845e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r3::massic_internal_energy_dt (500., 650.)
            , 0.181226279e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r3::massic_internal_energy_dt (200., 650.)
            , 0.226365868e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r3::massic_internal_energy_dt (500., 750.)
            , 0.210206932e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r3::massic_entropy_dt (500., 650.)
            , 0.405427273e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r3::massic_entropy_dt (200., 650.)
            , 0.485438792e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r3::massic_entropy_dt (500., 750.)
            , 0.446971906e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r3::massic_isobaric_heat_capacity_dt (500., 650.)
            , 0.138935717e2 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r3::massic_isobaric_heat_capacity_dt (200., 650.)
            , 0.446579342e2 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r3::massic_isobaric_heat_capacity_dt (500., 750.)
            , 0.634165359e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r3::speed_of_sound_dt (500., 650.)
            , 0.502005554e3
            , 5e-9
        ));
        CHECK(within_relative (
              r3::speed_of_sound_dt (200., 650.)
            , 0.383444594e3
            , 5e-9
        ));
        CHECK(within_relative (
              r3::speed_of_sound_dt (500., 750.)
            , 0.760696041e3
            , 5e-9
        ));

        CHECK(within_relative (
              r3::detail::b3ab_p (25e6)
            , 2.095936454e6
            , 5e-10
        ));
        CHECK(within_relative (
              r3::temperature_ph (20e6, 1700e3)
            , 6.293083892e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::temperature_ph (50e6, 2000e3)
            , 6.905718338e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::temperature_ph (100e6, 2100e3)
            , 7.336163014e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::temperature_ph (20e6, 2500e3)
            , 6.418418053e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::temperature_ph (50e6, 2400e3)
            , 7.351848618e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::temperature_ph (100e6, 2700e3)
            , 8.420460876e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_ph (20e6, 1700e3)
            , 1.749903962e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_ph (50e6, 2000e3)
            , 1.908139035e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_ph (100e6, 2100e3)
            , 1.676229776e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_ph (20e6, 2500e3)
            , 6.670547043e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_ph (50e6, 2400e3)
            , 2.801244590e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_ph (100e6, 2700e3)
            , 2.404234998e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::temperature_ps (20e6, 3.8e3)
            , 6.282959869e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::temperature_ps (50e6, 3.6e3)
            , 6.297158726e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::temperature_ps (100e6, 4.0e3)
            , 7.056880237e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::temperature_ps (20e6, 5.0e3)
            , 6.401176443e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::temperature_ps (50e6, 4.5e3)
            , 7.163687517e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::temperature_ps (100e6, 5.0e3)
            , 8.474332825e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_ps (20e6, 3.8e3)
            , 1.733791463e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_ps (50e6, 3.6e3)
            , 1.469680170e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_ps (100e6, 4.0e3)
            , 1.555893131e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_ps (20e6, 5.0e3)
            , 6.262101987e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_ps (50e6, 4.5e3)
            , 2.332634294e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_ps (100e6, 5.0e3)
            , 2.449610757e-3
            , 5e-10
        ));

        CHECK(within_relative (
              r3::pressure_hs (1700e3, 3.8e3)
            , 2.555703246e7
            , 5e-10
        ));
        CHECK(within_relative (
              r3::pressure_hs (2000e3, 4.2e3)
            , 4.540873468e7
            , 5e-10
        ));
        CHECK(within_relative (
              r3::pressure_hs (2100e3, 4.3e3)
            , 6.078123340e7
            , 5e-10
        ));
        CHECK(within_relative (
              r3::pressure_hs (2600e3, 5.1e3)
            , 3.434999263e7
            , 5e-10
        ));
        CHECK(within_relative (
              r3::pressure_hs (2400e3, 4.7e3)
            , 6.363924887e7
            , 5e-10
        ));
        CHECK(within_relative (
              r3::pressure_hs (2700e3, 5.0e3)
            , 8.839043281e7
            , 5e-10
        ));

        CHECK(within_relative (
              r3::detail::t_3ab_p (40.0e6)
            , 6.930341408e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::detail::t_3cd_p (25.0e6)
            , 6.493659208e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::detail::t_3ef_p (40.0e6)
            , 7.139593992e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::detail::t_3gh_p (23.0e6)
            , 6.498873759e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::detail::t_3ij_p (23.0e6)
            , 6.515778091e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::detail::t_3jk_p (23.0e6)
            , 6.558338344e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::detail::t_3mn_p (22.8e6)
            , 6.496054133e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::detail::t_3op_p (22.8e6)
            , 6.500106943e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::detail::t_3qu_p (22.0e6)
            , 6.456355027e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::detail::t_3rx_p (22.0e6)
            , 6.482622754e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::detail::t_3uv_p (22.3e6)
            , 6.477996121e2
            , 5e-10
        ));
        CHECK(within_relative (
              r3::detail::t_3wx_p (22.3e6)
            , 6.482049480e2
            , 5e-10
        ));

        CHECK(
               r3::detail::subregion_pt (50.0e6, 630.00)
            == r3::detail::subregion::a
        );
        CHECK(
               r3::detail::subregion_pt (80.0e6, 670.00)
            == r3::detail::subregion::a
        );
        CHECK(
               r3::detail::subregion_pt (50.0e6, 710.00)
            == r3::detail::subregion::b
        );
        CHECK(
               r3::detail::subregion_pt (80.0e6, 750.00)
            == r3::detail::subregion::b
        );
        CHECK(
               r3::detail::subregion_pt (20.0e6, 630.00)
            == r3::detail::subregion::c
        );
        CHECK(
               r3::detail::subregion_pt (30.0e6, 650.00)
            == r3::detail::subregion::c
        );
        CHECK(
               r3::detail::subregion_pt (26.0e6, 656.00)
            == r3::detail::subregion::d
        );
        CHECK(
               r3::detail::subregion_pt (30.0e6, 670.00)
            == r3::detail::subregion::d
        );
        CHECK(
               r3::detail::subregion_pt (26.0e6, 661.00)
            == r3::detail::subregion::e
        );
        CHECK(
               r3::detail::subregion_pt (30.0e6, 675.00)
            == r3::detail::subregion::e
        );
        CHECK(
               r3::detail::subregion_pt (26.0e6, 671.00)
            == r3::detail::subregion::f
        );
        CHECK(
               r3::detail::subregion_pt (30.0e6, 690.00)
            == r3::detail::subregion::f
        );
        CHECK(
               r3::detail::subregion_pt (23.6e6, 649.00)
            == r3::detail::subregion::g
        );
        CHECK(
               r3::detail::subregion_pt (24.0e6, 650.00)
            == r3::detail::subregion::g
        );
        CHECK(
               r3::detail::subregion_pt (23.6e6, 652.00)
            == r3::detail::subregion::h
        );
        CHECK(
               r3::detail::subregion_pt (24.0e6, 654.00)
            == r3::detail::subregion::h
        );
        CHECK(
               r3::detail::subregion_pt (23.6e6, 653.00)
            == r3::detail::subregion::i
        );
        CHECK(
               r3::detail::subregion_pt (24.0e6, 655.00)
            == r3::detail::subregion::i
        );
        CHECK(
               r3::detail::subregion_pt (23.5e6, 655.00)
            == r3::detail::subregion::j
        );
        CHECK(
               r3::detail::subregion_pt (24.0e6, 660.00)
            == r3::detail::subregion::j
        );
        CHECK(
               r3::detail::subregion_pt (23.0e6, 660.00)
            == r3::detail::subregion::k
        );
        CHECK(
               r3::detail::subregion_pt (24.0e6, 670.00)
            == r3::detail::subregion::k
        );
        CHECK(
               r3::detail::subregion_pt (22.6e6, 646.00)
            == r3::detail::subregion::l
        );
        CHECK(
               r3::detail::subregion_pt (23.0e6, 646.00)
            == r3::detail::subregion::l
        );
        CHECK(
               r3::detail::subregion_pt (22.6e6, 648.60)
            == r3::detail::subregion::m
        );
        CHECK(
               r3::detail::subregion_pt (22.8e6, 649.30)
            == r3::detail::subregion::m
        );
        CHECK(
               r3::detail::subregion_pt (22.6e6, 649.00)
            == r3::detail::subregion::n
        );
        CHECK(
               r3::detail::subregion_pt (22.8e6, 649.70)
            == r3::detail::subregion::n
        );
        CHECK(
               r3::detail::subregion_pt (22.6e6, 649.10)
            == r3::detail::subregion::o
        );
        CHECK(
               r3::detail::subregion_pt (22.8e6, 649.90)
            == r3::detail::subregion::o
        );
        CHECK(
               r3::detail::subregion_pt (22.6e6, 649.40)
            == r3::detail::subregion::p
        );
        CHECK(
               r3::detail::subregion_pt (22.8e6, 650.20)
            == r3::detail::subregion::p
        );
        CHECK(
               r3::detail::subregion_pt (21.1e6, 640.00)
            == r3::detail::subregion::q
        );
        CHECK(
               r3::detail::subregion_pt (21.8e6, 643.00)
            == r3::detail::subregion::q
        );
        CHECK(
               r3::detail::subregion_pt (21.1e6, 644.00)
            == r3::detail::subregion::r
        );
        CHECK(
               r3::detail::subregion_pt (21.8e6, 648.00)
            == r3::detail::subregion::r
        );
        CHECK(
               r3::detail::subregion_pt (19.1e6, 635.00)
            == r3::detail::subregion::s
        );
        CHECK(
               r3::detail::subregion_pt (20.0e6, 638.00)
            == r3::detail::subregion::s
        );
        CHECK(
               r3::detail::subregion_pt (17.0e6, 626.00)
            == r3::detail::subregion::t
        );
        CHECK(
               r3::detail::subregion_pt (20.0e6, 640.00)
            == r3::detail::subregion::t
        );
        CHECK(
               r3::detail::subregion_pt (21.5e6, 644.60)
            == r3::detail::subregion::u
        );
        CHECK(
               r3::detail::subregion_pt (22.0e6, 646.10)
            == r3::detail::subregion::u
        );
        CHECK(
               r3::detail::subregion_pt (22.5e6, 648.60)
            == r3::detail::subregion::v
        );
        CHECK(
               r3::detail::subregion_pt (22.3e6, 647.90)
            == r3::detail::subregion::v
        );
        CHECK(
               r3::detail::subregion_pt (22.15e6, 647.50)
            == r3::detail::subregion::w
        );
        CHECK(
               r3::detail::subregion_pt (22.3e6, 648.10)
            == r3::detail::subregion::w
        );
        CHECK(
               r3::detail::subregion_pt (22.11e6, 648.00)
            == r3::detail::subregion::x
        );
        CHECK(
               r3::detail::subregion_pt (22.3e6, 649.00)
            == r3::detail::subregion::x
        );
        CHECK(
               r3::detail::subregion_pt (22.0e6, 646.84)
            == r3::detail::subregion::y
        );
        CHECK(
               r3::detail::subregion_pt (22.064e6, 647.05)
            == r3::detail::subregion::y
        );
        CHECK(
               r3::detail::subregion_pt (22.0e6, 646.89)
            == r3::detail::subregion::z
        );
        CHECK(
               r3::detail::subregion_pt (22.064e6, 647.15)
            == r3::detail::subregion::z
        );

        CHECK(within_relative (
              r3::massic_volume_pt (50.0e6, 630.00)
            , 1.470853100e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (80.0e6, 670.00)
            , 1.503831359e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (50.0e6, 710.00)
            , 2.204728587e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (80.0e6, 750.00)
            , 1.973692940e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (20.0e6, 630.00)
            , 1.761696406e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (30.0e6, 650.00)
            , 1.819560617e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (26.0e6, 656.00)
            , 2.245587720e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (30.0e6, 670.00)
            , 2.506897702e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (26.0e6, 661.00)
            , 2.970225962e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (30.0e6, 675.00)
            , 3.004627086e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (26.0e6, 671.00)
            , 5.019029401e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (30.0e6, 690.00)
            , 4.656470142e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (23.6e6, 649.00)
            , 2.163198378e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (24.0e6, 650.00)
            , 2.166044161e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (23.6e6, 652.00)
            , 2.651081407e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (24.0e6, 654.00)
            , 2.967802335e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (23.6e6, 653.00)
            , 3.273916816e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (24.0e6, 655.00)
            , 3.550329864e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (23.5e6, 655.00)
            , 4.545001142e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (24.0e6, 660.00)
            , 5.100267704e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (23.0e6, 660.00)
            , 6.109525997e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (24.0e6, 670.00)
            , 6.427325645e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.6e6, 646.00)
            , 2.117860851e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (23.0e6, 646.00)
            , 2.062374674e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.6e6, 648.60)
            , 2.533063780e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.8e6, 649.30)
            , 2.572971781e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.6e6, 649.00)
            , 2.923432711e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.8e6, 649.70)
            , 2.913311494e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.6e6, 649.10)
            , 3.131208996e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.8e6, 649.90)
            , 3.221160278e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.6e6, 649.40)
            , 3.715596186e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.8e6, 650.20)
            , 3.664754790e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (21.1e6, 640.00)
            , 1.970999272e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (21.8e6, 643.00)
            , 2.043919161e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (21.1e6, 644.00)
            , 5.251009921e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (21.8e6, 648.00)
            , 5.256844741e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (19.1e6, 635.00)
            , 1.932829079e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (20.0e6, 638.00)
            , 1.985387227e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (17.0e6, 626.00)
            , 8.483262001e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (20.0e6, 640.00)
            , 6.227528101e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (21.5e6, 644.60)
            , 2.268366647e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.0e6, 646.10)
            , 2.296350553e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.5e6, 648.60)
            , 2.832373260e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.3e6, 647.90)
            , 2.811424405e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.15e6, 647.50)
            , 3.694032281e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.3e6, 648.10)
            , 3.622226305e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.11e6, 648.00)
            , 4.528072649e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.3e6, 649.00)
            , 4.556905799e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.0e6, 646.84)
            , 2.698354719e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.064e6, 647.05)
            , 2.717655648e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.0e6, 646.89)
            , 3.798732962e-3
            , 5e-10
        ));
        CHECK(within_relative (
              r3::massic_volume_pt (22.064e6, 647.15)
            , 3.701940010e-3
            , 5e-10
        ));
    };
    /*
    SUBCASE("iapws-r7-region-4")
    {
            using namespace r4;
        CHECK(within_relative (
              saturation_pressure_t (300.)
            , 0.353658941e-2 * 1e6
            , 5e-9
        ));
        CHECK(within_relative (
              saturation_pressure_t (500.)
            , 0.263889776e1 * 1e6
            , 5e-9
        ));
        CHECK(within_relative (
              saturation_pressure_t (600.)
            , 0.123443146e2 * 1e6
            , 5e-9
        ));
        CHECK(within_relative (
              saturation_temperature_p (0.1e6)
            , 0.372755919e3
            , 5e-9
        ));
        CHECK(within_relative (
              saturation_temperature_p (1.0e6)
            , 0.453035632e3
            , 5e-9
        ));
        CHECK(within_relative (
              saturation_temperature_p (10e6)
            , 0.584149488e3
            , 5e-9
        ));
    };
    */
    SUBCASE("Region 3 densities")
    {
        // The density of the backward equations v(p, T) of SR5-05(2016)
        // against the root of the basic equation, p(rho, T) = p, found by
        // Newton's method from it, on three grids: two near the critical
        // point, where the subregions are small (20 to 25 MPa and 640 to
        // 660 K; 21.8 to 22.2 MPa and 646 to 648 K, which reaches the
        // strip of subregion 3z above the saturation temperature from
        // 21.90 to 21.93 MPa), and a coarse one over the whole region.
        // Within the permissible deviation of the backward equations of
        // subregions 3a to 3t, 1e-5 (Section 3 of the release; measured:
        // 9.4e-6), and the maximum deviations of the auxiliary equations
        // of subregions 3u to 3z given in Table 14, but for 3z: 1.81e-2
        // measured at 22.065 MPa, next to the critical point, where Table
        // 14 gives 1.80e-2, hence 2e-2.
            namespace
        root_finding = calculisto::root_finding;
            auto const
        tolerance = [] (int subregion)
        {
            switch (subregion)
            {
                case r3::detail::subregion::u: return 9.7e-4;
                case r3::detail::subregion::v: return 8.2e-4;
                case r3::detail::subregion::w: return 6.5e-4;
                case r3::detail::subregion::x: return 9.0e-4;
                case r3::detail::subregion::y: return 1.77e-2;
                case r3::detail::subregion::z: return 2e-2;
                default: return 1e-5;
            }
        };
            auto const
        check = [&] (double pressure, double temperature)
        {
            if (region_pt (pressure, temperature) != 3)
            {
                return;
            }
                auto const
            subregion = r3::detail::subregion_pt (pressure, temperature);
            INFO(
                  "p = ", pressure, ", T = ", temperature
                , ", subregion 3"
                , std::string (1, static_cast <char> ('a' + subregion - 1))
            );
                auto const
            density = r3::density_pt (pressure, temperature);
                auto const
            root = root_finding::newton (
                  [&] (double d)
                  {
                    return r3::pressure_dt (d, temperature) - pressure;
                  }
                , [&] (double d)
                  {
                    return
                        1 / (d * r3::isothermal_compressibility_dt (
                              d
                            , temperature
                        ));
                  }
                , density
            );
            CHECK(within_relative (density, root, tolerance (subregion)));
        };
        for (auto i = 0; i <= 200; ++i)
        {
            for (auto j = 0; j <= 100; ++j)
            {
                check (20e6 + 5e6 * i / 200, 640. + 20. * j / 100);
            }
        }
        for (auto i = 0; i <= 80; ++i)
        {
            for (auto j = 0; j <= 100; ++j)
            {
                check (21.8e6 + 0.4e6 * i / 80, 646. + 2. * j / 100);
            }
        }
        for (auto i = 0; i <= 50; ++i)
        {
            for (auto j = 0; j <= 50; ++j)
            {
                check (16.5e6 + 83.5e6 * i / 50, 623.15 + 240. * j / 50);
            }
        }
    }
    SUBCASE("Regions of the pairs of variables")
    {
        // On a grid of regions 1, 2 and 3 in (p, T), the regions given by
        // (p, h), (p, s) and (h, s) are those of (p, T), but within 0.1 K
        // of a boundary, where the boundary equations in (h, s)
        // approximate the isotherms and B23 (within 25 mK). In region 3,
        // h and s at the root of the basic equation.
            namespace
        root_finding = calculisto::root_finding;
        for (auto i = 0; i <= 100; ++i)
        {
            for (auto j = 0; j <= 100; ++j)
            {
                    auto const
                pressure = std::pow (
                      10.
                    , std::log10 (611.2127)
                    + (8. - std::log10 (611.2127)) * i / 100
                );
                    auto const
                temperature = 273.15 + 800. * j / 100;
                    auto const
                region = region_pt (pressure, temperature);
                if (
                       region < 1
                    or region > 3
                    or (
                            temperature > 273.15
                        and region_pt (pressure, temperature - 0.1) != region
                       )
                    or region_pt (pressure, temperature + 0.1) != region
                ){
                    continue;
                }
                    double
                enthalpy, entropy;
                if (region == 3)
                {
                        auto const
                    density = root_finding::newton (
                          [&] (double d)
                          {
                            return r3::pressure_dt (d, temperature) - pressure;
                          }
                        , [&] (double d)
                          {
                            return
                                1 / (d * r3::isothermal_compressibility_dt (
                                      d
                                    , temperature
                                ));
                          }
                        , r3::density_pt (pressure, temperature)
                    );
                    enthalpy = r3::massic_enthalpy_dt (density, temperature);
                    entropy = r3::massic_entropy_dt (density, temperature);
                }
                else
                {
                    enthalpy = massic_enthalpy_pt (pressure, temperature);
                    entropy = massic_entropy_pt (pressure, temperature);
                }
                INFO("p = ", pressure, ", T = ", temperature);
                CHECK(region_ph (pressure, enthalpy) == region);
                CHECK(region_ps (pressure, entropy) == region);
                CHECK(region_hs (enthalpy, entropy) == region);
            }
        }
    }
    SUBCASE("Properties of pairs of variables")
    {
        // On a grid of regions 1, 2 and 3 in (p, T), the functions of
        // (p, h), (p, s) and (h, s) against the properties at (p, T) (in
        // region 3, at the root of the basic equation), away from the
        // boundaries (0.1 K). They take the temperature (and pressure)
        // from the backward equations, which the releases keep within 25
        // mK and the like: hence errors up to (measured) 2.2e-4 on v,
        // 1.5e-3 on c_p, 4.4e-4 on w, 190 J/kg on u and h, and 0.33
        // J/(kg K) on s; 2.4e-4 on c_v, 1.1e-3 on kappa_T, 4.2e-3 on the
        // isothermal stress coefficient, 317 J/kg on g and f. alpha_v
        // crosses zero (in the liquid near 277 K): within 1e-3 relative
        // and 1e-5 /K; beta_p = alpha_v / (p kappa_T), within 1e-3
        // relative and 1e-5 / (p kappa_T). In region 3, the density comes
        // from the backward equations of the pair too (v(p, h), v(p, s) of
        // SR3-03(2014)).
            namespace
        root_finding = calculisto::root_finding;
            auto const
        volume = [] (double value, double expected)
        {
            return within_relative (value, expected, 2.5e-4);
        };
            auto const
        heat_capacity = [] (double value, double expected)
        {
            return within_relative (value, expected, 1.5e-3);
        };
            auto const
        speed = [] (double value, double expected)
        {
            return within_relative (value, expected, 5e-4);
        };
            auto const
        energy = [] (double value, double expected)
        {
            return within_relative (value, expected, 1e-12, 200.);
        };
            auto const
        entropy = [] (double value, double expected)
        {
            return within_relative (value, expected, 1e-12, 0.4);
        };
        for (auto i = 0; i <= 50; ++i)
        {
            for (auto j = 0; j <= 50; ++j)
            {
                    auto const
                p = std::pow (
                      10.
                    , std::log10 (611.2127)
                    + (8. - std::log10 (611.2127)) * i / 50
                );
                    auto const
                t = 273.15 + 800. * j / 50;
                    auto const
                region = region_pt (p, t);
                if (
                       region < 1
                    or region > 3
                    or (
                            t > 273.15
                        and region_pt (p, t - 0.1) != region
                       )
                    or region_pt (p, t + 0.1) != region
                ){
                    continue;
                }
                    auto
                d = density_pt (p, t);
                if (region == 3)
                {
                    d = root_finding::newton (
                          [&] (double x) { return r3::pressure_dt (x, t) - p; }
                        , [&] (double x)
                          {
                            return 1 / (
                                x * r3::isothermal_compressibility_dt (x, t)
                            );
                          }
                        , d
                    );
                }
                    auto const
                v = 1 / d;
#define CALCULISTO_IAPWS_PROPERTY(NAME)                                      \
                    auto const                                               \
                NAME = region == 3 ? r3::NAME##_dt (d, t) : NAME##_pt (p, t);
                CALCULISTO_IAPWS_PROPERTY(massic_internal_energy)
                CALCULISTO_IAPWS_PROPERTY(massic_enthalpy)
                CALCULISTO_IAPWS_PROPERTY(massic_entropy)
                CALCULISTO_IAPWS_PROPERTY(massic_isobaric_heat_capacity)
                CALCULISTO_IAPWS_PROPERTY(speed_of_sound)
                CALCULISTO_IAPWS_PROPERTY(massic_isochoric_heat_capacity)
                CALCULISTO_IAPWS_PROPERTY(isobaric_cubic_expansion_coefficient)
                CALCULISTO_IAPWS_PROPERTY(isothermal_compressibility)
                CALCULISTO_IAPWS_PROPERTY(relative_pressure_coefficient)
                CALCULISTO_IAPWS_PROPERTY(isothermal_stress_coefficient)
                CALCULISTO_IAPWS_PROPERTY(massic_gibbs_free_energy)
                CALCULISTO_IAPWS_PROPERTY(massic_helmholtz_free_energy)
#undef CALCULISTO_IAPWS_PROPERTY
                    auto const&
                u = massic_internal_energy;
                    auto const&
                h = massic_enthalpy;
                    auto const&
                s = massic_entropy;
                    auto const&
                cp = massic_isobaric_heat_capacity;
                    auto const&
                w = speed_of_sound;
                INFO("p = ", p, ", T = ", t, ", region ", region);
                CHECK(volume (massic_volume_ph (p, h), v));
                CHECK(volume (density_ph (p, h), d));
                CHECK(energy (massic_internal_energy_ph (p, h), u));
                CHECK(entropy (massic_entropy_ph (p, h), s));
                CHECK(heat_capacity (
                      massic_isobaric_heat_capacity_ph (p, h)
                    , cp
                ));
                CHECK(speed (speed_of_sound_ph (p, h), w));
                CHECK(volume (massic_volume_ps (p, s), v));
                CHECK(volume (density_ps (p, s), d));
                CHECK(energy (massic_internal_energy_ps (p, s), u));
                CHECK(energy (massic_enthalpy_ps (p, s), h));
                CHECK(heat_capacity (
                      massic_isobaric_heat_capacity_ps (p, s)
                    , cp
                ));
                CHECK(speed (speed_of_sound_ps (p, s), w));
                CHECK(volume (massic_volume_hs (h, s), v));
                CHECK(volume (density_hs (h, s), d));
                CHECK(energy (massic_internal_energy_hs (h, s), u));
                CHECK(heat_capacity (
                      massic_isobaric_heat_capacity_hs (h, s)
                    , cp
                ));
                CHECK(speed (speed_of_sound_hs (h, s), w));
                // The other properties, of each pair.
#define CALCULISTO_IAPWS_TEST_PAIRS(NAME, ...)                               \
                CHECK(within_relative (NAME##_ph (p, h), NAME, __VA_ARGS__)); \
                CHECK(within_relative (NAME##_ps (p, s), NAME, __VA_ARGS__)); \
                CHECK(within_relative (NAME##_hs (h, s), NAME, __VA_ARGS__));
                CALCULISTO_IAPWS_TEST_PAIRS(
                      massic_isochoric_heat_capacity
                    , 3e-4
                )
                CALCULISTO_IAPWS_TEST_PAIRS(
                      isobaric_cubic_expansion_coefficient
                    , 1e-3
                    , 1e-5
                )
                CALCULISTO_IAPWS_TEST_PAIRS(isothermal_compressibility, 1.5e-3)
                CALCULISTO_IAPWS_TEST_PAIRS(
                      relative_pressure_coefficient
                    , 1e-3
                    , 1e-5 / (p * isothermal_compressibility)
                )
                CALCULISTO_IAPWS_TEST_PAIRS(isothermal_stress_coefficient, 5e-3)
                CALCULISTO_IAPWS_TEST_PAIRS(
                      massic_gibbs_free_energy
                    , 1e-12
                    , 400.
                )
                CALCULISTO_IAPWS_TEST_PAIRS(
                      massic_helmholtz_free_energy
                    , 1e-12
                    , 400.
                )
#undef CALCULISTO_IAPWS_TEST_PAIRS
            }
        }
    }
    SUBCASE("Region 4")
    {
        // Mixtures of saturated liquid and vapour at T, p = p_sat(T), with
        // vapour fractions 0.1 to 0.9, against the mixture of the
        // saturated states of the basic equations: regions 1 and 2 below
        // 623.15 K, region 3 above (at the roots of p(rho, T) = p from the
        // backward densities on each side). Measured: below 623.15 K, the
        // functions of (p, h) and (p, s) within 2.1e-13, those of (h, s)
        // within the accuracy of T_sat(h, s) of SR4-04(2014): T 2.0e-6,
        // p 3.1e-5, v 3.0e-5, u 1.5e-7; from 623.15 K to 640 K, v 4.5e-6,
        // u, h, s 2.0e-7; above, the auxiliary equations v(p, T) near the
        // critical point: v 5.7e-4, u, h, s 2.0e-5. The other properties
        // are NaN; T_sat(h, s) holds from s''(623.15 K) up only. The
        // energies near the triple point are close to 0: within 1e-6 J/kg
        // there.
            namespace
        root_finding = calculisto::root_finding;
            auto const
        check = [&] (double temperature, double fraction)
        {
                auto const
            p = saturation_pressure_t (temperature);
                auto const
            t_sat = saturation_temperature_p (p);
                auto const
            region_3 = temperature > 623.15;
                auto const
            root = [&] (double guess)
            {
                return root_finding::newton (
                      [&] (double d)
                      {
                        return r3::pressure_dt (d, temperature) - p;
                      }
                    , [&] (double d)
                      {
                        return
                            1 / (d * r3::isothermal_compressibility_dt (
                                  d
                                , temperature
                            ));
                      }
                    , guess
                );
            };
                auto const
            liquid_density = region_3
                ? root (r3::density_pt (p, t_sat))
                : r1::density_pt (p, temperature);
                auto const
            vapour_density = region_3
                ? root (r3::density_pt (p, std::nextafter (t_sat, 1e9)))
                : r2::density_pt (p, temperature);
#define CALCULISTO_IAPWS_MIXTURE(NAME)                                       \
                auto const                                                   \
            NAME = (1 - fraction) * (region_3                                \
                ? r3::NAME##_dt (liquid_density, temperature)                \
                : r1::NAME##_pt (p, temperature)                             \
            ) + fraction * (region_3                                         \
                ? r3::NAME##_dt (vapour_density, temperature)                \
                : r2::NAME##_pt (p, temperature)                             \
            );
            CALCULISTO_IAPWS_MIXTURE(massic_internal_energy)
            CALCULISTO_IAPWS_MIXTURE(massic_enthalpy)
            CALCULISTO_IAPWS_MIXTURE(massic_entropy)
            CALCULISTO_IAPWS_MIXTURE(massic_gibbs_free_energy)
#undef CALCULISTO_IAPWS_MIXTURE
                auto const
            v = (1 - fraction) / liquid_density + fraction / vapour_density;
                auto const&
            h = massic_enthalpy;
                auto const&
            s = massic_entropy;
                auto const
            near_critical = temperature > 640;
                auto const
            volume = region_3 ? (near_critical ? 1e-3 : 1e-5) : 1e-12;
                auto const
            energy = region_3 ? (near_critical ? 5e-5 : 5e-7) : 1e-12;
            INFO("T = ", temperature, ", x = ", fraction);
            REQUIRE(region_ph (p, h) == 4);
            REQUIRE(region_ps (p, s) == 4);
            CHECK(within_relative (temperature_ph (p, h), temperature, 1e-13));
            CHECK(within_relative (temperature_ps (p, s), temperature, 1e-13));
            CHECK(within_relative (massic_volume_ph (p, h), v, volume));
            CHECK(within_relative (density_ph (p, h), 1 / v, volume));
            CHECK(within_relative (massic_volume_ps (p, s), v, volume));
            CHECK(within_relative (
                  massic_internal_energy_ph (p, h)
                , massic_internal_energy
                , energy
                , 1e-6
            ));
            CHECK(within_relative (massic_entropy_ph (p, h), s, energy, 1e-9));
            CHECK(within_relative (massic_enthalpy_ps (p, s), h, energy, 1e-6));
            CHECK(within_relative (
                  massic_gibbs_free_energy_ps (p, s)
                , massic_gibbs_free_energy
                , energy
                , 1e-6
            ));
            CHECK(std::isnan (massic_isobaric_heat_capacity_ph (p, h)));
            CHECK(std::isnan (speed_of_sound_ps (p, s)));
            if (s < 5.210887825e3)
            {
                // Out of the range of T_sat(h, s).
                CHECK(region_hs (h, s) == 0);
                CHECK(std::isnan (temperature_hs (h, s)));
                return;
            }
            REQUIRE(region_hs (h, s) == 4);
            CHECK(within_relative (temperature_hs (h, s), temperature, 3e-6));
            CHECK(within_relative (pressure_hs (h, s), p, 5e-5));
            CHECK(within_relative (massic_volume_hs (h, s), v, 5e-5));
            CHECK(within_relative (
                  massic_internal_energy_hs (h, s)
                , massic_internal_energy
                , 5e-7
            ));
            CHECK(std::isnan (massic_isobaric_heat_capacity_hs (h, s)));
        };
        for (auto i = 0; i <= 100; ++i)
        {
            for (auto j = 1; j <= 9; ++j)
            {
                check (273.16 + (640. - 273.16) * i / 100, j / 10.);
            }
        }
        for (auto i = 1; i <= 13; ++i)
        {
            for (auto j = 1; j <= 9; ++j)
            {
                check (640. + 0.5 * i, j / 10.);
            }
        }
    }
    SUBCASE("iapws-r7-region-5")
    {
        CHECK(within_relative (
              r5::massic_volume_pt (0.5e6, 1500.)
            , 0.138455090e1
            , 5e-9
        ));
        CHECK(within_relative (
              r5::massic_volume_pt (30.e6, 1500.)
            , 0.230761299e-1
            , 5e-9
        ));
        CHECK(within_relative (
              r5::massic_volume_pt (30.e6, 2000.)
            , 0.311385219e-1
            , 5e-9
        ));
        CHECK(within_relative (
              r5::massic_enthalpy_pt (0.5e6, 1500.)
            , 0.521976855e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r5::massic_enthalpy_pt (30.e6, 1500.)
            , 0.516723514e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r5::massic_enthalpy_pt (30.e6, 2000.)
            , 0.657122604e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r5::massic_internal_energy_pt (0.5e6, 1500.)
            , 0.452749310e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r5::massic_internal_energy_pt (30.e6, 1500.)
            , 0.447495124e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r5::massic_internal_energy_pt (30.e6, 2000.)
            , 0.563707038e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r5::massic_entropy_pt (0.5e6, 1500.)
            , 0.965408875e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r5::massic_entropy_pt (30.e6, 1500.)
            , 0.772970133e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r5::massic_entropy_pt (30.e6, 2000.)
            , 0.853640523e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r5::massic_isobaric_heat_capacity_pt (0.5e6, 1500.)
            , 0.261609445e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r5::massic_isobaric_heat_capacity_pt (30.e6, 1500.)
            , 0.272724317e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r5::massic_isobaric_heat_capacity_pt (30.e6, 2000.)
            , 0.288569882e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              r5::speed_of_sound_pt (0.5e6, 1500.)
            , 0.917068690e3
            , 5e-9
        ));
        CHECK(within_relative (
              r5::speed_of_sound_pt (30.e6, 1500.)
            , 0.928548002e3
            , 5e-9
        ));
        CHECK(within_relative (
              r5::speed_of_sound_pt (30.e6, 2000.)
            , 0.106736948e4
            , 5e-9
        ));
    };
    SUBCASE("region P-T")
    {
        CHECK(within_relative (
              boundary_23_pressure_t (0.623150000e3)
            , 0.165291643e8
            , 5e-9
        ));
        CHECK(within_relative (
              boundary_23_temperature_p (0.165291643e8)
            , 0.623150000e3
            , 5e-9
        ));
        CHECK(region_pt (50e6, 280.) == 1);
        CHECK(region_pt (50e6, 1070.) == 2);
        CHECK(region_pt (50e6, 630.) == 3);
        CHECK(region_pt (10e6, 1100.) == 5);
        // The constants of the saturation pressure, printed with 17 digits
        // from the same computation. Where the compiler contracts a * b + c
        // into a fused multiply-add (clang on arm64), the function rounds
        // differently: by 23 ulps at 623.15 K with clang++ -mfma on x86-64.
        // The formula cancels terms: the value computed in long double is
        // 55 ulps away without contraction and 32 with it at 623.15 K, 10
        // and 18 at 273.15 K.
            auto const
        ulps = [] (double value, double expected)
        {
                auto const
            ulp = std::nextafter (
                  std::fabs (expected)
                , std::numeric_limits <double>::infinity ()
            ) - std::fabs (expected);
            return std::fabs (value - expected) / ulp;
        };
            auto const
        p_623_15 = saturation_pressure_t (opaque <double> (623.15));
            auto const
        p_273_15 = saturation_pressure_t (opaque <double> (273.15));
        CHECK(ulps (detail::p_s_623_15, p_623_15) <= 64);
        CHECK(ulps (detail::p_s_273_15, p_273_15) <= 64);
    }
    SUBCASE("saturation line at (p T)")
    {
        // Both regions 1 and 2 include the saturation line: it is region 1,
        // the liquid, at every temperature, and region 2 just below.
        for (auto t = 273.16; t <= 623.15; t += 0.37)
        {
                auto const
            pressure = saturation_pressure_t (opaque <double> (t));
            INFO("T = ", t);
            CHECK(region_pt (pressure, t) == 1);
            CHECK(region_pt (std::nextafter (pressure, 0.), t) == 2);
            CHECK(density_pt (pressure, t) == r1::density_pt (pressure, t));
        }
    }
    SUBCASE("outside the ranges")
    {
        // The regions are 0, and the general functions NaN, outside the
        // range of IF97 and of its backward equations, and for NaN
        // arguments.
            auto const
        nan = std::numeric_limits <double>::quiet_NaN ();
        // At (p, T): 0 < p <= 100 MPa from 273.15 K to 1073.15 K, p <= 50
        // MPa up to 2273.15 K.
        for (auto const& [p, t]: {
              std::pair { nan, 300. }
            , std::pair { 1e5, nan }
            , std::pair { 0., 300. }
            , std::pair { -1., 300. }
            , std::pair { std::nextafter (100e6, 1e9), 300. }
            , std::pair { 1e5, std::nextafter (273.15, 0.) }
            , std::pair { 1e5, std::nextafter (2273.15, 1e4) }
            , std::pair { std::nextafter (50e6, 1e9), 1500. }
            , std::pair { std::numeric_limits <double>::infinity (), 300. }
        })
        {
            INFO("p = ", p, ", T = ", t);
            CHECK(region_pt (opaque <double> (p), t) == 0);
            CHECK(std::isnan (density_pt (opaque <double> (p), t)));
            CHECK(std::isnan (massic_enthalpy_tp (t, opaque <double> (p))));
        }
        CHECK(region_pt (100e6, 273.15) == 1);
        CHECK(region_pt (100e6, 700.) == 3);
        CHECK(region_pt (100e6, 1073.15) == 2);
        CHECK(region_pt (50e6, 2273.15) == 5);
        CHECK(region_pt (std::numeric_limits <double>::min (), 300.) == 2);
        // At (p, h) and (p, s): 0 < p <= 100 MPa, between the isotherms
        // 273.15 K and 1073.15 K.
        for (auto const& p: { 100., 1e5, 1e7, 100e6 })
        {
            INFO("p = ", p);
                auto const
            region_low = p >= saturation_pressure_t (273.15) ? 1 : 2;
                auto const
            h_low = region_low == 1
                ? r1::massic_enthalpy_pt (p, 273.15)
                : r2::massic_enthalpy_pt (p, 273.15);
                auto const
            s_low = region_low == 1
                ? r1::massic_entropy_pt (p, 273.15)
                : r2::massic_entropy_pt (p, 273.15);
                auto const
            h_high = r2::massic_enthalpy_pt (p, 1073.15);
                auto const
            s_high = r2::massic_entropy_pt (p, 1073.15);
            CHECK(region_ph (p, opaque <double> (h_low)) == region_low);
            CHECK(region_ph (p, opaque <double> (h_high)) == 2);
            CHECK(region_ps (p, opaque <double> (s_low)) == region_low);
            CHECK(region_ps (p, opaque <double> (s_high)) == 2);
            for (auto const& h: {
                  std::nextafter (h_low, -1e9)
                , std::nextafter (h_high, 1e9)
                , nan
            })
            {
                CHECK(region_ph (p, opaque <double> (h)) == 0);
                CHECK(std::isnan (temperature_ph (p, opaque <double> (h))));
                CHECK(std::isnan (density_hp (opaque <double> (h), p)));
            }
            for (auto const& s: {
                  std::nextafter (s_low, -1e9)
                , std::nextafter (s_high, 1e9)
                , nan
            })
            {
                CHECK(region_ps (p, opaque <double> (s)) == 0);
                CHECK(std::isnan (temperature_ps (p, opaque <double> (s))));
                CHECK(std::isnan (massic_enthalpy_sp (opaque <double> (s), p)));
            }
        }
        for (auto const& p: { nan, 0., std::nextafter (100e6, 1e9) })
        {
            INFO("p = ", p);
            CHECK(region_ph (opaque <double> (p), 1e6) == 0);
            CHECK(region_ps (opaque <double> (p), 3e3) == 0);
            CHECK(std::isnan (temperature_ph (opaque <double> (p), 1e6)));
            CHECK(std::isnan (temperature_ps (opaque <double> (p), 3e3)));
        }
        // At (h, s): the pressure and temperature of the backward equations
        // within 0 < p <= 100 MPa and 273.15 K <= T <= 1073.15 K, within
        // their accuracy (25 mK, 1e-3 relative); not the states of region 5,
        // where the equations of region 2 would be extrapolated far out of
        // their range, nor the two-phase states below s''(623.15 K).
        for (auto const& t: { 1073.2, 1200., 2273.15 })
        {
            for (auto const& p: { 1e3, 1e6, 50e6 })
            {
                    auto const
                h = r5::massic_enthalpy_pt (p, t);
                    auto const
                s = r5::massic_entropy_pt (p, t);
                INFO("p = ", p, ", T = ", t);
                CHECK(region_hs (opaque <double> (h), s) == 0);
                CHECK(std::isnan (temperature_hs (opaque <double> (h), s)));
                CHECK(std::isnan (pressure_sh (s, opaque <double> (h))));
                CHECK(std::isnan (density_hs (opaque <double> (h), s)));
            }
        }
        for (auto const& t: { 273.16, 400., 623.15 })
        {
            for (auto const& x: { 0.01, 0.1, 0.5 })
            {
                    auto const
                p = saturation_pressure_t (t);
                    auto const
                h =
                      (1 - x) * r1::massic_enthalpy_pt (p, t)
                    + x * r2::massic_enthalpy_pt (p, t);
                    auto const
                s =
                      (1 - x) * r1::massic_entropy_pt (p, t)
                    + x * r2::massic_entropy_pt (p, t);
                INFO("T = ", t, ", x = ", x);
                if (s >= 5.210887825e3) continue;
                CHECK(region_hs (opaque <double> (h), s) == 0);
                CHECK(std::isnan (temperature_hs (opaque <double> (h), s)));
                CHECK(std::isnan (
                    massic_internal_energy_hs (opaque <double> (h), s)
                ));
            }
        }
        for (auto const& [h, s]: {
              std::pair { nan, 4e3 }
            , std::pair { 2e6, nan }
            , std::pair { -1e6, 4e3 }
            , std::pair { 2e6, -1e3 }
            , std::pair { 1e7, 4e3 }
            // Below the isotherm 273.15 K, in the two-phase region:
            // T_sat(h, s) = 92 K.
            , std::pair { 1e5, 6e3 }
            // The liquid above 100 MPa, and below 273.15 K.
            , std::pair {
                  r1::massic_enthalpy_pt (150e6, 300.)
                , r1::massic_entropy_pt (150e6, 300.)
              }
            , std::pair {
                  r1::massic_enthalpy_pt (10e6, 260.)
                , r1::massic_entropy_pt (10e6, 260.)
              }
        })
        {
            INFO("h = ", h, ", s = ", s);
            CHECK(region_hs (opaque <double> (h), s) == 0);
            CHECK(std::isnan (temperature_hs (opaque <double> (h), s)));
            CHECK(std::isnan (massic_volume_hs (opaque <double> (h), s)));
        }
        // On the isotherm 273.15 K, the backward temperature is below it
        // (SR4-04(2014)'s test value at (1 J/kg, 0): 273.139 K), within the
        // accuracy of the backward equations; and so is the backward
        // pressure at 100 MPa.
        CHECK(region_hs (opaque <double> (0.001e3), 0.) == 1);
        for (auto const& t: { 273.15, 300., 600. })
        {
                auto const
            h = r1::massic_enthalpy_pt (100e6, t);
                auto const
            s = r1::massic_entropy_pt (100e6, t);
            INFO("T = ", t);
            CHECK(region_hs (opaque <double> (h), s) == 1);
            CHECK(not std::isnan (temperature_hs (opaque <double> (h), s)));
        }
    }
    SUBCASE("region H-S")
    {
        CHECK(within_relative (detail::h_p_1_s (1.0e3), 3.085509647e5, 5e-10));
        CHECK(within_relative (detail::h_p_1_s (2.0e3), 7.006304472e5, 5e-10));
        CHECK(within_relative (detail::h_p_1_s (3.0e3), 1.198359754e6, 5e-10));
        CHECK(within_relative (detail::h_p_3a_s (3.8e3), 1.685025565e6, 5e-10));
        CHECK(within_relative (detail::h_p_3a_s (4.0e3), 1.816891476e6, 5e-10));
        CHECK(within_relative (detail::h_p_3a_s (4.2e3), 1.949352563e6, 5e-10));
        CHECK(within_relative (
              detail::h_pp_2ab_s (7.0e3)
            , 2.723729985e6
            , 5e-10
        ));
        CHECK(within_relative (
              detail::h_pp_2ab_s (8.0e3)
            , 2.599047210e6
            , 5e-10
        ));
        CHECK(within_relative (
              detail::h_pp_2ab_s (9.0e3)
            , 2.511861477e6
            , 5e-10
        ));
        CHECK(within_relative (
              detail::h_pp_2c3b_s (5.5e3)
            , 2.687693850e6
            , 5e-10
        ));
        CHECK(within_relative (
              detail::h_pp_2c3b_s (5.0e3)
            , 2.451623609e6
            , 5e-10
        ));
        CHECK(within_relative (
              detail::h_pp_2c3b_s (4.5e3)
            , 2.144360448e6
            , 5e-10
        ));
        CHECK(within_relative (detail::h_b13_s (3.7e3), 1.632525047e6, 5e-10));
        CHECK(within_relative (detail::h_b13_s (3.6e3), 1.593027214e6, 5e-10));
        CHECK(within_relative (detail::h_b13_s (3.5e3), 1.566104611e6, 5e-10));
        CHECK(within_relative (
              detail::t_b23_hs (2600e3, 5.10e3)
            , 7.135259364e2
            , 5e-10
        ));
        CHECK(within_relative (
              detail::t_b23_hs (2700e3, 5.15e3)
            , 7.685345532e2
            , 5e-10
        ));
        CHECK(within_relative (
              detail::t_b23_hs (2800e3, 5.20e3)
            , 8.176202120e2
            , 5e-10
        ));
        CHECK(region_hs (0.001e3,    0.) == 1);
        CHECK(region_hs (   90e3,    0.) == 1);
        CHECK(region_hs ( 1500e3, 3.4e3) == 1);
        CHECK(region_hs ( 2800e3, 6.5e3) == 2);
        CHECK(region_hs ( 2800e3, 9.5e3) == 2);
        CHECK(region_hs ( 4100e3, 9.5e3) == 2);
        CHECK(region_hs ( 2800e3, 6.0e3) == 2);
        CHECK(region_hs ( 3600e3, 6.0e3) == 2);
        CHECK(region_hs ( 3600e3, 7.0e3) == 2);
        CHECK(region_hs ( 2800e3, 5.1e3) == 2);
        CHECK(region_hs ( 2800e3, 5.8e3) == 2);
        CHECK(region_hs ( 3400e3, 5.8e3) == 2);
        CHECK(region_hs ( 1700e3, 3.8e3) == 3);
        CHECK(region_hs ( 2000e3, 4.2e3) == 3);
        CHECK(region_hs ( 2100e3, 4.3e3) == 3);
        CHECK(region_hs ( 2600e3, 5.1e3) == 3);
        CHECK(region_hs ( 2400e3, 4.7e3) == 3);
        CHECK(region_hs ( 2700e3, 5.0e3) == 3);
        CHECK(region_hs ( 1800e3, 5.3e3) == 4);
        CHECK(region_hs ( 2400e3, 6.0e3) == 4);
        CHECK(region_hs ( 2500e3, 5.5e3) == 4);
    }
    SUBCASE("region P-H")
    {
        CHECK(region_ph (    3e6,  500e3) == 1);
        CHECK(region_ph (   80e6,  500e3) == 1);
        CHECK(region_ph (   80e6, 1500e3) == 1);
        CHECK(region_ph (0.001e6, 3000e3) == 2);
        CHECK(region_ph (    3e6, 3000e3) == 2);
        CHECK(region_ph (    3e6, 4000e3) == 2);
        CHECK(region_ph (    5e6, 3500e3) == 2);
        CHECK(region_ph (    5e6, 4000e3) == 2);
        CHECK(region_ph (   25e6, 3500e3) == 2);
        CHECK(region_ph (   40e6, 2700e3) == 2);
        CHECK(region_ph (   60e6, 2700e3) == 2);
        CHECK(region_ph (   60e6, 3200e3) == 2);
        CHECK(region_ph (   20e6, 1700e3) == 3);
        CHECK(region_ph (   50e6, 2000e3) == 3);
        CHECK(region_ph (  100e6, 2100e3) == 3);
        CHECK(region_ph (   20e6, 2500e3) == 3);
        CHECK(region_ph (   50e6, 2400e3) == 3);
        CHECK(region_ph (  100e6, 2700e3) == 3);
        // 4?
    }
    SUBCASE("region P-S")
    {
        CHECK(region_ps (    3e6,  0.5e3) == 1);
        CHECK(region_ps (   80e6,  0.5e3) == 1);
        CHECK(region_ps (   80e6,  3.0e3) == 1);
        CHECK(region_ps (  0.1e6,  7.5e3) == 2);
        CHECK(region_ps (  0.1e6,    8e3) == 2);
        CHECK(region_ps (  2.5e6,    8e3) == 2);
        CHECK(region_ps (    8e6,    6e3) == 2);
        CHECK(region_ps (    8e6,  7.5e3) == 2);
        CHECK(region_ps (   90e6,    6e3) == 2);
        CHECK(region_ps (   20e6, 5.75e3) == 2);
        CHECK(region_ps (   80e6, 5.25e3) == 2);
        CHECK(region_ps (   80e6, 5.75e3) == 2);
        CHECK(region_ps (   20e6,  3.8e3) == 3);
        CHECK(region_ps (   50e6,  3.6e3) == 3);
        CHECK(region_ps (  100e6,  4.0e3) == 3);
        CHECK(region_ps (   20e6,  5.0e3) == 3);
        CHECK(region_ps (   50e6,  4.5e3) == 3);
        CHECK(region_ps (  100e6,  5.0e3) == 3);
        // 4?
    }
    SUBCASE("functions of swapped variables")
    {
        // The functions of (T, p), (h, p), (s, p) and (s, h) are those of
        // (p, T), (p, h), (p, s) and (h, s): in regions 1, 2, 3, and in the
        // two-phase region at 1 MPa.
        for (auto const& [p_value, t_value, mix]: {
              std::tuple { 1e5, 300., 0. }
            , std::tuple { 1e6, 500., 0. }
            , std::tuple { 30e6, 650., 0. }
            , std::tuple { 80e6, 700., 0. }
            , std::tuple { 10e6, 900., 0. }
            , std::tuple { 1e6, 0., 0.25 }
            , std::tuple { 1e6, 0., 0.75 }
        })
        {
                auto const
            p = opaque <double> (p_value);
                auto const
            t = opaque <double> (t_value);
            // In the two-phase region, h is that of a mixture with a mass
            // fraction mix of vapour.
                auto const
            h = mix == 0
                ? massic_enthalpy_pt (p, t)
                : (1 - mix) * r1::massic_enthalpy_pt (
                      p
                    , saturation_temperature_p (p)
                  )
                  + mix * r2::massic_enthalpy_pt (
                      p
                    , saturation_temperature_p (p)
                  );
                auto const
            s = massic_entropy_ph (p, h);
            // The same value, or NaN for both (e.g. the heat capacities in
            // the two-phase region, and the functions of (h, s) below
            // s''(623.15 K)).
                auto const
            same = [] (double a, double b)
            {
                return a == b or (std::isnan (a) and std::isnan (b));
            };
            INFO("p = ", p, ", h = ", h, ", s = ", s);
            CHECK(same (massic_entropy_hp (h, p), massic_entropy_ph (p, h)));
            CHECK(same (massic_enthalpy_sp (s, p), massic_enthalpy_ps (p, s)));
            CHECK(same (temperature_hp (h, p), temperature_ph (p, h)));
            CHECK(same (temperature_sp (s, p), temperature_ps (p, s)));
            CHECK(same (temperature_sh (s, h), temperature_hs (h, s)));
            CHECK(same (pressure_sh (s, h), pressure_hs (h, s)));
            if (mix == 0)
            {
                CHECK(same (
                      massic_enthalpy_tp (t, p)
                    , massic_enthalpy_pt (p, t)
                ));
                CHECK(same (
                      massic_entropy_tp (t, p)
                    , massic_entropy_pt (p, t)
                ));
            }
#define CALCULISTO_IAPWS_TEST_FUNCTION(NAME)                                 \
            CHECK(same (NAME##_hp (h, p), NAME##_ph (p, h)));                \
            CHECK(same (NAME##_sp (s, p), NAME##_ps (p, s)));                \
            CHECK(same (NAME##_sh (s, h), NAME##_hs (h, s)));                \
            if (mix == 0)                                                    \
            {                                                                \
                CHECK(same (NAME##_tp (t, p), NAME##_pt (p, t)));            \
            }
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_volume)
            CALCULISTO_IAPWS_TEST_FUNCTION(density)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_internal_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_gibbs_free_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_helmholtz_free_energy)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_isobaric_heat_capacity)
            CALCULISTO_IAPWS_TEST_FUNCTION(massic_isochoric_heat_capacity)
            CALCULISTO_IAPWS_TEST_FUNCTION(speed_of_sound)
            CALCULISTO_IAPWS_TEST_FUNCTION(isobaric_cubic_expansion_coefficient)
            CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_compressibility)
            CALCULISTO_IAPWS_TEST_FUNCTION(isothermal_stress_coefficient)
            CALCULISTO_IAPWS_TEST_FUNCTION(relative_pressure_coefficient)
#undef CALCULISTO_IAPWS_TEST_FUNCTION
        }
    }
    SUBCASE("main API")
    {
        auto const t = 300.;
        auto const p = 3e6;
        auto const h = 1e6;
        auto const s = 1e3;
        // dp ?
        // pt
        massic_volume_pt                 (p, t);
        density_pt                       (p, t);
        massic_enthalpy_pt               (p, t);
        massic_internal_energy_pt        (p, t);
        massic_entropy_pt                (p, t);
        massic_isobaric_heat_capacity_pt (p, t);
        speed_of_sound_pt                (p, t);
        // hs
        pressure_hs                      (h, s);
        temperature_hs                   (h, s);
        massic_volume_hs                 (h, s);
        density_hs                       (h, s);
        massic_internal_energy_hs        (h, s);
        massic_isobaric_heat_capacity_hs (h, s);
        speed_of_sound_hs                (h, s);
        // ph
        temperature_ph                   (p, h);
        massic_volume_ph                 (p, h);
        density_ph                       (p, h);
        massic_internal_energy_ph        (p, h);
        massic_entropy_ph                (p, h);
        massic_isobaric_heat_capacity_ph (p, h);
        speed_of_sound_ph                (p, h);
        // ps
        temperature_ps                   (p, s);
        massic_volume_ps                 (p, s);
        density_ps                       (p, s);
        massic_enthalpy_ps               (p, s);
        massic_internal_energy_ps        (p, s);
        massic_isobaric_heat_capacity_ps (p, s);
        speed_of_sound_ps                (p, s);

        CHECK(within_relative (
              massic_enthalpy_pt (0.0035e6, 300.)
            , 0.254991145e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_enthalpy_pt (0.0035e6, 700.)
            , 0.333568375e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_enthalpy_pt (0.5e6, 1500.)
            , 0.521976855e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_enthalpy_pt (3. * 1e6, 300.)
            , 0.115331273e3 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_enthalpy_pt (3. * 1e6, 500.)
            , 0.975542239e3 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_enthalpy_pt (30.e6, 1500.)
            , 0.516723514e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_enthalpy_pt (30.e6, 2000.)
            , 0.657122604e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_enthalpy_pt (30e6, 700.)
            , 0.263149474e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_enthalpy_pt (80. * 1e6, 300.)
            , 0.184142828e3 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_entropy_pt (0.0035e6, 300.)
            , 0.852238967e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_entropy_pt (0.0035e6, 700.)
            , 0.101749996e2 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_entropy_pt (0.5e6, 1500.)
            , 0.965408875e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_entropy_pt (3. * 1e6, 300.)
            , 0.392294792 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_entropy_pt (3. * 1e6, 500.)
            , 0.258041912e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_entropy_pt (30.e6, 1500.)
            , 0.772970133e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_entropy_pt (30.e6, 2000.)
            , 0.853640523e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_entropy_pt (30e6, 700.)
            , 0.517540298e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_entropy_pt (80. * 1e6, 300.)
            , 0.368563852 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_internal_energy_pt (0.0035e6, 300.)
            , 0.241169160e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_internal_energy_pt (0.0035e6, 700.)
            , 0.301262819e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_internal_energy_pt (0.5e6, 1500.)
            , 0.452749310e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_internal_energy_pt (3. * 1e6, 300.)
            , 0.112324818e3 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_internal_energy_pt (3. * 1e6, 500.)
            , 0.971934985e3 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_internal_energy_pt (30.e6, 1500.)
            , 0.447495124e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_internal_energy_pt (30.e6, 2000.)
            , 0.563707038e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_internal_energy_pt (30e6, 700.)
            , 0.246861076e4 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_internal_energy_pt (80. * 1e6, 300.)
            , 0.106448356e3 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_isobaric_heat_capacity_pt (0.0035e6, 300.)
            , 0.191300162e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_isobaric_heat_capacity_pt (0.0035e6, 700.)
            , 0.208141274e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_isobaric_heat_capacity_pt (0.5e6, 1500.)
            , 0.261609445e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_isobaric_heat_capacity_pt (3. * 1e6, 300.)
            , 0.417301218e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_isobaric_heat_capacity_pt (3. * 1e6, 500.)
            , 0.465580682e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_isobaric_heat_capacity_pt (30.e6, 1500.)
            , 0.272724317e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_isobaric_heat_capacity_pt (30.e6, 2000.)
            , 0.288569882e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_isobaric_heat_capacity_pt (30e6, 700.)
            , 0.103505092e2 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_isobaric_heat_capacity_pt (80. * 1e6, 300.)
            , 0.401008987e1 * 1e3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_volume_ph (100e6, 2100e3)
            , 1.676229776e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_ph (100e6, 2700e3)
            , 2.404234998e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_ph (20e6, 1700e3)
            , 1.749903962e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_ph (20e6, 2500e3)
            , 6.670547043e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_ph (50e6, 2000e3)
            , 1.908139035e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_ph (50e6, 2400e3)
            , 2.801244590e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_ps (100e6, 4.0e3)
            , 1.555893131e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_ps (100e6, 5.0e3)
            , 2.449610757e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_ps (20e6, 3.8e3)
            , 1.733791463e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_ps (20e6, 5.0e3)
            , 6.262101987e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_ps (50e6, 3.6e3)
            , 1.469680170e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_ps (50e6, 4.5e3)
            , 2.332634294e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (0.0035e6, 300.)
            , 0.394913866e2
            , 5e-9
        ));
        CHECK(within_relative (
              massic_volume_pt (0.0035e6, 700.)
            , 0.923015898e2
            , 5e-9
        ));
        CHECK(within_relative (
              massic_volume_pt (0.5e6, 1500.)
            , 0.138455090e1
            , 5e-9
        ));
        CHECK(within_relative (
              massic_volume_pt (17.0e6, 626.00)
            , 8.483262001e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (19.1e6, 635.00)
            , 1.932829079e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (20.0e6, 630.00)
            , 1.761696406e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (20.0e6, 638.00)
            , 1.985387227e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (20.0e6, 640.00)
            , 6.227528101e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (21.1e6, 640.00)
            , 1.970999272e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (21.1e6, 644.00)
            , 5.251009921e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (21.5e6, 644.60)
            , 2.268366647e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (21.8e6, 643.00)
            , 2.043919161e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (21.8e6, 648.00)
            , 5.256844741e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.064e6, 647.05)
            , 2.717655648e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.064e6, 647.15)
            , 3.701940010e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.0e6, 646.10)
            , 2.296350553e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.0e6, 646.84)
            , 2.698354719e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.0e6, 646.89)
            , 3.798732962e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.11e6, 648.00)
            , 4.528072649e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.15e6, 647.50)
            , 3.694032281e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.3e6, 647.90)
            , 2.811424405e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.3e6, 648.10)
            , 3.622226305e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.3e6, 649.00)
            , 4.556905799e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.5e6, 648.60)
            , 2.832373260e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.6e6, 646.00)
            , 2.117860851e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.6e6, 648.60)
            , 2.533063780e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.6e6, 649.00)
            , 2.923432711e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.6e6, 649.10)
            , 3.131208996e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.6e6, 649.40)
            , 3.715596186e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.8e6, 649.30)
            , 2.572971781e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.8e6, 649.70)
            , 2.913311494e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.8e6, 649.90)
            , 3.221160278e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (22.8e6, 650.20)
            , 3.664754790e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (23.0e6, 646.00)
            , 2.062374674e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (23.0e6, 660.00)
            , 6.109525997e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (23.5e6, 655.00)
            , 4.545001142e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (23.6e6, 649.00)
            , 2.163198378e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (23.6e6, 652.00)
            , 2.651081407e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (23.6e6, 653.00)
            , 3.273916816e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (24.0e6, 650.00)
            , 2.166044161e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (24.0e6, 654.00)
            , 2.967802335e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (24.0e6, 655.00)
            , 3.550329864e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (24.0e6, 660.00)
            , 5.100267704e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (24.0e6, 670.00)
            , 6.427325645e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (26.0e6, 656.00)
            , 2.245587720e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (26.0e6, 661.00)
            , 2.970225962e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (26.0e6, 671.00)
            , 5.019029401e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (3. * 1e6, 300.)
            , 0.100215168e-2
            , 5e-9
        ));
        CHECK(within_relative (
              massic_volume_pt (3. * 1e6, 500.)
            , 0.120241800e-2
            , 5e-9
        ));
        CHECK(within_relative (
              massic_volume_pt (30.0e6, 650.00)
            , 1.819560617e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (30.0e6, 670.00)
            , 2.506897702e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (30.0e6, 675.00)
            , 3.004627086e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (30.0e6, 690.00)
            , 4.656470142e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (30.e6, 1500.)
            , 0.230761299e-1
            , 5e-9
        ));
        CHECK(within_relative (
              massic_volume_pt (30.e6, 2000.)
            , 0.311385219e-1
            , 5e-9
        ));
        CHECK(within_relative (
              massic_volume_pt (30e6, 700.)
            , 0.542946619e-2
            , 5e-9
        ));
        CHECK(within_relative (
              massic_volume_pt (50.0e6, 630.00)
            , 1.470853100e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (50.0e6, 710.00)
            , 2.204728587e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (80. * 1e6, 300.)
            , 0.971180894e-3
            , 5e-9
        ));
        CHECK(within_relative (
              massic_volume_pt (80.0e6, 670.00)
            , 1.503831359e-3
            , 5e-10
        ));
        CHECK(within_relative (
              massic_volume_pt (80.0e6, 750.00)
            , 1.973692940e-3
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (0.001e3, 0.)
            , 9.800980612e2
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (1500e3, 3.4e3)
            , 5.868294423e7
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (1700e3, 3.8e3)
            , 2.555703246e7
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (2000e3, 4.2e3)
            , 4.540873468e7
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (2100e3, 4.3e3)
            , 6.078123340e7
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (2400e3, 4.7e3)
            , 6.363924887e7
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (2600e3, 5.1e3)
            , 3.434999263e7
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (2700e3, 5.0e3)
            , 8.839043281e7
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (2800e3, 5.1e3)
            , 9.439202060e7
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (2800e3, 5.8e3)
            , 8.414574124e6
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (2800e3, 6.0e3)
            , 4.793911442e6
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (2800e3, 6.5e3)
            , 1.371012767e6
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (2800e3, 9.5e3)
            , 1.879743844e3
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (3400e3, 5.8e3)
            , 8.376903879e7
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (3600e3, 6.0e3)
            , 8.395519209e7
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (3600e3, 7.0e3)
            , 7.527161441e6
            , 5e-10
        ));
        CHECK(within_relative (
              pressure_hs (4100e3, 9.5e3)
            , 1.024788997e5
            , 5e-10
        ));
        CHECK(within_relative (pressure_hs (90e3, 0.), 9.192954727e7, 5e-10));
        CHECK(within_relative (
              speed_of_sound_pt (0.0035e6, 300.)
            , 0.427920172e3
            , 5e-9
        ));
        CHECK(within_relative (
              speed_of_sound_pt (0.0035e6, 700.)
            , 0.644289068e3
            , 5e-9
        ));
        CHECK(within_relative (
              speed_of_sound_pt (0.5e6, 1500.)
            , 0.917068690e3
            , 5e-9
        ));
        CHECK(within_relative (
              speed_of_sound_pt (3. * 1e6, 300.)
            , 0.150773921e4
            , 5e-9
        ));
        CHECK(within_relative (
              speed_of_sound_pt (3. * 1e6, 500.)
            , 0.124071337e4
            , 5e-9
        ));
        CHECK(within_relative (
              speed_of_sound_pt (30.e6, 1500.)
            , 0.928548002e3
            , 5e-9
        ));
        CHECK(within_relative (
              speed_of_sound_pt (30.e6, 2000.)
            , 0.106736948e4
            , 5e-9
        ));
        CHECK(within_relative (
              speed_of_sound_pt (30e6, 700.)
            , 0.480386523e3
            , 5e-9
        ));
        CHECK(within_relative (
              speed_of_sound_pt (80. * 1e6, 300.)
            , 0.163469054e4
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ph (0.001e6, 3000e3)
            , 0.534433241e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ph (100e6, 2100e3)
            , 7.336163014e2
            , 5e-10
        ));
        CHECK(within_relative (
              temperature_ph (100e6, 2700e3)
            , 8.420460876e2
            , 5e-10
        ));
        CHECK(within_relative (
              temperature_ph (20e6, 1700e3)
            , 6.293083892e2
            , 5e-10
        ));
        CHECK(within_relative (
              temperature_ph (20e6, 2500e3)
            , 6.418418053e2
            , 5e-10
        ));
        CHECK(within_relative (
              temperature_ph (25e6, 3500e3)
            , 0.875279054e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ph (3e6, 3000e3)
            , 0.575373370e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ph (3e6, 4000e3)
            , 0.101077577e4
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ph (3e6, 500e3)
            , 0.391798509e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ph (40e6, 2700e3)
            , 0.743056411e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ph (50e6, 2000e3)
            , 6.905718338e2
            , 5e-10
        ));
        CHECK(within_relative (
              temperature_ph (50e6, 2400e3)
            , 7.351848618e2
            , 5e-10
        ));
        CHECK(within_relative (
              temperature_ph (5e6, 3500e3)
            , 0.801299102e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ph (5e6, 4000e3)
            , 0.101531583e4
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ph (60e6, 2700e3)
            , 0.791137067e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ph (60e6, 3200e3)
            , 0.882756860e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ph (80e6, 1500e3)
            , 0.611041229e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ph (80e6, 500e3)
            , 0.378108626e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ps (0.1e6, 7.5e3)
            , 0.399517097e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ps (0.1e6, 8e3)
            , 0.514127081e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ps (100e6, 4.0e3)
            , 7.056880237e2
            , 5e-10
        ));
        CHECK(within_relative (
              temperature_ps (100e6, 5.0e3)
            , 8.474332825e2
            , 5e-10
        ));
        CHECK(within_relative (
              temperature_ps (2.5e6, 8e3)
            , 0.103984917e4
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ps (20e6, 3.8e3)
            , 6.282959869e2
            , 5e-10
        ));
        CHECK(within_relative (
              temperature_ps (20e6, 5.0e3)
            , 6.401176443e2
            , 5e-10
        ));
        CHECK(within_relative (
              temperature_ps (20e6, 5.75e3)
            , 0.697992849e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ps (3e6, 0.5e3)
            , 0.307842258e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ps (50e6, 3.6e3)
            , 6.297158726e2
            , 5e-10
        ));
        CHECK(within_relative (
              temperature_ps (50e6, 4.5e3)
            , 7.163687517e2
            , 5e-10
        ));
        CHECK(within_relative (
              temperature_ps (80e6, 0.5e3)
            , 0.309979785e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ps (80e6, 3.0e3)
            , 0.565899909e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ps (80e6, 5.25e3)
            , 0.854011484e3
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ps (80e6, 5.75e3)
            , 0.949017998e3
            , 5e-9
        ));
        CHECK(within_relative (temperature_ps (8e6, 6e3), 0.600484040e3, 5e-9));
        CHECK(within_relative (
              temperature_ps (8e6, 7.5e3)
            , 0.106495556e4
            , 5e-9
        ));
        CHECK(within_relative (
              temperature_ps (90e6, 6e3)
            , 0.103801126e4
            , 5e-9
        ));
    }
    SUBCASE("expansion compressibility and pressure coefficient")
    {
            using namespace detail;
        for (auto it = 0u; it != T.size (); ++it)
        {
                auto const
            t = T.at (it) + 273.15;
            for (auto ip = 0u; ip != P.size (); ++ip)
            {
                    auto const
                p = P.at (ip) * 1e5;
                    auto const
                a = table_9.at (it).at (ip) * 1e-6;
                    auto const
                b = table_10.at (it).at (ip) * 1e-9;
                    auto const
                c = table_19.at (it).at (ip) * 1e-3;
                    auto const
                d = table_20.at (it).at (ip);
                    auto const
                r = region_pt (p, t);
                INFO("P = ", p * 1e-5, ", T = ", t - 273.15, ", region = ", r);
                // The tables have 5 significant digits: their rounding is
                // within 5e-5 relative, which bounds the error in regions
                // 1 and 2 (measured: 4.95e-5). In region 3, the density is
                // given by the backward equations v(p, T), which are only
                // approximate: up to 5.4e-5 measured, hence 1e-4; and up
                // to 3.7e-3 near the critical point (subregions 3u to 3z),
                // where these derivatives are very sensitive to the
                // density:
                // - the density given by v(p, T) has an error of 8.6e-4
                //   at 220 bar, 375 °C, which gives errors up to 3.7e-3;
                // - the values in the book might have been computed from
                //   an approximate density too: at 220 bar, 375 °C, they
                //   are all reproduced by rho = 204.128 kg/m3, whereas the
                //   exact root of the basic equation is 204.165 kg/m3.
                    auto const
                near_critical
                    =   r == 3
                    and r3::detail::subregion_pt (p, t)
                        >= r3::detail::subregion::u;
                    auto const
                tolerance = near_critical ? 5e-3 : r == 3 ? 1e-4 : 5e-5;
                CHECK(within_relative (
                      isobaric_cubic_expansion_coefficient_pt (p, t)
                    , a
                    , tolerance
                ));
                CHECK(within_relative (
                      isothermal_compressibility_pt (p, t)
                    , b
                    , tolerance
                ));
                CHECK(within_relative (
                      relative_pressure_coefficient_pt (p, t)
                    , c
                    , tolerance
                ));
                CHECK(within_relative (
                      isothermal_stress_coefficient_pt (p, t)
                    , d
                    , tolerance
                ));
            }
        }
    }
}

