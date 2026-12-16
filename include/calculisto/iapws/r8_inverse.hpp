#pragma once
#include "r8.hpp"
#include "r6_inverse.hpp"
#include "detail/root_finding.hpp"
#include <utility>

// The functions of R8 at (p, T), the density found by R6's inverse
// (r6_inverse::density_pt), as R8-97 prescribes. They follow the common
// interface described in detail/root_finding.hpp: after their arguments, an
// initial guess of the density, the options of the method
// (root_finding::newton_options_t) and the info to return, each of which may
// be omitted.
    namespace
calculisto::thermodynamics::h2o::iapws::r8_inverse
{
    inline namespace
r8_97
{
#define CALCULISTO_IAPWS_R8_INVERSE_GENERATE_FUNCTIONS(NAME)                 \
    template <class Pressure, class Temperature, class... Optional>          \
    requires iapws::detail::newton_arguments <Optional...>                   \
    auto                                                                     \
NAME##_pt (                                                                  \
      Pressure const& pressure                                               \
    , Temperature const& temperature                                         \
    , Optional const&... optional                                            \
){                                                                           \
        auto const                                                           \
    density = r6_inverse::density_pt (pressure, temperature, optional...);   \
    if constexpr (                                                           \
        root_finding::optional_info_tag <Optional...> == info::tag::none     \
    ){                                                                       \
        return r8::NAME##_dt (density, temperature);                         \
    }                                                                        \
    else                                                                     \
    {                                                                        \
        return std::pair {                                                   \
              r8::NAME##_dt (density.first, temperature)                     \
            , density.second                                                 \
        };                                                                   \
    }                                                                        \
}                                                                            \
                                                                             \
    template <class Temperature, class Pressure, class... Optional>          \
    requires iapws::detail::newton_arguments <Optional...>                   \
    auto                                                                     \
NAME##_tp (                                                                  \
      Temperature const& temperature                                         \
    , Pressure const& pressure                                               \
    , Optional const&... optional                                            \
){                                                                           \
    return NAME##_pt (pressure, temperature, optional...);                   \
}

CALCULISTO_IAPWS_R8_INVERSE_GENERATE_FUNCTIONS(relative_permittivity)
CALCULISTO_IAPWS_R8_INVERSE_GENERATE_FUNCTIONS(
    d_relative_permittivity_d_density_at_temperature
)
CALCULISTO_IAPWS_R8_INVERSE_GENERATE_FUNCTIONS(
    d2_relative_permittivity_d_density2_at_temperature
)
CALCULISTO_IAPWS_R8_INVERSE_GENERATE_FUNCTIONS(
    d_relative_permittivity_d_temperature_at_density
)
CALCULISTO_IAPWS_R8_INVERSE_GENERATE_FUNCTIONS(
    d2_relative_permittivity_d_temperature2_at_density
)
CALCULISTO_IAPWS_R8_INVERSE_GENERATE_FUNCTIONS(
    d_relative_permittivity_d_density_at_temperature_d_temperature_at_density
)
CALCULISTO_IAPWS_R8_INVERSE_GENERATE_FUNCTIONS(
    d_relative_permittivity_d_pressure_at_temperature
)
CALCULISTO_IAPWS_R8_INVERSE_GENERATE_FUNCTIONS(
    d_relative_permittivity_d_temperature_at_pressure
)
CALCULISTO_IAPWS_R8_INVERSE_GENERATE_FUNCTIONS(
    d2_relative_permittivity_d_temperature2_at_pressure
)
#undef CALCULISTO_IAPWS_R8_INVERSE_GENERATE_FUNCTIONS
} // namespace r8_97
} // namespace calculisto::thermodynamics::h2o::iapws::r8_inverse
