#pragma once
#include "r12.hpp"
#include "r6_inverse.hpp"
#include "detail/root_finding.hpp"
#include <utility>

// The viscosity of R12 at (p, T), the density found by R6's inverse
// (r6_inverse::density_pt), as Section 2.4 of R12-08 recommends. It follows
// the common interface described in detail/root_finding.hpp: after its
// arguments, an initial guess of the density, the options of the method
// (root_finding::newton_options_t) and the info to return, each of which may
// be omitted. The viscosity for industrial use at (p, T),
// r12::industrial::viscosity_pt, needs no root finding: it takes the density
// of IAPWS-IF97 (R7).
    namespace
calculisto::thermodynamics::iapws::r12_inverse
{
    inline namespace
r12_08_2008
{
    template <class Pressure, class Temperature, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
viscosity_pt (
      Pressure const& pressure
    , Temperature const& temperature
    , Optional const&... optional
){
        auto const
    density = r6_inverse::density_pt (pressure, temperature, optional...);
    if constexpr (
        iapws::detail::optional_info_tag <Optional...> == info::tag::none
    ){
        return r12::viscosity_dt (density, temperature);
    }
    else
    {
        return std::pair {
              r12::viscosity_dt (density.first, temperature)
            , density.second
        };
    }
}
    template <class Temperature, class Pressure, class... Optional>
    requires iapws::detail::newton_arguments <Optional...>
    auto
viscosity_tp (
      Temperature const& temperature
    , Pressure const& pressure
    , Optional const&... optional
){
    return viscosity_pt (pressure, temperature, optional...);
}
} // namespace r12_08_2008
} // namespace calculisto::thermodynamics::iapws::r12_inverse
