#include <doctest/doctest.h>
#include <cmath>
#include <calculisto/iapws/iapws.hpp>
    namespace
iapws = calculisto::thermodynamics::iapws;

TEST_CASE("iapws.hpp")
{
    // The main header gives every formulation: a function of each, at a
    // state in its range, is finite.
    CHECK (std::isfinite (iapws::r6::pressure_dt (1000., 300.)));
    CHECK (std::isfinite (iapws::r6_inverse::density_pt (1e5, 300.)));
    CHECK (std::isfinite (iapws::r7::r1::density_pt (1e5, 300.)));
    CHECK (std::isfinite (iapws::r8::relative_permittivity_dt (1000., 300.)));
    CHECK (std::isfinite (
        iapws::r8_inverse::relative_permittivity_pt (1e5, 300.)
    ));
    CHECK (std::isfinite (iapws::r10::massic_volume_pt (1e5, 250.)));
    CHECK (std::isfinite (iapws::r10_inverse::pressure_vt (1.09e-3, 250.)));
    CHECK (std::isfinite (iapws::r12::viscosity_dt (1000., 300.)));
    CHECK (std::isfinite (iapws::r12_inverse::viscosity_pt (1e5, 300.)));
    CHECK (std::isfinite (iapws::r14::ice_ih::sublimation_pressure_t (250.)));
    CHECK (std::isfinite (
        iapws::r14_inverse::ice_ih::melting_temperature_p (100e6)
    ));
    CHECK (std::isfinite (iapws::g12::density_tp (250., 1e5)));
    CHECK (std::isfinite (
        iapws::g12_inverse::homogeneous_ice_nucleation_temperature_p (1e5)
    ));
} // TEST_CASE("iapws.hpp")
