#include <calculisto/iapws/g12.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
#include <cmath>
    namespace
iapws = calculisto::thermodynamics::h2o::iapws;

    int
main ()
{
    // The density of R6 at a state of Table 7 of R6-95(2018), found with
    // root_finding (a dependency), and that of G12 at a state of Table 5 of
    // G12-15, computed with array (the other one), within half a unit of
    // their last digit.
        auto const
    r6_density = iapws::r6_inverse::density_pt (0.0992418352e6, 300.);
        auto const
    g12_density = iapws::g12::density_tp (273.15, 0.101325e6);
    return
            std::fabs (r6_density - 996.556) <= 5e-4
        and std::fabs (g12_density - 999.84229) <= 5e-6
        ? 0
        : 1;
}
