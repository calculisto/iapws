#pragma once
#include <calculisto/root_finding/root_finding.hpp>

// The functions that find roots take root_finding's info as an argument:
// its names are part of iapws's interface, in its namespace (e.g.
// r6_inverse::density_pt (p, t, iapws::info::evaluations)). The methods
// themselves are named with their namespace, root_finding::newton.
    namespace
calculisto::thermodynamics::iapws
{
        using
    calculisto::root_finding::info_t;
        using
    calculisto::root_finding::info_tag_t;
        namespace
    info = calculisto::root_finding::info;
} // namespace calculisto::thermodynamics::iapws
