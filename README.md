# calculisto::iapws
A C++20 header-only library implementing releases and guidelines of the
International Association for the Properties of Water and Steam,
[IAPWS][iapws].

## Formulations
Each formulation has its header in `include/calculisto/iapws` and its
namespace in `calculisto::thermodynamics::h2o::iapws`:
- `r6`: [R6-95(2018)][r6], IAPWS-95, the equation of state of ordinary water
  (liquid and vapour) for general and scientific use, in density and
  temperature.
- `r7`: [R7-97(2012)][r7], IAPWS-IF97, the industrial formulation, faster but
  less accurate than R6, by regions (`r7::r1`, `r7::r2`, ...).
- `r8`: [R8-97][r8], the static dielectric constant of ordinary water.
- `r10`: [R10-06(2009)][r10], the equation of state of ice Ih, in pressure and
  temperature.
- `r12`: [R12-08][r12], the viscosity of ordinary water, and its version for
  industrial use (`r12::industrial`).
- `r14`: [R14-08(2011)][r14], the pressure along the melting and sublimation
  curves.
- `g12`: [G12-15][g12], the thermodynamic properties of supercooled water, in
  temperature and pressure.

The headers `*_inverse.hpp` (`r6_inverse`, `r8_inverse`, `r10_inverse`,
`r12_inverse`, `r14_inverse`, `g12_inverse`) give the properties in other
variables, with a root-finding method: e.g. R6 at pressure and temperature,
the density found by Newton's method.

The header `iapws.hpp` includes them all.

## Usage
The names of the functions end with their arguments, in order: `p` for the
pressure, `t` for the temperature, `d` for the density, `v` for the massic
volume, `h` and `s` for the massic enthalpy and entropy (e.g. `density_pt (p,
t)`, `massic_enthalpy_dt (rho, t)`). The units are those of the SI: Pa, K,
kg/m3, J/kg.

The other functions throw nothing: they give NaN where they aren't defined.
R7's general functions (e.g. `r7::density_pt`, unlike those of a region,
`r7::r1::density_pt`) give NaN outside the range of IAPWS-IF97 (0 < p <= 100
MPa from 273.15 K to 1073.15 K, p <= 50 MPa up to 2273.15 K) and of its
backward equations (at (h, s): not in region 5, nor in the two-phase region
below s''(623.15 K)).

The functions that find roots take, after their arguments, an initial guess,
the options of the method and the info to return, each of which may be
omitted (see `include/calculisto/iapws/detail/root_finding.hpp`). Where the
method doesn't converge, they throw, or note it in the info.

```cpp
#include <calculisto/iapws/r6_inverse.hpp>
#include <calculisto/iapws/r7.hpp>
#include <cstdio>
    namespace
iapws = calculisto::thermodynamics::h2o::iapws;

    int
main ()
{
    // Liquid water at 0.1 MPa and 300 K: its density from IAPWS-IF97 (R7),
    // and from IAPWS-95 (R6), found by Newton's method, with the number of
    // evaluations it took, then its massic enthalpy.
        auto const
    industrial_density = iapws::r7::r1::density_pt (0.1e6, 300.);
        auto const
    [density, info] = iapws::r6_inverse::density_pt (
          0.1e6
        , 300.
        , iapws::info::evaluations
    );
        auto const
    enthalpy = iapws::r6::massic_enthalpy_dt (density, 300.);
    std::printf (
          "%.6f kg/m3 (IF97), %.6f kg/m3 (%d evaluations), %.2f J/kg\n"
        , industrial_density
        , density
        , info.evaluation_count
        , enthalpy
    );
}
```
prints `996.557482 kg/m3 (IF97), 996.556340 kg/m3 (5 evaluations), 112653.68
J/kg`.

Some phase diagrams built with this library are shown at
https://calcul-isto.cnrs-orleans.fr/misc/diagrams.

## Dependencies
- A C++20 compiler. gcc 13 rejects some uses of root_finding's methods
  ("info_tag_t's copy constructor used before its definition"): use gcc 14
  or later.
- The [array][array] library, version 0.1, and the
  [root_finding][root_finding] library, version 0.2, with its dependency, the
  [automatic_differentiation][ad] library. With CMake, if they aren't
  installed, CMake downloads them.
- [CMake](https://cmake.org) 3.25 or later, to install the library or run the
  tests.
- To run the tests, the [doctest](https://github.com/doctest/doctest) library,
  version 2.5 or later, and the [finite_difference][fd] library, version 0.1,
  0.1.1 or later. If they aren't installed, CMake downloads them.

## Installation
This is a header-only library. It can be used in any of these ways:
- copy the `include` directory where your compiler can find it, with those of
  its dependencies;
- from a CMake project, with `add_subdirectory` or `FetchContent`, then link to
  the `calculisto::iapws` target;
- install it with CMake:
  ```
  cmake --preset dev
  cmake --install build/dev --prefix <directory>
  ```
  then, from a CMake project:
  ```cmake
  find_package (calculisto_iapws 0.2 REQUIRED)
  target_link_libraries (<target> PRIVATE calculisto::iapws)
  ```
  adding `<directory>` to `CMAKE_PREFIX_PATH` if it isn't a standard location.
  If CMake downloaded array and root_finding, they are installed too, in the
  same directory.

## Tests
To configure, build and run the tests with the default compiler, execute
```
cmake --workflow --preset dev
```
in the root directory of the project. The tests are compiled with warnings as
errors, and run with the address sanitizer and, except with MSVC and clang-cl,
the undefined behavior sanitizer. They also check that the installed library
can be used with `find_package`.

With clang-cl, the address sanitizer doesn't detect the use of the stack after
a return: its instrumentation crashes a function whose catch handler is left
by an exception ([llvm/llvm-project#215376][215376]).

Other presets select a compiler: `gcc`, `clang`, `clang-libcxx`, and on
Windows `msvc` and `clang-cl`. `cmake --list-presets=workflow` lists them.

## License
SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

## Affiliation
This material is developed by the Numerical Modelling platform at the
Institut des Sciences de la Terre d'Orléans (https://www.isto-orleans.fr),
a joint laboratory of the University of Orléans (https://www.univ-orleans.fr),
the french National Center For Scientific Research (https://www.cnrs.fr) and
the french Geological Survey (https://www.brgm.fr).

[![logo ISTO][isto-logo]][isto] &emsp;
[![logo CNRS][cnrs-logo]][cnrs] &emsp;
[![logo UO][uo-logo]][uo] &emsp;
[![logo BRGM][brgm-logo]][brgm]

[isto-logo]: https://calcul-isto.cnrs-orleans.fr/logos/isto-156.png
[isto]: https://www.isto-orleans.fr
[cnrs-logo]: https://calcul-isto.cnrs-orleans.fr/logos/cnrs-128.png
[cnrs]: https://www.cnrs.fr
[uo-logo]: https://calcul-isto.cnrs-orleans.fr/logos/uo-128.png
[uo]: https://www.univ-orleans.fr
[brgm-logo]: https://calcul-isto.cnrs-orleans.fr/logos/brgm-256.png
[brgm]: https://www.brgm.fr
[iapws]: https://iapws.org
[r6]: https://iapws.org/technical-guidance/release/IAPWS-95
[r7]: https://iapws.org/technical-guidance/release/IF97-Rev
[r8]: https://iapws.org/technical-guidance/release/Dielec
[r10]: https://iapws.org/technical-guidance/release/Ice-2009
[r12]: https://iapws.org/technical-guidance/release/viscosity
[r14]: https://iapws.org/technical-guidance/release/MeltSub
[g12]: https://iapws.org/technical-guidance/release/Supercooled
[array]: https://github.com/calculisto/array
[root_finding]: https://github.com/calculisto/root_finding
[ad]: https://github.com/calculisto/automatic_differentiation
[fd]: https://github.com/calculisto/finite_difference
[215376]: https://github.com/llvm/llvm-project/issues/215376
