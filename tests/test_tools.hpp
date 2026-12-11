#pragma once
#include <doctest/doctest.h>
#include <cmath>
#include <concepts>

// A comparison within a relative tolerance, and optionally an absolute one:
// |value - expected| < absolute + epsilon max (|value|, |expected|).
// doctest's Approx has a default scale of 1, which makes its tolerance
// absolute for values much smaller than 1 (e.g. a compressibility of 5e-10
// Pa-1 would pass any check "within 1e-8"). An absolute tolerance is needed
// where the expected value can be zero.
    inline doctest::Approx
relative_approx (double expected, double epsilon, double absolute = 0)
{
    return doctest::Approx { expected }
        .epsilon (epsilon)
        .scale (absolute / epsilon);
}

// A value printed in a table, and half a unit of its last digit.
    struct
printed_t
{
        double
    value;
        double
    half_unit;
};
// Within the rounding of a printed value.
    inline doctest::Approx
within_half_unit (printed_t const& printed)
{
    return relative_approx (
          printed.value
        , printed.half_unit / std::abs (printed.value)
    );
}

// x converted to Real, which the compiler cannot know: the results are
// computed at run time, as in the std:: functions they are compared with.
    template <std::floating_point Real, class Number>
    Real
opaque (Number const& x)
{
        volatile Real
    v = static_cast <Real> (x);
    return v;
}
