#pragma once
#include <doctest/doctest.h>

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
