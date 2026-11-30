#pragma once
#include <doctest/doctest.h>

// A comparison within a relative tolerance: |value - expected| < epsilon
// max (|value|, |expected|). doctest's Approx has a default scale of 1, which
// makes its tolerance absolute for values much smaller than 1 (e.g. a
// compressibility of 5e-10 Pa-1 would pass any check "within 1e-8").
    inline doctest::Approx
relative_approx (double expected, double epsilon)
{
    return doctest::Approx { expected }.epsilon (epsilon).scale (0);
}
