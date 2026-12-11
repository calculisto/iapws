#include "test_tools.hpp"
#include <doctest/doctest.h>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>

    template <class T>
    T
next_up (T x, int n = 1)
{
    for (int i = 0; i < n; ++i)
    {
        x = std::nextafter (x, std::numeric_limits <T>::infinity ());
    }
    return x;
}

TEST_CASE_TEMPLATE("within_ulps", T, float, double, long double)
{
        using limits = std::numeric_limits <T>;
        auto const
    one = opaque <T> (1);
    // 4 ulps of 1 is 4 epsilon; next_up (1, 4) is 1 + 4 epsilon.
    CHECK(within_ulps (next_up (one, 4), one, 4));
    CHECK_FALSE(within_ulps (next_up (one, 5), one, 4));
    // Symmetric, and relative to the larger: 1 - 4 epsilon is 4 epsilon
    // from 1, 4 ulps of 1 but more than 4 ulps of 1 - 4 epsilon.
    CHECK(within_ulps (one, next_up (one, 4), 4));
        auto const
    below = one - 4 * limits::epsilon ();
    CHECK(within_ulps (below, one, 4));
    CHECK(within_ulps (one, below, 4));
    CHECK(within_ulps (opaque <T> (0), T { 0 }, 0));
    CHECK(within_ulps (-opaque <T> (0), T { 0 }, 0));
    CHECK(within_ulps (limits::infinity (), limits::infinity (), 4));
    CHECK_FALSE(within_ulps (limits::infinity (), T { 1 }, 4));
    CHECK_FALSE(within_ulps (T { 1 }, limits::infinity (), 4));
    CHECK_FALSE(within_ulps (limits::infinity (), -limits::infinity (), 4));
    CHECK_FALSE(within_ulps (limits::quiet_NaN (), limits::quiet_NaN (), 4));
    CHECK_FALSE(within_ulps (limits::quiet_NaN (), T { 1 }, 4));
    CHECK_FALSE(within_ulps (limits::denorm_min (), T { 0 }, 4));
}

TEST_CASE_TEMPLATE("within_relative", T, float, double, long double)
{
        auto const
    x = opaque <T> (2);
    CHECK(within_relative (x * T (1.0625), x, T (0.0625)));
    CHECK_FALSE(within_relative (x * T (1.125), x, T (0.0625)));
    CHECK(within_relative (opaque <T> (0.25), T { 0 }, T { 0 }, T (0.25)));
    CHECK_FALSE(within_relative (opaque <T> (0.5), T { 0 }, T { 0 }, T (0.25)));
}

TEST_CASE("within_half_unit")
{
    CHECK(within_ulps (half_unit (999.84229, 8), 5e-6, 4));
    CHECK(half_unit (0., 6) == 0.);
    CHECK(within_half_unit (opaque <double> (999.842294), 999.84229, 8));
    CHECK_FALSE(within_half_unit (opaque <double> (999.842296), 999.84229, 8));
}

TEST_CASE("description")
{
        auto const
    comparison = within_ulps (opaque <double> (1. + 1e-12), 1., 4);
    CHECK_FALSE(comparison);
        auto const
    text = doctest::StringMaker <comparison_t>::convert (comparison);
    MESSAGE(text);
    CHECK(std::string (text.c_str ()).find ("0x1.0000000001198p+0")
        != std::string::npos);
    CHECK(std::string (text.c_str ()).find ("4 ulps") != std::string::npos);
    // The decimal digits that identify the value.
    CHECK(std::string (text.c_str ()).find ("(1.0000000000010001)")
        != std::string::npos);
}

// The decimal of the value printed in the description reads back as the
// value itself: it has enough digits.
TEST_CASE_TEMPLATE("description round trip", T, float, double, long double)
{
        auto const
    value = next_up (opaque <T> (1) / 3, 1);
        std::string const
    text = doctest::StringMaker <comparison_t>::convert (
        within_ulps (value, T { 0 }, 4)
    ).c_str ();
        auto const
    open = text.find ('(');
        auto const
    close = text.find (')', open);
    REQUIRE(open != std::string::npos);
    REQUIRE(close != std::string::npos);
        std::string const
    decimal = text.substr (open + 1, close - open - 1);
        auto const
    read = static_cast <T> (std::strtold (decimal.c_str (), nullptr));
    MESSAGE(text.substr (0, close + 1));
    CHECK(read == value);
}

// Failures on purpose, to see what doctest prints: run with -tc=shown*.
TEST_CASE("shown failure" * doctest::skip ())
{
    CHECK(within_ulps (opaque <double> (1. + 1e-12), 1., 4));
    CHECK(within_half_unit (opaque <double> (999.842296), 999.84229, 8));
}
