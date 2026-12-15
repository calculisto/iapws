#pragma once
#include <doctest/doctest.h>
#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstdio>
#include <limits>
#include <string>
#include <type_traits>

// The comparisons of the tests within a tolerance. Each gives a
// comparison_t, checked as CHECK(within_ulps (value, expected, 4)): when it
// fails, doctest prints its description, both values in hexadecimal and in
// decimal with all their digits, and the tolerance. (A comparison written
// value == something prints the value with doctest's 6 digits, and a
// function giving a bool prints "false".) Equal values, infinities
// included, are always within the tolerance; a NaN never is: check it with
// std::isnan.

// The result of a comparison, and its description.
    struct
comparison_t
{
        bool
    success;
        std::string
    description;

        explicit
    operator bool () const noexcept
    {
        return success;
    }
};

    template <>
    struct
doctest::StringMaker <comparison_t>
{
        static doctest::String
    convert (comparison_t const& comparison)
    {
        return comparison.description.c_str ();
    }
};

    namespace
test_tools_detail
{
    // x in hexadecimal, exact, and in decimal with the digits that identify
    // it, e.g. "0x1.0000000000119p+0 (1.0000000000010001)".
        inline std::string
    printed (long double x)
    {
            char
        buffer [128];
        std::snprintf (
              buffer
            , sizeof buffer
            , "%La (%.*Lg)"
            , x
            , std::numeric_limits <long double>::max_digits10
            , x
        );
        return buffer;
    }
        template <std::floating_point T>
            requires (not std::same_as <T, long double>)
        std::string
    printed (T x)
    {
            char
        buffer [128];
        std::snprintf (
              buffer
            , sizeof buffer
            , "%a (%.*g)"
            , static_cast <double> (x)
            , std::numeric_limits <T>::max_digits10
            , static_cast <double> (x)
        );
        return buffer;
    }

        template <std::floating_point T>
        comparison_t
    compare (
          T const& value
        , T const& expected
        , T const& tolerance
        , std::string const& tolerance_description
    ){
            using std::abs, std::isfinite;
        // Unequal values: both finite (the tolerance relative to an infinite
        // value is infinite).
            bool const
        success =
               value == expected
            or (
                       isfinite (value)
                   and isfinite (expected)
                   and abs (value - expected) <= tolerance
               );
        return {
              success
            , "value " + printed (value)
                + ", expected " + printed (expected)
                + ", difference " + printed (value - expected)
                + ", tolerance " + tolerance_description
                + " = " + printed (tolerance)
        };
    }
} // namespace test_tools_detail

// value is expected within ulps units in the last place of the larger of
// the two: |value - expected| <= ulps epsilon max (|value|, |expected|).
    template <std::floating_point T>
    comparison_t
within_ulps (T const& value, std::type_identity_t <T> const& expected, int ulps)
{
        using std::abs, std::max;
    return test_tools_detail::compare (
          value
        , expected
        , static_cast <T> (ulps) * std::numeric_limits <T>::epsilon ()
            * max (abs (value), abs (expected))
        , std::to_string (ulps) + " ulps"
    );
}

// value is expected within a relative tolerance, and an absolute one where
// expected can be 0: |value - expected| <= absolute + relative max (|value|,
// |expected|).
    template <std::floating_point T>
    comparison_t
within_relative (
      T const& value
    , std::type_identity_t <T> const& expected
    , std::type_identity_t <T> const& relative
    , std::type_identity_t <T> const& absolute = 0
){
        using std::abs, std::max;
    return test_tools_detail::compare (
          value
        , expected
        , absolute + relative * max (abs (value), abs (expected))
        , "relative " + test_tools_detail::printed (relative)
            + ", absolute " + test_tools_detail::printed (absolute)
    );
}

// Half a unit of the last of the significant digits of v, as printed (e.g.
// by SUPCRT92, with 6): the largest rounding error of a printed value. Zero
// for zero, which is printed exactly.
    template <std::floating_point T>
    T
half_unit (T const& v, int digits)
{
        using std::abs, std::floor, std::log10, std::pow;
    if (v == 0)
    {
        return 0;
    }
    return static_cast <T> (0.5)
        * pow (static_cast <T> (10), floor (log10 (abs (v))) - (digits - 1));
}

// value is a printed value, with the given number of significant digits,
// within its rounding: |value - printed| <= half_unit (printed, digits).
    template <std::floating_point T>
    comparison_t
within_half_unit (
      T const& value
    , std::type_identity_t <T> const& printed
    , int digits
){
    return test_tools_detail::compare (
          value
        , printed
        , half_unit (printed, digits)
        , "half a unit of " + std::to_string (digits) + " digits"
    );
}

// x converted to T, an arithmetic type, which the compiler cannot know: the
// results are computed at run time, as in the std:: functions they are
// compared with.
    template <class T, class Number>
    requires std::is_arithmetic_v <T>
    T
opaque (Number const& x)
{
        volatile T
    v = static_cast <T> (x);
    return v;
}
