#pragma once
#include <doctest/doctest.h>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <calculisto/root_finding/root_finding.hpp>

// The options of Newton's method allowing one iteration only, in which it
// can't converge.
    inline auto const
one_iteration = calculisto::root_finding::newton_options_t <
      double
    , double
    , double
> { .maximum_iterations = 1 };
    inline auto const
one_iteration_multidimensional
    = calculisto::root_finding::multidimensional_newton_options_t <3, double> {
        .maximum_iterations = 1
    };

// Checks a function finding a root, solve (info...), whose method doesn't
// converge: without info, it throws root_finding's exception, a
// std::runtime_error; with info::evaluations and info::convergence, it
// notes it, with the evaluations made (one, with one_iteration).
    void
check_no_convergence (auto const& solve)
{
        namespace
    info = calculisto::root_finding::info;
    CHECK_THROWS_WITH_AS(
          solve ()
        , "newton: no convergence in 1 iterations"
        , std::runtime_error
    );
    // The info is the last element of the result.
        auto const
    last = [] (auto const& result)
    {
            using
        result_t = std::remove_cvref_t <decltype (result)>;
        return std::get <std::tuple_size_v <result_t> - 1> (result);
    };
        auto const
    evaluations = last (solve (info::evaluations));
    CHECK_FALSE(evaluations.converged);
    CHECK(evaluations.evaluation_count == 1);
        auto const
    convergence = last (solve (info::convergence));
    CHECK_FALSE(convergence.converged);
    CHECK(convergence.convergence.size () == 1);
}
