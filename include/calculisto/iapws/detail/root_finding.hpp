#pragma once
#include <calculisto/root_finding/root_finding.hpp>
#include <concepts>
#include <type_traits>

// The functions that find roots take root_finding's info as an argument:
// its names are part of iapws's interface, in its namespace (e.g.
// r6_inverse::density_pt (p, t, iapws::info::evaluations)). The methods
// themselves are named with their namespace, root_finding::newton.
    namespace
calculisto::thermodynamics::h2o::iapws
{
        using
    calculisto::root_finding::info_t;
        using
    calculisto::root_finding::info_tag_t;
        namespace
    info = calculisto::root_finding::info;

// The common interface of the functions that find roots, root_finding's
// optional arguments: after their arguments, they take an initial guess (one
// or more floating-point values), the options of the method and the info to
// return, each of which may be omitted:
//     density_pt (p, t)
//     density_pt (p, t, guess)
//     density_pt (p, t, options)
//     density_pt (p, t, info)
//     density_pt (p, t, guess, options)
//     density_pt (p, t, guess, info)
//     density_pt (p, t, options, info)
//     density_pt (p, t, guess, options, info)
    namespace
detail
{
    // The optional arguments of a function finding one value with
    // root_finding::newton.
        template <class... Optional>
        concept
    newton_arguments = root_finding::optional_arguments <
          1
        , root_finding::is_newton_options
        , Optional...
    >;

        template <class... Optional>
        requires newton_arguments <Optional...>
        auto
    with_newton_arguments (
          auto const& solver
        , auto const& default_guess
        , Optional const&... optional
    ){
        return root_finding::with_optional_arguments <
              1
            , root_finding::is_newton_options
        > (
              solver
            , default_guess
            , optional...
        );
    }

    // root_finding::newton, with the options given or its default ones.
        template <class Options, info_tag_t InfoTag>
        auto
    newton (
          auto const& function
        , auto const& derivative
        , auto const& initial_guess
        , Options const& options
        , info_t <InfoTag> info
    ){
        if constexpr (std::same_as <Options, root_finding::default_options_t>)
        {
            return root_finding::newton (
                  function
                , derivative
                , initial_guess
                , {}
                , info
            );
        }
        else
        {
            return root_finding::newton (
                  function
                , derivative
                , initial_guess
                , options
                , info
            );
        }
    }

    // The scale of the pressures found by Newton's method, 0.1 MPa: sqrt
    // (epsilon) times it, 1.5e-3 Pa in double, exceeds the noise of the
    // pressure (measured with R10 and G12: from 1e3 Pa, they converge down to
    // 0 Pa, with the same evaluations and accuracy).
        inline constexpr auto
    pressure_scale = 1e5;

    // root_finding::newton, with the options given, or with its default
    // ones with the given scale. The default convergence test is relative to
    // |current|, and never met near a root at 0, where the rounding noise of
    // the function, absolute there, exceeds sqrt (epsilon) |current|: e.g.
    // the pressure at a massic volume, whose noise is about epsilon /
    // kappa_T, 4e-7 Pa for G12. The scale makes it absolute below it.
        template <class Options, info_tag_t InfoTag>
        auto
    newton (
          auto const& function
        , auto const& derivative
        , auto const& initial_guess
        , Options const& options
        , info_t <InfoTag> info
        , auto const& scale
    ){
        if constexpr (std::same_as <Options, root_finding::default_options_t>)
        {
                using
            value_t = std::remove_cvref_t <decltype (initial_guess)>;
                using
            function_result_t = std::invoke_result_t <
                  decltype (function)
                , value_t const&
            >;
                using
            derivative_result_t = std::invoke_result_t <
                  decltype (derivative)
                , value_t const&
            >;
            return root_finding::newton (
                  function
                , derivative
                , initial_guess
                , root_finding::newton_options_t <
                      value_t
                    , function_result_t
                    , derivative_result_t
                  > { .scale = value_t (scale) }
                , info
            );
        }
        else
        {
            return detail::newton (
                  function
                , derivative
                , initial_guess
                , options
                , info
            );
        }
    }
} // namespace detail
} // namespace calculisto::thermodynamics::h2o::iapws
