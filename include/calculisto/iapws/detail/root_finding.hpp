#pragma once
#include <calculisto/root_finding/root_finding.hpp>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <tuple>
#include <type_traits>
#include <utility>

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

// The common interface of the functions that find roots: after their
// arguments, they take an initial guess (one or more floating-point values),
// the options of the method and the info to return, each of which may be
// omitted:
//     density_pt (p, t)
//     density_pt (p, t, guess)
//     density_pt (p, t, options)
//     density_pt (p, t, info)
//     density_pt (p, t, guess, options)
//     density_pt (p, t, guess, info)
//     density_pt (p, t, options, info)
//     density_pt (p, t, guess, options, info)
// A function of this interface takes the optional arguments as a pack,
// constrained with optional_arguments, and completes them with
// complete_optional_arguments.
    namespace
detail
{
    // Stands for the options that weren't given: the method uses its
    // default ones.
        struct
    default_options_t
    {};

        template <class T>
        struct
    info_tag_of
    {
            static constexpr info_tag_t
        value = info::tag::none;
            static constexpr bool
        is_info = false;
    };
        template <info_tag_t InfoTag>
        struct
    info_tag_of <info_t <InfoTag>>
    {
            static constexpr info_tag_t
        value = InfoTag;
            static constexpr bool
        is_info = true;
    };

        template <class T>
        struct
    is_newton_options
        : std::false_type
    {};
        template <class Value, class FunctionResult, class DerivativeResult>
        struct
    is_newton_options <
        root_finding::newton_options_t <Value, FunctionResult, DerivativeResult>
    >
        : std::true_type
    {};

    // Where the optional arguments are: the number of values of the guess
    // given (0 if omitted), whether the options and the info are given, and
    // whether the arguments are in the order of the interface.
        struct
    optional_arguments_layout_t
    {
            std::size_t
        guess_count;
            bool
        has_options;
            bool
        has_info;
            bool
        valid;
    };

        template <
              std::size_t GuessCount
            , template <class> class IsOptions
            , class... Optional
        >
        consteval optional_arguments_layout_t
    optional_arguments_layout ()
    {
        // One more element than arguments, so that none is empty.
            bool const
        is_guess [] = { std::floating_point <Optional>..., false };
            bool const
        is_options [] = { IsOptions <Optional>::value..., false };
            bool const
        is_info [] = { info_tag_of <Optional>::is_info..., false };
            auto
        count = sizeof... (Optional);
            bool const
        has_info = count > 0 and is_info [count - 1];
        count -= has_info;
            bool const
        has_options = count > 0 and is_options [count - 1];
        count -= has_options;
            auto
        valid = count == 0 or count == GuessCount;
        for (std::size_t i = 0; i < count; ++i)
        {
            valid = valid and is_guess [i];
        }
        return { count, has_options, has_info, valid };
    }

    // The optional arguments of a function whose guess has GuessCount values
    // and whose method takes the options recognized by IsOptions.
        template <
              std::size_t GuessCount
            , template <class> class IsOptions
            , class... Optional
        >
        concept
    optional_arguments = optional_arguments_layout <
          GuessCount
        , IsOptions
        , Optional...
    > ().valid;

    // The tag of the info given, info::tag::none if omitted.
        template <class... Optional>
        constexpr info_tag_t
    optional_info_tag = []
    {
            auto
        tag = info::tag::none;
        ((tag = info_tag_of <Optional>::value), ...);
        return tag;
    } ();

    // The guess, the options and the info, in a tuple: the values given, or
    // the guess computed by default_guess (a tuple of its values),
    // default_options_t and info::none.
        template <
              std::size_t GuessCount
            , template <class> class IsOptions
            , class... Optional
        >
        requires optional_arguments <GuessCount, IsOptions, Optional...>
        auto
    complete_optional_arguments (
          auto const& default_guess
        , Optional const&... optional
    ){
            constexpr auto
        layout = optional_arguments_layout <
              GuessCount
            , IsOptions
            , Optional...
        > ();
            auto const
        given = std::forward_as_tuple (optional...);
            auto const
        guess = [&]
        {
            if constexpr (layout.guess_count == 0)
            {
                return default_guess ();
            }
            else
            {
                return [&] <std::size_t... I> (std::index_sequence <I...>)
                {
                    return std::tuple { std::get <I> (given)... };
                } (std::make_index_sequence <GuessCount> {});
            }
        } ();
            auto const
        options = [&]
        {
            if constexpr (layout.has_options)
            {
                return std::get <layout.guess_count> (given);
            }
            else
            {
                return default_options_t {};
            }
        } ();
            auto const
        info = [&]
        {
            if constexpr (layout.has_info)
            {
                return std::get <sizeof... (Optional) - 1> (given);
            }
            else
            {
                return info::none;
            }
        } ();
        return std::tuple_cat (guess, std::tuple { options, info });
    }

    // Calls solver with the arguments completed by
    // complete_optional_arguments.
        template <
              std::size_t GuessCount
            , template <class> class IsOptions
            , class... Optional
        >
        requires optional_arguments <GuessCount, IsOptions, Optional...>
        auto
    with_optional_arguments (
          auto const& solver
        , auto const& default_guess
        , Optional const&... optional
    ){
        return std::apply (
              solver
            , complete_optional_arguments <GuessCount, IsOptions> (
                  default_guess
                , optional...
              )
        );
    }

    // The optional arguments of a function finding one value with
    // root_finding::newton.
        template <class... Optional>
        concept
    newton_arguments = optional_arguments <1, is_newton_options, Optional...>;

        template <class... Optional>
        requires newton_arguments <Optional...>
        auto
    with_newton_arguments (
          auto const& solver
        , auto const& default_guess
        , Optional const&... optional
    ){
        return with_optional_arguments <1, is_newton_options> (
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
        if constexpr (std::same_as <Options, default_options_t>)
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

    // The default convergence test of root_finding::newton, with |current|
    // replaced by max (|current|, scale). Its tests, relative to |current|,
    // are never met near a root at 0, where the rounding noise of the
    // function, absolute there, exceeds sqrt (epsilon) |current|: e.g. the
    // pressure at a massic volume, whose noise is about epsilon / kappa_T,
    // 4e-7 Pa for G12.
        template <std::floating_point Value>
        auto
    newton_converged_with_scale (Value const& scale)
    {
        return [scale] (
              Value const& current
            , Value const& previous
            , Value const& before_previous
            , auto const& f
        ){
                using std::fabs, std::fmax, std::sqrt;
                constexpr auto
            epsilon = std::numeric_limits <Value>::epsilon ();
                auto const
            magnitude = fmax (fabs (current), scale);
                auto const
            step = fabs (current - previous);
                auto const
            previous_step = fabs (previous - before_previous);
            return
                   f == 0
                || step <= epsilon * magnitude
                || (step >= previous_step && step <= sqrt (epsilon) * magnitude)
            ;
        };
    }

    // The scale of the pressures found by Newton's method, 0.1 MPa: sqrt
    // (epsilon) times it, 1.5e-3 Pa in double, exceeds the noise of the
    // pressure (measured with R10 and G12: from 1e3 Pa, they converge down to
    // 0 Pa, with the same evaluations and accuracy).
        constexpr auto
    pressure_scale = 1e5;

    // root_finding::newton, with the options given, or with its default
    // ones and the convergence test newton_converged_with_scale (scale).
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
        if constexpr (std::same_as <Options, default_options_t>)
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
                auto
            default_options = root_finding::newton_options_t <
                  value_t
                , function_result_t
                , derivative_result_t
            > {};
            default_options.converged = newton_converged_with_scale (
                value_t (scale)
            );
            return root_finding::newton (
                  function
                , derivative
                , initial_guess
                , default_options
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
} // namespace calculisto::thermodynamics::iapws
