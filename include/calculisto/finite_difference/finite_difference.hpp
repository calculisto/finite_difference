#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <ios>
#include <iterator>
#include <limits>
#include <ostream>
#include <tuple>
#include <type_traits>
#include <utility>

    namespace
calculisto::finite_difference
{
    namespace
detail
{
    // The arguments x, with the one at Index shifted by delta.
        template <std::size_t Index, class... X>
        constexpr auto
    shift_by (auto const& delta, std::tuple <X...> const& x)
    {
            auto
        r = x;
        std::get <Index> (r) = std::get <Index> (r) + delta;
        return r;
    }

    // The central scheme for the derivative of order Order with the given
    // accuracy:
    //   f^(Order) (x) ~ sum (coefficients[i] * f (x + offsets[i] * h))
    //                   / denominator / h^Order
        template <std::size_t Order, std::size_t Accuracy>
        struct
    stencil_t;

        template <>
        struct
    stencil_t <1, 2>
    {
            static constexpr int
        offsets[] { -1, 1 };
            static constexpr int
        coefficients[] { -1, 1 };
            static constexpr int
        denominator = 2;
    };

        template <>
        struct
    stencil_t <1, 4>
    {
            static constexpr int
        offsets[] { -2, -1, 1, 2 };
            static constexpr int
        coefficients[] { 1, -8, 8, -1 };
            static constexpr int
        denominator = 12;
    };

        template <>
        struct
    stencil_t <2, 2>
    {
            static constexpr int
        offsets[] { -1, 0, 1 };
            static constexpr int
        coefficients[] { 1, -2, 1 };
            static constexpr int
        denominator = 1;
    };

        template <>
        struct
    stencil_t <2, 4>
    {
            static constexpr int
        offsets[] { -2, -1, 0, 1, 2 };
            static constexpr int
        coefficients[] { -1, 16, -30, 16, -1 };
            static constexpr int
        denominator = 12;
    };

    // The term i of the sum: the argument at Index is not shifted for a zero
    // offset, so that it is passed unchanged (e.g. -0.0 stays -0.0).
        template <std::size_t Index, class Stencil, std::size_t I>
        constexpr auto
    term (auto& function, auto const& delta, auto const& x)
    {
            constexpr auto
        offset = Stencil::offsets[I];
            constexpr auto
        coefficient = Stencil::coefficients[I];
        if constexpr (offset == 0)
        {
            return coefficient * std::apply (function, x);
        }
        else
        {
                auto const
            y = shift_by <Index> (offset * delta, x);
            return coefficient * std::apply (function, y);
        }
    }

        template <std::size_t Index, std::size_t Order, std::size_t Accuracy>
        constexpr auto
    evaluate (auto& function, auto const& delta, auto const& x)
    {
            using
        scheme_t = stencil_t <Order, Accuracy>;
            constexpr auto
        size = std::size (scheme_t::offsets);
            auto const
        sum = [&] <std::size_t... I> (std::index_sequence <I...>)
        {
            return (... + term <Index, scheme_t, I> (function, delta, x));
        } (std::make_index_sequence <size> {});
        if constexpr (Order == 1)
        {
            return sum / scheme_t::denominator / delta;
        }
        else
        {
            return sum / scheme_t::denominator / delta / delta;
        }
    }

    // The argument X can be shifted by multiples of the step D without changing
    // its type: an int argument would truncate a double step, a float one would
    // round it.
        template <class X, class D>
        concept
    shiftable_by = requires (X const& x, int k, D const& delta)
    {
        { x + k * delta } -> std::same_as <X>;
    };

    // The type of the argument at Index.
        template <std::size_t Index, class... Args>
        using
    argument_t = std::remove_cvref_t <
          std::tuple_element_t <Index, std::tuple <Args...>>
    >;

        template <std::size_t Order, std::size_t Accuracy>
        concept
    implemented = requires { stencil_t <Order, Accuracy>::denominator; };

    // A function of type Function can be called with the arguments X, and its
    // values support the arithmetic of a scheme of order Order with a step D.
        template <std::size_t Order, class Function, class D, class... X>
        concept
    differentiable =
            std::invocable <Function&, X const&...>
        and requires (
              std::invoke_result_t <Function&, X const&...> const& r
            , int k
            , D const& delta
            ){
                (k * r + k * r) / k / delta;
            }
        and (
                   Order == 1
                or requires (
                      std::invoke_result_t <Function&, X const&...> const& r
                    , int k
                    , D const& delta
                   ){
                       (k * r + k * r) / k / delta / delta;
                   }
            );

    // Nothing differentiable <Order, Function, D, X...> checks throws: calling
    // the function, copying the arguments, shifting the one at Index and
    // assigning it, and the arithmetic of the scheme.
        template <
              std::size_t Index
            , std::size_t Order
            , class Function
            , class D
            , class... X
        >
        concept
    nothrow_differentiable =
            std::is_nothrow_invocable_v <Function&, X const&...>
        and (std::is_nothrow_copy_constructible_v <X> and ...)
        and std::is_nothrow_move_assignable_v <argument_t <Index, X...>>
        and requires (
              argument_t <Index, X...> const& x
            , std::invoke_result_t <Function&, X const&...> const& r
            , int k
            , D const& delta
            ){
                { x + k * delta } noexcept;
                { (k * r + k * r) / k / delta } noexcept;
            }
        and (
                   Order == 1
                or requires (
                      std::invoke_result_t <Function&, X const&...> const& r
                    , int k
                    , D const& delta
                   ){
                       { (k * r + k * r) / k / delta / delta } noexcept;
                   }
            );
} // namespace detail

// The derivative of order Order (1 or 2) of function with respect to its
// argument number Index, at arguments, by the central scheme of the given
// accuracy (2 or 4) with the step delta: the truncation error is proportional
// to delta^Accuracy, the rounding error to epsilon / delta^Order.
//
// The call is valid (and only then) when Index designates an argument, the
// scheme is implemented, the argument at Index shifted by multiples of delta
// keeps its type (an int argument would truncate a double step, a float one
// would round it), and function can be called as an lvalue with the
// arguments as const lvalues (it is called several times), giving values
// that support the arithmetic of the scheme. It is noexcept when none of these
// operations throws.
    template <
          std::size_t Index = 0
        , std::size_t Order = 1
        , std::size_t Accuracy = 2
    >
    constexpr auto
central_finite_difference (
      auto&& function
    , auto const& delta
    , auto const&... arguments
)
    noexcept (detail::nothrow_differentiable <
          Index
        , Order
        , std::remove_reference_t <decltype (function)>
        , std::remove_cvref_t <decltype (delta)>
        , std::remove_cvref_t <decltype (arguments)>...
    >)
    requires
            (Index < sizeof... (arguments))
        and detail::implemented <Order, Accuracy>
        and detail::shiftable_by <
              detail::argument_t <Index, decltype (arguments)...>
            , std::remove_cvref_t <decltype (delta)>
            >
        and detail::differentiable <
              Order
            , std::remove_reference_t <decltype (function)>
            , std::remove_cvref_t <decltype (delta)>
            , std::remove_cvref_t <decltype (arguments)>...
            >
{
    // The function is called with copies of the arguments, as const lvalues.
        std::tuple <std::remove_cvref_t <decltype (arguments)>...> const
    x { arguments... };
    return detail::evaluate <Index, Order, Accuracy> (function, delta, x);
}

// The result of the comparison of a derivative with a central finite
// difference (see check_derivative): true if they differ by at most the
// tolerance, false if one of them is NaN.
    template <std::floating_point T>
    struct
derivative_check_t
{
        T
    derivative;
        T
    finite_difference;
        T
    tolerance;

        constexpr explicit
    operator bool () const noexcept
    {
            using std::abs;
        return abs (derivative - finite_difference) <= tolerance;
    }
};

    namespace
detail
{
    // x in hexadecimal, exact, and in decimal with the digits that identify
    // it, e.g. "0x1.0000000000119p+0 (1.0000000000010001)"; the format of out
    // is left unchanged.
        template <std::floating_point T>
        void
    print (std::ostream& out, T const& x)
    {
            auto const
        flags = out.flags ();
            auto const
        precision = out.precision ();
        out << std::hexfloat << x << " (" << std::defaultfloat;
        out.precision (std::numeric_limits <T>::max_digits10);
        out << x << ")";
        out.flags (flags);
        out.precision (precision);
    }
} // namespace detail

// The values of the check, with all their digits, e.g. for a test framework
// to print when the check fails.
    template <std::floating_point T>
    std::ostream&
operator << (std::ostream& out, derivative_check_t <T> const& check)
{
    out << "{ derivative: ";
    detail::print (out, check.derivative);
    out << ", finite difference: ";
    detail::print (out, check.finite_difference);
    out << ", difference: ";
    detail::print (out, check.derivative - check.finite_difference);
    out << ", tolerance: ";
    detail::print (out, check.tolerance);
    return out << " }";
}

    namespace
detail
{
    // The noise of function along its argument Index at x: the largest second
    // difference over 17 points around x (the function evaluated once at
    // each of the 19 points involved), at steps from 4 ulps of the argument,
    // multiplied by 16 while they stay below sqrt (epsilon) |x| (where the
    // curvature contributes about epsilon |f|), divided by 4 (a second
    // difference of values off by at most s is off by at most 4 s); plus the
    // rounding of the value itself, invisible to the second differences
    // where the function changes by less than an ulp over the steps. The
    // larger steps see the rounding errors that change too slowly to show
    // at 4 ulps, as in 1 - cos (x) for a small x.
        template <std::size_t Index, class... X>
        constexpr auto
    noise (auto const& function, std::tuple <X...> const& x)
    {
            using std::abs, std::max;
            auto const
        value = std::apply (function, x);
            using
        result_t = std::remove_cvref_t <decltype (value)>;
            constexpr auto
        epsilon = std::numeric_limits <result_t>::epsilon ();
            auto const
        x_i = std::get <Index> (x);
            using
        shifted_t = argument_t <Index, X...>;
            constexpr auto
        argument_epsilon = std::numeric_limits <shifted_t>::epsilon ();
            auto const
        at = [&] (shifted_t const& y)
        {
                auto
            shifted = x;
            std::get <Index> (shifted) = y;
            return std::apply (function, std::as_const (shifted));
        };
            auto
        largest = result_t {};
        for (
              auto step = 4 * argument_epsilon
            ; step * step < argument_epsilon
            ; step *= 16
        ){
                auto const
            delta = step * abs (x_i);
                std::array <result_t, 19>
            values {};
            for (auto k = std::size_t {}; k < values.size (); ++k)
            {
                values[k] = at (
                    x_i + (static_cast <shifted_t> (k) - 9) * delta
                );
            }
            for (auto k = std::size_t { 1 }; k + 1 < values.size (); ++k)
            {
                largest = max (
                      largest
                    , abs (values[k + 1] - 2 * values[k] + values[k - 1])
                );
            }
        }
        return largest / 4 + epsilon * abs (value);
    }

    // The function, or its derivative, can be checked: called as a const
    // lvalue with the arguments X as const lvalues, it gives a floating-point
    // value.
        template <class Function, class... X>
        concept
    checkable =
            std::invocable <Function const&, X const&...>
        and std::floating_point <std::remove_cvref_t <
              std::invoke_result_t <Function const&, X const&...>
            >>;
} // namespace detail

// Compares derivative, the derivative of function with respect to its
// argument number Index, with the central finite difference of function, at
// arguments. The step, h = epsilon^(1/3) |x| rounded to a power of 2 (so that
// x + h and x - h are exact), balances the truncation error of the
// difference (h^2) and its rounding error (1 / h). Since it is relative to
// x, the argument must be nonzero (at 0 the step is 0, and the check fails),
// and the function must vary on the scale of |x|.
//
// The tolerance comes from the noise, not from a fixed relative error, so
// that it holds where the derivative crosses zero: the truncation error is
// bounded by |D (h) - D (2 h)| (Richardson: three times that of D (h)); the
// rounding errors by the noise of function, divided by h, and that of
// derivative, both measured at the arguments (see detail::noise), times 8.
// On 20,000 random points of each of 12 functions of std:: (5,000 in long
// double), the correct derivatives need at most 0.86 of the 8 in double and
// long double, and a derivative off by a relative 1e-6 fails, except where
// it is nearly 0. In float, the errors smaller than about 1e-3 pass.
//
// The check converts to true when it passes, and prints its values. It is
// noexcept when calling function and derivative and copying the arguments
// are.
    template <std::size_t Index = 0, class Function, class Derivative>
    constexpr auto
check_derivative (
      Function const& function
    , Derivative const& derivative
    , auto const&... arguments
)
    noexcept (
            (std::is_nothrow_copy_constructible_v <
                  std::remove_cvref_t <decltype (arguments)>
             > and ...)
        and std::is_nothrow_invocable_v <
              Function const&
            , std::remove_cvref_t <decltype (arguments)> const&...
            >
        and std::is_nothrow_invocable_v <
              Derivative const&
            , std::remove_cvref_t <decltype (arguments)> const&...
            >
    )
    requires
            (Index < sizeof... (arguments))
        and std::floating_point <
              detail::argument_t <Index, decltype (arguments)...>
            >
        and detail::checkable <
              Function
            , std::remove_cvref_t <decltype (arguments)>...
            >
        and detail::checkable <
              Derivative
            , std::remove_cvref_t <decltype (arguments)>...
            >
{
        using std::abs, std::cbrt, std::exp2, std::log2, std::round;
        auto const
    x = std::tuple <std::remove_cvref_t <decltype (arguments)>...> {
        arguments...
    };
        auto const
    x_i = std::get <Index> (x);
        using
    shifted_t = std::remove_cvref_t <decltype (x_i)>;
        auto const
    h = exp2 (round (log2 (
        cbrt (std::numeric_limits <shifted_t>::epsilon ()) * abs (x_i)
    )));
        auto const
    d_h = central_finite_difference <Index> (function, h, arguments...);
        auto const
    d_2h = central_finite_difference <Index> (function, 2 * h, arguments...);
        auto const
    value = std::apply (derivative, x);
        using
    result_t = std::common_type_t <decltype (d_h), decltype (value)>;
    return derivative_check_t <result_t> {
          value
        , d_h
        , abs (d_h - d_2h)
            + 8 * (
                  detail::noise <Index> (function, x) / h
                + detail::noise <Index> (derivative, x)
              )
    };
}
} // namespace calculisto::finite_difference
