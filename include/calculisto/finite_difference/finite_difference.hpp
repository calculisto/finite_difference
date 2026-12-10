#pragma once
#include <concepts>
#include <cstddef>
#include <iterator>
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
    differentiable = std::invocable <Function&, X const&...>
        and requires (
              std::invoke_result_t <Function&, X const&...> const& r
            , int k
            , D const& delta
        ){
            (k * r + k * r) / k / delta;
        }
        and (Order == 1 or requires (
              std::invoke_result_t <Function&, X const&...> const& r
            , int k
            , D const& delta
        ){
            (k * r + k * r) / k / delta / delta;
        });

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
        and (Order == 1 or requires (
              std::invoke_result_t <Function&, X const&...> const& r
            , int k
            , D const& delta
        ){
            { (k * r + k * r) / k / delta / delta } noexcept;
        });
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
    requires (Index < sizeof... (arguments))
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
} // namespace calculisto::finite_difference
