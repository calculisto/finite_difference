#include "test_tools.hpp"
#include <doctest/doctest.h>
#include <calculisto/finite_difference/finite_difference.hpp>
    using calculisto::finite_difference::central_finite_difference;
    using calculisto::finite_difference::check_derivative;
    using calculisto::finite_difference::derivative_check_t;
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <ios>
#include <limits>
#include <numbers>
#include <sstream>
#include <string>
#include <utility>

namespace
{
    // Whether central_finite_difference <Index> (a...) is a valid call.
        template <std::size_t Index, class... A>
        concept
    callable = requires (A&&... a)
    {
        central_finite_difference <Index> (std::forward <A> (a)...);
    };

    // Whether central_finite_difference <0, Order, Accuracy> (a...) is a valid
    // call.
        template <std::size_t Order, std::size_t Accuracy, class... A>
        concept
    callable_scheme = requires (A&&... a)
    {
        central_finite_difference <0, Order, Accuracy> (
              std::forward <A> (a)...
        );
    };

        constexpr auto
    identity = [] (auto x) { return x; };

        constexpr auto
    identity_2 = [] (auto x, auto) { return x; };

        using
    identity_t = decltype (identity);

        using
    identity_2_t = decltype (identity_2);
    // x^N, computed by repeated multiplication: exact on the dyadic values used
    // below.
        template <int N>
        constexpr auto
    monomial = [] (double x)
    {
            double
        r = 1.0;
        for (auto i = 0; i < N; ++i)
        {
            r *= x;
        }
        return r;
    };

    // The derivative of order K of x^N.
        template <int N, int K>
        double
    monomial_derivative (double x)
    {
            double
        r = 1.0;
        for (auto i = 0; i < K; ++i)
        {
            r *= N - i;
        }
        for (auto i = 0; i < N - K; ++i)
        {
            r *= x;
        }
        return r;
    }

    // A central scheme of order K and accuracy P is exact for the polynomials
    // of degree less than K + P. With x = 1 and h = 1/2, all the values are
    // exactly representable, so the result is exact.
        template <std::size_t K, std::size_t P, int N>
        void
    check_exact ()
    {
            volatile double
        x = 1.0;
            volatile double
        h = 0.5;
        CAPTURE(N);
        CHECK(central_finite_difference <0, K, P> (monomial <N>, h, x)
            == monomial_derivative <N, int (K)> (x));
    }

        template <std::size_t K, std::size_t P, int... N>
        void
    check_exact_up_to (std::integer_sequence <int, N...>)
    {
        (check_exact <K, P, N> (), ...);
    }

    // The ratio of the errors of the scheme of order K and accuracy P on exp at
    // 1, with the steps 0.1 and 0.05.
        template <std::size_t K, std::size_t P>
        double
    convergence_ratio ()
    {
            volatile double
        x = 1.0;
            auto const
        f = [] (double t) { return std::exp (t); };
            double const
        exact = std::exp (x);
            auto const
        error = [&] (double h)
        {
            return central_finite_difference <0, K, P> (f, h, x) - exact;
        };
        return error (0.1) / error (0.05);
    }

    // Whether central_finite_difference <Index, Order> (a...) is noexcept.
        template <std::size_t Index, std::size_t Order, class... A>
        constexpr bool
    nothrow = noexcept (
        central_finite_difference <Index, Order> (std::declval <A> ()...)
    );

    // The quotient of a throwing_value_t by the step: its division by the
    // step, for the second derivatives, throws if Throwing is 5.
        template <int Throwing>
        struct
    throwing_rate_t
    {
            double
        value;
            friend throwing_rate_t
        operator / (throwing_rate_t const& a, double h)
            noexcept (Throwing != 5)
        {
            return { a.value / h };
        }
    };

    // A value of a function whose operation number Throwing throws: 1, the
    // multiplication by an int; 2, the sum; 3, the division by an int; 4, the
    // division by the step.
        template <int Throwing>
        struct
    throwing_value_t
    {
            double
        value;
            friend throwing_value_t
        operator * (int k, throwing_value_t const& a) noexcept (Throwing != 1)
        {
            return { k * a.value };
        }
            friend throwing_value_t
        operator + (throwing_value_t const& a, throwing_value_t const& b)
            noexcept (Throwing != 2)
        {
            return { a.value + b.value };
        }
            friend throwing_value_t
        operator / (throwing_value_t const& a, int k) noexcept (Throwing != 3)
        {
            return { a.value / k };
        }
            friend throwing_rate_t <Throwing>
        operator / (throwing_value_t const& a, double h)
            noexcept (Throwing != 4)
        {
            return { a.value / h };
        }
    };

        template <int Throwing>
        constexpr auto
    throwing_value = [] (double x) noexcept
    {
        return throwing_value_t <Throwing> { x };
    };

        template <int Throwing>
        using
    throwing_value_function_t = decltype (throwing_value <Throwing>);

    // An argument whose operation number Throwing throws: 6, the copy; 7, the
    // assignment; 8, the shift by the step.
        template <int Throwing>
        struct
    throwing_argument_t
    {
            double
        value;
            explicit
        throwing_argument_t (double x) noexcept
            : value { x }
        {}
        throwing_argument_t (throwing_argument_t const& other)
            noexcept (Throwing != 6)
            : value { other.value }
        {}
            throwing_argument_t&
        operator = (throwing_argument_t const& other) noexcept (Throwing != 7)
        {
            value = other.value;
            return *this;
        }
            friend throwing_argument_t
        operator + (throwing_argument_t const& a, double delta)
            noexcept (Throwing != 8)
        {
            return throwing_argument_t { a.value + delta };
        }
    };

        template <int Throwing>
        constexpr auto
    of_throwing_argument = [] (throwing_argument_t <Throwing> const& x) noexcept
    {
        return x.value;
    };

        template <int Throwing>
        using
    of_throwing_argument_t = decltype (of_throwing_argument <Throwing>);

        constexpr auto
    noexcept_identity = [] (auto x) noexcept { return x; };

        using
    noexcept_identity_t = decltype (noexcept_identity);

        constexpr auto
    noexcept_first = [] (auto x, auto) noexcept { return x; };

        using
    noexcept_first_t = decltype (noexcept_first);

    // Whether check_derivative <Index> (a...) is a valid call.
        template <std::size_t Index, class... A>
        concept
    checkable = requires (A&&... a)
    {
        check_derivative <Index> (std::forward <A> (a)...);
    };

    // Whether check_derivative <Index> (a...) is noexcept.
        template <std::size_t Index, class... A>
        constexpr bool
    nothrow_check = noexcept (
        check_derivative <Index> (std::declval <A> ()...)
    );

    // x as the test tools print it: in hexadecimal, and in decimal with the
    // digits that identify it.
        template <class T>
        std::string
    printed (T x)
    {
            char
        buffer [128];
        if constexpr (std::same_as <T, long double>)
        {
            std::snprintf (
                  buffer
                , sizeof buffer
                , "%La (%.*Lg)"
                , x
                , std::numeric_limits <T>::max_digits10
                , x
            );
        }
        else
        {
            std::snprintf (
                  buffer
                , sizeof buffer
                , "%a (%.*g)"
                , static_cast <double> (x)
                , std::numeric_limits <T>::max_digits10
                , static_cast <double> (x)
            );
        }
        return buffer;
    }

    // The derivative of f multiplied by 1 + relative.
        auto
    off_by (auto const& derivative, double relative)
    {
        return [&derivative, relative] (auto const&... x)
        {
            return derivative (x...) * (1 + relative);
        };
    }
} // namespace

TEST_CASE("exact for the polynomials of degree less than order + accuracy")
{
    check_exact_up_to <1, 2> (std::make_integer_sequence <int, 3> {});
    check_exact_up_to <1, 4> (std::make_integer_sequence <int, 5> {});
    check_exact_up_to <2, 2> (std::make_integer_sequence <int, 4> {});
    check_exact_up_to <2, 4> (std::make_integer_sequence <int, 6> {});
}

TEST_CASE("leading error term for the polynomial of degree order + accuracy")
{
    // The error is c h^P f^(K+P) (x), with c = 1/6, -1/30, 1/12 and -1/90.
    // With x = 1 and h = 1/2, it is exact.
        volatile double
    x = 1.0;
        volatile double
    h = 0.5;
    CHECK(central_finite_difference <0, 1, 2> (monomial <3>, h, x)
        == 3.0 + 0.25);
    CHECK(central_finite_difference <0, 1, 4> (monomial <5>, h, x)
        == 5.0 - 0.25);
    CHECK(central_finite_difference <0, 2, 2> (monomial <4>, h, x)
        == 12.0 + 0.5);
    CHECK(central_finite_difference <0, 2, 4> (monomial <6>, h, x)
        == 30.0 - 0.5);
}

TEST_CASE("default order and accuracy: first derivative to second order")
{
        volatile double
    x = 1.0;
        volatile double
    h = 0.5;
    CHECK(central_finite_difference (monomial <3>, h, x) == 3.0 + 0.25);
}

TEST_CASE("derivative with respect to the argument of the given index")
{
    // f (x, y) = x^3 y^5 + x y, exact on dyadic values.
        auto const
    f = [] (double x, double y)
    {
        return monomial <3> (x) * monomial <5> (y) + x * y;
    };
        volatile double
    x = 1.0;
        volatile double
    y = 0.5;
        volatile double
    h = 0.25;
    // Degree 3 in x: the fourth order schemes are exact.
    CHECK(central_finite_difference <0, 1, 4> (f, h, x, y)
        == 3.0 * x * x * monomial <5> (y) + y);
    CHECK(central_finite_difference <0, 2, 4> (f, h, x, y)
        == 6.0 * x * monomial <5> (y));
    // Degree 5 in y: the sixth derivative vanishes, so the fourth order
    // scheme is exact for the second derivative...
    CHECK(central_finite_difference <1, 2, 4> (f, h, x, y)
        == x * x * x * 20.0 * monomial <3> (y));
    // ... but not for the first derivative: error -h^4/30 * 120 x^3.
    CHECK(central_finite_difference <1, 1, 4> (f, h, x, y)
        == x * x * x * 5.0 * monomial <4> (y) + x
            - 4.0 * h * h * h * h * x * x * x);
}

TEST_CASE("convergence compared with std::exp")
{
    // Halving the step divides the error by about 2^P.
    // The higher order terms make it differ by at most 9e-4 relatively.
    CHECK(within_relative (convergence_ratio <1, 2> (), 4.0, 0.01));
    CHECK(within_relative (convergence_ratio <1, 4> (), 16.0, 0.01));
    CHECK(within_relative (convergence_ratio <2, 2> (), 4.0, 0.01));
    CHECK(within_relative (convergence_ratio <2, 4> (), 16.0, 0.01));
}

TEST_CASE("the function is called as an lvalue: it is called several times")
{
    // The rvalue overload stands for one that consumes the object (e.g.
    // moves from a member): calling it more than once would be a use after
    // move.
        struct
    function_t
    {
            double
        operator () (double x) const&
        {
            return x * x;
        }
            double
        operator () (double) &&
        {
            return 0.0;
        }
    };
        volatile double
    x = 1.0;
        volatile double
    h = 0.5;
    CHECK(central_finite_difference <0, 1, 2> (function_t {}, h, x) == 2.0);
    CHECK(central_finite_difference <0, 1, 4> (function_t {}, h, x) == 2.0);
    CHECK(central_finite_difference <0, 2, 2> (function_t {}, h, x) == 2.0);
    CHECK(central_finite_difference <0, 2, 4> (function_t {}, h, x) == 2.0);
}

TEST_CASE("the shifted argument keeps its type: no narrowing")
{
    // A double step would be truncated by an int argument, and rounded by a
    // float one (1000.f + 1e-6 == 1000.f).
    static_assert (not callable <0, identity_t, double, int>);
    static_assert (not callable <0, identity_t, double, float>);
    static_assert (not callable <1, identity_2_t, double, double, int>);
    static_assert (callable <0, identity_t, double, double>);
    static_assert (callable <0, identity_t, float, float>);
    static_assert (callable <0, identity_t, int, int>);
    static_assert (callable <1, identity_2_t, double, int, double>);
    // A float step on a double argument is exact.
    static_assert (callable <0, identity_t, float, double>);
        volatile double
    x = 1.0;
        volatile float
    h = 0.5f;
    CHECK(central_finite_difference (monomial <2>, h, x) == 2.0);
}

TEST_CASE("only the implemented schemes are callable")
{
    static_assert (callable_scheme <1, 2, identity_t, double, double>);
    static_assert (callable_scheme <1, 4, identity_t, double, double>);
    static_assert (callable_scheme <2, 2, identity_t, double, double>);
    static_assert (callable_scheme <2, 4, identity_t, double, double>);
    static_assert (not callable_scheme <0, 2, identity_t, double, double>);
    static_assert (not callable_scheme <3, 2, identity_t, double, double>);
    static_assert (not callable_scheme <1, 0, identity_t, double, double>);
    static_assert (not callable_scheme <1, 3, identity_t, double, double>);
    static_assert (not callable_scheme <1, 6, identity_t, double, double>);
}

TEST_CASE("the index must designate an argument")
{
    static_assert (not callable <1, identity_t, double, double>);
    static_assert (not callable <2, identity_2_t, double, double, double>);
    static_assert (not callable <0, identity_t, double>);
}

TEST_CASE("the function must be callable with the arguments")
{
        constexpr auto
    takes_string = [] (std::string const&) { return 0.0; };
        constexpr auto
    takes_two = [] (double, double) { return 0.0; };
        struct
    rvalue_only_t
    {
            double
        operator () (double x) &&
        {
            return x;
        }
    };
    static_assert (not callable <0, decltype (takes_string), double, double>);
    static_assert (not callable <0, decltype (takes_two), double, double>);
    // The function is called several times: it must be callable as an
    // lvalue.
    static_assert (not callable <0, rvalue_only_t, double, double>);
}

TEST_CASE("the values of the function support the arithmetic of the scheme")
{
        constexpr auto
    returns_void = [] (double) {};
        constexpr auto
    returns_string = [] (double) { return std::string {}; };
    static_assert (not callable <0, decltype (returns_void), double, double>);
    static_assert (not callable <0, decltype (returns_string), double, double>);
}

TEST_CASE("noexcept when nothing the scheme does throws")
{
    static_assert (nothrow <0, 1, noexcept_identity_t, double, double>);
    static_assert (nothrow <0, 2, noexcept_identity_t, double, double>);
    static_assert (nothrow <1, 2, noexcept_first_t, double, double, double>);
    // The function.
    static_assert (not nothrow <0, 1, identity_t, double, double>);
    static_assert (not nothrow <0, 2, identity_t, double, double>);
    // The arithmetic of the values.
    static_assert (
        nothrow <0, 2, throwing_value_function_t <0>, double, double>
    );
    static_assert (
        not nothrow <0, 1, throwing_value_function_t <1>, double, double>
    );
    static_assert (
        not nothrow <0, 1, throwing_value_function_t <2>, double, double>
    );
    static_assert (
        not nothrow <0, 1, throwing_value_function_t <3>, double, double>
    );
    static_assert (
        not nothrow <0, 1, throwing_value_function_t <4>, double, double>
    );
    // The second division by the step is only for the second derivatives.
    static_assert (
        nothrow <0, 1, throwing_value_function_t <5>, double, double>
    );
    static_assert (
        not nothrow <0, 2, throwing_value_function_t <5>, double, double>
    );
    // The arguments.
    static_assert (nothrow <
          0, 1, of_throwing_argument_t <0>, double, throwing_argument_t <0>
    >);
    static_assert (not nothrow <
          0, 1, of_throwing_argument_t <6>, double, throwing_argument_t <6>
    >);
    static_assert (not nothrow <
          0, 1, of_throwing_argument_t <7>, double, throwing_argument_t <7>
    >);
    static_assert (not nothrow <
          0, 1, of_throwing_argument_t <8>, double, throwing_argument_t <8>
    >);
    // An argument that isn't shifted is copied, never assigned nor shifted.
    static_assert (nothrow <
          0, 1, noexcept_first_t, double, double, throwing_argument_t <7>
    >);
    static_assert (nothrow <
          0, 1, noexcept_first_t, double, double, throwing_argument_t <8>
    >);
    static_assert (not nothrow <
          0, 1, noexcept_first_t, double, double, throwing_argument_t <6>
    >);
    // The types above compute the right values.
        auto const
    x = opaque <double> (1.0);
    CHECK(central_finite_difference <0, 2> (
          [] (double t) noexcept { return throwing_value_t <0> { t * t }; }
        , 0.5
        , x
    ).value == 2.0);
    CHECK(central_finite_difference (
          of_throwing_argument <0>
        , 0.5
        , throwing_argument_t <0> { x }
    ) == 1.0);
}

TEST_CASE("check_derivative: correct derivatives pass")
{
        auto const
    exp = [] (double x) { return std::exp (x); };
        auto const
    log = [] (double x) { return std::log (x); };
        auto const
    inverse = [] (double x) { return 1 / x; };
        auto const
    sin = [] (double x) { return std::sin (x); };
        auto const
    cos = [] (double x) { return std::cos (x); };
    for (auto const x: { -20.0, -1.5, 1e-3, 0.7, 3.0, 40.0 })
    {
        CAPTURE(x);
        CHECK(check_derivative (exp, exp, opaque <double> (x)));
        CHECK(check_derivative (sin, cos, opaque <double> (x)));
    }
    for (auto const x: { 1e-3, 0.7, 1.0, 3.0, 1e3 })
    {
        CAPTURE(x);
        CHECK(check_derivative (log, inverse, opaque <double> (x)));
    }
    // Where the derivative is 0, or nearly: a fixed relative tolerance would
    // fail there.
    CHECK(check_derivative (
          [] (double x) { return x * x * x - 3 * x; }
        , [] (double x) { return 3 * x * x - 3; }
        , opaque <double> (1.0)
    ));
    CHECK(check_derivative (sin, cos, opaque <double> (std::numbers::pi / 2)));
    // With respect to the second argument.
    CHECK(check_derivative <1> (
          [] (double x, double y) { return std::sin (x * y) + x / y; }
        , [] (double x, double y) { return x * std::cos (x * y) - x / (y * y); }
        , opaque <double> (0.3)
        , opaque <double> (-2.5)
    ));
    // In float and long double.
    CHECK(check_derivative (
          [] (float x) { return std::exp (x); }
        , [] (float x) { return std::exp (x); }
        , opaque <float> (1.5)
    ));
    CHECK(check_derivative (
          [] (long double x) { return std::exp (x); }
        , [] (long double x) { return std::exp (x); }
        , opaque <long double> (1.5)
    ));
}

TEST_CASE("check_derivative: each part of the tolerance is needed")
{
    // The truncation error, bounded by Richardson's estimate, where the
    // function varies faster than its argument.
    CHECK(check_derivative (
          [] (double x) { return std::sin (100 * x); }
        , [] (double x) { return 100 * std::cos (100 * x); }
        , opaque <double> (1.0)
    ));
    // The noise of the function, computed with a cancellation.
    CHECK(check_derivative (
          [] (double x) { return (std::exp (x) + 1e8) - 1e8; }
        , [] (double x) { return std::exp (x); }
        , opaque <double> (1.0)
    ));
    // The noise of the derivative, computed with a cancellation.
    CHECK(check_derivative (
          [] (double x) { return std::exp (x); }
        , [] (double x) { return (std::exp (x) + 1e8) - 1e8; }
        , opaque <double> (1.0)
    ));
    // A variation smaller than the rounding of the value: the function is
    // constant in floating point, and its finite difference 0.
    CHECK(check_derivative (
          [] (double x) { return 1 + 1e-17 * x; }
        , [] (double /* x */) { return 1e-17; }
        , opaque <double> (1.0)
    ));
    // A rounding error that changes too slowly to show at 4 ulps of the
    // argument: 1 - cos (x) is the same over many ulps of a small x.
    for (auto const x: { 0.0114139647, 0.0174529257, 0.0242074089 })
    {
        CAPTURE(x);
        CHECK(check_derivative (
              [] (double t) { return (1 - std::cos (t)) / (t * t); }
            , [] (double t)
            {
                return (t * std::sin (t) - 2 * (1 - std::cos (t)))
                    / (t * t * t);
            }
            , opaque <double> (x)
        ));
    }
}

TEST_CASE("check_derivative: wrong derivatives fail")
{
        auto const
    exp = [] (double x) { return std::exp (x); };
        auto const
    log = [] (double x) { return std::log (x); };
        auto const
    inverse = [] (double x) { return 1 / x; };
        auto const
    sqrt = [] (double x) { return std::sqrt (x); };
        auto const
    d_sqrt = [] (double x) { return 1 / (2 * std::sqrt (x)); };
    for (auto const x: { -1.5, 0.7, 3.0, 40.0 })
    {
        CAPTURE(x);
            auto const
        y = opaque <double> (x);
        CHECK(not check_derivative (exp, off_by (exp, 1e-6), y));
        CHECK(not check_derivative (exp, off_by (exp, -1e-6), y));
    }
    for (auto const x: { 1e-3, 0.7, 3.0, 1e3 })
    {
        CAPTURE(x);
            auto const
        y = opaque <double> (x);
        CHECK(not check_derivative (log, off_by (inverse, 1e-6), y));
        CHECK(not check_derivative (sqrt, off_by (d_sqrt, 1e-6), y));
    }
    // Where the function is computed accurately, much smaller errors fail:
    // 1e-8 is 12 to 19 times the tolerance.
    for (auto const x: { 0.7, 3.0, 1e3 })
    {
        CAPTURE(x);
            auto const
        y = opaque <double> (x);
        CHECK(not check_derivative (sqrt, off_by (d_sqrt, 1e-8), y));
        CHECK(not check_derivative (sqrt, off_by (d_sqrt, -1e-8), y));
    }
    // A coefficient forgotten.
    CHECK(not check_derivative (
          [] (double x) { return std::sin (2 * x); }
        , [] (double x) { return std::cos (2 * x); }
        , opaque <double> (0.3)
    ));
    // With respect to the wrong argument.
    CHECK(not check_derivative <1> (
          [] (double x, double y) { return x * x * y; }
        , [] (double x, double y) { return 2 * x * y; }
        , opaque <double> (0.3)
        , opaque <double> (-2.5)
    ));
}

TEST_CASE("check_derivative: the argument must be nonzero")
{
    // The step is 0: the finite difference is NaN, and the check fails.
        auto const
    check = check_derivative (
          [] (double x) { return std::exp (x); }
        , [] (double x) { return std::exp (x); }
        , opaque <double> (0.0)
    );
    CHECK(not check);
    CHECK(std::isnan (check.finite_difference));
}

TEST_CASE("derivative_check_t: true within the tolerance")
{
    CHECK(derivative_check_t <double> { 1.0, 1.0, 0.0 });
    CHECK(derivative_check_t <double> { 1.0, 1.5, 0.5 });
    CHECK(derivative_check_t <double> { 1.5, 1.0, 0.5 });
    CHECK(not derivative_check_t <double> { 1.0, 1.5, 0.25 });
    CHECK(not derivative_check_t <double> { 1.5, 1.0, 0.25 });
        constexpr auto
    nan = std::numeric_limits <double>::quiet_NaN ();
        constexpr auto
    infinity = std::numeric_limits <double>::infinity ();
    CHECK(not derivative_check_t <double> { nan, 1.0, infinity });
    CHECK(not derivative_check_t <double> { 1.0, nan, infinity });
    CHECK(not derivative_check_t <double> { 1.0, 1.0, nan });
}

TEST_CASE("derivative_check_t: printed with all the digits")
{
        auto const
    expected = [] <class T> (T d, T f, T t)
    {
        return "{ derivative: " + printed (d)
            + ", finite difference: " + printed (f)
            + ", difference: " + printed (d - f)
            + ", tolerance: " + printed (t) + " }";
    };
    {
            std::ostringstream
        out;
        out << derivative_check_t <double> { 0.1, 1.0 / 3, 1e-300 };
        CHECK(out.str () == expected (0.1, 1.0 / 3, 1e-300));
    }
    {
            std::ostringstream
        out;
        out << derivative_check_t <float> { 0.1f, 1.0f / 3, 1e-30f };
        CHECK(out.str () == expected (0.1f, 1.0f / 3, 1e-30f));
    }
    {
            std::ostringstream
        out;
        out << derivative_check_t <long double> { 0.1L, 1.0L / 3, 1e-300L };
        CHECK(out.str () == expected (0.1L, 1.0L / 3, 1e-300L));
    }
    // The format of the stream is left as it was.
        std::ostringstream
    out;
    out << std::fixed;
    out.precision (3);
        auto const
    flags = out.flags ();
    out << derivative_check_t <double> { 0.1, 0.2, 0.3 };
    CHECK(out.flags () == flags);
    CHECK(out.precision () == 3);
}

TEST_CASE("check_derivative: the calls that are valid")
{
        constexpr auto
    exp = [] (double x) { return std::exp (x); };
        using
    exp_t = decltype (exp);
        constexpr auto
    to_string = [] (double) { return std::string {}; };
        using
    to_string_t = decltype (to_string);
        constexpr auto
    of_two = [] (double x, double y) { return x * y; };
        using
    of_two_t = decltype (of_two);
    static_assert (checkable <0, exp_t, exp_t, double>);
    static_assert (checkable <0, exp_t, exp_t, float>);
    static_assert (checkable <1, of_two_t, of_two_t, double, double>);
    // The argument Index must exist, and be a floating-point number.
    static_assert (not checkable <1, exp_t, exp_t, double>);
    static_assert (not checkable <0, exp_t, exp_t, int>);
    static_assert (checkable <1, of_two_t, of_two_t, int, double>);
    // The function and the derivative take the arguments.
    static_assert (not checkable <0, of_two_t, exp_t, double>);
    static_assert (not checkable <0, exp_t, of_two_t, double>);
    // They give floating-point values.
    static_assert (not checkable <0, to_string_t, exp_t, double>);
    static_assert (not checkable <0, exp_t, to_string_t, double>);
}

TEST_CASE("check_derivative: noexcept when the functions are")
{
        constexpr auto
    nothrow_exp = [] (double x) noexcept { return std::exp (x); };
        using
    nothrow_exp_t = decltype (nothrow_exp);
        constexpr auto
    exp = [] (double x) { return std::exp (x); };
        using
    exp_t = decltype (exp);
    static_assert (nothrow_check <0, nothrow_exp_t, nothrow_exp_t, double>);
    static_assert (not nothrow_check <0, exp_t, nothrow_exp_t, double>);
    static_assert (not nothrow_check <0, nothrow_exp_t, exp_t, double>);
    // The arguments are copied.
        constexpr auto
    of_two = [] (double x, auto const& y) noexcept
    {
        return x * y.value;
    };
        using
    of_two_t = decltype (of_two);
    static_assert (not nothrow_check <
          0, of_two_t, of_two_t, double, throwing_argument_t <6>
    >);
    static_assert (nothrow_check <
          0, of_two_t, of_two_t, double, throwing_argument_t <0>
    >);
}
