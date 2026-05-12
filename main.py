# Liron Sasonker, 207354366


import sympy

# import math

x = sympy.Symbol('x')


def poly_to_func(p):
    return sympy.lambdify(x, p, "math")


def Bisection_Method(p, start_point, end_point, epsilon=0.0001):
    f = poly_to_func(p)

    if f(start_point) * f(end_point) > 0:
        return None, 0

    a = start_point
    b = end_point
    counter = 0

    while abs(b - a) >= epsilon:
        counter += 1
        m = (a + b) / 2.0

        if abs(f(m)) < epsilon:
            return m, counter

        if f(a) * f(m) < 0:
            b = m
        else:
            a = m

    return (a + b) / 2.0, counter


def Newton_Raphson(p, start_point, end_point, epsilon=0.0001):
    f = poly_to_func(p)
    p_diff = sympy.diff(p, x)
    df = poly_to_func(p_diff)

    x_r = (start_point + end_point) / 2.0
    max_iter = 100
    counter = 0

    while counter < max_iter:
        counter += 1
        f_val = f(x_r)
        df_val = df(x_r)

        if abs(f_val) < epsilon:
            return x_r, counter

        if abs(df_val) < 1e-10:
            return None, counter

        x_next = x_r - (f_val / df_val)
        if abs(x_next - x_r) < epsilon:
            return x_next, counter

        x_r = x_next

    return None, counter


def secant_method(p, start_point, end_point, epsilon=0.0001):
    f = poly_to_func(p)
    max_iter = 100
    x0 = start_point
    x1 = end_point
    counter = 0

    while counter < max_iter:
        counter += 1
        f_x0 = f(x0)
        f_x1 = f(x1)

        if abs(f_x1) < epsilon:
            return x1, counter

        if f_x1 - f_x0 == 1e-10:
            print("ERROR!")
            return None, counter

        x_next = (x0 * f_x1 - x1 * f_x0) / (f_x1 - f_x0)

        if abs(x_next - x1) < epsilon:
            return x_next, counter

        x0 = x1
        x1 = x_next

    print("ERROR! Max iterations reached")
    return None, counter


def find_roots_in_range(p, range_start, range_end, method_func, step=0.1, epsilon=0.0001):
    f = poly_to_func(p)
    p_diff = sympy.diff(p, x)
    f_diff = poly_to_func(p_diff)

    found_roots = []

    a = range_start

    while round(a, 10) < range_end:
        b = round(a + step, 10)
        if b > range_end:
            b = range_end

        fa = f(a)
        fb = f(b)

        if fa * fb < 0:
            root, iters = method_func(p, a, b)
            if root is not None:
                if all(abs(root - r) > epsilon for r in found_roots):
                    found_roots.append(root)
                    print(f"Root: {round(root, 6)}, Iters: {iters}")

        da = f_diff(a)
        db = f_diff(b)
        if da * db < 0:
            root, iters = method_func(p_diff, a, b)
            if root is not None:
                if abs(f(root)) < 0.01:
                    if all(abs(root - r) > epsilon for r in found_roots):
                        found_roots.append(root)
                        print(f"Root: {round(root, 6)}, Iters: {iters}")

        a = b

    return found_roots


def main():
    p = x ** 3 - 6 * x ** 2 + 11 * x - 6
    range_start = 0
    range_end = 4
    step = 0.1

    print("=" * 50)
    print(f"poly: {50}")
    print(f"range: [{range_start}, {range_end}]")
    print("=" * 50)

    print("Type: 1-Bisection 2-Newton-Raphson 3-Secant")
    choice = input("Enter your choice: ").strip()

    methods = {
        "1": ("Bisection", Bisection_Method),
        "2": ("Newton-Raphson", Newton_Raphson),
        "3": ("Secant", secant_method),
    }

    if choice not in methods:
        print("Invalid")
        return

    method_name, method_func = methods[choice]
    print(f"\nMethod: {method_name}")
    print("=" * 50)

    roots = find_roots_in_range(p, range_start, range_end, step)

    print("-" * 50)
    print(f"num of roots: {len(roots)}")
    print(f"roots: {[round(r, 6) for r in sorted(roots)]}")


if __name__ == "__main__":
    main()
