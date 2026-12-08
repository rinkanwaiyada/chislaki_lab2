from math import ceil

import matplotlib.pyplot as graph

def value(f, x, values):
    if x not in values:
        values[x] = f(x)
    return values[x]


def result(f, a, b, values, history, reason, iterations):
    x = (a + b) / 2
    fx = value(f, x, values)
    return x, fx, a, b, iterations, len(values), history, reason


def grid_search(f, a, b, eps=None, budget=None):
    if eps is not None and b - a <= 2 * eps:
        values = {a: f(a)}
        value(f, b, values)
        return result(f, a, b, values, [], "точность", 0)

    if budget is None:
        n = ceil((b - a) / eps) + 1
        if n > 10**5:
            return None, None, a, b, 0, 0, [], f"превышен лимит, узлов {n}"
        if (b - a) / (n - 1) >= eps and n < 10**5:
            n += 1
    else:
        n = budget - 1

    values = {a: f(a)}
    value(f, b, values)
    h = (b - a) / (n - 1)
    points = [a]
    for i in range(1, n - 1):
        points.append(a + i * h)
    points.append(b)

    for i in range(1, n):
        if points[i - 1] >= points[i]:
            return result(f, a, b, values, [], "округление", 0)

    history = []
    best = 0
    for i in range(n):
        x = points[i]
        fx = value(f, x, values)
        history.append((a, b, x, fx))
        if fx < values[points[best]]:
            best = i

    a = points[max(0, best - 1)]
    b = points[min(n - 1, best + 1)]
    reason = "бюджет"
    if eps is not None:
        reason = "точность" if b - a <= 2 * eps else "округление"

    return result(f, a, b, values, history, reason, 1)


def dichotomy(f, a, b, eps=None, budget=None, delta=5 * 10**-7):
    values = {a: f(a)}
    value(f, b, values)
    history = []
    reason = "точность"

    while eps is None or b - a > 2 * eps:
        x = (a + b) / 2
        c = x - delta
        d = x + delta
        if not a < c < d < b:
            reason = "округление"
            break

        new = (c not in values) + (d not in values)
        if budget is not None and len(values) + new > budget - 1:
            reason = "бюджет"
            break

        fc = value(f, c, values)
        fd = value(f, d, values)
        history.append((a, b, c, d, fc, fd))
        if fc <= fd:
            b = d
        else:
            a = c

    return result(f, a, b, values, history, reason, len(history))


def golden(f, a, b, eps=None, budget=None):
    values = {a: f(a)}
    value(f, b, values)
    history = []
    reason = "точность"
    r = (5**0.5 - 1) / 2
    c = b - r * (b - a)
    d = a + r * (b - a)

    while eps is None or b - a > 2 * eps:
        if not a < c < d < b:
            reason = "округление"
            break

        new = (c not in values) + (d not in values)
        if budget is not None and len(values) + new > budget - 1:
            reason = "бюджет"
            break

        fc = value(f, c, values)
        fd = value(f, d, values)
        history.append((a, b, c, d, fc, fd))
        if fc <= fd:
            b = d
            d = c
            c = b - r * (b - a)
        else:
            a = c
            c = d
            d = a + r * (b - a)

    return result(f, a, b, values, history, reason, len(history))


def fibonacci(f, a, b, eps=None, budget=None):
    values = {a: f(a)}
    value(f, b, values)
    history = []
    fib = [0, 1, 1, 2]
    if budget is None:
        while (b - a) * 1.002 / fib[-1] > 2 * eps:
            fib.append(fib[-1] + fib[-2])
    else:
        while len(fib) <= budget - 2:
            fib.append(fib[-1] + fib[-2])

    m = len(fib) - 1
    c = a + (b - a) * fib[m - 2] / fib[m]
    d = a + (b - a) * fib[m - 1] / fib[m]
    reason = "бюджет" if budget is not None else "точность"

    while m >= 3 and (eps is None or b - a > 2 * eps):
        if m == 3:
            d = c + (b - a) / 1000

        if not a < c < d < b:
            reason = "округление"
            break

        new = (c not in values) + (d not in values)
        if budget is not None and len(values) + new > budget - 1:
            reason = "бюджет"
            break

        fc = value(f, c, values)
        fd = value(f, d, values)
        history.append((a, b, c, d, fc, fd))
        if fc <= fd:
            b = d
            d = c
            if m > 4:
                c = a + (b - a) * fib[m - 3] / fib[m - 1]
        else:
            a = c
            c = d
            if m > 4:
                d = a + (b - a) * fib[m - 2] / fib[m - 1]

        m -= 1

    if eps is not None and b - a > 2 * eps:
        reason = "округление"

    return result(f, a, b, values, history, reason, len(history))


def brent(f, a, b, eps):
    values = {a: f(a)}
    value(f, b, values)
    history = []
    x = (a + b) / 2
    fx = value(f, x, values)
    w = x
    v = x
    fw = fx
    fv = fx
    old_step = b - a
    reason = "точность"

    while b - a > 2 * eps:
        u = x
        kind = "золотое сечение"
        if x != w and x != v and w != v:
            p = (fw - fx) / (w - x)
            q = (fv - fw) / (v - w)
            s = (q - p) / (v - x)
            if s > 0:
                candidate = (x + w - p / s) / 2
                margin = (b - a) / 100
                if (
                    a + margin < candidate < b - margin
                    and a + margin < x < b - margin
                    and 0 < abs(candidate - x) < abs(old_step) / 2
                ):
                    u = candidate
                    kind = "парабола"

        if kind == "золотое сечение":
            if x < (a + b) / 2:
                u = x + (3 - 5**0.5) / 2 * (b - x)
            else:
                u = x + (3 - 5**0.5) / 2 * (a - x)

        if not a < u < b or u == x:
            reason = "округление"
            break

        old_step = u - x
        fu = value(f, u, values)
        history.append((a, b, x, u, fx, fu, kind))
        if fu < fx or (fu == fx and u < x):
            if u < x:
                b = x
            else:
                a = x

            v, fv = w, fw
            w, fw = x, fx
            x, fx = u, fu
        else:
            if u < x:
                a = u
            else:
                b = u

            if fu <= fw or w == x:
                v, fv = w, fw
                w, fw = u, fu
            elif fu <= fv or v == x or v == w:
                v, fv = u, fu

    return result(f, a, b, values, history, reason, len(history))


def f0(x):
    return 1


def f1(x):
    return x


def f2(x):
    return -x


def f3(x):
    return (x - 0.37)**2


def f4(x):
    return abs(x - 0.37)


def f5(x):
    return (x - 0.37)**4


def f6(x):
    return max(abs(x - 0.37) - 0.4, 0)**2


def edge(x):
    return (x - 2)**2


def g(x):
    return min((x - 1.2)**2, (x + 0.8)**2 + 0.15)




def errors(x, fx, left, right, f_min):
    ex = max(left - x, x - right, 0)
    ef = fx - f_min
    return ex, ef


def task_3():
    lengths = {}
    for method in (dichotomy, golden, fibonacci):
        x, fx, a, b, k, n, history, reason = method(f3, -2, 2, 10**-6)
        lengths[method.__name__] = [end - start for start, end, *_ in history]
        lengths[method.__name__].append(b - a)

    graph.figure()
    for name, l_values in lengths.items():
        graph.plot(range(len(l_values)), l_values, marker="o", label=name)
    graph.yscale("log")
    graph.xlabel("Номер итерации")
    graph.ylabel("Длина интервала")
    graph.legend()
    graph.grid(True)
    graph.show()

    graph.figure()
    for name, l_values in lengths.items():
        ratios = [l_values[i + 1] / l_values[i] for i in range(len(l_values) - 1)]
        graph.plot(range(len(ratios)), ratios, marker="o", label=name)
    graph.xlabel("Номер итерации")
    graph.ylabel("Отношение соседних длин")
    graph.legend()
    graph.grid(True)
    graph.show()


def task_4_1():
    cases = [(f0, -2, 2, 1), (edge, 2, 2, 0)]
    eps = 10**-4

    print("f | метод | eps | Nf | L | x | Ex | Ef | остановка")
    for f, left, right, f_min in cases:
        for method in (grid_search, dichotomy, golden, fibonacci):
            x, fx, a, b, k, n, history, reason = method(f, -2, 2, eps)
            ex, ef = errors(x, fx, left, right, f_min)
            print(f.__name__, method.__name__, eps, n, b - a, x, ex, ef, reason, sep=" | ")


def task_4_2():
    cases = [
        (f1, -2, -2, -2),
        (f2, 2, 2, -2),
        (f3, 0.37, 0.37, 0),
        (f4, 0.37, 0.37, 0),
        (f5, 0.37, 0.37, 0),
        (f6, 0.37 - 0.4, 0.37 + 0.4, 0),
    ]

    print("f | метод | eps | Nf | L | x | Ex | Ef | остановка")
    for f, left, right, f_min in cases:
        graph.figure()
        for method in (grid_search, dichotomy, golden, fibonacci):
            e_values = []
            n_values = []
            for eps in (10**-2, 10**-4, 10**-6):
                x, fx, a, b, k, n, history, reason = method(f, -2, 2, eps)

                if x is None:
                    print(f.__name__, method.__name__, eps, n, "-", "-", "-", "-", reason, sep=" | ")
                else:
                    ex, ef = errors(x, fx, left, right, f_min)
                    print(f.__name__, method.__name__, eps, n, b - a, x, ex, ef, reason, sep=" | ")
                    e_values.append(eps)
                    n_values.append(n)

            graph.loglog(e_values, n_values, marker="o", label=method.__name__)

        graph.xlabel("Точность")
        graph.ylabel(f"Nf ({f.__name__})")
        graph.legend()
        graph.grid(True)
        graph.show()


def task_4_3():
    cases = [(f3, 0.37, 0.37), (f6, 0.37 - 0.4, 0.37 + 0.4)]

    print("f | метод | бюджет | Nf | L | x | Ex | Ef | остановка")
    for f, left, right in cases:
        results = {}
        for method in (grid_search, dichotomy, golden, fibonacci):
            rows = []
            for budget in (10, 20, 40):
                x, fx, a, b, k, n, history, reason = method(f, -2, 2, budget=budget)
                ex, ef = errors(x, fx, left, right, 0)
                print(f.__name__, method.__name__, budget, n, b - a, x, ex, ef, reason, sep=" | ")
                rows.append((n, b - a, ex, ef))

            results[method.__name__] = rows

        for i, label in [(1, "L"), (2, "Ex"), (3, "Ef")]:
            graph.figure()
            for name, rows in results.items():
                n_values = [row[0] for row in rows]
                y_values = [row[i] for row in rows]
                graph.plot(n_values, y_values, marker="o", label=name)

            if f is f3:
                graph.yscale("log")
            graph.xlabel("Nf")
            graph.ylabel(f"{label} ({f.__name__})")
            graph.legend()
            graph.grid(True)
            graph.show()


def task_5():
    for a, b in [(-2, 2), (0.5, 2)]:
        x_values = [a + i * (b - a) / 400 for i in range(401)]
        y_values = [g(x) for x in x_values]
        graph.figure()
        graph.plot(x_values, y_values)
        graph.xlabel("x")
        graph.ylabel("g(x)")
        graph.grid(True)
        graph.show()

        print(a, b, sep=" | ")
        print("метод | Nf | L | x | Ex | Ef | остановка")
        histories = {}
        for method in (grid_search, dichotomy, golden, fibonacci):
            x, fx, left, right, k, n, history, reason = method(g, a, b, 10**-4)
            ex, ef = errors(x, fx, 1.2, 1.2, 0)
            print(method.__name__, n, right - left, x, ex, ef, reason, sep=" | ")
            if method is not grid_search:
                histories[method.__name__] = history

        graph.figure()
        print("метод | k | c | d | f(c) | f(d) | a_new | b_new")
        for name, history in histories.items():
            a_values = [a]
            b_values = [b]
            first = None

            for i, row in enumerate(history, 1):
                left, right, c, d, fc, fd = row

                if fc <= fd:
                    a_new, b_new = left, d
                else:
                    a_new, b_new = c, right

                a_values.append(a_new)
                b_values.append(b_new)
                if first is None and not a_new <= 1.2 <= b_new:
                    first = (i, c, d, fc, fd, a_new, b_new)

            if first is not None:
                print(name, *first, sep=" | ")

            graph.plot(a_values, label=f"{name}, a")
            graph.plot(b_values, label=f"{name}, b")

        graph.xlabel("Номер итерации")
        graph.ylabel("Границы интервала")
        graph.legend()
        graph.grid(True)
        graph.show()


def task_6():
    for f in (f3, f5):
        base = golden(f, -2, 2, 10**-6)
        print(f.__name__)
        print("A | B | x | a | b | Nf | Ex | Ef исходной f | Ef масштабированной f")
        for scale in (10**-12, 1, 10**12):
            for offset in (0, 10**16):
                def new_f(x):
                    return scale * f(x) + offset

                x, fx, a, b, k, n, history, reason = golden(new_f, -2, 2, 10**-6)
                print(scale, offset, x, a, b, n, abs(x - 0.37), f(x), fx - offset, sep=" | ")

                first = None
                for i, row in enumerate(base[6], 1):
                    left, right, c, d, fc, fd = row
                    fc_new = new_f(c)
                    fd_new = new_f(d)
                    if (fc < fd, fc > fd) != (fc_new < fd_new, fc_new > fd_new):
                        first = (i, c, d, fc, fd, fc_new, fd_new)
                        break

                branch = None
                for i, (old, new) in enumerate(zip(base[6], history), 1):
                    if (old[4] <= old[5]) != (new[4] <= new[5]):
                        branch = i
                        break

                print("Первое изменение сравнения:", first)
                print("Первое изменение выбранного интервала:", branch)


def task_7_3():
    print("f | метод | eps | Nf | L | x | Ex | Ef | остановка")

    for f in (f3, f4, f5):
        for eps in (10**-4, 10**-6):
            for method in (golden, brent):
                x, fx, a, b, k, n, history, reason = method(f, -2, 2, eps)
                ex, ef = errors(x, fx, 0.37, 0.37, 0)
                print(f.__name__, method.__name__, eps, n, b - a, x, ex, ef, reason, sep=" | ")

            kinds = [row[-1] for row in history]
            print("Шаги Брента:", kinds)


if __name__ == "__main__":
    task_3()
    task_4_1()
    task_4_2()
    task_4_3()
    task_5()
    task_6()
    task_7_3()
