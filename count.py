"""Count stationary points of the calibrated 3-mode protocol on 0 < exp(-w) < 1."""

from flint import arb as R, arb_poly as Poly, ctx
from math import comb
from pathlib import Path
import json

ctx.prec = 320


def polynomial():
    rates = [1, 14, 100]
    x = Poly([0, 1])
    modes = [(R(1) / 5 + x**r) * p for r, p in zip(rates, [2, 69, 129])]
    D = sum(modes)
    star = R(299) / 300
    B = [modes[0], modes[0] + modes[1]]
    U = [b - b(star) / D(star) * D for b in B]
    V = [D * b.derivative() - D.derivative() * b for b in B]

    def gram(i, j):
        def s(a, b):
            return rates[a] + rates[b]

        return (R(s(i, j + 1) * s(i + 1, j)) / (s(i, j) * s(i + 1, j + 1))).log()

    return sum(U[i] * V[j] * gram(i, j) for i in range(2) for j in range(2))


def bernstein(poly):
    d = 299
    if poly.degree() > d:
        raise ArithmeticError("degree")
    u = [poly[j] / comb(d, j) for j in range(d + 1)]
    return [sum(u[j] * comb(i, j) for j in range(i + 1)) for i in range(d + 1)]


def split(p):
    a, b = [p[0]], [p[-1]]
    while len(p) > 1:
        p = [(x + y) / 2 for x, y in zip(p, p[1:])]
        a.append(p[0])
        b.append(p[-1])
    return a, b[::-1]


def isolate(p, j=0, k=0):
    signs = [1 if x > 0 else -1 if x < 0 else 0 for x in p]
    if not all(signs):
        raise ValueError("uncertain sign")
    count = sum(x != y for x, y in zip(signs, signs[1:]))
    if count == 0:
        return []
    if k == 24:
        if count != 1:
            raise ValueError("unresolved roots")
        return [[j, signs[0], signs[-1]]]
    a, b = split(p)
    return isolate(a, j * 2, k + 1) + isolate(b, 2 * j + 1, k + 1)


def check(rec, expected):
    if type(rec) is not list or len(rec) != 5:
        raise ValueError("five cells")
    if any(
        type(x) is not list or len(x) != 3 or any(type(y) is not int for y in x)
        for x in rec
    ):
        raise ValueError("integer triples")
    if rec != expected or [x[1:] for x in rec] != [
        [-1, 1],
        [1, -1],
        [-1, 1],
        [1, -1],
        [-1, 1],
    ]:
        raise ValueError("cells or signs")


if __name__ == "__main__":
    import sys

    f = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).with_name("cells.json")
    )
    p = polynomial()
    cells = isolate(bernstein(p))
    check(json.loads(f.read_text()), cells)
    print("complete: degree bound 299; cells at depth 24")
    for j, left, right in reversed(cells):
        z = R(j) / 2**24
        print(
            "minimum" if left < 0 else "maximum",
            j,
            (-(z.union(z + R(1) / 2**24).log())),
        )
