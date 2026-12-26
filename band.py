"""Uniform bound for the entire 1% rate band, not a spectral discretization."""

from flint import arb as R, ctx

ctx.prec = 112


def bounds(w, h):
    t = R(w, h)
    a = R(1) / 5
    b = R(101) / 100
    d = b - 1
    p = 1 / (1 + a * (t * (R(1).union(b))).exp())
    z = R(1).union(b)
    k2 = p * (1 - p) * z**2 + p * R(0).union(d * d)
    k3 = p * (1 - p) * (1 - 2 * p) * z**3 + R(0, 4 * d * d)
    k4 = p * (1 - p) * (1 - 6 * p * (1 - p)) * z**4 + R(0, 30 * d * d)
    u = 1 / t - z + p * z
    l1 = -1 / t**2 - k2
    l2 = 2 / t**3 + k3
    l3 = -6 / t**4 - k4
    g = t * p * R(1).union((t * d).exp()).union((-t * d).exp())
    return (
        g,
        g * u,
        g * (u * u + l1),
        g * (u**3 + 3 * u * l1 + l2),
        g * (u**4 + 6 * u * u * l1 + 3 * l1**2 + 4 * u * l2 + l3),
    )


def test(N):
    t0 = R("1.4")
    t1 = R("2")
    low = []
    for i in range(N):
        w = t0 + (t1 - t0) * (2 * i + 1) / (2 * N)
        h = (t1 - t0) / (2 * N)
        x, a, b, c, d = bounds(w, h)
        val = 3 * b * b + 4 * a * c + (x - R(0).union(R(".84"))) * d
        if not val > R(".19"):
            raise ArithmeticError("inconclusive cell")
        low.append(float(val.lower()))
    print(N, min(low), low.index(min(low)))


if __name__ == "__main__":
    test(100)
    ratio = R(101) / 100
    m = 1 - R(1) / 2 - ratio / (1 + R(2).exp() / 5)
    n = 1 / R("1.4") - ratio + 1 / (1 + (ratio * R("1.4")).exp() / 5)
    if not (m > R(".09") and n > R(".25")):
        raise ArithmeticError("outside")
    if not (
        R(".815") * R("1.815").exp() > 5
        and R(".815") * R(".03").exp() < R(".84")
        and 15 < R(".84") * R(3).exp()
    ):
        raise ArithmeticError("height")
    print("outer lower bounds", float(n.lower()), float(m.lower()))
