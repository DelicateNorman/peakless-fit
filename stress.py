"""Independent numerical integration of the post-step traces; not a root count."""

import mpmath as mp

mp.mp.dps = 52
rates = (1, 14, 100)
p = [mp.mpf(t) / 200 for t in (2, 69, 129)]
a = mp.mpf(1) / 5
w0 = mp.log(mp.mpf(300) / 299)


def G(s):
    return sum(v * mp.exp(-r * s) for r, v in zip(rates, p))


def G1(s):
    return -sum(r * v * mp.exp(-r * s) for r, v in zip(rates, p))


def evaluate(w):
    D = G(w) + a
    D1 = G1(w)
    Dtrue = G(w0) + a

    def integrand(logs):
        s = mp.exp(logs)
        fresh = a * G(s)
        trace = (G(w + s) + fresh) / D
        slope = (G1(w + s) - D1 * trace) / D
        diff = trace - (G(w0 + s) + fresh) / Dtrue
        return diff * (diff + 2j * slope)

    return mp.quad(integrand, [-54, -10, -6, -4, -2, 0, 2, 5])


for x in [
    "0.0033389012655146",
    "0.03890236011858",
    "0.36377966296158",
    "0.42456404080379",
    "0.60769454668090",
]:
    val = evaluate(mp.mpf(x))
    print(x, mp.nstr(val.real, 18), mp.nstr(val.imag, 6), flush=True)
