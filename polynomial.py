"""Verify the trigonometric minorants (Section 6) with integer polynomials.

Take x=tan(|eta|/2). Both tent branches are checked on each entire
interval. The first knot, used to sample the tent during search, is
therefore not needed. Positive and negative angles have opposite sine
coefficients. Each endpoint at a discontinuity is checked from both sides.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, isqrt, lcm
import json
from pathlib import Path

m = F(410742, 10**6)
w = F("4.4934")
u = F(".40324")
p = F(".362096")
delta = F(".00006206")
D = 10**12
scale = 10**10
T = 10**18
pi0 = F("3.141592653589793238462643383279")


def need(ok, *msg):
    if not ok:
        raise ValueError(msg)


def floor(x, scale=T):
    return F((x * scale).__floor__(), scale)


def ceil(x, scale=T):
    return -floor(-x, scale)


def sqrtup(x):
    need(x >= 0, x)
    return F(1 + isqrt((x * T * T).__floor__()), T)


def verify_pi():
    def series(x, n):
        return sum((-1) ** j * F(1, (2 * j + 1) * x ** (2 * j + 1)) for j in range(n))

    need(pi0 < 16 * series(5, 26) - 4 * series(239, 27))
    need(pi0 + F(1, 10**30) > 16 * series(5, 27) - 4 * series(239, 26))
    need(F("1.39831") < 2 * pi0 / w < 2 * (pi0 + F(1, 10**30)) / w < F("1.39832"))


@lru_cache(None)
def trig(x, sin=False):
    # Maclaurin through degree 48 after subtracting an approximate period.
    k = round(x / (2 * pi0))
    y = x - 2 * pi0 * k
    acc = sum((-1) ** (j // 2) * y**j / factorial(j) for j in range(int(sin), 49, 2))
    err = abs(y) ** 49 / factorial(49) + 2 * abs(k) * F(1, 10**30)
    return floor(acc - err), ceil(acc + err)


@lru_cache(None)
def moment(j):
    return ceil(1 - 2 * m + 2 * m * trig(w * j, True)[1] / (w * j))


def spectral():
    verify_pi()
    weights = [33, 87, 130, 130, 87, 33]
    P = [
        F((1 if j == 0 else 2) * sum(weights[i] * weights[i + j] for i in range(6 - j)), 250000)
        for j in range(6)
    ]
    need(sum(P) == 1 and P[1] == p and sum(P[j] * (j * w) ** 2 / 2 for j in range(6)) <= 36)
    need(moment(1) < delta < F(".00788") ** 2 and u + p * F(".00788") < F(".4061"))
    need(P[0] + sum(P[j] * sqrtup(moment(j)) for j in range(2, 6)) <= u)
    for z, low in [("0.11", "0.60"), ("0.195", "0.205")]:
        need(3 * w * F(z) < pi0)
        need(sum(P[j] * trig(w * j * F(z))[0] for j in range(4)) - P[4] - P[5] > F(low))
    need(0 < w * F(".332") < pi0)
    need(trig(w * F(".332"))[0] > F(".078"))
    for z, low in [
        (".015", ".002"),
        (".07", ".048"),
        (".155", ".2"),
        (".27", ".5"),
        (".03", ".009"),
    ]:
        need(1 - trig(w * F(z))[1] > F(low), z)


def homogenize(f, left, right):
    # Multiply f((a+b*x)/(c+d*x)) by (c+d*x)^degree.
    n = len(f) - 1
    a, b = left, right if right is not None else D
    c, d = D, D if right is not None else 0
    out = [f[-1]]
    for j in range(n - 1, -1, -1):
        m0 = len(out)
        out = [a * v + b * t for v, t in zip(out + [0], [0] + out)]
        if f[j]:
            for i in range(m0 + 1):
                out[i] += f[j] * comb(m0, i) * c ** (m0 - i) * d**i
    return out


def certify(f, depth=0):
    # Put v=t/(1-t). Normalize Bernstein coefficients by multiplying
    # by n!/binom(n,i); midpoint subdivision only needs integer sums.
    if min(f) >= 0:
        return 1
    need(f[0] >= 0 and f[-1] >= 0 and depth < 35, "unproved polynomial", depth)
    n = len(f) - 1
    if depth == 0:
        f = [val * factorial(i) * factorial(n - i) for i, val in enumerate(f)]
    a = []
    b = []
    for j in range(n, -1, -1):
        a.append(f[0] << j)
        b.append(f[-1] << j)
        f = [x + y for x, y in zip(f, f[1:])]
    return certify(a, depth + 1) + certify(b[::-1], depth + 1)


def basepoly(C, S, sign):
    # minus the trigonometric polynomial, times scale*(1+x^2)^n
    n = len(C) - 1
    out = [0] * (2 * n + 1)
    for j, co in enumerate(C):
        si = sign * S[j - 1] if j else 0
        for h in range(2 * j + 1):
            v = -(co if h % 2 == 0 else si) * (-1) ** (h // 2) * comb(2 * j, h)
            for i in range(n - j + 1):
                out[h + 2 * i] += v * comb(n - j, i)
    return out


def rowproof(row):
    C, S, h = row["cos"], row["sin"], row["h"]
    arc = row["kind"] == "arc"
    n = len(C) - 1
    need(type(row["r"]) == int and 13 <= row["r"] <= 28 and row["kind"] in ("arc", "ann"))
    if not arc:
        need(S == [], "annulus rows must have an empty sine list")
    need(1 <= n <= 50 and len(S) == (n if arc else 0) and h >= 0)
    need(all(type(t) == int for t in C + S + [h] + row["knots"]))
    S = S or [0] * n
    r = F(row["r"], 1000)
    k = (w * r) ** 2 / 2
    if arc:
        _, cut = row["knots"]
        need(0 < cut and F(cut, D) * trig(w * F(".166"))[0] >= trig(w * F(".166"), True)[1])
        intervals = [(1, 0, cut, 0), (1, cut, None, 1), (-1, 0, None, 0)]
    else:
        _, lo, hi = row["knots"]
        z = w * (F(".398") - r) / 2
        need(0 < lo < hi and F(hi, D) * trig(z)[1] <= trig(z, True)[0])
        intervals = [(1, 0, lo, 0), (1, lo, hi, 2), (1, hi, None, 0)]
    leaves = 0
    for sign, left, right, mode in intervals:
        base = basepoly(C, S, sign)
        for tent in [0, 1]:
            # Prove both pieces, so the precise tent breakpoint is unnecessary.
            t0, t1, t2 = F(-tent * h), F(0), tent * h * (2 / k - 1)
            if mode == 1:
                t0 += scale
                t2 += scale
            if mode == 2:
                t1 -= 2 * scale * trig(w * r, True)[1]
                t2 += 2 * scale * trig(w * r)[0]
            mul = lcm(t0.denominator, t1.denominator, t2.denominator)
            poly = [v * mul for v in base]
            for i in range(n):
                for j, t in enumerate([t0, t1, t2]):
                    poly[2 * i + j] += int(t * mul) * comb(n - 1, i)
            leaves += certify(homogenize(poly, left, right))
    norm = [sqrtup(F(x * x + y * y, scale**2)) for x, y in zip(C[1:], S)]
    alpha = F(C[0], scale) - sum(norm[j - 1] * sqrtup(moment(j)) for j in range(2, n + 1))
    return (floor(alpha), F(h, scale), norm[0]), leaves


def load(path=None):
    spectral()
    cert = json.loads(Path(path or Path(__file__).with_name("proof.json")).read_text())
    records = {}
    leaves = 0
    for row in cert:
        f, t = rowproof(row)
        records.setdefault((row["kind"], row["r"]), []).append(f)
        leaves += t
    print("Verified", len(cert), "minorants in", leaves, "nonnegative polynomial pieces.")
    return records


if __name__ == "__main__":
    load()
