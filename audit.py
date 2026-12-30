"""Second replay. No imports from the search or the main proof checker.

Direct trigonometric interpolation on two charts, and a separate rectangular
partition for the scalar inequalities. All inequalities use integers or rationals.
"""
from fractions import Fraction as R
from pathlib import Path
import json, sys
from math import isqrt, factorial
from functools import lru_cache

W = R(22467, 5000)
M = R(205371, 500000)
DEL = R(6206, 10**8)
P = R(362096, 10**6)
U0 = R(40324, 100000)
U1 = R(4061, 10000)
CM = R(788, 100000)
TG = 10**24
DEN = 10**10
TOL = R(1, 10**7)
Q0 = R(0)


def check(test, *msg):
    if not test:
        raise ArithmeticError(msg)


def up(x):
    return -(-(x * TG) // 1)


@lru_cache(None)
def wave(x):
    # Reduce by scaling, then double the argument eight times.
    # The complex error at step zero is <3/TG. Each squaring
    # at |v|<=1+e has error <=2e+e^2 plus rounding (<2/TG).
    y = x / 256
    check(abs(y) <= 1 and R(1, factorial(30)) * TG < 1)
    re = im = R(0)
    term = R(1)
    for j in range(30):
        if j % 2:
            im += term
        else:
            re += term
        term = term * y / (j + 1) * (-1 if j % 2 else 1)
    a, b = up(re), up(im)
    er = 3
    for _ in range(8):
        a, b = (a * a - b * b) // TG, (2 * a * b) // TG
        er = 2 * er + 3
    check(er < 2000)
    return a, b


def lo_cos(x):
    return R(wave(x)[0] - 2000, TG)


def hi_sin(x):
    return R(wave(x)[1] + 2000, TG)


def hi_cos(x):
    return R(wave(x)[0] + 2000, TG)


def sq(x):
    check(x >= 0)
    return R(1 + isqrt((x * TG * TG) // 1), TG)


def spec(j):
    return 1 - 2 * M + 2 * M * hi_sin(j * W) / (j * W)


def fundamentals():
    # 3 < pi < 4 and the signs of sin at these two points bracket the root.
    check(wave(R("1.39831") * W / 2)[1] > 2000 and wave(R("1.39832") * W / 2)[1] < -2000)
    # From 3 < pi < 4, the bracket above encloses the first positive root.
    lower_L, upper_L = R("1.39831"), R("1.39832")
    check(3 < lower_L * W / 2 < upper_L * W / 2 < 4)
    check(3 * W * R(".195") < lower_L * W / 2)
    check(W * R(".332") < lower_L * W / 2)
    check(R(".36") - R(".028") >= R(".332"))
    check(upper_L / 2 + R(".028") - R(".332") < lower_L - 1)
    check(upper_L / 2 + 3 * R(".028") - R(".332") < lower_L / 2)
    check(spec(1) < DEL < CM**2 and U0 + P * CM < U1)
    wts = [33, 87, 130, 130, 87, 33]
    c = [
        R(sum(wts[i] * wts[j] for i in range(6) for j in range(6) if abs(i - j) == n), 250000)
        for n in range(6)
    ]
    check(sum(c) == 1 and c[1] == P and sum(x * (j * W) ** 2 for j, x in enumerate(c)) < 72)
    check(c[0] + sum(c[j] * sq(spec(j)) for j in range(2, 6)) <= U0)
    for width, v in [(110, 600), (195, 205)]:
        check(
            sum(c[j] * lo_cos(j * W * width / 1000) for j in range(4)) - sum(c[4:]) > R(v, 1000)
        )
    check(lo_cos(W * R(".332")) >= R(".078") and lo_cos(W * R(".028")) >= R(".99"))
    for i, j in [(15, 2), (70, 48), (155, 200), (224, 334), (270, 500), (30, 9)]:
        check(1 - hi_cos(W * i / 1000) > R(j, 1000), i, j)
    al = R(".99") * W**2 / (24 * M * M)
    be = 3 * DEL * W**2 / (8 * M * M)
    check(al * R(".99") > R("4.88") and be * be < 4 * R(".01") * al * R(".00004"))
    check(U1 * R(".16") / (2 * M) < R(".08") and (W * R(".08")) ** 2 < R(".2"))
    check(R("1.052") ** 2 > R(16, 25) * R(6, 5) ** 3)


def replay_row(data):
    arc = data["kind"] == "arc"
    r = R(data["r"], 1000)
    check(data["kind"] in ("arc", "ann") and 13 <= data["r"] <= 28)
    k = (W * r) ** 2 / 2
    k1, k2 = k.numerator, k.denominator
    h = data["h"]
    A = data["cos"]
    n = len(A) - 1
    if not arc:
        check(data["sin"] == [], "annulus rows must have an empty sine list")
    B = data["sin"] if arc else [0] * n
    check(all(type(i) == int for i in A + B + [h]) and len(B) == n and 1 <= n <= 50)
    check(0 <= h <= 100 * DEN and sum(map(abs, A + B)) <= 1000 * DEN and k > R(".001"))
    knots = [R(i, 10**12) for i in data["knots"]]
    if arc:
        start = knots[-1]
        check(0 < start < 1 and start * lo_cos(W * R(".166")) > hi_sin(W * R(".166")))
        tests = [(0, start, 0, 1), (start, 1, 1, 1), (0, 1, 1, 2), (0, 1, 0, -1), (0, 1, 0, -2)]
    else:
        start, end = knots[1:]
        edge = W * (R(".398") - r) / 2
        check(0 < start < 1 < end and end * hi_cos(edge) < R(wave(edge)[1] - 2000, TG))
        tests = [(0, start, 0, 1), (start, 1, 2, 1), (1 / end, 1, 2, 2), (0, 1 / end, 0, 2)]
    pairs = list(zip(A[1:], B))
    # Both smooth slack functions have second derivative <= bound
    # in angular coordinates, even when the active tent switches.
    curv = (
        sum(j * j * (abs(x) + abs(y)) for j, (x, y) in enumerate(pairs, 1))
        + DEN
        + (h * k2) // k1
        + 1
    )
    wr, wi = wave(W * r)

    def val(v, kind, chart):
        a, b = v.numerator, v.denominator
        d = a * a + b * b
        x = TG * (b * b - a * a) // d
        if abs(chart) == 2:
            x = -x
        y = TG * 2 * a * b // d
        if chart < 0:
            y = -y
        # Component errors in the j-th power are <=4*j/TG:
        # a unit-modulus factor, base error and truncation each cost sqrt(2)/TG.
        s = TG
        t = 0
        num = -A[0] * TG
        for cx, cy in pairs:
            s, t = (s * x - t * y) // TG, (t * x + s * y) // TG
            num -= cx * s + cy * t
        num -= h * max(0, TG - ((TG - x) * k2) // k1)
        if kind == 1:
            num += DEN * TG
        if kind == 2:
            num += DEN * ((wr * (TG - x) - wi * y) // TG)
        # Bound after accumulating all coefficient, wave, and tent errors.
        return num - 10**7 * DEN

    def prove(a, b, fa, fb, kind, chart, depth=0):
        check(min(fa, fb) > 0 and depth < 40, "end", r, kind, chart, a, b)
        # |d angle / d v| <= 2 on both charts. Linear interpolation
        # on an angular interval loses at most curvature*length^2/8.
        d = b - a
        if 2 * min(fa, fb) * d.denominator**2 > curv * TG * d.numerator**2:
            return 1
        c = (a + b) / 2
        fc = val(c, kind, chart)
        return prove(a, c, fa, fc, kind, chart, depth + 1) + prove(
            c, b, fc, fb, kind, chart, depth + 1
        )

    leaves = 0
    for a, b, t, chart in tests:
        a = R(a)
        b = R(b)
        leaves += prove(a, b, val(a, t, chart), val(b, t, chart), t, chart)
    factor = R(A[0], DEN)
    for j, (x, y) in enumerate(pairs, 1):
        if j == 1:
            penalty = sq(R(x * x + y * y, DEN * DEN))
        else:
            factor -= sq(spec(j) * R(x * x + y * y, DEN * DEN))
    return (factor, R(h, DEN), penalty), leaves


def read(path):
    fundamentals()
    grouped = {}
    n = 0
    for row in json.loads(path.read_text()):
        v, leaves = replay_row(row)
        n += leaves
        grouped.setdefault((row["kind"], row["r"]), []).append(v)
    print(n, "certified interpolation intervals", flush=True)
    return grouped


# Repartition the proof independently. Units in the table are thousandths.
ENDPOINTS = (0, 9, 19, 28, 38, 48, 54, 67, 80, 122, 174, 260)
RADII = (28, 23, 20, 18, 17, 16, 15, 14, 13, 13, 13)


def audit_band(index, group):
    rc = RADII[index]
    r = R(rc, 1000)
    left = R(ENDPOINTS[index], 1000)
    right = R(ENDPOINTS[index + 1], 1000)
    lift = index < 9
    k = W * W * r * r / 2
    b = k * (1 - k / 6)
    e = 4 * r * M / 3
    bse = 1 - 2 * M + e - DEL / b
    check(bse > U1 - R(".26"))
    lam = [144 * r * r, R(".062"), R(".24")][0 if index < 8 else 1 if index < 10 else 2]
    a0 = U0 - right
    s = R(".055") if lift else R(".05")
    h = r if index < 8 else 2 * r if index < 10 else s
    check(144 * r * r <= lam and 2 * (1 - 36 * h * h / lam) * (1 - 36 * (r + h / 2) ** 2) >= 1)
    if h == r:
        check(a0 * (1 - lam) >= 3 * U1 / 4 and 3 * (1 - lam) >= 2)
    if h < s:
        check(U1 / (1 - 36 * (r + s / 2) ** 2) < a0 * (2 - 36 * s * s))
    if lift:
        check(r * r * (1 + right / ((1 - 36 * r * r) * a0)) < R(".038") ** 2)
        check(2 * r * r < R(".04") ** 2 and e > 3 * DEL)
        check(R("1.052") * (e + DEL / R(".002")) < R(".60") * a0 * a0)
        check(R("1.052") * (e + DEL / R(".048")) < R(".205") * a0 * a0)
    else:
        check(2 * r * r < R(".02") ** 2 and DEL < e * R(".009"))
    check((2 * e + 2 * DEL) * R("1.052") < a0 * a0)
    num = 0
    minimum = R(1)

    def success(value):
        nonlocal num, minimum
        num += 1
        minimum = min(minimum, value)
        return True

    def box(low, high, c, d):
        a = U0 + P * c - high
        Wmax = U0 + P * d
        V = high / (1 - 36 * r * r)

        def scale(y):
            return min(R("1.052") / y, (2 * y + V) / (2 * y * y))

        # Use separate endpoints instead of the stationary point for c.
        start = bse + c * c / b - Wmax * (Wmax - (1 - lam) * low)
        rest = 1 - U0 - P * c
        direct = start - rest * (2 * e + 2 * DEL) * scale(a)
        if direct > TOL:
            return success(direct)
        if not lift:
            return False

        def mass(which, key):
            return max(Q0, max(t + u * a - v * d for t, u, v in group[which, key]))

        guard = mass("ann", rc)
        arc = mass("arc", 28)
        halfmass = (R(".078") + R(".912") * a - d) / R("2.156")

        # Work with the sum of squared masses. Output includes both orders.
        def over(z, q):
            beta = (1 - b) / b
            shift = R(".00004") + k * V / q
            if R("4.88") * (R(".16") * q) ** 2 - shift < b:
                return None
            slope = R("4.88") * beta * q * q
            intercept = 1 + 2 * beta * shift
            if z * z * slope <= intercept:
                return intercept * intercept / (4 * slope)
            return max(Q0, z * z / 2 * (intercept - slope * z * z / 2))

        outer = (e + 5 * DEL) * scale(a)

        def loss(lo, hi, depth):
            if lo * 2 * guard + c * c > DEL:
                return True
            plus = 2 * guard * lo / b
            if direct + plus > TOL:
                return success(direct + plus)
            q = a - hi
            if q > 0:
                D = max(outer, (e + 2 * DEL) * scale(q))
                if D < a:
                    v = over(arc, q)
                    if v is not None:
                        val = start + plus - rest * D - v - over(max(arc, halfmass), q)
                        if val > TOL:
                            return success(val)
            if not depth:
                return False
            # Split asymmetrically to resolve small losses first.
            mid = (3 * lo + 2 * hi) / 5
            return loss(lo, mid, depth - 1) and loss(mid, hi, depth - 1)

        return loss(Q0, (Wmax - low + V) / 2, 9)

    def go(a, b1, c, d, level):
        if box(a, b1, c, d):
            return
        check(level < 25, "band", rc, a, b1, c, d)
        if (b1 - a) > 2 * (d - c):
            mid = (a + b1) / 2
            go(a, mid, c, d, level + 1)
            go(mid, b1, c, d, level + 1)
        else:
            mid = (c + d) / 2
            go(a, b1, c, mid, level + 1)
            go(a, b1, mid, d, level + 1)

    go(left, right, Q0, CM, 0)
    print(
        rc,
        "range",
        ENDPOINTS[index : index + 2],
        "lower margin in units of 1e-9:",
        (minimum * 10**9) // 1,
        flush=True,
    )
    return minimum, num


def main():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("proof.json")
    g = read(path)
    check(ENDPOINTS[0] == 0 and ENDPOINTS[-1] == 260 and len(ENDPOINTS) == 1 + len(RADII))
    check(all(13 <= r <= 28 for r in RADII) and list(RADII) == sorted(RADII, reverse=True))
    check(all(x < y for x, y in zip(ENDPOINTS, ENDPOINTS[1:])))
    results = [audit_band(i, g) for i in range(len(RADII))]
    print("Independent audit passed. C_1c <=", M, "and 1/C_1c >=", 1 / M)


if __name__ == "__main__":
    main()
