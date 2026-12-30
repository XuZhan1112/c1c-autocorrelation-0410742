"""Prove the finite inequalities in Sections 2--7 of bound.pdf.

The inputs are local integer rows. No coefficient declared to be an upper
or lower bound by the optimizer is trusted. All geometric constants are
those of the manuscript. Capital V is an upper bound on q-a, not on q.
"""
import sys
from polynomial import F, need, load, w, m, p, u, delta, trig

# r is in thousandths, gaps in thousandths.
PLAN = [
    (28, 0, 9),
    (23, 9, 19),
    (20, 19, 28),
    (18, 28, 38),
    (17, 38, 48),
    (16, 48, 54),
    (15, 54, 67),
    (14, 67, 80),
    (13, 80, 122),
    (13, 122, 174),
    (13, 174, 260),
]
B = 36
U = F(".4061")
C = F(".00788")
alpha = F("4.88")
eps = F(".000040")
cap = F(".16")
zero = F(0)
target = F(1, 10**6)


def fixed():
    # Phase-variance estimate with clipped arc mass.
    need(cap * U / (2 * m) < F(".08"))
    need((w * F(".08")) ** 2 / 20 < F(".01"))
    need(1 - trig(w * F(".224"))[1] > F(1, 3))
    A = F(".99") * w * w / (6 * (2 * m) ** 2)
    b0 = 3 * delta * w * w / (2 * (2 * m) ** 2)
    need(A * F(".99") >= alpha and b0 * b0 / (F(".04") * A) <= eps)
    need(F(".36") - F(".028") >= F(".332"))
    need(F(".69916") + F(".028") - F(".332") < F(".39831"))
    need(1 - (w * F(".028")) ** 2 / 2 > F(".99"))
    need(F(".4061") - F(".149") < F(".26"))
    need(F("1.052") ** 2 > (F(4, 5) ** 2) * F(6, 5) ** 3)


def barrier(x):
    return 1 + x / 2 if x < F(".104") else F("1.052")


def setup(rc, glo, ghi):
    """Prove the center and intermediate-distance conditions on a whole row."""
    r = F(rc, 1000)
    k = (w * r) ** 2 / 2
    b = k - k * k / 6
    E = 4 * m * r / 3
    j = 1 - 2 * m + E - delta / b
    need(j > F(".149"))
    a0 = u - ghi
    need(a0 > 0 and b > 0 and 13 <= rc <= 28 and 0 <= glo < ghi <= F(".26"))
    need(1 / b > p * p and F("1.5") * (1 - 4 * B * r * r) >= 1)
    if ghi <= F(".08"):
        lam = 4 * B * r * r
        h = r
        need(3 * U / 4 <= a0 * (1 - 4 * B * r * r), "mid", rc, a0)
    elif ghi <= F(".174"):
        lam = F(".062")
        h = 2 * r
    else:
        lam = F(".24")
        h = F(".05")
    s = F(".055") if ghi <= F(".122") else F(".05")
    beta = B / lam
    need(0 < lam <= 1 and beta <= 1 / (4 * r * r) and B * r * r < 1)
    need(2 * (1 - beta * h * h) * (1 - B * (r + h / 2) ** 2) >= 1, "near", rc)
    if h < s:
        need(U <= a0 * (2 - B * s * s) * (1 - B * (r + s / 2) ** 2), "disjoint", rc)
    if ghi <= F(".122"):
        # The check for the largest values of s, where the kernel is small.
        need(F("1.052") * (E + delta / F(".002")) <= a0 * a0 * F(".60"))
        need(F("1.052") * (E + delta / F(".048")) <= a0 * a0 * F(".205"))
        need(2 * r * r < F(".04") ** 2 and 3 * delta < E)
        # A window on the short circle has R^2 <= r^2 (1+g/(a(1-Br^2))).
        need(r * r * (1 + ghi / (a0 * (1 - B * r * r))) < F(".038") ** 2)
    else:
        need(2 * r * r <= F(".02") ** 2 and delta / F(".009") < E)
    need((2 * E + 2 * delta) * F("1.052") < a0 * a0)
    return (k, b, E, j, lam)


def minorant(rows, g1, c0, c1):
    """Minimize each affine expression (16) before taking their maximum."""
    return max(
        [zero]
        + [a + h * (u - g1) + min((p * h - v) * c0, (p * h - v) * c1) for a, h, v in rows]
    )


def arc_error(k, b, V, Q, S):
    """One ordered rectangle from (12)--(13), or None if clipping failed."""
    shift = eps + k * V / Q
    if alpha * (cap * Q) ** 2 - shift < b:
        return None
    H = 1 + 2 * (1 - b) * shift / b
    rate = (1 - b) * alpha * Q * Q / b
    t = max(H / (4 * rate), S * S / 4)
    return max(zero, t * (H - 2 * rate * t))


def run_box(data, rc, constants, g0, g1, c0, c1, doubled, depth=0):
    """Certify [g0,g1] x [c0,c1] at a fixed radius.

    All bounds are one-sided. On the smaller subintervals [l0,l1],
    l0 controls the annular gain while l1 controls both the loss in
    primary mass and the upper envelope for the rectangle integral.
    Failure to certify a box triggers refinement or an explicit error.
    """
    k, b, E, j, lam = constants
    zeta = 1 / b - p * p
    x = min(c1, max(c0, u * p / zeta))
    base = j - u * u + zeta * x * x - 2 * u * p * x + (1 - lam) * u * g0
    a = u + p * c0 - g1
    V = g1 / (1 - B * F(rc, 1000) ** 2)
    G = barrier(V / a) / a
    plain = base - (1 - u) * (2 * E + 2 * delta) * G
    if plain > target:
        return plain, "short", 1
    if doubled:
        ann = minorant(data["ann", rc], g1, c0, c1)
        arc = minorant(data["arc", 28], g1, c0, c1)
        big = (F(".078") + F(".912") * a - c1) / (2 * F("1.078"))
        DI = (E + 5 * delta) * G
        lmax = (U + V) / 2
        if ann > 0:
            lmax = min(lmax, (delta - c0 * c0) / (2 * ann))
        lmax = max(zero, lmax)

        # For ell in [l0,l1], try (17) first, then (18).
        def split(l0, l1, lev):
            gain = 2 * l0 * ann / b
            if plain + gain > target:
                return plain + gain, 1
            Q = a - l1
            if Q > 0:
                D = max(DI, (E + 2 * delta) * barrier(V / Q) / Q)
                if D < a:
                    small = arc_error(k, b, V, Q, arc)
                    large = arc_error(k, b, V, Q, max(arc, big))
                    if small is not None and large is not None:
                        gap = base + gain - (1 - u) * D - 2 * (small + large)
                        if gap > target:
                            return gap, 1
            if lev == 0 or l1 == l0:
                return None, 0
            mid = (l0 + l1) / 2
            x, n = split(l0, mid, lev - 1)
            if x is None:
                return None, 0
            y, t = split(mid, l1, lev - 1)
            if y is None:
                return None, 0
            return min(x, y), n + t

        margin, count = split(zero, lmax, 7)
        if margin is not None:
            return margin, "lift", count
    if depth >= 13:
        raise ArithmeticError("not certified", rc, (g0, g1, c0, c1, plain))
    # Subdivide g and c only when a coarse box failed.
    if g1 - g0 >= (c1 - c0) / 2:
        t = (g1 + g0) / 2
        boxes = [(g0, t, c0, c1), (t, g1, c0, c1)]
    else:
        t = (c1 + c0) / 2
        boxes = [(g0, g1, c0, t), (g0, g1, t, c1)]
    vals = [run_box(data, rc, constants, *box, doubled, depth + 1) for box in boxes]
    return min(z[0] for z in vals), "split", sum(z[2] for z in vals)


def main(path=None):
    data = load(path)
    fixed()
    prev = 0
    last = 28
    number = 0
    minimum = 1
    for rc, lo, hi in PLAN:
        need(13 <= rc <= last <= 28 and prev == lo < hi)
        prev = hi
        last = rc
        const = setup(rc, F(lo, 1000), F(hi, 1000))
        margins = []
        for j in range(lo, hi):
            a, b = F(j, 1000), F(j + 1, 1000)
            gap, mode, n = run_box(data, rc, const, a, b, zero, C, hi <= 122)
            margins.append(gap)
            number += n
        minimum = min(minimum, min(margins))
        print(
            "1000*r, 1000*g:",
            rc,
            (lo, hi),
            "margin x 10^9 >=",
            int(min(margins) * 10**9),
            flush=True,
        )
    need(prev == 260 and minimum > target)
    print(
        "PASS. Subboxes:",
        number,
        "minimum certified margin x 10^9 >=",
        int(minimum * 10**9),
        "bound",
        m,
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
