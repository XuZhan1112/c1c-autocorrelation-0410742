"""Find minorants numerically. No step of the proof relies on scipy."""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog

W = 4.4934
M = 0.410745  # trial point used during discovery; the checkers use 0.410742
D = 10**12
SCALE = 10**10
ROOT = Path(__file__).resolve().parent


def ranges(kind, r):
    k = (W * r) ** 2 / 2
    t0 = int(np.floor(np.sqrt(k / (2 - k)) * D))
    if kind == "arc":
        cut = int(np.ceil(np.tan(0.332 * W / 2) * D)) + 1
        return [(0, t0, 0), (t0, cut, 0), (cut, None, 1)]
    lo = int(np.ceil(np.tan(W * r) * D)) + 1
    hi = int(np.floor(np.tan((0.398 - r) * W / 2) * D)) - 1
    return [(0, t0, 0), (t0, lo, 0), (lo, hi, 2), (hi, None, 0)]


def design(kind, rc, a, n, cost1=0.0, phases=12):
    r = rc / 1000
    k = (W * r) ** 2 / 2
    Mj = np.sqrt(1 - 2 * M + 2 * M * np.sinc(np.arange(1, n + 1) * W / np.pi))
    Mj[0] = cost1
    zz = []
    yy = []
    for x, y, side in ranges(kind, r):
        left = 2 * np.arctan(x / D)
        right = np.pi if y is None else 2 * np.arctan(y / D)
        grid = np.linspace(left, right, int(180 * (right - left)) + 3)
        val = {
            0: np.zeros_like(grid),
            1: np.ones_like(grid),
            2: np.cos(W * r) - np.cos(grid - W * r),
        }[side]
        zz.append(grid)
        yy.append(val)
        if kind == "arc":
            zz.append(-grid)
            yy.append(np.zeros_like(grid))
    z = np.concatenate(zz)
    Y = np.concatenate(yy)
    K = np.maximum(0, 1 - (1 - np.cos(z)) / k)
    ii = np.arange(1, n + 1)
    angles = np.array([0, np.pi]) if kind == "ann" else np.arange(phases) * 2 * np.pi / phases
    # Add violated continuous constraints at numerically located minima.
    for rnd in range(8):
        Z = z[:, None] * ii
        C, S = np.cos(Z), np.sin(Z)
        mat = np.vstack([np.cos(t) * C.T + np.sin(t) * S.T for t in angles] + [[-K]])
        opt = linprog(
            Y,
            A_ub=mat,
            b_ub=np.r_[np.tile(Mj, len(angles)), -a],
            A_eq=np.ones((1, len(z))),
            b_eq=[1],
            method="highs-ds",
            options={
                "dual_feasibility_tolerance": 1.0e-9,
                "primal_feasibility_tolerance": 1.0e-9,
            },
        )
        if not opt.success:
            raise RuntimeError(opt.message)
        raw = opt.ineqlin.marginals
        cc = raw[:-1].reshape((-1, n)).T @ np.exp(1j * angles)
        if kind == "ann":
            cc = cc.real + 0j
        f0 = opt.eqlin.marginals[0]
        h = -raw[-1]
        # Locate interior minima of the slack by bracketing on a fine grid.
        from scipy.optimize import minimize_scalar

        zn = []
        yn = []
        worst = 0
        for x, y, side in ranges(kind, r):
            left = 2 * np.arctan(x / D)
            right = np.pi if y is None else 2 * np.arctan(y / D)
            for sign in [1, -1] if kind == "arc" else [1]:

                def target(t):
                    if sign == -1 or side == 0:
                        return t * 0.0
                    if side == 1:
                        return t * 0.0 + 1
                    return np.cos(W * r) - np.cos(t - W * r)

                def slack(t):
                    phi = sign * np.asarray(t)[..., None] * ii
                    return (
                        target(t)
                        - f0
                        - h * np.maximum(0, 1 - (1 - np.cos(t)) / k)
                        - np.cos(phi) @ cc.real
                        - np.sin(phi) @ cc.imag
                    )

                grid = np.linspace(left, right, 2001)
                vals = slack(grid)
                for j in 1 + np.flatnonzero(
                    (vals[1:-1] <= vals[:-2]) & (vals[1:-1] < vals[2:])
                ):
                    result = minimize_scalar(
                        slack,
                        method="bounded",
                        bounds=(grid[j - 1], grid[j + 1]),
                        options={"xatol": 1e-14},
                    )
                    if result.fun < -2e-10:
                        zn.append(sign * result.x)
                        yn.append(target(result.x))
                        worst = min(worst, result.fun)
        if not zn or worst > -2e-9:
            break
        z = np.r_[z, zn]
        Y = np.r_[Y, yn]
        K = np.maximum(0, 1 - (1 - np.cos(z)) / k)
    pad = max(2e-8, -worst + 2e-8)
    out = dict(
        kind=kind,
        r=rc,
        knots=[q[1] for q in ranges(kind, r)[:-1]],
        h=round(h * SCALE),
        cos=[round((f0 - pad) * SCALE)] + [round(t * SCALE) for t in cc.real],
        sin=[round(t * SCALE) for t in cc.imag] if kind == "arc" else [],
    )
    print(
        kind,
        rc,
        a,
        n,
        "value",
        round(f0 - pad + a * h - abs(cc) @ Mj, 8),
        "h",
        round(h, 6),
        "p1",
        round(abs(cc[0]), 6),
        flush=True,
    )
    return out


# r in thousandths, trial tent masses, polynomial degree
PLAN = [
    ("arc", 28, [0.401, 0.393, 0.38], 18, 0.003),
    ("ann", 28, [0.401, 0.395], 44, 0.0),
    ("ann", 23, [0.387, 0.382], 30, 0.0),
    ("ann", 20, [0.377, 0.373], 32, 0.0),
    ("ann", 18, [0.366, 0.362], 32, 0.0),
    ("ann", 17, [0.366, 0.36, 0.356], 44, 0.0),
    ("ann", 16, [0.355, 0.347], 32, 0.0),
    ("ann", 15, [0.349, 0.345, 0.34], 44, 0.0),
    ("ann", 14, [0.34], 34, 0.0),
    ("ann", 14, [0.32], 44, 0.0),
    ("ann", 13, [0.325, 0.315, 0.305, 0.295, 0.282], 44, 0.0),
]
if __name__ == "__main__":
    cert = []
    for kind, r, points, n, c in PLAN:
        for a in points:
            cert.append(design(kind, r, a, n, c))
    (ROOT / "candidate.json").write_text(json.dumps(cert, indent=1) + "\n")
