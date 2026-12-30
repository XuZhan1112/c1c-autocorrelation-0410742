"""Adversarial checks. Each modification should break one step of the proof."""
import copy, json, io
from contextlib import redirect_stdout
from pathlib import Path
import polynomial as pol
import audit
import verify
from fractions import Fraction as F


def reject(name, fn):
    try:
        with redirect_stdout(io.StringIO()):
            fn()
    except (ValueError, ArithmeticError):
        print("REJECT", name)
        return
    raise RuntimeError("unexpected acceptance: " + name)


def check():
    rows = json.loads(Path(__file__).with_name("proof.json").read_text())
    for label, source, change in [
        ("raised arc constant", 0, lambda x: x["cos"].__setitem__(0, x["cos"][0] + 10**7)),
        ("invalid arc cut", 0, lambda x: x["knots"].__setitem__(-1, 10**11)),
        ("wrong sine sign", 1, lambda x: x.update(sin=[-b for b in x["sin"]])),
        ("unexpected annulus sine", 3, lambda x: x.update(sin=[10**15] * (len(x["cos"]) - 1))),
        ("raised tent", 3, lambda x: x.update(h=x["h"] + 10**6)),
        ("invalid annulus end", 3, lambda x: x["knots"].__setitem__(-1, 2 * 10**12)),
        (
            "interior cosine perturbation",
            -2,
            lambda x: x["cos"].__setitem__(9, x["cos"][9] + 10**6),
        ),
    ]:
        row = copy.deepcopy(rows[source])
        change(row)
        reject("Bernstein " + label, lambda: pol.rowproof(row))
        reject("interpolation " + label, lambda: audit.replay_row(row))
    data = pol.load()

    def broken(which, band):
        trial = copy.deepcopy(data)
        trial[which, 28 if which == "arc" else verify.PLAN[band][0]] = [(F(0), F(0), F(0))]
        rc, lo, hi = verify.PLAN[band]
        a = F(lo, 1000)
        b = F(hi, 1000)
        const = verify.setup(rc, a, b)
        reject(
            "main checker without " + which,
            lambda: verify.run_box(trial, rc, const, a, b, F(0), verify.C, True),
        )
        reject("second checker without " + which, lambda: audit.audit_band(band, trial))

    broken("arc", 0)
    broken("ann", 5)
    print("PASS: all planted errors rejected.")


if __name__ == "__main__":
    check()
