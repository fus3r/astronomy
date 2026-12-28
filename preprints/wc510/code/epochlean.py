"""Write the two numerical Lean statements directly from the scan certificate.
Run in a scratch directory with 'epoch/motion.json'. No external libraries.
"""

from epochverify import *
import sys


def const(x):
    x = F(x)
    return (
        f"({x.numerator} / {x.denominator})"
        if x.denominator != 1
        else f"({x.numerator})"
    )


def decompose(A):
    B = [list(map(F, row)) for row in A]
    rows = []
    for i in range(len(B)):
        d = B[i][i]
        assert d > 0
        rows.append((d, [v / d for v in B[i][i:]]))
        for j in range(i + 1, len(B)):
            for k in range(i + 1, len(B)):
                B[j][k] -= B[i][k] * B[j][i] / d
    return rows


def render(inp, case):
    p = next(
        x for x in inp["bounds"] if x["kind"] == "motion" and x["hypothesis"] == case
    )
    A = inp["data"]
    k = {"long": 115, "cross": 127}[case]
    lo, hi, r = cases[case]
    cols = "abcdp"
    expr = "xyuvz"
    factor = Y**3 * 100
    c = p["c"] * 100 * Y**2
    q = case.capitalize()
    # The matrix below is recomputed by Lean from all individual entries.
    top = [[0] * 5 for _ in range(5)]
    weight = 0
    data = []
    for a, w in zip(A, p["w"]):
        row = [a["tid"], a["fov"], *a["X"][:5], w, a["r"]]
        data.append("  ⟨" + ", ".join(map(str, row)) + "⟩")
        weight -= 2 * k * w * a["r"] + k**2 * w**2
        for i in range(5):
            for j in range(5):
                top[i][j] += min(90 * w, 115 * w) * a["X"][i] * a["X"][j]
    header = (
        f"""import ScanRows

/- Generated with epochlean.py. All integers and Gram coefficients
   are checked by the kernel against the rows below. No numerical oracle. -/
noncomputable section
namespace ScanBound.Data.{q}
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
def data : List Row := [
"""
        + ",\n".join(data)
        + "]\n\n"
    )
    names = []
    s = header
    for i, ch in enumerate(cols):
        for j in range(i, 5):
            name = "gram" + ch + cols[j]
            names.append(name)
            s += f"private lemma {name} : gram data Row.{ch} Row.{cols[j]} = {top[i][j]} := by decide +kernel\n"
    s += f"""
private lemma zero : total Row.w data = 0 := by decide +kernel
private lemma offset : total sideWeight data = 0 := by decide +kernel
private lemma measured : total (bias {k}) data = {weight} := by decide +kernel

theorem count : data.length = 54 := by decide +kernel
"""
    mat = [a[:] for a in top]
    mat[0][0] += c * lo * hi - factor
    mat[0][1] -= c * (lo + hi) / 2
    mat[1][0] = mat[0][1]
    mat[1][1] += c - factor
    terms = []
    for i, (p, U) in enumerate(decompose(mat)):
        lin = " + ".join((const(v) + "*" + name) for v, name in zip(U, expr[i:]))
        terms.append((const(p), f"({lin})^2"))
    s += (
        f"""
private theorem positive (x y u v z : ℝ) :
    0 ≤ quad data x y u v z - 100*S^3*(x^2 + y^2) -
       {c} * sector {const(lo)} {const(hi)} x y := by
  have ident : quad data x y u v z - 100*S^3*(x^2 + y^2) -
       {c} * sector {const(lo)} {const(hi)} x y =
      """
        + " +\n      ".join(x + " * " + y for x, y in terms)
        + " := by\n"
    )
    s += "    unfold quad\n    rw [" + ", ".join(names) + "]\n"
    s += "    unfold S sector\n    push_cast\n    ring\n  rw [ident]\n  positivity\n"
    s += f"""
/-- Any pair in this sector with ≥{r} mas separation, both light fractions ≥20%,
    arbitrary relative proper motion and differential parallax, two arbitrary
    offsets, and per-scan gain in [0.90,1.15], incurs an RMS width residual
    of at least 25 mas² on the recorded 54 rows. -/
theorem observed (f : Row → ℝ) (x y u v z B F p : ℝ)
    (gain : ∀ i ∈ data, 90/100 ≤ f i ∧ f i ≤ 115/100)
    (lp : 1/5 ≤ p) (hp : p ≤ 4/5)
    (size : {r}^2 ≤ x^2 + y^2)
    (direction : 0 ≤ sector {const(lo)} {const(hi)} x y) :
    54 * 25^2 ≤ (data.map (sqError f x y u v z B F (p*(1-p)))).sum := by
  refine threshold data f x y u v z B F (p*(1-p)) {k} {r} gain
    (light lp hp) (by norm_num) zero offset ?_ ?_
  · rw [measured]
    norm_num [S]
  · have hh := positive x y u v z
    have nonneg := mul_nonneg (by norm_num : (0:ℝ) ≤ {c}) direction
    have lower := mul_le_mul_of_nonneg_left size (by norm_num [S] : 0 ≤ 100*S^3)
    linarith only [hh, nonneg, lower]

#print axioms count
#print axioms observed
end ScanBound.Data.{q}
"""
    return s


if __name__ == "__main__":
    d = json.loads((D / "motion.json").read_text())
    verify(d)
    folder = Path(sys.argv[1])
    for case in cases:
        out = folder / ("Scan" + case.capitalize() + ".lean")
        out.write_text(render(d, case))
        print(out, out.stat().st_size)
