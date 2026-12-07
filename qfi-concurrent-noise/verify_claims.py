"""Claim-by-claim verification of every quantitative statement in the paper.

Each check prints PASS/FAIL, the paper location it backs, and the measured value.
Dependencies: NumPy, SciPy (same as numerics.py) and the Python standard library.
High-precision checks use the standard-library `decimal` module (80 significant digits)
with cos/sin/pi implemented below, so no extra package is needed.

Run from the replication-package root:  python3 verify_claims.py
"""
import hashlib
import json
import re
import sys
from decimal import Decimal as D, getcontext
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from numerics import qfi_master, qfi_closed, ReK, lower_bound_boxed, v_and_dv, cfi_explicit_measurement

ROOT = Path(__file__).resolve().parent
RESULTS = []


def check(tag, text, ok, value):
    RESULTS.append(ok)
    print(f"{'PASS' if ok else 'FAIL'} [{tag:<9s}] {text:<52s} {value}")


# ---------------------------------------------------------------- 80-digit arithmetic
getcontext().prec = 80


def _atan_inv(n):
    x, n2, s, k, sign = D(1) / n, n * n, D(0), 1, 1
    term = x
    while term != 0:
        s += sign * term / k
        x /= n2
        term, k, sign = x, k + 2, -sign
    return s


PI = 16 * _atan_inv(5) - 4 * _atan_inv(239)


def _reduce(x):
    two_pi = 2 * PI
    return x - two_pi * (x / two_pi).to_integral_value()


def dcos(x):
    x = _reduce(x)
    s, term, k = D(0), D(1), 0
    while abs(term) > D(10) ** -90:
        s += term
        term *= -x * x / ((2 * k + 1) * (2 * k + 2))
        k += 1
    return s


def dsin(x):
    x = _reduce(x)
    s, term, k = D(0), x, 0
    while abs(term) > D(10) ** -90:
        s += term
        term *= -x * x / ((2 * k + 2) * (2 * k + 3))
        k += 1
    return s


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cdiv(a, b):
    den = b[0] * b[0] + b[1] * b[1]
    return ((a[0] * b[0] + a[1] * b[1]) / den, (a[1] * b[0] - a[0] * b[1]) / den)


def FQ_hp(G, phi, q):
    """Closed form (3) for rho0 = (1-q)|g><g| + q|+><+|, t = 1, in 80-digit arithmetic."""
    G, phi, q = D(G), D(phi), D(q)
    e = (dcos(phi), -dsin(phi))                      # e^{-i phi}
    eG = (-G).exp()
    z = (G, -phi)                                    # Gamma - i theta
    num = (e[0] - eG, e[1])
    vp = cmul((G, D(0)), cdiv(num, z))
    # d/dtheta of Gamma (e - e^{-Gamma}) / z  =  Gamma [ -i e z + i (e - e^{-Gamma}) ] / z^2
    t1 = cmul((D(0), D(-1)), cmul(e, z))
    t2 = cmul((D(0), D(1)), num)
    dvp = cmul((G, D(0)), cdiv((t1[0] + t2[0], t1[1] + t2[1]), cmul(z, z)))
    v = (q * e[0] + (1 - q) * vp[0], q * e[1] + (1 - q) * vp[1])
    de = cmul((D(0), D(-1)), e)
    dv = (q * de[0] + (1 - q) * dvp[0], q * de[1] + (1 - q) * dvp[1])
    w = 1 - (1 - q) * eG
    absdv2 = dv[0] ** 2 + dv[1] ** 2
    re = v[0] * dv[0] + v[1] * dv[1]                 # Re(conj(v) dv)
    gap = w * w - (v[0] ** 2 + v[1] ** 2)
    return absdv2 / w + (re * re / (w * gap) if gap > 0 else D(0))


def h_hp(p):
    p = D(p)
    c, s = dcos(p), dsin(p)
    return 2 * (1 - c) / p ** 2 - 1 + (p * c - s) ** 2 / (2 * p ** 3 * (p - s))


def h_np(p):
    return 2 * (1 - np.cos(p)) / p ** 2 - 1 + (p * np.cos(p) - np.sin(p)) ** 2 / (2 * p ** 3 * (p - np.sin(p)))


print("Claim-by-claim verification  |  seed-free, deterministic  |  numpy", np.__version__)
print("tag = where the claim appears in the paper\n")

# ---------------------------------------------------------------- Lemma 1, Eq. (3), Theorem 1 on the grid
gam = np.logspace(-3, 3, 61)
phis = np.linspace(0.0, 12.0, 49)
F = np.array([[qfi_master(p, g, 1.0, 0.0) for g in gam] for p in phis])
Fc = np.array([[qfi_closed(p, g, 1.0, 0.0) for g in gam] for p in phis])
LB = np.array([[lower_bound_boxed(p, g, 1.0) for g in gam] for p in phis])
CFI = np.array([[cfi_explicit_measurement(p, g, 1.0) for g in gam] for p in phis])
DV = np.array([[abs(v_and_dv(p, g, 1.0, 0.0)[1]) ** 2 / v_and_dv(p, g, 1.0, 0.0)[2] for g in gam] for p in phis])
F0 = np.array([qfi_master(p, 0.0, 1.0, 0.0) for p in phis])
check("Lem1,(3)", "master-equation QFI = closed form (3), 61x49 grid", np.max(np.abs(F - Fc) / F) < 1e-9,
      f"max rel. dev. {np.max(np.abs(F - Fc) / F):.1e}")
check("Thm 1", "F_Q(Gamma=0) = 0 for all 49 values of theta*t", np.max(np.abs(F0)) < 1e-12, f"max {np.max(np.abs(F0)):.1e}")
chain = np.all(LB <= DV * (1 + 1e-9)) and np.all(DV <= CFI * (1 + 1e-9)) and np.all(CFI <= F * (1 + 1e-9))
check("Thm 1", "bound <= |dv|^2/w <= I_explicit <= F_Q at all points", bool(chain), f"{F.size} points")
check("Thm 1", "proven lower bound > 0 at all grid points", bool(np.all(LB > 0)), f"min {LB.min():.2e}")
i, j = np.unravel_index(np.argmin(F), F.shape)
check("Sec 7(1)", "smallest grid F_Q (Gamma>0) = 7.6e-6 at (1e-3, 12)",
      abs(F[i, j] - 7.6e-6) < 5e-8 and gam[j] == 1e-3 and phis[i] == 12.0,
      f"{F[i, j]:.3e} at Gt={gam[j]:g}, tt={phis[i]:g}")

# ---------------------------------------------------------------- Table 1
TABLE = {0.5: ["0.031985 / 0.023611", "0.260491 / 0.207409", "0.818379 / 0.806902", "0.980176 / 0.980052"],
         2.0: ["0.024938 / 0.012583", "0.210341 / 0.128360", "0.794786 / 0.761776", "0.979816 / 0.979332"],
         5.0: ["0.006104 / 0.000129", "0.068890 / 0.009012", "0.683568 / 0.565535", "0.977805 / 0.975316"]}
ok_t, ok_c = True, True
for p, row in TABLE.items():
    for g, cell in zip([0.1, 1.0, 10.0, 100.0], row):
        fm, lb = qfi_master(p, g, 1.0, 0.0), lower_bound_boxed(p, g, 1.0)
        ok_t &= f"{fm:.6f} / {lb:.6f}" == cell
        ok_c &= f"{qfi_closed(p, g, 1.0, 0.0):.6f}" == cell.split(" / ")[0]
        ok_t &= abs(qfi_master(p, 0.0, 1.0, 0.0)) < 1e-12
check("Table 1", "all 12 cells (master / bound) reproduced to 6 dp", ok_t, "12/12")
check("Table 1", "closed form (3) gives the first number in every cell", ok_c, "12/12")

# ---------------------------------------------------------------- Lemma 3 / Remark 1 / Eq. (5)
err, mn = 0.0, np.inf
for g in [1e-3, 1e-2, 0.1, 1.0, 5.0, 30.0]:
    for th in np.linspace(0.0, 80.0, 801):
        rq = quad(lambda s: (1 - s) * np.exp(-g * s) * np.cos(th * s), 0, 1, limit=500)[0]
        err = max(err, abs(rq - ReK(th, g, 1.0)))
        if th > 0:
            rhs = (np.exp(-g) * (1 - np.cos(th)) + quad(lambda s: np.exp(-g * s) * (g * g * (1 - s) + 2 * g) *
                                                          (1 - np.cos(th * s)), 0, 1, limit=500)[0]) / th ** 2
            err = max(err, abs(rhs - rq))
        mn = min(mn, ReK(th, g, 1.0) * (1 + th ** 2))
check("Lem3,(5)", "quadrature = Remark 1 closed form = RHS of (5)", err < 1.3e-10, f"max abs. dev. {err:.1e}")
check("Lem 3", "min (1+theta^2) Re K = 2.0e-3 > 0", mn > 0 and f"{mn:.1e}" == "2.0e-03", f"{mn:.4e}")

# ---------------------------------------------------------------- Proposition 1 (this model) and the limit
check("Prop 1", "F_Q/t^2 <= 1 at every grid point (ceiling t^2)", bool(F.max() <= 1 + 1e-12), f"max {F.max():.6f}")
lims = [qfi_closed(2.0, g, 1.0, 0.0) for g in [1e2, 1e3, 1e4, 1e5, 1e6]]
check("Prop 1", "F_Q/t^2 -> 1 as Gamma*t -> inf (theta*t = 2)", all(np.diff(lims) > 0) and 1 - lims[-1] < 1e-5,
      " ".join(f"{x:.6f}" for x in lims))
check("Prop 1", "F_Q(1e3, theta*t=2) = 0.997998 (results.json)", abs(qfi_closed(2.0, 1e3, 1.0, 0.0) - 0.997998) < 1e-6,
      f"{qfi_closed(2.0, 1e3, 1.0, 0.0):.6f}")

# ---------------------------------------------------------------- Section 6: endpoints, Eq. (6), h, phi*, dip
ok = all(abs(qfi_closed(p, 0.0, 1.0, q) - q) < 1e-12 and abs(qfi_closed(p, 1e6, 1.0, q) - 1) < 1e-5
         for q in [0.1, 0.5, 0.9] for p in [0.5, 2.0, 5.0])
check("Sec 6", "F_Q(0) = q t^2 and F_Q(inf) = t^2", ok, "q in {0.1,0.5,0.9}, theta*t in {0.5,2,5}")
eps, worst = D("1e-30"), D(0)
for q in ["0.1", "0.3", "0.5", "0.7", "0.9"]:
    for p in ["0.3", "1", "1.6", "1.8", "3", "7", "11"]:
        slope = (FQ_hp(eps, p, q) - FQ_hp(0, p, q)) / eps
        pred = (1 - D(q)) * h_hp(p)
        worst = max(worst, abs(slope - pred) / abs(pred))
check("Eq. (6)", "dF/dGamma(0+) = (1-q) t^3 h(theta t), 80-digit arithm.", worst < D("1e-20"),
      f"35 points, max rel. dev. {float(worst):.1e}")
fd = max(abs((qfi_master(p, 1e-6, 1.0, q) - q) / 1e-6 - (1 - q) * h_np(p)) / abs((1 - q) * h_np(p))
         for q in [0.2, 0.7] for p in [0.5, 1.5, 3.0, 7.0])
check("Eq. (6)", "same slope from master-equation finite differences", fd < 1e-3, f"max rel. dev. {fd:.1e}")
x = np.linspace(1e-3, 40.0, 4_000_001)
hx = h_np(x)
sc = np.where(np.diff(np.sign(hx)) != 0)[0]
dh = np.max(np.abs(np.diff(hx)))                  # max change between neighbouring samples
far = np.abs(hx) > 2 * dh
ok = len(sc) == 1 and np.all(far | (np.abs(x - x[sc[0]]) < 1e-3))
check("Sec 6", "one sign change on the [1e-3, 40] sample grid", bool(ok),
      f"sign changes {len(sc)}; |h| > 2 max|dh| away from root")
lo, hi = D("1.6"), D("1.8")
for _ in range(90):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if h_hp(mid) > 0 else (lo, mid)
check("Sec 6", "phi* = 1.676749 (bisection, 80 digits)", f"{float(lo):.6f}" == "1.676749", f"{str(lo)[:16]}")
small = [h_hp(D(10) ** -k) for k in (4, 6, 8)]
check("Sec 6", "h(0+) = 1/3", abs(small[-1] - D(1) / 3) < D("1e-12"), "h(1e-8) = " + str(small[-1])[:16])
check("Sec 6", "sampled h positive below phi*, negative above", bool(np.all(hx[x < 1.6767] > 0) and np.all(hx[x > 1.6768] < 0)),
      "on the 4e6-point grid")


def has_dip(p, q):
    return any(qfi_closed(p, g, 1.0, q) < q * (1 - 1e-10) for g in np.logspace(-4, 1, 400))


thr = []
for q in [0.1, 0.3, 0.5, 0.7, 0.9]:
    a, b = 0.5, 3.0
    for _ in range(30):
        m = 0.5 * (a + b)
        a, b = (a, m) if has_dip(m, q) else (m, b)
    thr.append(b)
check("Sec 7(4)", "dip onset in [1.6768, 1.6775], above phi*, q=0.1..0.9",
      all(1.6768 <= round(t, 4) <= 1.6775 and t > float(lo) for t in thr) and all(np.diff(thr) <= 0),
      " ".join(f"{t:.4f}" for t in thr))
check("Sec 7(4)", "bisection values equal results.json dip_threshold_theta_t_by_q",
      all(abs(t - res_thr) < 1e-12 for t, res_thr in zip(thr, json.loads((ROOT / "results.json").read_text())
                                                        ["dip_threshold_theta_t_by_q"].values())), "5/5")
fc, fm = qfi_closed(5.0, 1.0, 1.0, 0.5), qfi_master(5.0, 1.0, 1.0, 0.5)
check("Sec 7(4)", "F_Q(q=1/2, 5, 1) = 0.36562 < 0.5 = F_Q(0)", f"{fc:.5f}" == "0.36562" and abs(fc - fm) < 1e-9 and fc < 0.5,
      f"closed {fc:.8f}, master {fm:.8f}")

# ---------------------------------------------------------------- Lean record
lean_src = (ROOT / "lean/QFINoise/Basic.lean").read_text()
code_only = re.sub(r"/-.*?-/", "", lean_src, flags=re.S)
code_only = re.sub(r"--[^\n]*", "", code_only)
check("Sec 8", "Basic.lean contains no `sorry` (comments excluded)", "sorry" not in code_only,
      "sha256 " + hashlib.sha256(lean_src.encode()).hexdigest()[:16] + "...")
log = (ROOT / "lean/lean_output.txt").read_text()
ax = re.findall(r"depends on axioms: \[([^\]]*)\]", log)
check("Sec 8", "compiler exit 0, no error/warning lines", "exit code: 0" in log and not re.search(r"\b(error|warning)\b", log),
      log.strip().splitlines()[-1])
check("Sec 8", "3 main results use only propext, Classical.choice, Quot.sound",
      len(ax) == 3 and all(set(a.replace(" ", "").split(",")) == {"propext", "Classical.choice", "Quot.sound"} for a in ax),
      f"{len(ax)} audits")
mut = (ROOT / "lean/mutation_output.txt").read_text().strip().splitlines()
check("App C", "all 3 mutants rejected by Lean (exit 1)", len(mut) == 3 and all("exit 1" in m for m in mut), "3/3")
tests = (ROOT / "tests/test_output.txt").read_text()
check("App D", "lemma-level test suite: 36/36 passed", "36/36 passed" in tests, "36/36")
res = json.loads((ROOT / "results.json").read_text())
check("Sec 7", "results.json values quoted in Section 7",
      res['max_rel_err_master_vs_closed'] < 1e-9 and res['max_abs_err_ReK_quadrature_closed_ibp'] < 1.3e-10
      and f"{res['min_FQ_over_grid_Gamma_pos']:.1e}" == "7.6e-06",
      f"{res['max_rel_err_master_vs_closed']:.1e}, {res['max_abs_err_ReK_quadrature_closed_ibp']:.1e}, "
      f"{res['min_FQ_over_grid_Gamma_pos']:.1e}")

print(f"\n{sum(RESULTS)}/{len(RESULTS)} claims verified")
sys.exit(0 if all(RESULTS) else 1)
