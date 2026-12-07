"""
Test suite mirroring every definition and lemma of lean/QFINoise/Basic.lean.

Two kinds of checks:

  [exact]   The algebraic goals that Lean closes with `field_simp; ring` (or `ring`)
            are identities in the atoms a, b, e = exp(-a t), c = cos(b t),
            s = sin(b t), u, R1, Y1, w, x, d.  We evaluate (LHS - RHS) with exact
            rational arithmetic at random rational points, treating every atom as
            an independent variable, exactly as `ring` does.  A non-zero result
            means the goal is false; zero at 200 random points means the rational
            identity holds with overwhelming probability (Schwartz-Zippel).

  [numeric] Analytic statements (derivatives, initial values, inequalities) are
            checked in floating point: derivatives by the complex-step method
            (error ~1e-16, no subtractive cancellation), integrals by adaptive
            quadrature, inequalities on random samples and edge cases.

These tests provide independent finite-sample checks of the Lean statements.
They do not prove the universally quantified statements or check that Lean's
tactics succeed; compiling the file against Mathlib supplies that proof check.
"""
import math
import platform
import random
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import quad

rng = np.random.default_rng(20261104)
random.seed(20261104)
RESULTS = []


def record(name, kind, ok, detail):
    RESULTS.append((name, kind, ok, detail))
    print(f"  {'PASS' if ok else 'FAIL'}  [{kind:7s}] {name:<26s} {detail}")


# ------------------------------------------------------------------ definitions
# (verbatim transcriptions of the Lean `def`s; t may be complex for complex-step)
def R(a, b, t):
    m = a ** 2 + b ** 2
    return (a * t / m
            - (np.exp(-(a * t)) * ((b ** 2 - a ** 2) * np.cos(b * t) + 2 * a * b * np.sin(b * t))
               - (b ** 2 - a ** 2)) / m ** 2)


def R1(a, b, t):
    return (a - np.exp(-(a * t)) * (a * np.cos(b * t) - b * np.sin(b * t))) / (a ** 2 + b ** 2)


def u(b, t):
    return 1 - np.cos(b * t)


def Y(a, b, t):
    return b ** 2 * R(a, b, t) - np.exp(-(a * t)) * u(b, t)


def Y1(a, b, t):
    return b ** 2 * R1(a, b, t) - (np.exp(-(a * t)) * (b * np.sin(b * t)) - a * (np.exp(-(a * t)) * u(b, t)))


def E(a, b, t):
    return (Y1(a, b, t) - 2 * a * (np.exp(-(a * t)) * u(b, t))) / a ** 2


def cstep(f, t, h=1e-30):
    """Complex-step derivative f'(t) = Im f(t + i h) / h (exact to rounding)."""
    return np.imag(f(t + 1j * h)) / h


def rand_params(n, a_rng=(-5, 5), b_rng=(-20, 20), t_rng=(-3, 3), a_pos=False):
    out = []
    for _ in range(n):
        a = rng.uniform(1e-2, a_rng[1]) if a_pos else rng.uniform(*a_rng)
        b = rng.uniform(*b_rng)
        t = rng.uniform(*t_rng)
        if abs(a) < 1e-2:
            a = 1e-2
        out.append((a, b, t))
    return out


def rel(x, y):
    return abs(x - y) / max(1.0, abs(y))


# ------------------------------------------------------ exact ring identities
def rq(lo=-50, hi=50, den=97):
    """Random non-zero rational."""
    while True:
        v = Q(random.randint(lo * den, hi * den), random.randint(1, den))
        if v != 0:
            return v


def exact_identity(name, expr, nvars, trials=200, guard=None):
    for _ in range(trials):
        vals = [rq() for _ in range(nvars)]
        if guard is not None and not guard(*vals):
            continue
        val = expr(*vals)
        if val != 0:
            record(name, "exact", False, f"counterexample {vals} -> {val}")
            return
    record(name, "exact", True, f"LHS-RHS = 0 exactly at {trials} random rational points")


def run_exact():
    print("\n== [exact] goals closed by field_simp / ring ==")

    # hasDerivAt_R : derivative assembled by the HasDerivAt combinators == R1
    def g_R(a, b, e, c, s):
        m = a * a + b * b
        F = (b * b - a * a) * c + 2 * a * b * s
        Fp = (b * b - a * a) * (-s * b) + 2 * a * b * (c * b)
        h = a / m - ((e * (-a)) * F + e * Fp) / (m * m)
        return h - (a - e * (a * c - b * s)) / m
    exact_identity("hasDerivAt_R (goal)", g_R, 5, guard=lambda a, b, *_: a * a + b * b != 0)

    # hasDerivAt_R1 : derivative == e * c
    def g_R1(a, b, e, c, s):
        m = a * a + b * b
        h = -((e * (-a)) * (a * c - b * s) + e * (a * (-s * b) - b * (c * b))) / m
        return h - e * c
    exact_identity("hasDerivAt_R1 (goal)", g_R1, 5, guard=lambda a, b, *_: a * a + b * b != 0)

    # hasDerivAt_expu, inner goal  -(-sin(bt) * b) = b * sin(bt)
    exact_identity("hasDerivAt_expu (goal)", lambda b, s: -(-s * b) - b * s, 2)

    # hasDerivAt_Y : b^2 R1 - (e(-a)u + e(b s)) == Y1
    def g_Y(a, b, e, s, uu, r1):
        h = b * b * r1 - ((e * (-a)) * uu + e * (b * s))
        y1 = b * b * r1 - (e * (b * s) - a * (e * uu))
        return h - y1
    exact_identity("hasDerivAt_Y (goal)", g_Y, 6)

    # hasDerivAt_E : assembled derivative == e * u
    def g_E(a, b, e, c, s, uu):
        dY1 = b * b * (e * c) - (((e * (-a)) * (b * s) + e * (b * (c * b)))
                                 - a * ((e * (-a)) * uu + e * (b * s)))
        h = (dY1 - 2 * a * ((e * (-a)) * uu + e * (b * s))) / (a * a)
        return h - e * uu
    exact_identity("hasDerivAt_E (goal)", g_E, 6)

    # Y1_eq : Y1 = 2a(e u) + a^2 * ((Y1 - 2a(e u))/a^2)
    exact_identity("Y1_eq",
                   lambda a, e, uu, y1: y1 - (2 * a * (e * uu) + a * a * ((y1 - 2 * a * (e * uu)) / (a * a))), 4)

    # R_pos, case b = 0 :  R a 0 t = (a t - 1 + e)/a^2   (after simp: cos 0 = 1, sin 0 = 0)
    def g_R0(a, t, e):
        lhs = a * t / (a * a) - (e * ((0 - a * a) * 1 + 2 * a * 0 * 0) - (0 - a * a)) / (a * a) ** 2
        return lhs - (a * t - 1 + e) / (a * a)
    exact_identity("R_pos (b = 0 identity)", g_R0, 3)

    # R_pos, case b != 0 :  b^2 R = Y + e u
    exact_identity("R_pos (b != 0 identity)", lambda b, r, e, uu: b * b * r - ((b * b * r - e * uu) + e * uu), 4)

    # fisher_two_outcome key identity
    def g_F(w, x, d):
        lhs = (d / 2) ** 2 / ((w + x) / 2) + (d / 2) ** 2 / ((w - x) / 2) - d * d / w
        return lhs - d * d * x * x / (w * ((w + x) * (w - x)))
    exact_identity("fisher_two_outcome (key)", g_F, 3, guard=lambda w, x, d: w != 0 and w + x != 0 and w - x != 0)

    # R_zero / R1_zero / Y_zero / E_zero with e = 1, c = 1, s = 0, t = 0, u = 0
    def zeros(a, b):
        m = a * a + b * b
        Rz = a * 0 / m - (1 * ((b * b - a * a) * 1 + 2 * a * b * 0) - (b * b - a * a)) / (m * m)
        R1z = (a - 1 * (a * 1 - b * 0)) / m
        Yz = b * b * Rz - 1 * 0
        Y1z = b * b * R1z - (1 * (b * 0) - a * (1 * 0))
        Ez = (Y1z - 2 * a * (1 * 0)) / (a * a)
        return abs(Rz) + abs(R1z) + abs(Yz) + abs(Ez)
    exact_identity("R_zero/R1_zero/Y_zero/E_zero", zeros, 2)


# --------------------------------------------------------------- numeric tests
def run_numeric():
    print("\n== [numeric] derivatives (complex step) ==")
    P = rand_params(400)

    def deriv_test(name, f, fprime, scale=None):
        """scale(a,b,t): size of the terms that cancel inside f.  When given, the error is
        measured relative to that scale (floating point cannot do better than eps * scale)."""
        err, raw = 0.0, 0.0
        for a, b, t in P:
            approx = cstep(lambda s: f(a, b, s), t)
            exact = fprime(a, b, t)
            raw = max(raw, rel(approx, exact))
            sc = max(1.0, abs(exact), scale(a, b, t)) if scale else max(1.0, abs(exact))
            err = max(err, abs(approx - exact) / sc)
        extra = f" (raw rel. error {raw:.1e}; cancellation-scaled)" if scale else ""
        record(name, "numeric", err < 1e-12, f"max rel. error {err:.2e} over {len(P)} random (a,b,t){extra}")

    deriv_test("hasDerivAt_lin", lambda a, b, s: a * s, lambda a, b, s: a)
    deriv_test("hasDerivAt_expneg", lambda a, b, s: np.exp(-(a * s)), lambda a, b, s: np.exp(-(a * s)) * (-a))
    deriv_test("hasDerivAt_cosb", lambda a, b, s: np.cos(b * s), lambda a, b, s: -np.sin(b * s) * b)
    deriv_test("hasDerivAt_sinb", lambda a, b, s: np.sin(b * s), lambda a, b, s: np.cos(b * s) * b)
    deriv_test("hasDerivAt_R", R, R1)
    deriv_test("hasDerivAt_R1", R1, lambda a, b, s: np.exp(-(a * s)) * np.cos(b * s))
    deriv_test("hasDerivAt_expu", lambda a, b, s: np.exp(-(a * s)) * u(b, s),
               lambda a, b, s: np.exp(-(a * s)) * (-a) * u(b, s) + np.exp(-(a * s)) * (b * np.sin(b * s)))
    deriv_test("hasDerivAt_Y", Y, Y1)
    # E = (Y1 - 2a e u)/a^2 subtracts terms of size ~ b^2 e / a^2 to leave e u, so the
    # attainable floating-point accuracy is eps * b^2 e / a^2, not eps * |e u|.
    deriv_test("hasDerivAt_E", E, lambda a, b, s: np.exp(-(a * s)) * u(b, s),
               scale=lambda a, b, s: (b * b + abs(a * b) + a * a) * np.exp(-(a * s)) / a ** 2)

    print("\n== [numeric] initial values ==")
    Z = [(a, b) for a, b, _ in P]
    for name, f in [("R_zero", R), ("R1_zero", R1), ("Y_zero", Y), ("E_zero", E)]:
        err = max(abs(f(a, b, 0.0)) for a, b in Z)
        record(name, "numeric", err < 1e-12, f"max |value at t=0| = {err:.1e}")

    print("\n== [numeric] R is Re K (Cauchy repeated-integration formula) ==")
    errs = []
    for _ in range(300):
        a = rng.uniform(1e-2, 30); b = rng.choice([0.0, rng.uniform(-60, 60)]); t = rng.uniform(1e-2, 5)
        val = quad(lambda s: (t - s) * np.exp(-a * s) * np.cos(b * s), 0, t, limit=400, epsabs=1e-14)[0]
        errs.append(abs(R(a, b, t) - val) / max(1e-12, abs(val)))
    record("R = int (t-s)e^{-as}cos(bs)", "numeric", max(errs) < 1e-7,
           f"max rel. error vs quadrature {max(errs):.1e} (300 samples, a in [0.01,30], |b|<=60)")

    print("\n== [numeric] sign lemmas ==")
    vals = [u(b, x) for b, x in rng.uniform(-50, 50, (2000, 2))]
    record("u_nonneg", "numeric", min(vals) >= 0, f"min u = {min(vals):.2e} over 2000 samples")

    worst = np.inf
    for _ in range(2000):
        b = rng.uniform(-50, 50)
        x = rng.uniform(0, 1) * math.pi / abs(b)
        if x == 0:
            continue
        worst = min(worst, u(b, x))
    record("u_pos", "numeric", worst > 0, f"min u on 0 < |b|x < pi: {worst:.2e}")

    mono_ok = True
    for _ in range(200):
        a = rng.choice([-1, 1]) * rng.uniform(1e-2, 3); b = rng.uniform(-20, 20)
        ts = np.sort(rng.uniform(-3, 3, 400))
        Es = E(a, b, ts)
        if np.any(np.diff(Es) < -1e-10 * (1 + np.abs(Es[:-1]))):
            mono_ok = False
    record("E_monotone", "numeric", mono_ok, "E non-decreasing on 200 random sorted grids (a of both signs)")

    def pos_test(name, f, a_pos, need_b_nonzero, n=3000):
        worst, count = np.inf, 0
        for _ in range(n):
            a = rng.uniform(1e-2, 20) if a_pos else rng.choice([-1, 1]) * rng.uniform(1e-2, 2)
            b = rng.uniform(-40, 40)
            if not need_b_nonzero and rng.random() < 0.2:
                b = 0.0
            t = rng.uniform(1e-2, 6)
            v = f(a, b, t)
            worst = min(worst, v); count += 1
        record(name, "numeric", worst > 0, f"min value {worst:.3e} over {count} samples")

    pos_test("E_pos", E, a_pos=False, need_b_nonzero=True)
    pos_test("Y_pos", Y, a_pos=True, need_b_nonzero=True)
    pos_test("R_pos", R, a_pos=True, need_b_nonzero=False)

    # edge cases for R_pos where the integrand changes sign many times
    edge = [(1e-2, 60.0, 5.0), (1e-2, 2 * math.pi, 1.0), (0.05, 4 * math.pi, 1.0), (30.0, 0.0, 0.05),
            (1e-2, 0.0, 0.05), (5.0, 1e2, 3.0)]
    ok = all(R(a, b, t) > 0 for a, b, t in edge)
    record("R_pos (edge cases)", "numeric", ok,
           "; ".join(f"R({a:g},{b:.3g},{t:g})={R(a, b, t):.2e}" for a, b, t in edge[:3]) + "; ...")

    print("\n== [numeric] Fisher-information lemmas ==")
    worst = np.inf
    for _ in range(5000):
        w = rng.uniform(1e-3, 1); x = rng.uniform(-1, 1) * w * 0.999; d = rng.normal()
        lhs = d ** 2 / w
        rhs = (d / 2) ** 2 / ((w + x) / 2) + (d / 2) ** 2 / ((w - x) / 2)
        worst = min(worst, (rhs - lhs) / max(1, abs(rhs)))
    record("fisher_two_outcome", "numeric", worst >= -1e-12, f"min (RHS-LHS)/scale = {worst:.1e} (5000 samples)")

    worst = min(a * a * (kr * kr + ki * ki) - a * a * kr * kr for a, kr, ki in rng.normal(size=(5000, 3)))
    record("modsq_ge_re_sq", "numeric", worst >= 0, f"min gap = {worst:.2e}")

    worst = np.inf
    for _ in range(3000):
        a = rng.uniform(1e-2, 20); b = rng.uniform(-40, 40); t = rng.uniform(1e-2, 6)
        worst = min(worst, a * a * R(a, b, t) ** 2 / (1 - np.exp(-(a * t))))
    record("final_bound_pos", "numeric", worst > 0, f"min bound {worst:.3e}")

    worst = np.inf
    for _ in range(3000):
        a = rng.uniform(1e-2, 20); b = rng.uniform(-40, 40); t = rng.uniform(1e-2, 6)
        z = a - 1j * b
        K = (z * t - 1 + np.exp(-z * t)) / z ** 2          # complex K; Re K must equal R
        assert abs(K.real - R(a, b, t)) < 1e-9 * max(1, abs(K.real))
        w = 1 - np.exp(-(a * t)); x = rng.uniform(-1, 1) * w * 0.999
        d = math.sqrt(a * a * (R(a, b, t) ** 2 + K.imag ** 2))
        cfi = (d / 2) ** 2 / ((w + x) / 2) + (d / 2) ** 2 / ((w - x) / 2)
        worst = min(worst, cfi)
    record("cfi_strictly_positive", "numeric", worst > 0, f"min CFI {worst:.3e} (Re K from Lean R, Im K from closed form)")


def run_integration():
    print("\n== [integration] Lean bound vs full master-equation QFI ==")
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from numerics import qfi_master
    worst = np.inf
    for _ in range(300):
        a = 10 ** rng.uniform(-2, 2); b = rng.uniform(0, 12); t = 1.0
        bound = a * a * R(a, b, t) ** 2 / (1 - np.exp(-(a * t)))
        F = qfi_master(b, a, t, 0.0)
        worst = min(worst, (F - bound) / F)
    record("Theorem 1 chain", "integr.", worst >= -1e-9,
           f"min (F_Q - bound)/F_Q = {worst:.3f} over 300 random (Gamma t, theta t); F_Q(0) = {qfi_master(1.0, 0.0):.1e}")


if __name__ == "__main__":
    t0 = time.time()
    print("QFINoise test suite  |  mirrors lean/QFINoise/Basic.lean")
    print(f"python {platform.python_version()}  numpy {np.__version__}  scipy {scipy.__version__}  seed 20261104")
    run_exact()
    run_numeric()
    run_integration()
    n_ok = sum(1 for r in RESULTS if r[2])
    print(f"\n{n_ok}/{len(RESULTS)} passed in {time.time() - t0:.1f} s")
    sys.exit(0 if n_ok == len(RESULTS) else 1)
