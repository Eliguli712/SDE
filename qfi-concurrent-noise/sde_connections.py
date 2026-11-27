"""
Numerical checks for the README section "How this relates to SDEs, inference and maximum entropy".
Every model-specific statement made there is checked here; the output is in sde_connections_output.txt.

Model as in numerics.py (levels g, a, b; t = 1):  H = theta G,  L = sqrt(Gamma) |+><g|,  rho(0) = |g><g|.

 S1  quantum-jump unravelling: a Poisson-driven stochastic Schroedinger equation, integrated with the generic
     first-order Monte Carlo wave-function scheme (no use of the model's structure). The trajectory average
     reproduces rho(t) of the master equation; no trajectory jumps twice; the no-jump fraction is e^{-Gamma t}.
 S2  diffusive unravelling: quantum state diffusion, an Ito SDE driven by a complex Wiener process,
     integrated with Euler-Maruyama. The trajectory average reproduces rho(t).
 S3  averaging the single exponential jump time gives the paper's Lemma 1 formula.
 S4  Fisher information with the emission record: F_rec = int_0^t Gamma e^{-Gamma s} (t-s)^2 ds
     = t^2 - 2t/Gamma + 2(1 - e^{-Gamma t})/Gamma^2. It equals the QFI of the pure system + environment state
     of the collision-model (Trotter/Stinespring) dilation as the step goes to 0, does not depend on theta,
     and F_Q(Gamma) <= F_rec(Gamma) <= t^2.
 S5  entropy vs QFI: S(rho(t)) = 0 at Gamma = 0, > 0 for Gamma > 0, -> 0 as Gamma -> infinity,
     while F_Q goes from 0 to t^2.
 S6  curvature of the relative entropy: 2 D(rho_theta || rho_theta+d) / d^2 -> F_KM (Kubo-Mori metric),
     and F_KM > F_Q (SLD) strictly in this model.
 S7  de Bruijn's identity d/dv H(X + sqrt(v) Z) = J(X + sqrt(v) Z) / 2 (Stam 1959, eq. 2.12), X = +-1.
"""
import sys
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm, logm

from numerics import G, L0, g, plus, qfi_master, qfi_sld, rho_and_drho

T = 1.0
RNG = np.random.default_rng(20261126)
RESULTS = []


def check(tag, claim, ok, detail):
    RESULTS.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'} [{tag:3s}] {claim:72s} {detail}")


def rho_master(theta, Gam):
    return rho_and_drho(theta, Gam, T, 0.0)[0]


def lindblad_parts(theta, Gam):
    H = theta * G
    L = np.sqrt(Gam) * L0
    return H, L, L.conj().T @ L


def average(psis):
    return np.einsum("ni,nj->ij", psis, psis.conj()) / len(psis)


def stat_err(psis):
    outer = np.einsum("ni,nj->nij", psis, psis.conj())
    return (outer.real.std(axis=0) + outer.imag.std(axis=0)).max() / np.sqrt(len(psis))


# ---------------------------------------------------------------- S1 jump unravelling
def jump_unravelling(theta, Gam, n_traj=40000, dt=1e-3):
    H, L, LL = lindblad_parts(theta, Gam)
    U_nojump = expm(-1j * (H - 0.5j * LL) * dt)          # non-Hermitian evolution between jumps
    psi = np.tile(g, (n_traj, 1))
    jumps = np.zeros(n_traj, dtype=int)
    for _ in range(int(round(T / dt))):
        p = np.einsum("ni,ij,nj->n", psi.conj(), LL, psi).real * dt   # jump probability <L^dag L> dt
        jump = RNG.random(n_traj) < p
        new = psi @ U_nojump.T
        jumped = psi[jump] @ L.T
        new[jump] = jumped
        psi = new / np.linalg.norm(new, axis=1, keepdims=True)
        jumps += jump
    return psi, jumps


for theta, Gam in [(2.0, 1.0), (5.0, 10.0)]:
    dt = 1e-3
    psi, jumps = jump_unravelling(theta, Gam, dt=dt)
    err = np.abs(average(psi) - rho_master(theta, Gam)).max()
    tol = 5 * stat_err(psi) + 2 * Gam * dt
    check("S1", f"jump SSE average = master-equation rho (theta={theta:g}, Gamma={Gam:g})", err < tol,
          f"max |diff| {err:.1e} < {tol:.1e}")
    p0, n = np.mean(jumps == 0), len(jumps)
    tol0 = 5 * np.sqrt(p0 * (1 - p0) / n) + 2 * Gam * dt
    check("S1", f"  at most one jump; no-jump fraction = e^(-Gamma t) (Gamma={Gam:g})",
          jumps.max() == 1 and abs(p0 - np.exp(-Gam * T)) < tol0,
          f"max jumps {jumps.max()}, {p0:.2e} vs {np.exp(-Gam * T):.2e}")


# ---------------------------------------------------------------- S2 diffusive unravelling (QSD)
def qsd_unravelling(theta, Gam, n_traj=20000, dt=1e-3):
    H, L, LL = lindblad_parts(theta, Gam)
    psi = np.tile(g, (n_traj, 1))
    for _ in range(int(round(T / dt))):
        l = np.einsum("ni,ij,nj->n", psi.conj(), L, psi)                # <L>
        Lpsi = psi @ L.T
        drift = (-1j * psi @ H.T - 0.5 * psi @ LL.T + np.conj(l)[:, None] * Lpsi
                 - 0.5 * (np.abs(l) ** 2)[:, None] * psi)
        dxi = (RNG.standard_normal(n_traj) + 1j * RNG.standard_normal(n_traj)) * np.sqrt(dt / 2)
        psi = psi + drift * dt + (Lpsi - l[:, None] * psi) * dxi[:, None]
        psi /= np.linalg.norm(psi, axis=1, keepdims=True)
    return psi


for theta, Gam in [(2.0, 1.0), (5.0, 10.0)]:
    dt = 1e-3
    psi = qsd_unravelling(theta, Gam, dt=dt)
    err = np.abs(average(psi) - rho_master(theta, Gam)).max()
    tol = 5 * stat_err(psi) + 2 * Gam * dt
    check("S2", f"QSD (Ito SDE) average = master-equation rho (theta={theta:g}, Gamma={Gam:g})", err < tol,
          f"max |diff| {err:.1e} < {tol:.1e}")


# ---------------------------------------------------------------- S3 Lemma 1 from the single jump
def psi_u(theta, u):
    return np.array([0, np.exp(-1j * theta * u / 2), np.exp(1j * theta * u / 2)]) / np.sqrt(2)


def rho_lemma1(theta, Gam):
    r = np.exp(-Gam * T) * np.outer(g, g.conj())
    for i in range(3):
        for j in range(3):
            def f(s, part):
                v = psi_u(theta, T - s)
                z = Gam * np.exp(-Gam * s) * v[i] * np.conj(v[j])
                return z.real if part == 0 else z.imag
            r[i, j] += quad(f, 0, T, args=(0,), epsabs=1e-13)[0] + 1j * quad(f, 0, T, args=(1,), epsabs=1e-13)[0]
    return r


worst = max(np.abs(rho_lemma1(th, Gm) - rho_master(th, Gm)).max()
            for th in (0.5, 2.0, 5.0) for Gm in (0.1, 1.0, 10.0))
check("S3", "average over one Exp(Gamma) jump time = Lemma 1 = master equation", worst < 1e-10,
      f"max |diff| {worst:.1e} over 9 (theta, Gamma)")


# ---------------------------------------------------------------- S4 Fisher information of the record
def f_rec_closed(Gam):
    return T ** 2 - 2 * T / Gam + 2 * (1 - np.exp(-Gam * T)) / Gam ** 2


def f_rec_quad(Gam):
    return quad(lambda s: Gam * np.exp(-Gam * s) * (T - s) ** 2, 0, T, epsabs=1e-14)[0]


def dilation_state(theta, Gam, n):
    """Collision model: per step exp(-i theta G d) on the system, then exp(-i sqrt(d)(L s+ + L^dag s-)) with a fresh
    ancilla in |0>. Returns the no-emission branch and the branch for each emission step (orthogonal ancilla states).
    Two-excitation amplitudes are asserted to vanish (L annihilates every branch that has already emitted)."""
    d = T / n
    U = expm(-1j * theta * G * d)
    _, L, LL = lindblad_parts(theta, Gam)
    w, V = np.linalg.eigh(LL)
    root = np.sqrt(np.clip(w, 0, None) * d)
    C = V @ np.diag(np.cos(root)) @ V.conj().T                                   # cos(sqrt(d L^dag L))
    S = V @ np.diag(np.where(root > 0, np.sin(root) / np.where(w > 0, np.sqrt(np.abs(w)), 1), np.sqrt(d))) @ V.conj().T
    psi0 = g.astype(complex)
    branches = np.zeros((n, 3), dtype=complex)
    for k in range(n):
        psi0 = U @ psi0
        branches[:k] = branches[:k] @ U.T
        assert np.abs(branches[:k] @ L.T).max(initial=0) < 1e-13       # no second emission
        branches[k] = -1j * L @ (S @ psi0)
        psi0 = C @ psi0
    return psi0, branches


def dilation_qfi_and_rho(theta, Gam, n, h=1e-5):
    p0, b0 = dilation_state(theta, Gam, n)
    pp, bp = dilation_state(theta + h, Gam, n)
    pm, bm = dilation_state(theta - h, Gam, n)
    d0, db = (pp - pm) / (2 * h), (bp - bm) / (2 * h)
    inner_dd = np.vdot(d0, d0) + np.vdot(db, db).real
    inner_pd = np.vdot(p0, d0) + np.sum(np.conj(b0) * db)
    rho_s = np.outer(p0, p0.conj()) + b0.T @ b0.conj()
    return 4 * (inner_dd.real - abs(inner_pd) ** 2), rho_s


worst = max(abs(f_rec_closed(Gm) - f_rec_quad(Gm)) / f_rec_quad(Gm) for Gm in np.logspace(-2, 3, 11))
check("S4", "F_rec closed form = quadrature of int Gamma e^{-Gamma s}(t-s)^2 ds", worst < 1e-8,
      f"max rel. diff {worst:.1e} (Gamma t = 0.01 ... 1000)")
for Gam in (1.0, 10.0):
    errs = []
    for n in (500, 2000):
        F_dil, rho_s = dilation_qfi_and_rho(2.0, Gam, n)
        errs.append(abs(F_dil - f_rec_closed(Gam)))
    rho_err = np.abs(rho_s - rho_master(2.0, Gam)).max()
    check("S4", f"  = QFI of system+environment dilation, step -> 0 (Gamma={Gam:g})",
          errs[1] < errs[0] and errs[1] < 5 * Gam / 2000 and rho_err < 5 * Gam / 2000,
          f"|F_dil - F_rec| {errs[0]:.1e} (n=500) -> {errs[1]:.1e} (n=2000); reduced rho err {rho_err:.1e}")
F_a, _ = dilation_qfi_and_rho(0.5, 10.0, 2000)
F_b, _ = dilation_qfi_and_rho(5.0, 10.0, 2000)
check("S4", "  dilation QFI does not depend on theta", abs(F_a - F_b) < 1e-8, f"theta=0.5: {F_a:.8f}, theta=5: {F_b:.8f}")
grid = [(th, Gm) for th in (0.5, 2.0, 5.0) for Gm in np.logspace(-2, 3, 26)]
gap = min(f_rec_closed(Gm) - qfi_master(th, Gm, T, 0.0) for th, Gm in grid)
top = max(f_rec_closed(Gm) for _, Gm in grid)
check("S4", "F_Q(Gamma) <= F_rec(Gamma) <= t^2 on 78 grid points", gap > -1e-10 and top <= T ** 2,
      f"min (F_rec - F_Q) {gap:.2e}, max F_rec {top:.6f}")


# ---------------------------------------------------------------- S5 entropy vs QFI
def entropy(r):
    lam = np.linalg.eigvalsh(0.5 * (r + r.conj().T))
    lam = lam[lam > 1e-15]
    return float(-np.sum(lam * np.log(lam)))


for theta in (0.5, 2.0, 5.0):
    gams = np.logspace(-3, 4, 71)
    S = np.array([entropy(rho_master(theta, Gm)) for Gm in gams])
    S0 = entropy(rho_master(theta, 0.0))
    imax = int(np.argmax(S))
    F_end = qfi_master(theta, gams[-1], T, 0.0)
    ok = S0 < 1e-12 and S.min() > 0 and S[-1] < 1e-3 and S[imax] > 100 * S[-1]
    check("S5", f"S(rho) 0 -> max -> 0 as Gamma: 0 -> inf, F_Q -> t^2 (theta={theta:g})", ok,
          f"S(0)={abs(S0):.0e}, max S={S[imax]:.3f} at Gamma t={gams[imax]:.2g}, S(1e4)={S[-1]:.1e}, F_Q(1e4)={F_end:.4f}")


# ---------------------------------------------------------------- S6 relative entropy curvature (Kubo-Mori) vs SLD
def kubo_mori(r, dr):
    lam, V = np.linalg.eigh(0.5 * (r + r.conj().T))
    d = V.conj().T @ (0.5 * (dr + dr.conj().T)) @ V
    F = 0.0
    for i in range(3):
        for j in range(3):
            if abs(lam[i] - lam[j]) < 1e-12:
                c = 1 / lam[i]
            else:
                c = (np.log(lam[i]) - np.log(lam[j])) / (lam[i] - lam[j])
            F += abs(d[i, j]) ** 2 * c
    return F


def rel_entropy(r, s):
    return float(np.trace(r @ (logm(r) - logm(s))).real)


worst_curv, min_ratio = 0.0, np.inf
for th in (0.5, 2.0, 5.0):
    for Gm in (0.1, 1.0, 10.0):
        r, dr = rho_and_drho(th, Gm, T, 0.0)
        F_km, F_q = kubo_mori(r, dr), qfi_sld(r, dr)
        dlt = 1e-3
        curv = (rel_entropy(r, rho_master(th + dlt, Gm)) + rel_entropy(r, rho_master(th - dlt, Gm))) / dlt ** 2
        worst_curv = max(worst_curv, abs(curv - F_km) / F_km)
        min_ratio = min(min_ratio, F_km / F_q)
check("S6", "2 D(rho_th || rho_th+d)/d^2 -> Kubo-Mori F_KM (9 points, d=1e-3)", worst_curv < 1e-4,
      f"max rel. diff {worst_curv:.1e}")
check("S6", "  F_KM > F_Q (SLD) strictly", min_ratio > 1 + 1e-6, f"min F_KM/F_Q {min_ratio:.4f}")


# ---------------------------------------------------------------- S7 de Bruijn
def dens(y, v):
    return 0.5 * (np.exp(-(y - 1) ** 2 / (2 * v)) + np.exp(-(y + 1) ** 2 / (2 * v))) / np.sqrt(2 * np.pi * v)


def ddens(y, v):
    return -0.5 * ((y - 1) * np.exp(-(y - 1) ** 2 / (2 * v)) + (y + 1) * np.exp(-(y + 1) ** 2 / (2 * v))) / (
        v * np.sqrt(2 * np.pi * v))


def H_ent(v):
    lim = 1 + 12 * np.sqrt(v)
    return quad(lambda y: -dens(y, v) * np.log(dens(y, v)), -lim, lim, epsabs=1e-14, limit=200)[0]


def J_fish(v):
    lim = 1 + 12 * np.sqrt(v)
    return quad(lambda y: ddens(y, v) ** 2 / dens(y, v), -lim, lim, epsabs=1e-14, limit=200)[0]


worst = 0.0
for v in (0.25, 1.0, 4.0):
    h = 1e-4
    dH = (H_ent(v + h) - H_ent(v - h)) / (2 * h)
    worst = max(worst, abs(dH - 0.5 * J_fish(v)) / (0.5 * J_fish(v)))
check("S7", "de Bruijn: dH/dv = J/2 for X = +-1 smoothed by Brownian motion", worst < 1e-6,
      f"max rel. diff {worst:.1e} at v = 0.25, 1, 4")

print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
sys.exit(0 if all(RESULTS) else 1)
