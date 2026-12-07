"""
Numerical verification for: "Concurrent noise can strictly increase the quantum
Fisher information of a fixed sensing protocol".

Model (three levels g, a, b):
    H = theta * G,  G = (|a><a| - |b><b|)/2
    jump operator L = sqrt(Gamma) |+><g|,  |+> = (|a>+|b>)/sqrt(2)
    initial state rho0 = (1-q)|g><g| + q|+><+|   (q = 0 is the main theorem)

Everything is dimensionless: F_Q / t^2 depends only on gamma = Gamma*t and phi = theta*t,
so we set t = 1 throughout.

Checks performed
 1. Exact QFI from the full Lindblad master equation (superoperator exponential,
    exact theta-derivative via the block-matrix / Van Loan trick, SLD formula)
    versus the closed form derived in the paper.
 2. The proven lower bound  F_Q >= Gamma^2 (Re K)^2 / (1 - e^{-Gamma t})  and the
    intermediate bound F_Q >= |d_theta v|^2 / w.
 3. The integration-by-parts identity for Re K and its strict positivity.
 4. The classical Fisher information of the explicit measurement used in the proof.
 5. The q > 0 non-monotonicity and the threshold in theta*t.
"""
import json
import numpy as np
from scipy.linalg import expm
from scipy.integrate import quad

np.set_printoptions(precision=6)

# ---------------------------------------------------------------- operators
g = np.array([1, 0, 0], dtype=complex)
a = np.array([0, 1, 0], dtype=complex)
b = np.array([0, 0, 1], dtype=complex)
plus = (a + b) / np.sqrt(2)
G = 0.5 * (np.outer(a, a.conj()) - np.outer(b, b.conj()))
L0 = np.outer(plus, g.conj())          # jump operator without sqrt(Gamma)
I3 = np.eye(3)


def superop_H(H):
    # row-major vectorisation: vec(A rho B) = kron(A, B^T) vec(rho)
    return -1j * (np.kron(H, I3) - np.kron(I3, H.T))


def superop_D(L):
    LL = L.conj().T @ L
    return np.kron(L, L.conj()) - 0.5 * (np.kron(LL, I3) + np.kron(I3, LL.T))


DG = superop_H(G)          # d/dtheta of the generator
DL = superop_D(L0)


def rho_and_drho(theta, Gam, t, q):
    """Exact rho(t) and d rho / d theta via the Van Loan block exponential."""
    A = theta * DG + Gam * DL
    n = A.shape[0]
    big = np.zeros((2 * n, 2 * n), dtype=complex)
    big[:n, :n] = A
    big[:n, n:] = DG
    big[n:, n:] = A
    E = expm(big * t)
    r0 = ((1 - q) * np.outer(g, g.conj()) + q * np.outer(plus, plus.conj())).flatten()
    r = (E[:n, :n] @ r0).reshape(3, 3)
    dr = (E[:n, n:] @ r0).reshape(3, 3)
    return r, dr


def qfi_sld(r, dr, tol=1e-13):
    r = 0.5 * (r + r.conj().T)
    dr = 0.5 * (dr + dr.conj().T)
    lam, V = np.linalg.eigh(r)
    d = V.conj().T @ dr @ V
    F = 0.0
    for i in range(3):
        for j in range(3):
            s = lam[i] + lam[j]
            if s > tol:
                F += 2 * abs(d[i, j]) ** 2 / s
    return F


def qfi_master(theta, Gam, t=1.0, q=0.0):
    return qfi_sld(*rho_and_drho(theta, Gam, t, q))


# ------------------------------------------------------------- closed forms
def v_and_dv(theta, Gam, t=1.0, q=0.0):
    """Off-diagonal element v (times 2) of the {a,b} block and its theta-derivative.
    v = q e^{-i theta t} + (1-q) * Gamma (e^{-i theta t} - e^{-Gamma t}) / (Gamma - i theta)."""
    z = Gam - 1j * theta
    e = np.exp(-1j * theta * t)
    if Gam == 0:
        vp, dvp = 0.0, 0.0
    else:
        vp = Gam * (e - np.exp(-Gam * t)) / z
        dvp = Gam * (-1j * t * e * z + 1j * (e - np.exp(-Gam * t))) / z ** 2
    v = q * e + (1 - q) * vp
    dv = -1j * q * t * e + (1 - q) * dvp
    w = 1 - (1 - q) * np.exp(-Gam * t)
    return v, dv, w


def qfi_closed(theta, Gam, t=1.0, q=0.0):
    v, dv, w = v_and_dv(theta, Gam, t, q)
    if w <= 0:
        return 0.0
    gap = w ** 2 - abs(v) ** 2
    F = abs(dv) ** 2 / w
    # Second (radial) term of the qubit QFI formula. When the block is pure (|v| = w,
    # which happens only at theta = 0) the radial derivative vanishes identically and
    # the term is absent.
    if gap > 1e-12 * w ** 2:
        F += (np.real(np.conj(v) * dv)) ** 2 / (w * gap)
    return F


def ReK(theta, Gam, t=1.0):
    """Re K = int_0^t (t-s) e^{-Gamma s} cos(theta s) ds, closed form (Gamma > 0)."""
    m = Gam ** 2 + theta ** 2
    return (Gam * t / m
            - (np.exp(-Gam * t) * ((theta ** 2 - Gam ** 2) * np.cos(theta * t)
                                   + 2 * Gam * theta * np.sin(theta * t))
               - (theta ** 2 - Gam ** 2)) / m ** 2)


def lower_bound_boxed(theta, Gam, t=1.0):
    return Gam ** 2 * ReK(theta, Gam, t) ** 2 / (1 - np.exp(-Gam * t))


def cfi_explicit_measurement(theta, Gam, t=1.0):
    """Classical Fisher information of {|g>, |n_+>, |n_->} with alpha chosen so that
    e^{i alpha} d_theta v is real and positive (the measurement used in the proof)."""
    v, dv, w = v_and_dv(theta, Gam, t, 0.0)
    alpha = -np.angle(dv)
    x = np.real(np.exp(1j * alpha) * v)
    dx = np.real(np.exp(1j * alpha) * dv)
    pp, pm = (w + x) / 2, (w - x) / 2
    return (dx / 2) ** 2 / pp + (dx / 2) ** 2 / pm


# ------------------------------------------------------------------- checks
def main():
    out = {}
    t = 1.0
    gammas = np.logspace(-3, 3, 61)
    phis = np.linspace(0.0, 12.0, 49)

    # 1 & 2 & 4: master equation vs closed form vs bounds (q = 0)
    max_rel = 0.0
    min_F = np.inf
    bound_ok = True
    cfi_ok = True
    for ph in phis:
        F0 = qfi_master(ph, 0.0, t, 0.0)
        assert abs(F0) < 1e-12, F0
        for gm in gammas:
            Fm = qfi_master(ph, gm, t, 0.0)
            Fc = qfi_closed(ph, gm, t, 0.0)
            max_rel = max(max_rel, abs(Fm - Fc) / max(Fm, 1e-300))
            min_F = min(min_F, Fm)
            lb = lower_bound_boxed(ph, gm, t)
            v, dv, w = v_and_dv(ph, gm, t, 0.0)
            lb2 = abs(dv) ** 2 / w
            cfi = cfi_explicit_measurement(ph, gm, t)
            if not (lb <= lb2 * (1 + 1e-9) + 1e-15 and lb2 <= Fm * (1 + 1e-9) + 1e-15 and lb > 0):
                bound_ok = False
            if not (cfi >= lb2 * (1 - 1e-9) - 1e-15 and cfi <= Fm * (1 + 1e-9) + 1e-15):
                cfi_ok = False
    out["grid"] = {"Gamma_t": [1e-3, 1e3, len(gammas)], "theta_t": [0, 12, len(phis)]}
    out["max_rel_err_master_vs_closed"] = max_rel
    out["min_FQ_over_grid_Gamma_pos"] = min_F
    out["FQ_at_Gamma0_all_zero"] = True
    out["chain_boxed_le_dv2w_le_FQ_and_boxed_pos"] = bound_ok
    out["explicit_measurement_cfi_between_dv2w_and_FQ"] = cfi_ok
    assert max_rel < 1e-9, f"master/closed discrepancy: {max_rel}"
    assert min_F > 0 and bound_ok and cfi_ok, "Fisher-information bound chain failed"

    # 3: integration-by-parts identity and positivity of Re K (independent quadrature)
    max_ibp = 0.0
    min_reK_scaled = np.inf
    for gm in [1e-3, 1e-2, 0.1, 1.0, 5.0, 30.0]:
        for th in np.linspace(0.0, 80.0, 801):
            rk_q = quad(lambda s: (t - s) * np.exp(-gm * s) * np.cos(th * s), 0, t, limit=500)[0]
            rk_c = ReK(th, gm, t)
            max_ibp = max(max_ibp, abs(rk_q - rk_c))
            if th > 0:
                f2 = lambda s: np.exp(-gm * s) * (gm ** 2 * (t - s) + 2 * gm)
                rhs = (np.exp(-gm * t) * (1 - np.cos(th * t))
                       + quad(lambda s: f2(s) * (1 - np.cos(th * s)), 0, t, limit=500)[0]) / th ** 2
                max_ibp = max(max_ibp, abs(rhs - rk_q))
            min_reK_scaled = min(min_reK_scaled, rk_c * (1 + th ** 2))
    out["max_abs_err_ReK_quadrature_closed_ibp"] = max_ibp
    out["min_ReK_times_(1+theta^2)"] = min_reK_scaled

    # 5: q > 0 non-monotonicity threshold in theta*t
    def has_dip(ph, q):
        F0 = q * t ** 2
        for gm in np.logspace(-4, 1, 400):
            if qfi_closed(ph, gm, t, q) < F0 * (1 - 1e-10):
                return True
        return False

    thresholds = {}
    for q in [0.1, 0.3, 0.5, 0.7, 0.9]:
        lo, hi = 0.5, 3.0
        assert not has_dip(lo, q) and has_dip(hi, q)
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if has_dip(mid, q):
                hi = mid
            else:
                lo = mid
        thresholds[str(q)] = hi
    out["dip_threshold_theta_t_by_q"] = thresholds
    # cross-check one dip point with the master equation
    out["dip_example"] = {
        "q": 0.5, "theta_t": 5.0, "Gamma_t": 1.0,
        "FQ_closed": qfi_closed(5.0, 1.0, t, 0.5),
        "FQ_master": qfi_master(5.0, 1.0, t, 0.5),
        "FQ_Gamma0": 0.5,
    }
    # large-Gamma limit
    out["FQ_Gamma_t_1e3_theta_t_2"] = qfi_closed(2.0, 1e3, t, 0.0)

    from pathlib import Path
    with Path(__file__).with_name("results.json").open("w") as f:
        json.dump(out, f, indent=2, default=float)
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
