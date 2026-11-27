"""Figures for the paper. Run after numerics.py (imports its model functions)."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.optimize import brentq

from numerics import qfi_closed, qfi_master, lower_bound_boxed

os.makedirs("figures", exist_ok=True)

# ---- style: thin marks, recessive axes, text in ink tokens ----------------
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
C = ["#2a78d6", "#eb6834", "#1baf7a"]          # validated categorical slots 1-3
try:
    plt.rcParams.update({"text.usetex": True,
                         "text.latex.preamble": r"\usepackage{amsmath}"})
    fig = plt.figure(); fig.text(0.5, 0.5, r"$\Gamma$"); fig.savefig("/dev/null", format="pdf"); plt.close(fig)
except Exception:
    plt.rcParams.update({"text.usetex": False, "mathtext.fontset": "cm"})
plt.rcParams.update({
    "font.family": "serif", "font.size": 9, "axes.labelsize": 9,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK2, "axes.linewidth": 0.6,
    "xtick.color": INK2, "ytick.color": INK2, "xtick.major.width": 0.6,
    "ytick.major.width": 0.6, "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "legend.fontsize": 8, "lines.linewidth": 1.5,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})

t = 1.0
phis = [0.5, 2.0, 5.0]
gam = np.logspace(-2, 3, 400)
gam_pts = np.logspace(-2, 3, 16)

# ---- Figure 1: F_Q(Gamma)/t^2 for q = 0 --------------------------------------
fig, ax = plt.subplots(figsize=(6.0, 3.3))
ax.axhline(1.0, color=INK2, lw=0.9, ls=(0, (4, 3)))
ax.text(1.3e-2, 1.025, r"noiseless optimum $t^2$ (start in $|{+}\rangle$)", color=INK2,
        fontsize=8, va="bottom")
for ph, col in zip(phis, C):
    F = np.array([qfi_closed(ph, gm, t, 0.0) for gm in gam])
    LB = np.array([lower_bound_boxed(ph, gm, t) for gm in gam])
    Fm = np.array([qfi_master(ph, gm, t, 0.0) for gm in gam_pts])
    ax.plot(gam, F, color=col, label=rf"$\theta t={ph:g}$")
    ax.plot(gam, LB, color=col, lw=1.0, ls=(0, (2, 2)))
    ax.plot(gam_pts, Fm, "o", ms=4.5, mfc=col, mec="white", mew=0.8, zorder=3)
leg_c = ax.legend(loc="lower right", title=r"phase", title_fontsize=8, handlelength=1.6)
ax.add_artist(leg_c)
sty = [ax.plot([], [], color=INK2)[0],
       ax.plot([], [], color=INK2, lw=1.0, ls=(0, (2, 2)))[0],
       ax.plot([], [], "o", ms=4.5, mfc=INK2, mec="white")[0]]
sty_lbl = [r"$F_Q$, closed form", r"proven bound $\Gamma^2(\mathrm{Re}\,K)^2/(1-e^{-\Gamma t})$",
           "full master equation (exact SLD)"]
ax.set_xscale("log")
ax.set_xlim(1e-2, 1e3)
ax.set_ylim(-0.02, 1.12)
ax.set_xlabel(r"noise strength $\Gamma t$")
ax.set_ylabel(r"$F_Q/t^2$")
ax.legend(sty, sty_lbl, loc="upper left", bbox_to_anchor=(0.0, 0.93))
ax.annotate(r"$F_Q(\Gamma{=}0)=0$ for every $\theta$", xy=(1.05e-2, 0.0), xytext=(1.6e-2, 0.26),
            fontsize=8, color=INK2, arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6))
fig.savefig("figures/fig1_qfi_vs_gamma.pdf")
fig.savefig("figures/fig1_qfi_vs_gamma.png", dpi=200)
plt.close(fig)

# ---- Figure 2: map of F_Q/t^2 over (Gamma t, theta t), q = 0 -------------------
gx = np.logspace(-3, 3, 241)
py = np.linspace(0.0, 12.0, 241)
Z = np.array([[qfi_closed(p, gm, t, 0.0) for gm in gx] for p in py])
fig, ax = plt.subplots(figsize=(6.0, 3.0))
pc = ax.pcolormesh(gx, py, Z, cmap="Blues", norm=LogNorm(vmin=1e-4, vmax=1.0),
                   shading="auto", rasterized=True)
cs = ax.contour(gx, py, Z, levels=[0.01, 0.1, 0.5, 0.9], colors=INK2, linewidths=0.6)
ax.clabel(cs, fmt=lambda x: f"{x:g}", fontsize=7)
ax.set_xscale("log")
ax.grid(False)
ax.set_xlabel(r"noise strength $\Gamma t$")
ax.set_ylabel(r"phase $\theta t$")
cb = fig.colorbar(pc, ax=ax, pad=0.02)
cb.set_label(r"$F_Q/t^2$", color=INK2)
cb.outline.set_linewidth(0.4)
fig.savefig("figures/fig2_qfi_map.pdf", dpi=300)
fig.savefig("figures/fig2_qfi_map.png", dpi=200)
plt.close(fig)
print("min of map:", Z.min(), " (theta t = 0 row min:", Z[0].min(), ")")

# ---- Figure 3: q > 0, non-monotonic; slope function h ------------------------
q = 0.5
h = lambda p: 2 * (1 - np.cos(p)) / p ** 2 - 1 + (p * np.cos(p) - np.sin(p)) ** 2 / (2 * p ** 3 * (p - np.sin(p)))
phistar = brentq(h, 1.0, 2.5, xtol=1e-14)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.4, 2.8), gridspec_kw={"width_ratios": [1.35, 1]})
ax1.axhline(1.0, color=INK2, lw=0.9, ls=(0, (4, 3)))
ax1.axhline(1 / q, color=MUTED, lw=0.8, ls=(0, (1, 2)))
ax1.text(1.2e-3, 1 / q + 0.03, r"$\Gamma\to\infty$: $1/q$", fontsize=8, color=INK2, va="bottom")
gg = np.logspace(-3, 3, 400)
for ph, col in zip(phis, C):
    R = np.array([qfi_closed(ph, gm, t, q) for gm in gg]) / (q * t ** 2)
    ax1.plot(gg, R, color=col, label=rf"$\theta t={ph:g}$")
    Rm = np.array([qfi_master(ph, gm, t, q) for gm in gam_pts]) / (q * t ** 2)
    ax1.plot(gam_pts, Rm, "o", ms=3.8, mfc=col, mec="white", mew=0.7, zorder=3)
ax1.set_xscale("log")
ax1.set_xlim(1e-3, 1e3)
ax1.set_ylim(0.6, 2.15)
ax1.legend(loc="upper left", bbox_to_anchor=(0.0, 0.9), handlelength=1.6)
ax1.set_xlabel(r"$\Gamma t$")
ax1.set_ylabel(r"$F_Q(\Gamma)/F_Q(0)$")
ax1.set_title(r"(a) $\rho_0=\frac{1}{2}|g\rangle\langle g|+\frac{1}{2}|{+}\rangle\langle{+}|$",
              fontsize=8.5, color=INK, loc="left")
pp = np.linspace(0.02, 12, 1200)
ax2.axhline(0, color=INK2, lw=0.8)
ax2.plot(pp, h(pp), color=C[0])
ax2.plot([phistar], [0], "o", ms=5, mfc=C[0], mec="white", mew=0.8, zorder=3)
ax2.annotate(rf"$\varphi^*\approx{phistar:.4f}$", xy=(phistar, 0), xytext=(3.2, 0.22), fontsize=8,
             color=INK, arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6))
ax2.set_xlim(0, 12)
ax2.set_xlabel(r"$\varphi=\theta t$")
ax2.set_ylabel(r"$h(\varphi)$")
ax2.set_title(r"(b) slope $\partial_\Gamma F_Q|_{0^+}=(1-q)\,t^3 h(\theta t)$", fontsize=8.5,
              color=INK, loc="left")
fig.tight_layout(w_pad=1.5)
fig.savefig("figures/fig3_nonmonotone.pdf")
fig.savefig("figures/fig3_nonmonotone.png", dpi=200)
plt.close(fig)
print("phi* =", phistar)
