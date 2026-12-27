"""
Detectability Atlas
===================
A planning tool for observational studies on an aggregated endpoint
(e.g. all-cause mortality, ACM). It computes what the data COULD detect
versus what is structurally impossible -- for both harmful and protective
effects -- under unmeasured confounding (the healthy-vaccinee effect, HVE),
power constraints, and effect-duration limits.

It does NOT estimate causal effects and does NOT adjust for confounding.
It parameterizes confounding (h) and quantifies detectability.

CONVENTION (used consistently in every bound)
---------------------------------------------
Effect size 1/X = one additional (harmful) or prevented (protective) event
per X doses, spread uniformly over the effect duration L. "Per X doses"
means per ALL doses, not per susceptible dose.

Core formulas (w = L is the optimal window)
-------------------------------------------
Detection threshold (both directions; HVE strength h KNOWN / adjusted):
    X_min(h, L)      = 1 / [ L * mu * (1-h) * (z_a + z_b) * SE ]
    SE               = sqrt( 1/(L*N_V*mu*(1-h)) + 1/(L*N_U*mu) )
    X_min_full(h,w,L)= min(w,L) / [ L*w*mu*(1-h)*(z_a+z_b)*SE(w) ]
    SE(w)            = sqrt( 1/(w*N_V*mu*(1-h)) + 1/(w*N_U*mu) )
    Detectable iff X <= X_min. Best case: assumes h is known.

Structural protective bound (p_C = disease-attributable fraction of ACM):
    X_max_prot(h,L;p_C) = 1 / [ p_C * mu * (1-h) * L ]
    Protective effects with X < X_max_prot are impossible.

Structural harmful ceiling (p_T = max susceptible fraction of vaccinees):
    X_max_tox(p_T) = 1 / p_T
    Harmful effects with X < X_max_tox are impossible. Scenario assumption:
    p_T here is a susceptible-POPULATION fraction, not a cause-of-death share.

Harmful visibility / masking bound (unadjusted, w = L):
    X_vis(h, L) = 1 / [ mu * h * L ]
    A harmful effect is masked by HVE (net ACM difference <= 0) iff X >= X_vis.
    Derivation: toxic rate (1/X)/L must exceed the HVE rate deficit h*mu.
    Cause-specific variant (proportional HVE within accessible cause fraction
    p_T): X_vis_cause = 1/(mu*h*p_T*L) -- masking relaxed by 1/p_T.

Behavior of X_min in the window w
---------------------------------
    w < L : X_min rises with w ;  w = L : MAXIMUM ;  w > L : X_min falls.

Verifications
-------------
1. Consistency: X_min_full(h, L, L) == X_min(h, L).
2. Monotonicity: X_min(w) maximized at w = L.
3. Monte-Carlo power ~ 0.90 at the threshold, BOTH directions.
4. Structural bounds + analytic masking check + 1/5000 verdict.

Author: gitfrid
License: GPL-3.0 (matches the repository LICENSE file)
"""

import os
import numpy as np
import matplotlib

# Headless backend -- the script writes files and exits.
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
from pathlib import Path
# ============================================================
# Configuration -- calibrate to your data
# ============================================================

BASE_DIR = Path(__file__).resolve().parent          # = Ordner des Skripts
OUT_DIR = BASE_DIR / "output" / "detectability-atlas"
OUT_DIR.mkdir(parents=True, exist_ok=True)
print(f"Output directory: {OUT_DIR}")


# Population parameters (illustrative -- replace with your data).
N_V = 6.0e6              # vaccinated individuals
N_U = 4.0e6              # unvaccinated individuals
MU = 3.0e-5              # baseline mortality per person per day

# Statistical parameters.
Z_ALPHA = 2.33           # Bonferroni (5 windows, alpha=0.05 one-sided)
Z_BETA = 1.282           # 90% power
Z_SUM = Z_ALPHA + Z_BETA

# Endpoint composition (ACM is an aggregate).
P_C = 0.05               # disease-attributable fraction of ACM (~2-10%)
P_T = 0.20               # max susceptible fraction for a toxic mechanism (~10-30%)

# Demo / headline parameters.
H_DEMO, L_DEMO, X_BENCH = 0.5, 180.0, 5000.0


# ============================================================
# Detection threshold (both directions)
# ============================================================
def X_min(h, L, N_V=N_V, N_U=N_U, mu=MU, z_sum=Z_SUM):
    """Smallest effect 1/X detectable with 90% power at w = L (h known).
    Applies symmetrically to harmful and protective effects."""
    h = np.clip(np.asarray(h, float), 0.0, 0.95)
    L = np.maximum(np.asarray(L, float), 1e-9)
    se = np.sqrt(1.0 / (L * N_V * mu * (1.0 - h)) + 1.0 / (L * N_U * mu))
    return 1.0 / (L * mu * (1.0 - h) * z_sum * se)


def X_min_full(h, w, L, N_V=N_V, N_U=N_U, mu=MU, z_sum=Z_SUM):
    """Detection threshold for arbitrary window w; collapses to X_min at w = L."""
    h = np.clip(np.asarray(h, float), 0.0, 0.95)
    w = np.maximum(np.asarray(w, float), 1e-9)
    L = np.maximum(np.asarray(L, float), 1e-9)
    se = np.sqrt(1.0 / (w * N_V * mu * (1.0 - h)) + 1.0 / (w * N_U * mu))
    return np.minimum(w, L) / (L * w * mu * (1.0 - h) * z_sum * se)


# ============================================================
# Structural bounds (ACM-specific)
# ============================================================
def X_max_prot(h, L, p_C=P_C, mu=MU):
    """Protective bound: cannot prevent more disease deaths than occur.
    Protective effects stronger than 1/X_max_prot (X < X_max_prot) impossible."""
    h = np.clip(np.asarray(h, float), 0.0, 0.95)
    L = np.maximum(np.asarray(L, float), 1e-9)
    return 1.0 / (p_C * mu * (1.0 - h) * L)


def X_max_tox(p_T=P_T):
    """Harmful ceiling = 1/p_T (p_T = max susceptible fraction of vaccinees).
    Harmful effects stronger than 1/p_T (X < X_max_tox) impossible.
    Approximately constant in h -- a population/biology bound, not confounding."""
    p_T = np.clip(np.asarray(p_T, float), 1e-9, 1.0)
    return 1.0 / p_T


def X_vis(h, L, mu=MU):
    """HVE masking bound (harmful, unadjusted, w = L), per-all-doses convention.
    Harm masked iff X >= X_vis = 1/(mu*h*L). No masking at h = 0 (-> inf)."""
    h = np.clip(np.asarray(h, float), 0.0, 0.95)
    L = np.maximum(np.asarray(L, float), 1e-9)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(h > 0, 1.0 / (mu * h * L), np.inf)


def X_vis_cause(h, L, p_T=P_T, mu=MU):
    """Cause-specific masking bound assuming proportional HVE within the
    accessible cause fraction p_T: 1/(mu*h*p_T*L). Masking relaxed by 1/p_T."""
    h = np.clip(np.asarray(h, float), 0.0, 0.95)
    L = np.maximum(np.asarray(L, float), 1e-9)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(h > 0, 1.0 / (mu * h * p_T * L), np.inf)


# ============================================================
# Verification 1 -- analytical consistency
# ============================================================
print("\n" + "=" * 78)
print("VERIFICATION 1: X_min_full(h, L, L) == X_min(h, L)")
print("=" * 78)
print(f"{'h':>5} {'L':>5} {'X_min(h,L)':>14} {'X_min_full(h,L,L)':>18} {'Status':>8}")
print("-" * 78)
for h in [0.0, 0.2, 0.5, 0.7]:
    for L in [7, 28, 90, 180]:
        a, b = float(X_min(h, L)), float(X_min_full(h, L, L))
        rel = abs(a - b) / max(a, 1e-30)
        status = "OK" if rel < 1e-10 else "ERROR"
        print(f"{h:>5.2f} {L:>5} {a:>14.0f} {b:>18.0f} {status:>8}")
print("-" * 78)

# ============================================================
# Verification 2 -- monotonicity in w for fixed L
# ============================================================
print("\n" + "=" * 78)
print("VERIFICATION 2: X_min(w) behavior for L=28, h=0.2")
print("=" * 78)
print(f"{'w':>5} {'X_min(w)':>14} {'Comment':>38}")
print("-" * 78)
for w in [1, 3, 7, 14, 28, 60, 90, 180]:
    val = float(X_min_full(0.2, w, 28))
    if w < 28:
        comment = "w < L: rising (more effect visible)"
    elif w == 28:
        comment = "w = L: MAXIMUM (optimum)"
    else:
        comment = "w > L: falling (more noise)"
    print(f"{w:>5} {val:>14.0f}  {comment}")
print("-" * 78)


# ============================================================
# Verification 3 -- Monte-Carlo power, BOTH directions
# ============================================================
def mc_power(h, w, L, X_target, direction="harm", n_sim=10000, seed=42,
             N_V=N_V, N_U=N_U, mu=MU):
    """Empirical power at effect 1/X_target. direction='harm' adds events,
    'prot' prevents events. Null assumes h known (rr_0 = N_V*(1-h)/N_U)."""
    rng = np.random.default_rng(seed)
    phi = 1.0 / X_target
    base = w * N_V * mu * (1.0 - h)
    eff = N_V * phi * np.minimum(w, L) / L
    lam_V = base + eff if direction == "harm" else max(base - eff, 1.0)
    EV = np.maximum(rng.poisson(lam_V, n_sim).astype(float), 1.0)
    EU = np.maximum(rng.poisson(w * N_U * mu, n_sim).astype(float), 1.0)
    se0 = np.sqrt(1.0 / (w * N_V * mu * (1.0 - h)) + 1.0 / (w * N_U * mu))
    Z = np.log((EV / EU) / (N_V * (1.0 - h) / N_U)) / se0
    return float(np.mean(Z > Z_ALPHA)) if direction == "harm" else float(np.mean(Z < -Z_ALPHA))


print("\n" + "=" * 78)
print("VERIFICATION 3: Monte-Carlo power at the threshold (both directions)")
print("=" * 78)
print(f"{'h':>5} {'w':>5} {'L':>5} {'X_formula':>12} {'Power_harm':>11} {'Power_prot':>11} {'Status':>8}")
print("-" * 78)
for (h, w, L) in [(0.2, 7, 7), (0.2, 14, 7), (0.2, 28, 7),
                  (0.2, 90, 90), (0.2, 180, 180), (0.5, 14, 7), (0.5, 90, 180)]:
    Xf = float(X_min_full(h, w, L))
    ph = mc_power(h, w, L, Xf, "harm", n_sim=8000)
    pp = mc_power(h, w, L, Xf, "prot", n_sim=8000)
    ok = (0.86 <= ph <= 0.94) and (0.86 <= pp <= 0.94)
    status = "OK" if ok else "CHECK"
    print(f"{h:>5.2f} {w:>5} {L:>5} {Xf:>12.0f} {ph:>11.3f} {pp:>11.3f} {status:>8}")
print("-" * 78)
print("Note: small windows (E_V ~ 1000) deviate ~5% (Poisson skewness); expected.")

# ============================================================
# Verification 4 -- structural bounds + masking check + verdict
# ============================================================
print("\n" + "=" * 78)
print(f"VERIFICATION 4: bounds (h={H_DEMO}, L={L_DEMO}, p_C={P_C}, p_T={P_T})")
print("=" * 78)
h, L = H_DEMO, L_DEMO
x_det = float(X_min(h, L))
x_prot = float(X_max_prot(h, L))
x_tox = float(X_max_tox())
x_vis = float(X_vis(h, L))
print(f"Detection threshold   X_min                = {x_det:>10.0f}")
print(f"Protective bound      X_max_prot (p_C={P_C}) = {x_prot:>10.0f}")
print(f"Harmful ceiling       X_max_tox  (p_T={P_T}) = {x_tox:>10.0f}")
print(f"Harmful visibility    X_vis                = {x_vis:>10.1f}")
print(f"  (cause-specific X_vis_cause, p_T={P_T}     = {float(X_vis_cause(h, L)):>10.0f})")
print()
print(f"Protective visible range: {x_prot:.0f} <= X <= {x_det:.0f}   (ratio {x_det/x_prot:.2f})")
print(f"Harmful visible range:    {x_tox:.0f} <= X <  {min(x_det, x_vis):.0f}   (ratio {min(x_det,x_vis)/x_tox:.1f})")

# Analytic masking check: unadjusted log rate ratio (naive null h=0), w=L.
def logRR_unadj(X, h, L, mu=MU):
    return np.log((mu * (1 - h) + 1.0 / (X * L)) / mu)

print("\nMasking check (unadjusted logRR; >0 visible harm, <0 looks protective):")
for X in [x_vis / 2, x_vis, 2 * x_vis]:
    print(f"  X={X:8.1f}  logRR_unadj={logRR_unadj(X, h, L):+.5f}")
assert abs(logRR_unadj(x_vis, h, L)) < 1e-12, "X_vis must give zero unadjusted contrast"

h_mask = 1.0 / (MU * L * X_BENCH)
pC_need = (1.0 / X_BENCH) / (MU * (1 - h) * L)
print(f"\n1/{X_BENCH:.0f} verdict:")
print(f"  Harmful    : masked by HVE for any h >= {h_mask:.4f}")
print(f"  Protective : structurally impossible for p_C <= {pC_need:.3%}")
print("-" * 78)


# ============================================================
# Plot 1 -- Facets: X_min(w) for fixed L
# ============================================================
h_fix = 0.2
L_vals = [7, 28, 90, 180]
w_line = np.linspace(1, 180, 400)
fig, axes = plt.subplots(2, 2, figsize=(14, 9), dpi=200, sharex=True)
for ax, L_val in zip(axes.flat, L_vals):
    ax.plot(w_line, X_min_full(h_fix, w_line, L_val), color="C0", linewidth=2,
            label=f"X_min(w), L={L_val}")
    ax.axvline(L_val, color="red", linestyle="--", linewidth=1.2, label=f"Optimum w=L={L_val}")
    ax.axhline(X_BENCH, color="gray", linestyle=":", linewidth=1, label="1/5000")
    ax.set_title(f"L={L_val} days (optimum X={float(X_min_full(h_fix, L_val, L_val)):.0f})")
    ax.set_yscale("log"); ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=8, loc="lower right")
for ax in axes[-1]:
    ax.set_xlabel("Window w (days)")
for ax in axes[:, 0]:
    ax.set_ylabel("X_min (log)")
fig.suptitle(f"X_min(w) for various L -- h={h_fix}", y=1.02)
plt.tight_layout(); plt.savefig(os.path.join(OUT_DIR, "facets_w_vs_L.png"), dpi=200); plt.close(fig)

# ============================================================
# Plot 2 -- 3D surface X_min(w, L)
# ============================================================
w_grid = np.linspace(1, 180, 120); L_grid = np.linspace(1, 180, 120)
W, Lg = np.meshgrid(w_grid, L_grid); Z = X_min_full(h_fix, W, Lg)
fig = plt.figure(figsize=(11, 7), dpi=200); ax = fig.add_subplot(111, projection="3d")
surf = ax.plot_surface(W, Lg, Z, cmap="viridis", linewidth=0, antialiased=True)
fig.colorbar(surf, ax=ax, shrink=0.6, label="X_min (doses per death)")
w_diag = np.linspace(1, 180, 100)
ax.plot(w_diag, w_diag, X_min_full(h_fix, w_diag, w_diag), color="red", linewidth=2, label="Optimum w=L")
ax.set_xlabel("Window w (days)"); ax.set_ylabel("Effect duration L (days)"); ax.set_zlabel("X_min")
ax.set_title(f"X_min(w,L) -- h={h_fix}, 90% power"); ax.legend(); ax.view_init(elev=25, azim=45)
plt.tight_layout(); plt.savefig(os.path.join(OUT_DIR, "surface_3d_w_L.png"), dpi=200); plt.close(fig)

# ============================================================
# Plot 3 -- Heatmap X_min(w, L)
# ============================================================
fig, ax = plt.subplots(figsize=(9, 7), dpi=200)
cf = ax.contourf(W, Lg, Z, levels=60, cmap="viridis")
plt.colorbar(cf, ax=ax, label="X_min (doses per death)")
ax.plot([1, 180], [1, 180], "w--", linewidth=2, label="Optimum w=L")
ax.set_xlabel("Window w (days)"); ax.set_ylabel("Effect duration L (days)")
ax.set_title(f"Heatmap X_min(w,L) -- h={h_fix}"); ax.legend(); ax.grid(True, alpha=0.3)
plt.tight_layout(); plt.savefig(os.path.join(OUT_DIR, "heatmap_w_L.png"), dpi=200); plt.close(fig)

# ============================================================
# Plot 4 -- Atlas (w=L): all bounds, harmful and protective
# ============================================================
h_grid = np.linspace(0.02, 0.9, 400)
L_show = [7, 28, 90, 180]
colors = {7: "#1f77b4", 28: "#ff7f0e", 90: "#2ca02c", 180: "#d62778"}
fig, axes = plt.subplots(1, 2, figsize=(16, 6.5), dpi=200)

# Left panel -- harmful side
ax = axes[0]
for L_val in L_show:
    ax.plot(h_grid, X_min(h_grid, L_val), color=colors[L_val], linewidth=2, label=f"X_min, L={L_val}")
ax.plot(h_grid, X_vis(h_grid, 180.0), color="black", linestyle="--", linewidth=2,
        label="X_vis(h), L=180 (masking)")
ax.axhline(float(X_max_tox()), color="purple", linestyle="--", linewidth=2, label=f"X_max_tox (p_T={P_T})")
ax.axhline(X_BENCH, color="red", linestyle="--", linewidth=1.5, label="1/5000")
ax.set_xlabel("HVE strength h"); ax.set_ylabel("X (doses per death)")
ax.set_yscale("log"); ax.set_ylim(1, 1e6)
ax.set_title("Harmful -- detection + visibility + structural")
ax.legend(fontsize=7, loc="lower right"); ax.grid(True, which="both", alpha=0.25)

# Right panel -- protective side
ax = axes[1]
for L_val in L_show:
    ax.plot(h_grid, X_min(h_grid, L_val), color=colors[L_val], linewidth=2, label=f"X_min, L={L_val}")
    ax.plot(h_grid, X_max_prot(h_grid, L_val), color=colors[L_val], linestyle=":", linewidth=1.5,
            alpha=0.8, label=f"X_max_prot, L={L_val}")
ax.axhline(X_BENCH, color="red", linestyle="--", linewidth=1.5, label="1/5000")
ax.set_xlabel("HVE strength h"); ax.set_ylabel("X (doses per death)")
ax.set_yscale("log"); ax.set_ylim(1, 1e6)
ax.set_title(f"Protective -- detection + structural (p_C={P_C})")
ax.legend(fontsize=7, loc="lower right"); ax.grid(True, which="both", alpha=0.25)
plt.tight_layout(); plt.savefig(os.path.join(OUT_DIR, "atlas_w_eq_L.png"), dpi=200); plt.close(fig)

# ============================================================
# Plot 5 -- E-value contours (additional unmeasured confounder)
# ============================================================
def X_contour_evalue(h, L, E_target, mu=MU):
    """X such that E(RR_adj)=E_target; exact inverse of E=RR+sqrt(RR(RR-1))."""
    if E_target <= 1.0:
        return np.full_like(np.asarray(h, float), np.nan)
    h = np.clip(np.asarray(h, float), 0.0, 0.95); L = np.asarray(L, float)
    return (2.0 * E_target - 1.0) / ((E_target - 1.0) ** 2 * L * mu * (1.0 - h))

fig, axes = plt.subplots(1, 2, figsize=(16, 6.5), dpi=200)
for ax, title, is_prot in [
    (axes[0], "Harmful -- E-value contours (w=L)", False),
    (axes[1], "Protective -- E-value contours (w=L)", True)]:
    for L_val in L_show:
        ax.plot(h_grid, X_min(h_grid, L_val), color=colors[L_val], linewidth=2, label=f"X_min, L={L_val}")
    if is_prot:
        for L_val in L_show:
            ax.plot(h_grid, X_max_prot(h_grid, L_val), color=colors[L_val], linestyle=":", linewidth=1, alpha=0.6)
    else:
        ax.plot(h_grid, X_vis(h_grid, 180.0), color="black", linestyle="--", linewidth=2, label="X_vis(h), L=180")
        ax.axhline(float(X_max_tox()), color="purple", linestyle="--", linewidth=2, label=f"X_max_tox (p_T={P_T})")
    for E_t, col, lab in [(1.5, "#777777", "E=1.5"), (2.0, "#000000", "E=2.0"), (3.0, "#8B0000", "E=3.0")]:
        y = X_contour_evalue(h_grid, 180.0, E_t)
        mask = np.isfinite(y) & (y > 1) & (y < 1e8)
        ax.plot(h_grid[mask], y[mask], linestyle="--", color=col, linewidth=1.5, alpha=0.8, label=f"{lab} (add. confounder)")
    ax.axhline(X_BENCH, color="red", linestyle="--", linewidth=1.5, label="1/5000")
    ax.set_xlabel("HVE strength h"); ax.set_ylabel("X (doses per death)")
    ax.set_yscale("log"); ax.set_ylim(1, 1e6); ax.set_title(title)
    ax.legend(fontsize=7, loc="lower right"); ax.grid(True, which="both", alpha=0.25)
plt.tight_layout(); plt.savefig(os.path.join(OUT_DIR, "atlas_evalue.png"), dpi=200); plt.close(fig)

# ============================================================
# Summary
# ============================================================
print(f"\nDone. Plots saved in: {OUT_DIR}")
print("  facets_w_vs_L.png   -- X_min(w) for various L")
print("  surface_3d_w_L.png  -- 3D surface X_min(w, L)")
print("  heatmap_w_L.png     -- heatmap X_min(w, L)")
print("  atlas_w_eq_L.png    -- all bounds (harmful + protective)")
print("  atlas_evalue.png    -- E-value contours")