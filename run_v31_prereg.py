#!/usr/bin/env python3
"""v3.1 Pre-Registration: λ_pos-Only Sensitivity & C2 Material-Budget Dependence.

Implements two investigations from v3.0 Future Directions:
  A) λ_pos-Only Sensitivity Study — trim with position-only tag, compare
     signal efficiency and upper-limit proxy against full-λ trimming
  B) C2 Material-Budget Dependence — partial correlation controlling for
     c_i, f-scan across {0.10, 0.25, 0.50, 1.00}

Configuration: E3 (f = 0.25 baseline, η = 2.0, 17-band geometry)
Seeds: i = 50–99 (50 seeds)
Focus mass: 17 MeV

Frozen modules: endcap_sim.py, mtag_v24.py, mtag_v22.py
(MD5 verified before execution)

Preregistration DOI: 10.5281/zenodo.24614000
Predecessor:        10.5281/zenodo.24581149 (v3.0 post-reg)
"""

import os, sys, json, csv, time, hashlib
import numpy as np
from scipy.stats import spearmanr

# ── MD5 verification of frozen modules ──
_FROZEN = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'frozen')
EXPECTED_MD5 = {
    'endcap_sim.py': '7daa81b2723a1c13df68ee69b428c2d0',
    'mtag_v24.py':   '39451a2189d71ec4a9d5990eacb54c6e',
    'mtag_v22.py':   'a687701efe4476a999e27b32341c8c39',
}

print("=" * 70)
print("MD5 Verification of Frozen Modules")
print("=" * 70)
for fname, expected in EXPECTED_MD5.items():
    path = os.path.join(_FROZEN, fname)
    actual = hashlib.md5(open(path, 'rb').read()).hexdigest()
    status = '✓' if actual == expected else '✗ MISMATCH'
    print(f"  {fname}: {actual}  {status}")
    if actual != expected:
        print(f"    Expected: {expected}")
        sys.exit(f"FATAL: MD5 mismatch for {fname}. Aborting.")
print("All frozen modules verified.\n")

# ── Set material scale BEFORE importing endcap_sim (E3: f = 0.25) ──
os.environ['V16_F'] = '0.25'

sys.path.insert(0, _FROZEN)
import endcap_sim
import mtag_v24
import mtag_v22

# ════════════════════════════════════════════════════════════
# Parameters (from preregistration DOI 10.5281/zenodo.24614000)
# ════════════════════════════════════════════════════════════
M_ALP       = 0.017        # 17 MeV in GeV
N_SIG_CAP   = 50_000
N_CONV_CAP  = 100_000
K_TRIM      = 0.01         # 1% from each tail → 2% total
SEEDS       = list(range(50, 100))       # 50 seeds
F_MAT_BASE  = 0.25         # baseline material scale (E3)
F_SCAN      = [0.10, 0.25, 0.50, 1.00]  # Investigation B f-scan

# Band geometry from 17-band tag
BAND_Z   = np.array(sorted([d[0] for d in mtag_v24.DISKS]))
BAND_HW  = np.array([d[2] for d in sorted(mtag_v24.DISKS, key=lambda d: d[0])])
BAND_X0  = np.array([d[1] for d in sorted(mtag_v24.DISKS, key=lambda d: d[0])])
_gaps    = np.diff(BAND_Z)
D_BAND   = float(_gaps.min() / 2.0)   # 17.5 mm

# Material coefficients c_i (from tag formula, f-independent)
C_I = BAND_X0 / BAND_X0.sum()

TGRID = mtag_v24.TGRID

# Which of the 17 bands are sensor disks vs service bands
_sensor_z  = set(d[0] for d in mtag_v24._SENSOR_DISKS)
IS_SENSOR  = np.array([z in _sensor_z for z in BAND_Z])

_DIR = os.path.dirname(os.path.abspath(__file__))


# ════════════════════════════════════════════════════════════
# Helper functions
# ════════════════════════════════════════════════════════════

def set_f_mat(f):
    """Update endcap_sim module globals for a different material scale factor.

    This modifies DISK_X0 (effective material), MS_TERM (multiple scattering),
    and F_MAT — the three quantities that depend on the material scale.
    The tag formula (mtag_v24) is unchanged as its coefficients are f-independent.
    """
    endcap_sim.F_MAT = f
    endcap_sim.DISK_X0 = np.array([d[1] for d in endcap_sim.DISKS], float) * f
    endcap_sim.MS_TERM = 2.0e-3 * np.sqrt(f)


def apply_trim(lam_vals, base_mask, k=K_TRIM):
    """Apply k% trim from each tail of the λ distribution.

    Tie-breaking: ascending event index (preregistered rule).
    Returns (removal_mask, n_rem_per_tail, removed_idx, lower_idx, upper_idx).
    """
    base_indices = np.where(base_mask)[0]
    n_base = len(base_indices)
    n_rem = int(np.floor(k * n_base))

    if n_rem == 0:
        empty = np.array([], dtype=int)
        return np.zeros(len(lam_vals), bool), 0, empty, empty, empty

    lam_base = lam_vals[base_indices]
    order = np.argsort(lam_base, kind='stable')
    lower_local = order[:n_rem]
    upper_local = order[-n_rem:]
    removed_local = np.union1d(lower_local, upper_local)

    removed_full = base_indices[removed_local]
    lower_full  = base_indices[lower_local]
    upper_full  = base_indices[upper_local]

    mask = np.zeros(len(lam_vals), bool)
    mask[removed_full] = True
    return mask, n_rem, removed_full, lower_full, upper_full


def classify_z(zm):
    """Near-band / inter-band classification based on d_band threshold."""
    dist = np.abs(zm[:, None] - BAND_Z[None, :]).min(axis=1)
    return dist <= D_BAND


def nearest_band_idx(zm):
    """Return index of nearest band for each vertex."""
    return np.argmin(np.abs(zm[:, None] - BAND_Z[None, :]), axis=1)


def compute_dchi2_z(zm, sz):
    """Compute Δχ²_z = (Δz/σ_z)² where Δz = z_m − Z_nearest."""
    dists = np.abs(zm[:, None] - BAND_Z[None, :])
    min_dist = dists.min(axis=1)
    return (min_dist / sz) ** 2


def compute_lam_pos(zm, sz):
    """Position-only tag: λ_pos = ln p_sig(z) − ln max(p_conv(z, σ_z), P_FLOOR)."""
    return np.log(mtag_v24.p_sig(zm)) - np.log(np.maximum(mtag_v24.p_conv(zm, sz), mtag_v24.P_FLOOR))


def compute_lam_fit(dchi2_3D):
    """Fit-only tag: λ_fit = Δχ²_3D/2."""
    d = np.where(np.isfinite(dchi2_3D), dchi2_3D, 0.0)
    return 0.5 * d


def scan_with_window(sig, bkg, lam_sig, lam_conv):
    """Scan tag threshold × mass window; return best configuration."""
    m = M_ALP
    S0 = sig['w'][sig['base']].sum()
    lim0 = endcap_sim.upper_limit(S0, 0)
    best = None

    cands = [(np.ones(len(sig['z']), bool),
              np.ones(len(bkg['z']), bool), None, None)]
    for lo in np.linspace(0, 1.5 * m, 31):
        for hi in (3 * m + 0.01, np.inf):
            cands.append(((sig['m'] > lo) & (sig['m'] < hi),
                          (bkg['m'] > lo) & (bkg['m'] < hi), lo, hi))

    for t in TGRID:
        if t is None:
            ts = np.ones(len(sig['z']), bool)
            tb = np.ones(len(bkg['z']), bool)
        else:
            ts = lam_sig >= t
            tb = lam_conv >= t
        for ms, mb, lo, hi in cands:
            cs = sig['base'] & ts & ms
            cb = bkg['base'] & tb & mb
            S = sig['w'][cs].sum()
            B = bkg['w'][cb].sum()
            lim = endcap_sim.upper_limit(S, B)
            if best is None or lim < best['limit']:
                best = dict(limit=lim, deg=lim / lim0, t=t,
                            B=float(B), S=float(S), m_lo=lo, m_hi=hi)
    return best


def surviving_mask_in_base(base_idx, removed):
    """Boolean mask over base_idx: True for surviving (not removed)."""
    mask = np.ones(len(base_idx), bool)
    for r in removed:
        pos = np.searchsorted(base_idx, r)
        if pos < len(base_idx) and base_idx[pos] == r:
            mask[pos] = False
    return mask


def partial_spearman(x, y, z):
    """Spearman partial correlation ρ(x, y | z) via rank residuals.

    Returns (rho_partial, rho_marginal).
    """
    from scipy.stats import rankdata
    rx = rankdata(x)
    ry = rankdata(y)
    rz = rankdata(z)

    # Regress rx on rz, ry on rz
    rz_c = rz - rz.mean()
    rx_c = rx - rx.mean()
    ry_c = ry - ry.mean()

    ss_z = (rz_c ** 2).sum()
    if ss_z == 0:
        return np.nan, spearmanr(x, y)[0]

    beta_xz = (rx_c * rz_c).sum() / ss_z
    beta_yz = (ry_c * rz_c).sum() / ss_z

    ex = rx_c - beta_xz * rz_c
    ey = ry_c - beta_yz * rz_c

    denom = np.sqrt((ex ** 2).sum() * (ey ** 2).sum())
    if denom == 0:
        return np.nan, spearmanr(x, y)[0]

    rho_partial = (ex * ey).sum() / denom
    rho_marginal = spearmanr(x, y)[0]
    return float(rho_partial), float(rho_marginal)


# ════════════════════════════════════════════════════════════
# Investigation A: λ_pos-Only Sensitivity Study
# ════════════════════════════════════════════════════════════

def run_seed_inv_a(i):
    """Run one seed for Investigation A.

    Compares full-λ trimming against λ_pos-only trimming on the same data.
    Returns result dict.
    """
    t0 = time.time()
    seed_conv = 100 * i + 5
    seed_sig  = 100 * i + 11

    # Generate data at baseline f = 0.25
    conv = endcap_sim.endcap_conversions(n=1_500_000, seed=seed_conv, config='E2')
    sig  = endcap_sim.endcap_signal(M_ALP, n=300_000, seed=seed_sig, config='E2')

    conv_s, _ = endcap_sim.subsample(conv, N_CONV_CAP)
    sig_s,  _ = endcap_sim.subsample(sig,  N_SIG_CAP)

    # Δχ²_3D
    dchi2_c, _ = endcap_sim.compute_dchi2_endcap(conv_s)
    dchi2_s, _ = endcap_sim.compute_dchi2_endcap(sig_s)

    # Full λ (17-band tag)
    lam_c = mtag_v24.lam(conv_s['zm'], conv_s['sz'], dchi2_c)
    lam_s = mtag_v24.lam(sig_s['zm'], sig_s['sz'], dchi2_s)

    # λ_pos (position-only)
    lam_pos_c = compute_lam_pos(conv_s['zm'], conv_s['sz'])
    lam_pos_s = compute_lam_pos(sig_s['zm'], sig_s['sz'])

    n_base = int(conv_s['base'].sum())
    base_idx = np.where(conv_s['base'])[0]

    # ── Full-λ trimming ──
    mask_full, n_rem_full, removed_full, lower_full, upper_full = apply_trim(lam_c, conv_s['base'])

    # ── λ_pos-only trimming ──
    mask_pos, n_rem_pos, removed_pos, lower_pos, upper_pos = apply_trim(lam_pos_c, conv_s['base'])

    # ── Near-band classification ──
    near_all = classify_z(conv_s['zm'][base_idx])
    dchi2z_all = compute_dchi2_z(conv_s['zm'][base_idx], conv_s['sz'][base_idx])

    # ── A1: Δχ²_z enrichment for λ_pos-removed (D1 replication) ──
    near_rem_pos = classify_z(conv_s['zm'][removed_pos])
    dchi2z_rem_pos = compute_dchi2_z(conv_s['zm'][removed_pos], conv_s['sz'][removed_pos])
    dchi2z_rem_pos_near = dchi2z_rem_pos[near_rem_pos]

    surv_mask_pos = surviving_mask_in_base(base_idx, removed_pos)
    surv_near_pos = near_all & surv_mask_pos
    dchi2z_surv_pos_near = dchi2z_all[surv_near_pos]

    mean_rem_pos = float(dchi2z_rem_pos_near.mean()) if len(dchi2z_rem_pos_near) > 0 else np.nan
    mean_surv_pos = float(dchi2z_surv_pos_near.mean()) if len(dchi2z_surv_pos_near) > 0 else np.nan
    if np.isnan(mean_rem_pos) or np.isnan(mean_surv_pos) or mean_surv_pos == 0:
        a1_ratio = np.nan
    else:
        a1_ratio = mean_rem_pos / mean_surv_pos

    # ── A2: Near-band background survival ratio ──
    # N_near_surv(λ_pos) / N_near_surv(full)
    surv_mask_full = surviving_mask_in_base(base_idx, removed_full)
    n_near_surv_pos  = int(surv_near_pos.sum())
    n_near_surv_full = int((near_all & surv_mask_full).sum())
    if n_near_surv_full > 0:
        a2_ratio = float(n_near_surv_pos / n_near_surv_full)
    else:
        a2_ratio = np.nan

    # ── A3: Upper-limit proxy degradation ──
    # Construct trimmed samples for scan_with_window
    # For full-λ trimming: mask out removed events from base
    conv_trimmed_full = dict(conv_s)
    base_full = conv_s['base'].copy()
    base_full[removed_full] = False
    conv_trimmed_full['base'] = base_full

    conv_trimmed_pos = dict(conv_s)
    base_pos = conv_s['base'].copy()
    base_pos[removed_pos] = False
    conv_trimmed_pos['base'] = base_pos

    # Recompute λ on trimmed samples (use same λ for threshold scan)
    scan_full = scan_with_window(sig_s, conv_trimmed_full, lam_s, lam_c)
    scan_pos  = scan_with_window(sig_s, conv_trimmed_pos, lam_pos_s, lam_pos_c)

    ul_full = scan_full['limit']
    ul_pos  = scan_pos['limit']
    if ul_full > 0 and np.isfinite(ul_full):
        a3_ul_ratio = float(ul_pos / ul_full)
    else:
        a3_ul_ratio = np.nan

    # ── A4: Upper-tail overlap (replication of v3.0 D-overlap) ──
    up_pos_set = set(upper_pos.tolist())
    up_full_set = set(upper_full.tolist())
    if len(up_pos_set) > 0:
        a4_overlap = float(len(up_pos_set & up_full_set) / len(up_pos_set))
    else:
        a4_overlap = np.nan

    # ── A5: Spearman ρ(|λ_pos|, Δχ²_z) for near-band base events ──
    lam_pos_base = np.abs(lam_pos_c[base_idx])
    if near_all.sum() > 2:
        a5_rho, a5_pval = spearmanr(lam_pos_base[near_all], dchi2z_all[near_all])
    else:
        a5_rho, a5_pval = np.nan, np.nan

    dt = time.time() - t0

    return dict(
        seed_i            = i,
        time_s            = round(dt, 1),
        n_base_conv       = n_base,
        n_rem_per_tail    = int(n_rem_full),
        # A1: Δχ²_z enrichment for λ_pos-removed
        a1_mean_rem_pos   = round(mean_rem_pos, 4) if not np.isnan(mean_rem_pos) else None,
        a1_mean_surv_pos  = round(mean_surv_pos, 4) if not np.isnan(mean_surv_pos) else None,
        a1_ratio          = round(a1_ratio, 4) if not np.isnan(a1_ratio) else None,
        # A2: Near-band survival ratio
        a2_n_near_surv_pos  = n_near_surv_pos,
        a2_n_near_surv_full = n_near_surv_full,
        a2_ratio          = round(a2_ratio, 4) if not np.isnan(a2_ratio) else None,
        # A3: Upper-limit proxy
        a3_ul_full        = round(ul_full, 6) if np.isfinite(ul_full) else None,
        a3_ul_pos         = round(ul_pos, 6) if np.isfinite(ul_pos) else None,
        a3_ul_ratio       = round(a3_ul_ratio, 4) if not np.isnan(a3_ul_ratio) else None,
        # A3 diagnostics: best-cut B, S, tag threshold, mass window
        # (np.inf mass upper edge → None for JSON compatibility)
        a3_B_full         = round(scan_full['B'], 4),
        a3_S_full         = round(scan_full['S'], 4),
        a3_t_full         = scan_full['t'],
        a3_mlo_full       = scan_full['m_lo'],
        a3_mhi_full       = scan_full['m_hi'] if scan_full['m_hi'] is not None and np.isfinite(scan_full['m_hi']) else None,
        a3_B_pos          = round(scan_pos['B'], 4),
        a3_S_pos          = round(scan_pos['S'], 4),
        a3_t_pos          = scan_pos['t'],
        a3_mlo_pos        = scan_pos['m_lo'],
        a3_mhi_pos        = scan_pos['m_hi'] if scan_pos['m_hi'] is not None and np.isfinite(scan_pos['m_hi']) else None,
        # A4: Overlap
        a4_overlap        = round(a4_overlap, 4) if not np.isnan(a4_overlap) else None,
        # A5: Correlation
        a5_rho            = round(float(a5_rho), 4) if not np.isnan(a5_rho) else None,
        a5_pval           = float(a5_pval) if not np.isnan(a5_pval) else None,
    )


# ════════════════════════════════════════════════════════════
# Investigation B: C2 Material-Budget Dependence
# ════════════════════════════════════════════════════════════

def run_seed_inv_b(i, f_mat):
    """Run one seed for Investigation B at a given material scale factor.

    Computes per-band removal rates and C2 = ρ(removal_rate, HW).
    At baseline f=0.25, also computes partial correlation controlling for c_i.
    Returns result dict.
    """
    t0 = time.time()
    seed_conv = 100 * i + 5
    seed_sig  = 100 * i + 11

    # Set material scale for this run
    set_f_mat(f_mat)

    # Generate data
    conv = endcap_sim.endcap_conversions(n=1_500_000, seed=seed_conv, config='E2')
    sig  = endcap_sim.endcap_signal(M_ALP, n=300_000, seed=seed_sig, config='E2')

    conv_s, _ = endcap_sim.subsample(conv, N_CONV_CAP)
    sig_s,  _ = endcap_sim.subsample(sig,  N_SIG_CAP)

    # Δχ²_3D
    dchi2_c, _ = endcap_sim.compute_dchi2_endcap(conv_s)

    # Full λ (17-band tag — tag formula is f-independent)
    lam_c = mtag_v24.lam(conv_s['zm'], conv_s['sz'], dchi2_c)

    base_idx = np.where(conv_s['base'])[0]

    # Trimming (full λ)
    mask, n_rem, removed, lower, upper = apply_trim(lam_c, conv_s['base'])

    # Near-band classification
    near_all = classify_z(conv_s['zm'][base_idx])
    near_rem = classify_z(conv_s['zm'][removed])

    # Per-band removal rates (same method as v3.0 Investigation C)
    band_idx_all = nearest_band_idx(conv_s['zm'][base_idx])
    band_idx_rem = nearest_band_idx(conv_s['zm'][removed])

    per_band_rates = []
    for b in range(17):
        n_near_b = int(((band_idx_all == b) & near_all).sum())
        n_rem_b  = int(((band_idx_rem == b) & near_rem).sum())
        if n_near_b > 0:
            per_band_rates.append(float(n_rem_b / n_near_b))
        else:
            per_band_rates.append(np.nan)

    # C2: Spearman ρ(removal_rate, band_HW)
    eval_mask = [not np.isnan(r) for r in per_band_rates]
    eval_rates = np.array([r for r, m in zip(per_band_rates, eval_mask) if m])
    eval_hw = BAND_HW[eval_mask]
    eval_ci = C_I[eval_mask]

    if len(eval_rates) > 2:
        c2_rho, c2_pval = spearmanr(eval_rates, eval_hw)
    else:
        c2_rho, c2_pval = np.nan, np.nan

    # Partial correlation ρ(removal_rate, HW | c_i) — only at baseline f
    if abs(f_mat - F_MAT_BASE) < 1e-6 and len(eval_rates) > 3:
        rho_partial, rho_marginal = partial_spearman(eval_rates, eval_hw, eval_ci)
    else:
        rho_partial, rho_marginal = np.nan, np.nan

    dt = time.time() - t0

    return dict(
        seed_i          = i,
        f_mat           = f_mat,
        time_s          = round(dt, 1),
        per_band_rates  = [round(r, 6) if not np.isnan(r) else None for r in per_band_rates],
        c2_rho          = round(c2_rho, 4) if not np.isnan(c2_rho) else None,
        c2_pval         = float(c2_pval) if not np.isnan(c2_pval) else None,
        rho_partial     = round(rho_partial, 4) if not np.isnan(rho_partial) else None,
        rho_marginal    = round(rho_marginal, 4) if not np.isnan(rho_marginal) else None,
    )


# ════════════════════════════════════════════════════════════
# Prediction evaluation
# ════════════════════════════════════════════════════════════

def evaluate_predictions(inv_a_results, inv_b_results_by_f):
    """Evaluate 9 preregistered predictions.  Returns list of dicts."""

    def safe_arr(results, key):
        vals = [r[key] for r in results if r.get(key) is not None]
        return np.array(vals) if vals else np.array([])

    # ── Investigation A ──

    # A1: Δχ²_z enrichment for λ_pos-removed > 2.0
    a1_arr = safe_arr(inv_a_results, 'a1_ratio')
    a1_mean = float(a1_arr.mean()) if len(a1_arr) > 0 else np.nan
    n_a1_na = sum(1 for r in inv_a_results if r['a1_ratio'] is None)

    # A2: Near-band survival ratio > 1.0
    a2_arr = safe_arr(inv_a_results, 'a2_ratio')
    a2_mean = float(a2_arr.mean()) if len(a2_arr) > 0 else np.nan

    # A3: Upper-limit proxy ratio < 2.0
    a3_arr = safe_arr(inv_a_results, 'a3_ul_ratio')
    a3_mean = float(a3_arr.mean()) if len(a3_arr) > 0 else np.nan

    # A4: Upper-tail overlap < 10%
    a4_arr = safe_arr(inv_a_results, 'a4_overlap')
    a4_mean = float(a4_arr.mean()) if len(a4_arr) > 0 else np.nan

    # A5: Spearman ρ(|λ_pos|, Δχ²_z) > 0.15
    a5_arr = safe_arr(inv_a_results, 'a5_rho')
    a5_mean = float(a5_arr.mean()) if len(a5_arr) > 0 else np.nan

    # ── Investigation B ──

    # B1: |ρ_partial| < |ρ_marginal| at f=0.25
    b_base = inv_b_results_by_f.get(0.25, [])
    rp_arr = safe_arr(b_base, 'rho_partial')
    rm_arr = safe_arr(b_base, 'rho_marginal')
    rp_mean = float(rp_arr.mean()) if len(rp_arr) > 0 else np.nan
    rm_mean = float(rm_arr.mean()) if len(rm_arr) > 0 else np.nan

    # C2 at each f value
    c2_by_f = {}
    for f_val in F_SCAN:
        c2_arr_f = safe_arr(inv_b_results_by_f.get(f_val, []), 'c2_rho')
        c2_by_f[f_val] = float(c2_arr_f.mean()) if len(c2_arr_f) > 0 else np.nan

    # B2: C2(f=0.10) > 0
    c2_010 = c2_by_f.get(0.10, np.nan)

    # B3: C2(f=1.00) < C2(f=0.25)
    c2_025 = c2_by_f.get(0.25, np.nan)
    c2_100 = c2_by_f.get(1.00, np.nan)

    # B4: Monotonic trend
    c2_050 = c2_by_f.get(0.50, np.nan)
    c2_vals = [c2_by_f.get(f, np.nan) for f in F_SCAN]
    all_f_available = all(not np.isnan(v) for v in c2_vals)
    monotonic = all_f_available and all(c2_vals[i] >= c2_vals[i+1]
                                         for i in range(len(c2_vals)-1))

    preds = [
        dict(id='A1', desc='λ_pos-removed have elevated Δχ²_z (D1 replication)',
             criterion='mean ratio > 2.0', tier='Core',
             value=round(a1_mean, 4) if not np.isnan(a1_mean) else None,
             detail=f'Mean ratio = {a1_mean:.4f} (N/A: {n_a1_na} seeds)' if not np.isnan(a1_mean) else 'Not evaluable',
             std=round(float(a1_arr.std()), 4) if len(a1_arr) > 0 else None,
             result='CONFIRMED' if not np.isnan(a1_mean) and a1_mean > 2.0 else
                    ('NOT EVALUABLE' if np.isnan(a1_mean) else 'REFUTED')),

        dict(id='A2', desc='λ_pos near-band survival ratio (descriptive)',
             criterion='R_B reported', tier='Diagnostic',
             value=round(a2_mean, 4) if not np.isnan(a2_mean) else None,
             detail=f'Mean R_B = {a2_mean:.4f}' if not np.isnan(a2_mean) else 'Not evaluable',
             std=round(float(a2_arr.std()), 4) if len(a2_arr) > 0 else None,
             result='REPORTED' if not np.isnan(a2_mean) else 'NOT EVALUABLE'),

        dict(id='A3', desc='λ_pos upper-limit proxy degradation bounded',
             criterion='UL ratio < 2.0', tier='Core',
             value=round(a3_mean, 4) if not np.isnan(a3_mean) else None,
             detail=f'Mean UL ratio = {a3_mean:.4f}' if not np.isnan(a3_mean) else 'Not evaluable',
             std=round(float(a3_arr.std()), 4) if len(a3_arr) > 0 else None,
             result='CONFIRMED' if not np.isnan(a3_mean) and a3_mean < 2.0 else
                    ('NOT EVALUABLE' if np.isnan(a3_mean) else 'REFUTED')),

        dict(id='A4', desc='Upper-tail removal sets differ (low overlap)',
             criterion='overlap < 10%', tier='Secondary',
             value=round(a4_mean * 100, 2) if not np.isnan(a4_mean) else None,
             detail=f'Mean overlap = {a4_mean*100:.2f}%' if not np.isnan(a4_mean) else 'Not evaluable',
             std=round(float(a4_arr.std() * 100), 2) if len(a4_arr) > 0 else None,
             result='CONFIRMED' if not np.isnan(a4_mean) and a4_mean < 0.10 else
                    ('NOT EVALUABLE' if np.isnan(a4_mean) else 'REFUTED')),

        dict(id='A5', desc='|λ_pos| correlates positively with Δχ²_z',
             criterion='Spearman ρ > 0.15', tier='Diagnostic',
             value=round(a5_mean, 4) if not np.isnan(a5_mean) else None,
             detail=f'Mean ρ = {a5_mean:.4f}' if not np.isnan(a5_mean) else 'Not evaluable',
             std=round(float(a5_arr.std()), 4) if len(a5_arr) > 0 else None,
             result='CONFIRMED' if not np.isnan(a5_mean) and a5_mean > 0.15 else
                    ('NOT EVALUABLE' if np.isnan(a5_mean) else 'REFUTED')),

        dict(id='B1', desc='Partial ρ(rate, HW | c_i) weaker than marginal at f = 0.25',
             criterion='|ρ_partial| < |ρ_marginal|', tier='Core',
             value=round(rp_mean, 4) if not np.isnan(rp_mean) else None,
             detail=f'ρ_partial = {rp_mean:.4f}, ρ_marginal = {rm_mean:.4f}' if not np.isnan(rp_mean) else 'Not evaluable',
             std=round(float(rp_arr.std()), 4) if len(rp_arr) > 0 else None,
             result='CONFIRMED' if not np.isnan(rp_mean) and not np.isnan(rm_mean) and
                    abs(rp_mean) < abs(rm_mean) else
                    ('NOT EVALUABLE' if np.isnan(rp_mean) else 'REFUTED')),

        dict(id='B2', desc='C2 remains positive at f = 0.10',
             criterion='ρ(rate, HW) > 0', tier='Secondary',
             value=round(c2_010, 4) if not np.isnan(c2_010) else None,
             detail=f'Mean C2(f=0.10) = {c2_010:.4f}' if not np.isnan(c2_010) else 'Not evaluable',
             result='CONFIRMED' if not np.isnan(c2_010) and c2_010 > 0 else
                    ('NOT EVALUABLE' if np.isnan(c2_010) else 'REFUTED')),

        dict(id='B3', desc='C2 weakens at high material: C2(f = 1.00) < C2(f = 0.25)',
             criterion='C2(1.00) < C2(0.25)', tier='Core',
             value=round(c2_100, 4) if not np.isnan(c2_100) else None,
             detail=f'C2(f=1.00) = {c2_100:.4f} vs C2(f=0.25) = {c2_025:.4f}'
                     if not np.isnan(c2_100) and not np.isnan(c2_025) else 'Not evaluable',
             result='CONFIRMED' if not np.isnan(c2_100) and not np.isnan(c2_025) and
                    c2_100 < c2_025 else
                    ('NOT EVALUABLE' if np.isnan(c2_100) or np.isnan(c2_025) else 'REFUTED')),

        dict(id='B4', desc='C2 decreases monotonically across f scan',
             criterion='C2(0.10) ≥ C2(0.25) ≥ C2(0.50) ≥ C2(1.00)', tier='Diagnostic',
             value=', '.join([f'{c2_by_f.get(f, np.nan):.4f}' for f in F_SCAN]),
             detail=f'C2: {" → ".join([f"f={f}: {c2_by_f.get(f, np.nan):.4f}" for f in F_SCAN])}',
             result='CONFIRMED' if monotonic else ('NOT EVALUABLE' if not all_f_available else 'REFUTED')),
    ]

    return preds, c2_by_f


# ════════════════════════════════════════════════════════════
# CSV export
# ════════════════════════════════════════════════════════════

def save_csv(inv_a_results, inv_b_results_by_f, predictions, dir_path):
    """Save per-seed raw statistics and prediction scorecard as CSV."""

    # 1. Investigation A per-seed
    csv_a_path = os.path.join(dir_path, 'v31_prereg_inv_a_per_seed.csv')
    fields_a = [
        'seed_i', 'n_base_conv', 'n_rem_per_tail',
        'a1_mean_rem_pos', 'a1_mean_surv_pos', 'a1_ratio',
        'a2_n_near_surv_pos', 'a2_n_near_surv_full', 'a2_ratio',
        'a3_ul_full', 'a3_ul_pos', 'a3_ul_ratio',
        'a3_B_full', 'a3_S_full', 'a3_t_full', 'a3_mlo_full', 'a3_mhi_full',
        'a3_B_pos', 'a3_S_pos', 'a3_t_pos', 'a3_mlo_pos', 'a3_mhi_pos',
        'a4_overlap', 'a5_rho', 'a5_pval', 'time_s',
    ]
    with open(csv_a_path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields_a, extrasaction='ignore')
        w.writeheader()
        for r in inv_a_results:
            w.writerow({k: r.get(k, '') for k in fields_a})
    print(f"  Saved: {csv_a_path}")

    # 2. Investigation B per-seed per-f
    csv_b_path = os.path.join(dir_path, 'v31_prereg_inv_b_per_seed.csv')
    fields_b = ['seed_i', 'f_mat', 'c2_rho', 'c2_pval', 'rho_partial', 'rho_marginal', 'time_s']
    with open(csv_b_path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields_b, extrasaction='ignore')
        w.writeheader()
        for f_val in F_SCAN:
            for r in inv_b_results_by_f.get(f_val, []):
                w.writerow({k: r.get(k, '') for k in fields_b})
    print(f"  Saved: {csv_b_path}")

    # 3. Prediction scorecard
    sc_path = os.path.join(dir_path, 'v31_prereg_prediction_scorecard.csv')
    with open(sc_path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['ID', 'Description', 'Criterion', 'Tier', 'Value', 'Std', 'Detail', 'Result'])
        for p in predictions:
            w.writerow([p['id'], p['desc'], p['criterion'], p['tier'],
                        p.get('value', ''), p.get('std', ''), p['detail'], p['result']])
    print(f"  Saved: {sc_path}")


# ════════════════════════════════════════════════════════════
# Main
# ════════════════════════════════════════════════════════════

def main():
    print("=" * 70)
    print("v3.1 Pre-Registration: λ_pos-Only Sensitivity & C2 Material-Budget")
    print(f"Config: E3 baseline (f = {F_MAT_BASE}), m = 17 MeV, 17-band geometry")
    print(f"d_band = {D_BAND} mm (half minimum inter-band gap)")
    print(f"Seeds: {SEEDS[0]}–{SEEDS[-1]} (50 seeds)")
    print(f"Investigation A: λ_pos-only vs full-λ trimming comparison")
    print(f"Investigation B: C2 material-budget dependence, f-scan {F_SCAN}")
    print("=" * 70)

    # ══════════════════════════════════════════
    # Investigation A: λ_pos-Only Sensitivity
    # ══════════════════════════════════════════
    print("\n▶ Investigation A: λ_pos-Only Sensitivity Study (50 seeds)")
    set_f_mat(F_MAT_BASE)  # ensure baseline

    inv_a_results = []
    t_a = time.time()

    for idx, i in enumerate(SEEDS):
        r = run_seed_inv_a(i)
        inv_a_results.append(r)
        a1_str = f"A1={r['a1_ratio']:.2f}" if r['a1_ratio'] is not None else "A1=N/A"
        a2_str = f"A2={r['a2_ratio']:.3f}" if r['a2_ratio'] is not None else "A2=N/A"
        a3_str = f"A3={r['a3_ul_ratio']:.3f}" if r['a3_ul_ratio'] is not None else "A3=N/A"
        print(f"  [{idx+1:2d}/50] seed {i}: {a1_str}  {a2_str}  {a3_str}  ({r['time_s']:.1f}s)")

    dt_a = time.time() - t_a
    print(f"  → Investigation A done in {dt_a:.0f}s")

    # ══════════════════════════════════════════
    # Investigation B: C2 Material-Budget Dependence
    # ══════════════════════════════════════════
    print(f"\n▶ Investigation B: C2 Material-Budget Dependence (f-scan × 50 seeds)")

    inv_b_results_by_f = {}

    for f_val in F_SCAN:
        print(f"\n  ── f = {f_val:.2f} ──")
        set_f_mat(f_val)
        results_f = []
        t_f = time.time()

        for idx, i in enumerate(SEEDS):
            r = run_seed_inv_b(i, f_val)
            results_f.append(r)
            c2_str = f"C2={r['c2_rho']:.3f}" if r['c2_rho'] is not None else "C2=N/A"
            rp_str = f"ρ_p={r['rho_partial']:.3f}" if r['rho_partial'] is not None else ""
            print(f"    [{idx+1:2d}/50] seed {i}: {c2_str}  {rp_str}  ({r['time_s']:.1f}s)")

        inv_b_results_by_f[f_val] = results_f
        dt_f = time.time() - t_f
        c2_arr = [r['c2_rho'] for r in results_f if r['c2_rho'] is not None]
        c2_mean = np.mean(c2_arr) if c2_arr else np.nan
        print(f"  → f={f_val:.2f} done in {dt_f:.0f}s, mean C2 = {c2_mean:.4f}")

    # Reset to baseline
    set_f_mat(F_MAT_BASE)

    # ── Evaluate predictions ──
    print("\n▶ Evaluating 9 predictions...")
    predictions, c2_by_f = evaluate_predictions(inv_a_results, inv_b_results_by_f)

    for p in predictions:
        status = '✓' if p['result'] == 'CONFIRMED' else ('?' if p['result'] in ('NOT EVALUABLE', 'REPORTED') else '✗')
        print(f"  {status} {p['id']} ({p['tier']}): {p['result']}  —  {p['detail']}")

    core = [p for p in predictions if p['tier'] == 'Core']
    n_core = sum(1 for p in core if p['result'] == 'CONFIRMED')
    print(f"\n  Core predictions: {n_core}/{len(core)} CONFIRMED")

    # ── Save JSON ──
    out = dict(
        config = dict(
            m_alp_GeV=M_ALP, f_mat_base=F_MAT_BASE, f_scan=F_SCAN,
            eta_ref=2.0, n_bands=17, d_band_mm=D_BAND, k_trim=K_TRIM,
            n_seeds=len(SEEDS), seed_range=[SEEDS[0], SEEDS[-1]],
            prereg_doi='10.5281/zenodo.24614000',
            predecessor_doi='10.5281/zenodo.24581149',
        ),
        inv_a_results = inv_a_results,
        inv_b_results_by_f = {str(k): v for k, v in inv_b_results_by_f.items()},
        c2_by_f = {str(k): v for k, v in c2_by_f.items()},
        predictions = predictions,
        summary = dict(
            n_core_confirmed = n_core,
            runtime_inv_a_s = round(dt_a, 1),
        ),
    )

    json_path = os.path.join(_DIR, 'v31_prereg_results.json')
    with open(json_path, 'w') as f:
        json.dump(out, f, indent=2, default=str)
    print(f"\n  Saved: {json_path}")

    # ── Save CSV ──
    print("\n▶ Saving CSV files...")
    save_csv(inv_a_results, inv_b_results_by_f, predictions, _DIR)

    total_time = time.time() - t_a
    print(f"\n{'=' * 70}")
    n_confirmed = sum(1 for p in predictions if p['result'] == 'CONFIRMED')
    print(f"All done in {total_time:.0f}s.  {n_confirmed}/9 predictions evaluated.")
    print(f"Core: {n_core}/{len(core)} CONFIRMED")
    print(f"{'=' * 70}")


if __name__ == '__main__':
    main()
