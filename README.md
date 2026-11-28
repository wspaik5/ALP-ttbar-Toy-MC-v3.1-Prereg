# ALP-ttbar Toy MC v3.1 — Pre-Registration

**λ_pos-Only Sensitivity Study & C2 Material-Budget Dependence**

DOI: [10.5281/zenodo.24614000](https://doi.org/10.5281/zenodo.24614000)
Predecessor: [10.5281/zenodo.24581149](https://doi.org/10.5281/zenodo.24581149) (v3.0 post-registration)
Date: 2026-11-28
Author: W. S. Paik

## Summary

This preregistration specifies two follow-up investigations from v3.0:

**Investigation A — λ_pos-Only Sensitivity Study:** Tests whether trimming
with the position-only tag λ_pos (Δχ²_3D/2 zeroed) retains comparable signal
sensitivity to full-λ trimming. Motivated by v3.0 D1 = 2.16 and 3.6%
upper-tail overlap.

**Investigation B — C2 Material-Budget Dependence:** Examines band
half-width and material coefficient c_i in per-band removal rates, using
partial Spearman correlation and an f-scan across {0.10, 0.25, 0.50, 1.00}.
Addresses the refuted C2 prediction (ρ = +0.779, predicted < 0).

## Predictions

| ID | Description | Criterion | Tier |
|----|-------------|-----------|------|
| A1 | λ_pos-removed elevated Δχ²_z | ratio > 2.0 | Core |
| A2 | λ_pos near-band survival ratio (descriptive) | R_B reported | Diagnostic |
| A3 | Upper-limit proxy degradation bounded | R_UL < 2.0 | Core |
| A4 | Upper-tail overlap low (replication) | overlap < 10% | Secondary |
| A5 | ρ(\|λ_pos\|, Δχ²_z) positive | ρ > 0.15 | Diagnostic |
| B1 | Partial ρ weaker than marginal | \|ρ_partial\| < \|ρ_marginal\| | Core |
| B2 | C2 positive at f = 0.10 | ρ > 0 | Secondary |
| B3 | C2 weakens: C2(1.00) < C2(0.25) | C2(1.00) < C2(0.25) | Core |
| B4 | C2 monotonic decrease across f | C2 non-increasing | Diagnostic |

## Files

| File | Description |
|------|-------------|
| `ALP-ttbar_Toy-MC_v3.1_Pre-Registration_Lambda-pos-Sensitivity-and-C2-Material-Budget_2026-11-28.pdf` | Preregistration report (PDF) |
| `run_v31_prereg.py` | Experiment runner (Investigations A & B) |
| `generate_v31_prereg.py` | PDF generator |
| `frozen/endcap_sim.py` | Frozen simulation module (MD5: 7daa81b2…) |
| `frozen/mtag_v24.py` | Frozen 17-band tag (MD5: 39451a21…) |
| `frozen/mtag_v22.py` | Frozen 9-band tag (MD5: a687701e…) |

## Execution

```bash
# Dependencies
pip install numpy scipy scikit-learn matplotlib reportlab

# Run experiment (50 seeds × 2 investigations, ~5 min)
python run_v31_prereg.py

# Generate PDF report (preregistration only — no results)
python generate_v31_prereg.py
```

Requires `frozen/` directory containing the three frozen modules.

## Configuration

- Baseline: E3 (f = 0.25), η = 2.0, 17-band geometry
- Seeds: i = 50–99 (50 seeds)
- Focus mass: m_a = 17 MeV
- Sample sizes: N_sig ≤ 50,000; N_conv ≤ 100,000
- Trim fraction: k = 1% per tail
- Investigation B f-scan: {0.10, 0.25, 0.50, 1.00}

## Frozen Module MD5 Verification

All three frozen modules are MD5-verified before execution:

```
7daa81b2723a1c13df68ee69b428c2d0  endcap_sim.py
39451a2189d71ec4a9d5990eacb54c6e  mtag_v24.py
a687701efe4476a999e27b32341c8c39  mtag_v22.py
```

## PDF SHA-256

```
87eda4c790eec2c2e6add7af0850e4d213fc05ce457075451c85971c5dbd52ba  ALP-ttbar_Toy-MC_v3.1_Pre-Registration_Lambda-pos-Sensitivity-and-C2-Material-Budget_2026-11-28.pdf
```

## DOI Chain

| Version | DOI |
|---------|-----|
| **v3.1 prereg** | **10.5281/zenodo.24614000** |
| v3.0 post-reg | 10.5281/zenodo.24581149 |
| v3.0 prereg | 10.5281/zenodo.24554495 |
| v2.9 post-reg | 10.5281/zenodo.24527398 |
| v2.9 prereg | 10.5281/zenodo.24466187 |
| v2.8 post-reg | 10.5281/zenodo.24437855 |
| v2.8 prereg | 10.5281/zenodo.24414960 |
| v2.7 post-reg | 10.5281/zenodo.24408990 |
| v2.7 prereg | 10.5281/zenodo.24388228 |
| v2.6 post-reg | 10.5281/zenodo.24373115 |
| v2.6 prereg | 10.5281/zenodo.24361872 |
| v2.5 results | 10.5281/zenodo.24341050 |
| v2.5 prereg | 10.5281/zenodo.24329044 |
| v2.4 results | 10.5281/zenodo.24302619 |
| v2.4 prereg | 10.5281/zenodo.24296796 |
| v2.3 results | 10.5281/zenodo.24273586 |
| v2.3 prereg | 10.5281/zenodo.24244893 |
| v2.2 results | 10.5281/zenodo.24238224 |
| v2.2 prereg | 10.5281/zenodo.24189990 |
| v2.1 results | 10.5281/zenodo.24136462 |
| v2.1 prereg | 10.5281/zenodo.24063091 |
| v2.0 | 10.5281/zenodo.24056097 |
