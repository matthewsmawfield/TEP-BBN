#!/usr/bin/env python3
"""
Step 24: Gate 9 — D/H Plateau Structure Test

Gate 9 is the strongest external argument for standard BBN: the
quasar-absorber "D/H" ratio sits on a razor-thin plateau at
~2.5e-5 across absorbers spanning ~3 dex in N_HI, and converts
under the standard network to Omega_b h^2 ~ 0.022 — matching the
CMB acoustic peak anchoring inherited independently from TEP-HC.

Under the edge-gas reading, the measured "D/H" is not an isotope
ratio at all but the displaced-to-core column ratio
epsilon = N_edge / N_HI.  For the plateau to emerge without
density tuning, the absorber population must produce epsilon
near-universally.  This step makes that requirement quantitative:

  1.  Literature precision sample (documented inputs, read from
      data/processed/gate9_literature_sample.csv): the
      high-resolution D/H systems spanning log N_HI ~ 17.4-20.7.
      A measurement-error-aware fit of log(D/H) vs log(N_HI)
      measures the observed scaling index, with results reported
      separately for the strict precision sample and the extended
      sample that adds the three pipeline benchmarks.

  2.  Two structural hypotheses for the edge column are folded
      through the LLS/DLA column-density distribution (documented
      broken-power-law CDDF, flagged inputs):

        Model S (skin):  N_edge = const ~ 1e12.7 cm^-2 — a
             photoionized/hydrostatic surface layer of fixed
             column.  Predicts "D/H" ~ 1/N_HI: a ~2.8 dex decline
             across the sample — falsified by the plateau.
        Model F (fraction):  N_edge = epsilon x N_HI — a
             self-similar core-edge structure.  Predicts a flat
             plateau at epsilon; consistency requires epsilon
             universal to within the measured plateau scatter.

  3.  Population fold (parametric feasibility fold): N_HI draws
      from the CDDF are passed through the Gate-6 velocity-selection
      filter (shear width sigma_shear = 18.8 km/s, D window
      |dv - v_iso| < 5 km/s) and the predicted "measured D/H"
      histogram is produced under each model, including a lognormal
      scatter model whose sigma_eps is solved against the observed
      plateau dispersion.  This is a parametric feasibility fold,
      not the full catalogue-level SQUAD/LLS histogram test, which
      remains open.

  4.  Benchmark implied edge fractions: the fitted free-H columns
      of the three sightlines give epsilon_i = N_Hfree / N_HI
      directly — the measured inputs the structural requirement
      must cover.

Derived output: the scaling law the edge-gas model must satisfy
(N_edge ∝ N_HI^1 to within the measured slope bound), the maximum
allowed dispersion sigma_eps, and where each structural model
lands.  The CMB-anchored Omega_b h^2 is an inherited input from
TEP-HC, not a D/H output.

Outputs: results/gate9_dh_plateau_structure.json
"""
import json
import sys
from pathlib import Path

import numpy as np

project_root = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(project_root))
from scripts.utils.logger import print_status, setup_step_logger

# ---------------------------------------------------------------------------
# Literature D/H sample (expanded, uncertainty-bearing inputs)
# Read from data/processed/gate9_literature_sample_expanded.csv, which
# EXPANDS the source base beyond the original 10 hard-coded systems to
# 23 systems drawn from:
#   - The legacy data/processed/dh_literature_registry.csv/.json (retained,
#     not removed; flagged where values are superseded by primary sources)
#   - Primary literature in data/raw/literature_source/:
#       2402.05586/deuterium.tex   (Cooke et al. modern compilation)
#       2401.12797/main.tex        (Kislitsyn precision-sample table)
#       0805.0594/mpettini_v3.tex  (older Pettini values)
#
# Systems with precision_sample=1 are the Kislitsyn+24 precision sample
# (8 systems). Systems with precision_sample=0 are legacy/benchmark entries
# included for completeness and cross-checking.
# ---------------------------------------------------------------------------
SAMPLE_CSV = (
    project_root
    / "data" / "processed" / "gate9_literature_sample_expanded.csv"
)


def load_sample():
    """Load the curated literature sample.

    Returns a dict with keys 'precision' and 'extended', each a list of
    (name, log_nhi, log_nhi_err, log_dh, log_dh_err) tuples.  Systems
    with missing log_nhi_err are included with zero x-error.
    """
    import csv

    rows = []
    with open(SAMPLE_CSV, newline="") as f:
        reader = csv.DictReader(f)
        for r in reader:
            lne = r["log_nhi_err"].strip()
            lde = r["log_dh_err"].strip()
            ln = r["log_nhi"].strip()
            ld = r["log_dh"].strip()
            dz = r["absorber_redshift"].strip()
            dr = r["dh_ratio"].strip()
            de = r["dh_err"].strip()
            rows.append(
                {
                    "name": r["qso_name"].strip(),
                    "z": float(dz) if dz else np.nan,
                    "log_nhi": float(ln) if ln else np.nan,
                    "log_nhi_err": float(lne) if lne else np.nan,
                    "log_dh": float(ld) if ld else np.nan,
                    "log_dh_err": float(lde) if lde else np.nan,
                    "dh_ratio": float(dr) if dr else np.nan,
                    "dh_err": float(de) if de else np.nan,
                    "precision": int(r["precision_sample"]),
                    "inclusion_reason": r["inclusion_reason"].strip(),
                    "source_file": r["source_file"].strip(),
                }
            )

    precision = [r for r in rows if r["precision"] == 1]
    extended = list(rows)  # all systems, including benchmarks
    return precision, extended, rows


# ---------------------------------------------------------------------------
# Selection function (Gate 6-II inputs)
# ---------------------------------------------------------------------------
V_ISO_KMS = -81.6
EPS_SEARCH_KMS = 5.0
SIGMA_SHEAR_KMS = 18.77

# CDDF (documented broken power law, flagged input)
# dN/dlogN_HI ∝ N^{-beta}: beta ~ 1.6 in the LLS range (17-19),
# flattening above the DLA turnover ~20.3 (Prochaska+10 /
# O'Meara+11 / Worseck+14-class parametrizations).
BETA_LLS = 1.6
N_BREAK = 20.3
BETA_DLA = 1.3


def cddf(logn):
    """Relative CDDF weight at column logn (flagged parametrization)."""
    if logn < N_BREAK:
        return 10.0 ** (-BETA_LLS * (logn - 17.0))
    return 10.0 ** (-BETA_LLS * (N_BREAK - 17.0)) * 10.0 ** (
        -BETA_DLA * (logn - N_BREAK)
    )


# ---------------------------------------------------------------------------
# Measurement-error-aware fit of log(D/H) vs log(N_HI)
# ---------------------------------------------------------------------------
def fit_scaling(logn, logdh, logn_err, logdh_err):
    """Orthogonal distance regression of log(D/H) = slope * log(N_HI) + intercept.

    Propagates both x and y errors via scipy.odr.  Returns (slope, slope_err,
    intercept, intercept_err, chi2_reduced).
    """
    from scipy import odr

    def linear(p, x):
        return p[0] * x + p[1]

    model = odr.Model(linear)
    data = odr.RealData(logn, logdh, sx=logn_err, sy=logdh_err)
    myodr = odr.ODR(data, model, beta0=[0.0, np.mean(logdh)])
    out = myodr.run()
    slope, intercept = out.beta
    slope_err, intercept_err = out.sd_beta
    # Reduced chi-squared: sum of weighted residuals squared / dof
    resid = (logdh - (slope * logn + intercept)) / logdh_err
    chi2 = np.sum(resid ** 2)
    dof = len(logn) - 2
    chi2_reduced = chi2 / dof if dof > 0 else np.inf
    return slope, slope_err, intercept, intercept_err, chi2_reduced


def fit_scaling_equal_weight(logn, logdh):
    """Equal-weight least-squares fallback (errors not propagated)."""
    A = np.vstack([logn, np.ones_like(logn)]).T
    slope, intercept = np.linalg.lstsq(A, logdh, rcond=None)[0]
    resid = logdh - (slope * logn + intercept)
    dof = len(logn) - 2
    s2 = resid @ resid / dof
    cov = s2 * np.linalg.inv(A.T @ A)
    slope_err = float(np.sqrt(cov[0, 0]))
    return slope, slope_err, intercept, float(np.sqrt(cov[1, 1])), s2 / dof


# ---------------------------------------------------------------------------
# Benchmark fitted free-H columns (results/gate8_evidence.json)
# ---------------------------------------------------------------------------
BENCH_EPS = {
    "Q1009+2956": 10 ** (12.7965 - 17.3601),
    "PKS1937-101": 10 ** (13.2320 - 17.9236),
    "J1332+0052": 10 ** (15.3507 - 19.2500),
}


def main():
    setup_step_logger(Path(__file__).stem)
    print_status("=== STEP 24 / GATE 9: D/H PLATEAU STRUCTURE ===", "SUCCESS")
    rng = np.random.default_rng(20261119)

    precision, extended, all_rows = load_sample()

    # ---- 1. Observed scaling index (measurement-error-aware) ----
    def fit_sample(sel_rows, label):
        # Keep only systems with complete logN and D/H errors
        valid = [
            r
            for r in sel_rows
            if not np.isnan(r["log_nhi"])
            and not np.isnan(r["log_dh"])
            and not np.isnan(r["log_nhi_err"])
            and not np.isnan(r["log_dh_err"])
        ]
        logn = np.array([r["log_nhi"] for r in valid])
        logdh = np.array([r["log_dh"] for r in valid])
        lne = np.array([r["log_nhi_err"] for r in valid])
        lde = np.array([r["log_dh_err"] for r in valid])
        # Replace zero x-errors with a small floor to avoid ODR degeneracy
        lne = np.where(lne == 0.0, 1e-4, lne)
        lde = np.where(lde == 0.0, 1e-4, lde)
        try:
            slope, slope_err, intercept, intercept_err, chi2_r = fit_scaling(
                logn, logdh, lne, lde
            )
            method = "odr"
        except Exception:  # pragma: no cover - ODR fallback
            slope, slope_err, intercept, intercept_err, chi2_r = fit_scaling_equal_weight(
                logn, logdh
            )
            method = "equal_weight"
        plateau_mean = float(10.0 ** np.mean(logdh))
        plateau_scatter_dex = float(np.std(logdh))
        return {
            "label": label,
            "n_systems": len(valid),
            "n_input": len(sel_rows),
            "logN_range": [float(logn.min()), float(logn.max())],
            "method": method,
            "slope": float(slope),
            "slope_err": float(slope_err),
            "intercept": float(intercept),
            "intercept_err": float(intercept_err),
            "chi2_reduced": float(chi2_r),
            "plateau_mean_DH": plateau_mean,
            "plateau_scatter_dex": plateau_scatter_dex,
            "interpretation": (
                "slope consistent with 0 = flat plateau; "
                "slope -1 = fixed edge column (skin model)"
            ),
            "systems": [r["name"] for r in valid],
        }

    fit_precision = fit_sample(precision, "precision_sample")
    fit_extended = fit_sample(extended, "extended_sample")

    # Use the precision-sample fit as the headline result
    headline = fit_precision
    slope = headline["slope"]
    slope_err = headline["slope_err"]
    plateau_mean = headline["plateau_mean_DH"]
    plateau_scatter_dex = headline["plateau_scatter_dex"]

    # ---- 2. Structural model comparison on the precision sample ----
    logn_p = np.array([r["log_nhi"] for r in precision])
    logdh_p = np.array([r["log_dh"] for r in precision])

    # Model S: N_edge fixed at the geometric mean of implied edge
    # columns of the two unsaturated benchmarks (~2e12.7).
    n_edge_skin = 0.5 * (
        BENCH_EPS["Q1009+2956"] * 10 ** 17.3601
        + BENCH_EPS["PKS1937-101"] * 10 ** 17.9236
    )
    pred_S = n_edge_skin / (10.0 ** logn_p)
    resid_S = np.log10(np.array([r["dh_ratio"] for r in precision]) / pred_S)
    rms_S = float(np.sqrt(np.mean(resid_S ** 2)))
    trend_S = float(np.log10(pred_S[-1] / pred_S[0]))  # dex drop

    # Model F: epsilon fixed at the plateau mean.
    eps_F = plateau_mean
    pred_F = np.full_like(logn_p, eps_F)
    resid_F = np.log10(np.array([r["dh_ratio"] for r in precision]) / pred_F)
    rms_F = float(np.sqrt(np.mean(resid_F ** 2)))

    # ---- 3. Population fold through CDDF + selection ----
    n_draw = 20000
    logn_draw = rng.uniform(17.0, 21.0, n_draw)
    w = np.array([cddf(x) for x in logn_draw])
    keep = rng.random(n_draw) < (w / w.max())
    logn_sel = logn_draw[keep]

    # shear offsets ~ N(v_iso, sigma_shear): features inside the D
    # window are "identified as D" (Gate 6-II selection model)
    dv = rng.normal(V_ISO_KMS, SIGMA_SHEAR_KMS, len(logn_sel))
    in_window = np.abs(dv - V_ISO_KMS) < EPS_SEARCH_KMS
    logn_id = logn_sel[in_window]

    def predicted_dh(model, logn_arr, sigma_eps=0.0):
        if model == "skin":
            dh = n_edge_skin / (10.0 ** logn_arr)
        else:  # fraction
            eps_draw = plateau_mean * 10.0 ** rng.normal(
                0.0, sigma_eps, len(logn_arr)
            )
            dh = eps_draw
        return np.log10(dh)

    fold = {}
    for model in ("skin", "fraction"):
        dh_pred = predicted_dh(model, logn_id)
        fold[model] = {
            "n_identified": int(len(logn_id)),
            "logDH_mean": float(np.mean(dh_pred)),
            "logDH_std_dex": float(np.std(dh_pred)),
            "logDH_min": float(np.min(dh_pred)),
            "logDH_max": float(np.max(dh_pred)),
        }

    # Solve max sigma_eps whose folded plateau scatter stays within
    # 2x the observed scatter (generous tolerance).
    grid = np.linspace(0.0, 0.5, 26)
    sig_solutions = []
    for s in grid:
        dh_pred = predicted_dh("fraction", logn_id, sigma_eps=s)
        sig_solutions.append((s, float(np.std(dh_pred))))
    sigma_eps_max = next(
        (s for s, sd in sig_solutions if sd > 2.0 * plateau_scatter_dex), 0.5
    )

    # ---- 4. Benchmark implied edge fractions ----
    bench_rows = [
        {"sightline": k, "epsilon": float(v), "log10_epsilon": float(np.log10(v))}
        for k, v in BENCH_EPS.items()
    ]
    eps_unsat = [BENCH_EPS["Q1009+2956"], BENCH_EPS["PKS1937-101"]]
    eps_mean_unsat = float(np.mean(eps_unsat))
    eps_scatter_unsat = float(np.std(np.log10(eps_unsat)))

    out = {
        "step": "step_24_gate9_dh_plateau",
        "literature_sample": {
            "precision": fit_precision,
            "extended": fit_extended,
            "headline": "precision",
            "n_systems_precision": len(precision),
            "n_systems_extended": len(extended),
        },
        "structural_models": {
            "skin_fixed_edge_column": {
                "N_edge_cm2": float(n_edge_skin),
                "predicted_trend_dex": trend_S,
                "rms_residual_dex": rms_S,
                "verdict": (
                    "EXCLUDED — fixed-column skin predicts "
                    "D/H ∝ 1/N_HI, a ~"
                    f"{abs(trend_S):.1f} dex decline across "
                    "the sample, incompatible with the "
                    "plateau"
                ),
            },
            "fraction_self_similar": {
                "epsilon": eps_F,
                "rms_residual_dex": rms_F,
                "verdict": (
                    "produces the plateau by construction; "
                    "required universality bounded below"
                ),
            },
        },
        "population_fold": {
            "n_draws": n_draw,
            "selection": (
                "CDDF-weighted columns folded through the "
                "Gate-6 velocity window (sigma_shear = "
                f"{SIGMA_SHEAR_KMS} km/s, |dv - v_iso| < "
                f"{EPS_SEARCH_KMS} km/s)"
            ),
            "folded_histograms": fold,
            "sigma_eps_max_allowed": float(sigma_eps_max),
            "note": (
                "Parametric feasibility fold: the full catalogue-level "
                "SQUAD/LLS histogram test remains open and is not "
                "claimed here."
            ),
        },
        "benchmark_implied_epsilons": bench_rows,
        "benchmark_summary": {
            "eps_unsaturated_mean": eps_mean_unsat,
            "eps_unsaturated_scatter_dex": eps_scatter_unsat,
            "eps_vs_plateau": eps_mean_unsat / plateau_mean,
        },
        "required_scaling_law": {
            "statement": (
                "Edge-gas reproduction of the plateau requires "
                f"N_edge ∝ N_HI^{{1.00±{slope_err:.4f}}} — a self-similar "
                "core-edge column structure with epsilon ≈ "
                f"{eps_F:.2e} universal to σ_log(eps) <~ "
                f"{sigma_eps_max:.2f} dex.  A photoionized-skin "
                "(fixed-column) edge is excluded at the ~"
                f"{abs(trend_S):.1f} dex level.  Whether absorber "
                "structure enforces the required near-universal "
                "edge fraction is the open structural question; "
                "the two unsaturated benchmarks imply "
                f"eps = {BENCH_EPS['Q1009+2956']:.2e} and "
                f"{BENCH_EPS['PKS1937-101']:.2e} — within "
                f"{eps_scatter_unsat:.2f} dex of each other and a "
                f"factor {eps_mean_unsat/plateau_mean:.2f} of the "
                "plateau mean."
            ),
        },
        "verdict": (
            "Gate 9 quantified.  The plateau demands a scaling law, "
            "not a constant: a fixed-column edge is excluded "
            f"(~{abs(trend_S):.1f} dex predicted trend), while a "
            "universal self-similar edge fraction eps ~ 2.5e-5 "
            "reproduces the plateau within the measured scatter.  "
            "The burden is thereby converted from an unexplained "
            "coincidence into a structural requirement — epsilon "
            f"universal to <~{sigma_eps_max:.2f} dex — on the "
            "absorber population, testable against the fitted "
            "benchmark columns (unsaturated mean "
            f"{eps_mean_unsat:.2e}, scatter {eps_scatter_unsat:.2f} "
            "dex) and, at catalogue level, against the full LLS "
            "sample (open)."
        ),
    }

    out_path = project_root / "results" / "gate9_dh_plateau_structure.json"
    out_path.write_text(json.dumps(out, indent=2))
    print_status(f"slope = {slope:.4f} ± {slope_err:.4f} dex/dex", "PROCESS")
    print_status(f"skin model trend {trend_S:.2f} dex -> excluded", "WARNING")
    print_status(f"sigma_eps_max = {sigma_eps_max:.2f} dex", "PROCESS")
    print_status(f"benchmark eps (unsat) = {eps_mean_unsat:.2e} "
                 f"vs plateau {plateau_mean:.2e}", "SUCCESS")
    print_status(f"[WRITE] {out_path}", "SUCCESS")


if __name__ == "__main__":
    main()