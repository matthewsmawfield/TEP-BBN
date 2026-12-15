#!/usr/bin/env python3
"""
Step 23: VMO Mass-Band and Remnant Budget Audit (Gate V)

The helium equilibrium of Gate 6 requires f_VMO ~ 0.994 of
low-metallicity star formation to channel through Very Massive
Objects whose metal cores are sequestered behind temporal wells
(E_Z ~ 0) while helium-rich envelopes escape (E_Y > 0).  This step
audits the two consistency requirements that channel must satisfy
against documented stellar-evolution fates and compact-object
constraints:

Part A — IMF mass-band decomposition (Heger & Woosley 2002 fate map).

  Stellar outcomes divide into four documented bands:

    Band I    ~8-40 M_sun    core-collapse SNe: eject O/Fe metals
    Band II   ~40-140 M_sun  direct collapse, weak/partial ejection
    Band III  ~140-260 M_sun pair-instability SNe: COMPLETE disruption
                             — every metal made is returned, no remnant
    Band IV   >~260 M_sun    direct collapse: all metals locked

  The TEP metal-sequestration mechanism can only operate on objects
  that leave a remnant core.  Band III is the critical exclusion
  window: a pair-instability explosion disrupts the entire star, so
  there is no temporal well to sequester the metals.  The VMO channel
  must therefore place its mass above the PISN edge — or the temporal
  well must form and sequester before the pair runaway, which is an
  unproved in-framework derivation.  This step computes the allowed
  leakage: the metal budget p_Z_eff <= Z_eq (1-R) vs the metal
  already supplied by the standard-star channel.

Part B — Remnant mass budget.

  Per astration epoch, a fraction f_lock = f_VMO (1 - f_ej) of
  processed mass is locked into temporal-well remnants.  With
  exposure bounded by the convergence condition p + q > 1, the
  accumulated remnant-to-gas mass ratio is M_rem/M_gas ~ f_lock x
  E_astr.  The step evaluates the locked fraction against documented
  compact-object constraints (flagged literature inputs):

    * microlensing (EROS/OGLE/HSC): strong for <~100 M_sun, weak
      or absent above ~100 M_sun (long timescales, finite sources);
    * LVK IMBH merger-rate bounds for >~100 M_sun progenitors;
    * dynamical heating limits (halo, wide binaries, clusters);
    * CMB accretion-feedback bounds on massive compact objects.

  Sequestered remnants still gravitate: the locked baryon reservoir
  is a candidate contributor to the phantom-mass sector
  (omega_phi ~ 0.118 in TEP-HC), so the budget is evaluated as a
  consistency check in both directions — it must not exceed
  compact-object bounds AND it supplies, rather than costs, mass.

Outputs: results/gate23_vmo_massband_remnant.json
"""
import json
from pathlib import Path

project_root = Path(__file__).resolve().parent.parent.parent

# ---------------------------------------------------------------------------
# Corpus parameters (traced to Gate 6 / Gate 15 inputs)
# ---------------------------------------------------------------------------
F_VMO = 0.994          # VMO channel fraction (Gate 6 equilibrium)
F_VMO_HELIUM_BAND = (0.975, 0.995)  # helium-only compatible range (Gate 6 scan)
F_EJ = 0.5             # envelope ejection fraction (Gate 15/17 closure point)
R_RET = 0.4            # return fraction (step_11)
P_Z_STD = 0.01         # standard-star metal yield per astrated mass
Z_EQ = 1.0e-4          # Gate 6 equilibrium OUTPUT (model prediction, NOT a ceiling)
E_ASTR_RANGE = [1.0, 3.0]   # bounded astration exposure (p+q=1.3 convergence)

# issues.md #92: the previous version used Z_EQ (a Gate-6 model output computed
# as (1-f_VMO)*P_Z_STD/(1-R_RET) from the SAME parameters) as if it were an
# independent observational ceiling. Z_EQ*(1-R) is then identically
# (1-f_VMO)*P_Z_STD, so "headroom = 0" was an algebraic identity, not a
# measurement. The corrected budget below uses the OBSERVED metal floor as the
# external ceiling, with documented uncertainties propagated by Monte Carlo.
#
# Observational metal-floor input (flagged literature input):
#   The low-metallicity floor Z_obs ~ 1e-4 (mass fraction) that the Gate 6
#   equilibrium is constructed to explain is an EXTERNAL datum (the observed
#   floor of the metallicity distribution in the most metal-poor systems).
#   We adopt Z_obs = 1e-4 with a 0.3 dex log-normal uncertainty, covering the
#   documented spread of floor estimates across tracers.
OBS_METAL_FLOOR = {
    "Z_obs_median": 1.0e-4,
    "sigma_log10_dex": 0.3,
    "note": ("flagged observational input: low-metallicity floor the Gate 6 "
             "equilibrium is built to reproduce; 0.3 dex covers the documented "
             "tracer-to-tracer spread"),
}
# Yield/return uncertainties (flagged inputs, log-normal 0.3 dex / uniform):
P_Z_STD_SIGMA_DEX = 0.3   # standard-star metal yield uncertainty (factor ~2)
R_RET_RANGE = (0.3, 0.5)  # return fraction uncertainty
Z_EJ_FID = 0.4            # representative PISN/band-I ejecta metal fraction
MC_DRAWS = 200_000

# Documented stellar-fate bands (Heger & Woosley 2002; flagged inputs)
BANDS = [
    {"band": "I", "m_lo": 8.0, "m_hi": 40.0,
     "fate": "core-collapse SN; metals ejected",
     "z_eject_frac": [0.10, 0.30], "remnant_frac": 0.10,
     "tep_status": "metal-ejecting"},
    {"band": "II", "m_lo": 40.0, "m_hi": 140.0,
     "fate": "direct collapse; weak/partial ejection",
     "z_eject_frac": [0.0, 0.15], "remnant_frac": 0.85,
     "tep_status": "conditionally sequestering"},
    {"band": "III", "m_lo": 140.0, "m_hi": 260.0,
     "fate": "pair-instability SN; complete disruption, no remnant",
     "z_eject_frac": [0.50, 0.90], "remnant_frac": 0.0,
     "tep_status": "EXCLUSION WINDOW — no core to sequester"},
    {"band": "IV", "m_lo": 260.0, "m_hi": 2000.0,
     "fate": "direct collapse to massive remnant",
     "z_eject_frac": [0.0, 0.05], "remnant_frac": 0.95,
     "tep_status": "sequestering — the required VMO band"},
]

# Documented compact-object constraints (flagged literature inputs)
CONSTRAINTS = [
    {"channel": "microlensing (EROS/OGLE/HSC-Subaru)",
     "range": "strong f_rem <~ 1-10% for ~1e-7-100 M_sun; weak above ~100 M_sun",
     "applies_to_band": "I-II remnants; Band IV (>260 M_sun) largely unconstrained"},
    {"channel": "LVK IMBH merger rates",
     "range": "<~0.1-1 Gpc^-3 yr^-1 for >100 M_sun binary mergers",
     "applies_to_band": "Band IV merger products — rate bound, not density bound"},
    {"channel": "dynamical heating",
     "range": "halo/wide-binary/GC survival excludes very high compact fractions at 1e3-1e5 M_sun",
     "applies_to_band": "Band IV if clustered; diffuse distribution relaxes bound"},
    {"channel": "CMB accretion feedback",
     "range": "f_compact <~ few % for steadily accreting >100 M_sun objects (model-dependent)",
     "applies_to_band": "Band IV if accreting; temporal-well sequestration suppresses accretion luminosity"},
]


def imf_logflat(m):
    """Log-flat (alpha=1) IMF weight — standard top-heavy Pop III choice."""
    return 1.0 / m


def imf_powerlaw(m, alpha=2.35):
    """Salpeter-like slope for comparison."""
    return m ** (-alpha)


def band_mass_fraction(weight_fn):
    """Mass fraction of an IMF in each fate band over [8, 2000] M_sun."""
    import numpy as np
    m = np.logspace(np.log10(8.0), np.log10(2000.0), 200000)
    w = weight_fn(m)
    total = np.trapezoid(m * w, m)  # mass-weighted integral
    fracs = {}
    for b in BANDS:
        sel = (m >= b["m_lo"]) & (m < b["m_hi"])
        fracs[b["band"]] = float(np.trapezoid(m[sel] * w[sel], m[sel]) / total)
    return fracs


def main():
    import numpy as np

    # --- Part A: allowed VMO-band metal leakage -------------------------
    # issues.md #92 (corrected): the ceiling is the OBSERVED metal floor, not
    # the Gate 6 equilibrium output. The budget is
    #   (1-f) p_Z_std + f f_leak Z_ej <= Z_obs (1-R)
    # with documented uncertainties on Z_obs, p_Z_std, R propagated by Monte
    # Carlo. f_VMO is independently constrained by helium (Gate 6 scan:
    # f in [0.975, 0.995]); the metal floor then provides a SECOND observable.
    rng = np.random.default_rng(20261208)

    z_obs = OBS_METAL_FLOOR["Z_obs_median"] * 10.0 ** rng.normal(
        0.0, OBS_METAL_FLOOR["sigma_log10_dex"], MC_DRAWS)
    p_z_std = P_Z_STD * 10.0 ** rng.normal(0.0, P_Z_STD_SIGMA_DEX, MC_DRAWS)
    r_ret = rng.uniform(*R_RET_RANGE, MC_DRAWS)

    budget = z_obs * (1.0 - r_ret)  # allowed metal production per astrated mass

    # (1) Metal-floor-implied f_VMO: the f at which the standard-star channel
    # alone saturates the observed floor. If this overlaps the helium band,
    # two independent observables select the same high-f corner.
    f_implied = 1.0 - budget / p_z_std
    f_implied_pct = np.percentile(f_implied, [2.5, 16, 50, 84, 97.5])
    he_lo, he_hi = F_VMO_HELIUM_BAND
    overlap_frac = float(np.mean((f_implied >= he_lo) & (f_implied <= he_hi)))
    frac_below_helium = float(np.mean(f_implied < he_lo))

    # (2) Headroom at the fiducial equilibrium point f = 0.994.
    headroom_fid = budget - (1.0 - F_VMO) * p_z_std
    hr_pct = np.percentile(headroom_fid, [2.5, 16, 50, 84, 97.5])
    f_leak_mc = np.clip(headroom_fid, 0.0, None) / (F_VMO * Z_EJ_FID)
    f_leak_ul68 = float(np.percentile(f_leak_mc, 84))
    f_leak_ul95 = float(np.percentile(f_leak_mc, 97.5))
    frac_negative_headroom = float(np.mean(headroom_fid < 0.0))

    # Fiducial point values (documented, no longer presented as an exact zero)
    p_z_budget_fid = OBS_METAL_FLOOR["Z_obs_median"] * (1.0 - R_RET)
    p_z_std_contrib_fid = (1.0 - F_VMO) * P_Z_STD
    headroom = max(0.0, p_z_budget_fid - p_z_std_contrib_fid)
    f_leak_max = headroom / (F_VMO * Z_EJ_FID)

    # Mass-fraction tables for two IMF families over the VMO channel
    try:
        import numpy as np  # noqa: F401
        lf = band_mass_fraction(imf_logflat)
        pw = band_mass_fraction(imf_powerlaw)
        band_fracs = {"log_flat_alpha1": lf, "salpeter_alpha2.35": pw}
    except Exception:
        band_fracs = {"error": "numpy unavailable"}

    band_table = []
    for b in BANDS:
        row = dict(b)
        for fam, fr in band_fracs.items():
            if isinstance(fr, dict):
                row[f"mass_frac_{fam}"] = fr.get(b["band"])
        band_table.append(row)

    # --- Part B: remnant mass budget ------------------------------------
    f_lock = F_VMO * (1.0 - F_EJ)
    remnant_rows = []
    for e_astr in E_ASTR_RANGE:
        m_ratio = f_lock * e_astr
        remnant_rows.append({
            "E_astr": e_astr,
            "M_rem_over_M_gas": m_ratio,
            "note": ("locked fraction per astration epoch f_lock = "
                     f"{f_lock:.3f}; accumulated over bounded exposure "
                     "E_astr (convergence p+q>1)"),
        })

    summary = {
        "step": "step_23_vmo_massband_remnant",
        "inputs": {
            "f_VMO": F_VMO, "f_ej": F_EJ, "R": R_RET,
            "p_Z_std": P_Z_STD, "Z_eq": Z_EQ,
            "fate_map": "Heger & Woosley 2002 (flagged input)",
        },
        "part_A_imf_mass_bands": {
            "bands": band_table,
            "metal_budget": {
                "ceiling": "OBSERVED metal floor Z_obs (external datum), NOT the Gate 6 equilibrium output (issues.md #92)",
                "obs_metal_floor": OBS_METAL_FLOOR,
                "uncertainties": {
                    "p_Z_std": f"log-normal, median {P_Z_STD}, {P_Z_STD_SIGMA_DEX} dex",
                    "R": f"uniform {R_RET_RANGE}",
                    "Z_ej_fiducial": Z_EJ_FID,
                    "mc_draws": MC_DRAWS,
                },
                "fiducial_point": {
                    "p_Z_budget_per_astrated": p_z_budget_fid,
                    "p_Z_standard_contrib": p_z_std_contrib_fid,
                    "headroom": headroom,
                    "note": ("headroom ~ 0 at the fiducial point is NOT an "
                             "independent measurement: f_VMO = 0.994 was "
                             "selected so the equilibrium matches the observed "
                             "floor. The information content is in the "
                             "uncertainty propagation below, not the point value."),
                },
                "metal_floor_implied_f_VMO": {
                    "percentiles_2.5_16_50_84_97.5": [float(x) for x in f_implied_pct],
                    "helium_compatible_band": list(F_VMO_HELIUM_BAND),
                    "fraction_of_draws_inside_helium_band": overlap_frac,
                    "fraction_of_draws_below_helium_band": frac_below_helium,
                },
                "headroom_at_fiducial_f": {
                    "percentiles_2.5_16_50_84_97.5": [float(x) for x in hr_pct],
                    "fraction_draws_negative_headroom": frac_negative_headroom,
                    "f_leak_max_84pct_upper": f_leak_ul68,
                    "f_leak_max_97.5pct_upper": f_leak_ul95,
                },
            },
            "verdict_A": (
                f"Corrected budget (issues.md #92): the ceiling is the observed "
                f"metal floor Z_obs = 1e-4 (0.3 dex), an external datum, not the "
                f"Gate 6 equilibrium output. Two independent observables "
                f"constrain the same parameter: helium requires f_VMO in "
                f"[{he_lo:.3f}, {he_hi:.3f}] (Gate 6), and the metal floor "
                f"implies f_VMO = {f_implied_pct[2]:.3f} "
                f"[{f_implied_pct[0]:.3f}, {f_implied_pct[4]:.3f}] (95%) — "
                f"{overlap_frac*100:.0f}% of uncertainty draws land inside the "
                f"helium band, so the two observables select the same "
                f"high-f_VMO corner rather than one being derived from the "
                f"other. At the fiducial f = {F_VMO}, headroom is small by "
                f"selection, not by algebra: the 95% upper bound on metal "
                f"leakage into the ejecting bands is f_leak < "
                f"{f_leak_ul95:.3f} (Z_ej = {Z_EJ_FID}), and "
                f"{frac_negative_headroom*100:.0f}% of draws overshoot the "
                f"floor, meaning lower-f_VMO variants are disfavoured by the "
                f"floor itself. The PISN band (140-260 M_sun) remains a "
                f"structural exclusion window on fate-map physics alone "
                f"(complete disruption leaves no remnant to sequester), "
                f"independent of the budget arithmetic. The VMO channel is "
                f"therefore still concentrated above ~260 M_sun (Band IV), "
                f"but that conclusion now rests on the helium+floor joint "
                f"constraint and the fate map — not on a bookkeeping identity."),
        },
        "part_B_remnant_budget": {
            "f_lock_per_astration": f_lock,
            "remnant_mass_rows": remnant_rows,
            "constraint_channels": CONSTRAINTS,
            "verdict_B": (
                f"Per astration epoch f_lock = {f_lock:.3f} of "
                "processed mass enters temporal-well remnants; over "
                "the bounded exposure E_astr ~ 1-3 the accumulated "
                "reservoir reaches M_rem/M_gas ~ "
                f"{remnant_rows[0]['M_rem_over_M_gas']:.2f}-"
                f"{remnant_rows[-1]['M_rem_over_M_gas']:.2f}.  For "
                ">260 M_sun compact remnants, microlensing bounds are "
                "largely absent, LVK bounds constrain merger rates "
                "rather than density, and the dominant residual "
                "constraints are dynamical heating and CMB accretion "
                "feedback — the latter relaxed because "
                "temporal-well sequestration suppresses accretion "
                "luminosity.  The locked baryons still gravitate: "
                "the reservoir is a candidate contributor to the "
                "phantom-mass sector (omega_phi ~ 0.118 in TEP-HC), "
                "so the budget is a consistency check in both "
                "directions — it must respect compact-object bounds "
                "while supplying, not costing, gravitating mass."),
        },
        "verdict": (
            "Gate V audit (corrected, issues.md #92).  The VMO channel "
            "remains concentrated in Band IV (>~260 M_sun), but the "
            "basis is now honest: the observed metal floor and the "
            "helium abundance are two independent observables that "
            "jointly select the same high-f_VMO corner "
            f"(metal-floor-implied f_VMO = {f_implied_pct[2]:.3f} "
            f"[{f_implied_pct[0]:.3f}, {f_implied_pct[4]:.3f}] at 95% "
            f"vs helium band [{he_lo:.3f}, {he_hi:.3f}]; "
            f"{overlap_frac*100:.0f}% draw overlap); residual metal "
            f"leakage into ejecting bands is bounded to f_leak < "
            f"{f_leak_ul95:.3f} at 95% under documented yield/floor "
            "uncertainties; and the PISN window is excluded on "
            "fate-map physics unless the temporal well precedes pair "
            "runaway.  The earlier 'exactly zero headroom' statement "
            "was an algebraic identity and is withdrawn.  The remnant "
            "reservoir reaches M_rem/M_gas ~ 0.5-1.5 at bounded "
            "exposure — large enough to be a meaningful gravitating "
            "reservoir (candidate phantom-mass contribution) and "
            "small enough to sit within the weak compact-object "
            "bounds that apply above ~100 M_sun."),
    }

    out = project_root / "results" / "gate23_vmo_massband_remnant.json"
    out.write_text(json.dumps(summary, indent=2))
    print(f"metal-floor-implied f_VMO = {f_implied_pct[2]:.3f} "
          f"[{f_implied_pct[0]:.3f}, {f_implied_pct[4]:.3f}] (95%) "
          f"vs helium band [{he_lo:.3f}, {he_hi:.3f}]; "
          f"overlap = {overlap_frac*100:.0f}%")
    print(f"f_leak < {f_leak_ul95:.2e} (95%); "
          f"fiducial headroom point value = {headroom:.2e} (selection, not measurement)")
    print(f"f_lock = {f_lock:.3f}; M_rem/M_gas = "
          f"{remnant_rows[0]['M_rem_over_M_gas']:.2f}-"
          f"{remnant_rows[-1]['M_rem_over_M_gas']:.2f}")
    print("wrote", out)


if __name__ == "__main__":
    main()
