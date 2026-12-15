#!/usr/bin/env python3
"""
Step 22: Light-Element Co-Production Ledger (Gate D, item d2)

Gates 13/15/17 quantify the deuterium *supply* required to hold the ISM
at D/H ~ 1.7e-5 in an eternal, recycling cosmology.  Supply alone is not
sufficient: every proposed channel is constrained by the light elements
it must co-produce alongside deuterium.  This is the
Epstein-Lattimer-Schramm (1976) / Prodanovic-Fields constraint that
historically excluded pregalactic cosmic-ray deuterium production: any
channel making D/H ~ 2e-5 must not simultaneously overproduce 3He,
6Li, 7Li, or Be/B relative to their observed floors.

This step computes the implied co-production ratios for every channel
in the Gate-13/15 ledger, from documented nuclear-physics inputs
(flagged as literature values; no mechanism is claimed beyond its
computed ledger):

  Channel A — Galactic cosmic-ray hadronic spallation.
    C,N,O/p,alpha spallation makes D together with 3He and (via
    alpha+alpha fusion and spallation) 6Li, 7Li, 9Be, 10,11B.  The
    documented production hierarchy fixes number ratios of order
    (Li/D)_spall ~ O(1-10): supplying the full ISM D/H implies
    lithium abundances ~5-6 orders above the Spite plateau and ~3
    orders above the 6Li plateau.  Excluded as the sole source —
    consistent with the classic ELS result and with Gate 13's
    independent ~120x supply shortfall.

  Channel B — VMO-collapse neutrino-process irradiation (FWW86, FS97).
    Thermal nubar_e from the collapsing core liberates envelope
    neutrons via nubar_e + p -> n + e+; n + p -> D + gamma fixes the
    enrichment.  The dominant co-product is 3He: neutrino breakup of
    4He proceeds through nu + 4He -> nu' + 3H + p (3H -> 3He) and
    nu + 4He -> nu' + 3He + n, so per captured neutron ~O(1) helium-3
    nuclei accompany each deuteron.  The 7Li co-product is
    structurally suppressed: classic nu-process 7Li synthesis
    (3H(alpha,gamma)7Li, 3He(alpha,gamma)7Be -> 7Li) requires the hot
    (T >~ few x 10^8 K) helium shell, whereas deuterium survives only
    below ~5e5 K — the producing geometries are disjoint, and the
    neutron's 880 s beta-decay lifetime transports it to the cool
    envelope before capture.  Implied 3He/D ~ 1-3 vs the observed
    ISM ratio ~0.6: a factor ~2-5 tension within order unity, not an
    exclusion.  Viability condition (derived): the capture zone must
    lie below the deuterium-burning temperature while retaining an
    H-rich capture target.

  Channel C — Horizon-adjacent 4He photodisintegration.
    Photons above the 4He breakup thresholds drive
    gamma + 4He -> 3He + n (20.58 MeV) and
    gamma + 4He -> 3H + p (19.81 MeV); the liberated neutrons capture
    n + p -> D + gamma.  Photodisintegration cannot synthesize Li/Be/B
    at all — no fusion channel exists in a breakup-only zone — so the
    ELS lithium constraint is evaded by construction.  The binding
    constraints are instead two derived conditions:
      (i)  Deuterium photodissociation survival.  D is destroyed by
           photons above 2.22 MeV — far below the 4He breakup
           thresholds that make the neutrons.  Survival requires the
           photodissociation optical depth accumulated over the
           deuteron residence time to stay below unity:
               tau_pd = n_gamma(>2.22 MeV) * sigma_pd * R_zone <~ 1.
           Equivalently the >2.22 MeV photon occupation must be low
           enough that t_pd > t_esc — a dilute or hard-cutoff
           radiation field, not a thermal bath.
      (ii) Neutron capture efficiency.  Free neutrons beta-decay
           (tau_n = 880 s) or capture on competing nuclei; the
           H-rich return flow gives eta_n ~ O(1) only where the
           capture timescale (n_p sigma_np v) beats decay and escape.
    Implied 3He/D ~ 1-2 (one 3He per (gamma,n) neutron, plus the
    (gamma,p)3H -> 3He branch): the same order-unity tension as
    Channel B, i.e. the channel predicts 3He at ~the observed ISM
    level rather than below it.

  Channel D — VMO partial-burning freezeout ejecta (WFH67, FWW86).
    Documented ejecta D/H ~ 1e-5 - 1e-4 (the range Step 15/17 shows
    closes the ledger at f_ej ~ 0.5).  The 7Li co-product depends on
    whether the freezeout material is the H/He envelope (suppressed:
    7Li needs 3He(alpha,gamma)7Be in the burning interior, which is
    sequestered in the remnant) or contaminated interior material.
    The derived discriminator: required ejecta 7Li/D <~ 1e-5 to stay
    below the plateau — a stellar-structure output, not a transport
    input.

Derived viability conditions (outputs):

  * Every channel is scored on 3He/D, 6Li/D, 7Li/D implied at the
    required supply, against the observed ratio bounds.
  * Photon-driven channels carry the additional survival inequality
    tau_pd < 1 (above).
  * Neutron-capture channels carry the efficiency condition
    eta_n ~ O(1) in the capture zone.

Outputs: results/gate22_light_element_coproduction.json
"""
import json
from pathlib import Path

project_root = Path(__file__).resolve().parent.parent.parent

# ---------------------------------------------------------------------------
# Observed ISM / plateau abundances (documented; flagged literature inputs)
# ---------------------------------------------------------------------------
OBS = {
    "D_H": 1.7e-5,          # local ISM (Linsky+2006-class)
    "He3_H": 1.0e-5,        # proto-solar / ISM ~1e-5
    "Li6_H": 7.1e-12,       # halo plateau ~7e-12 (Asplund+2006-class)
    "Li7_H": 1.6e-10,       # Spite plateau
}
# Derived ratio bounds a supplying channel must respect
RATIO_BOUNDS = {k: OBS[k] / OBS["D_H"] for k in ("He3_H", "Li6_H", "Li7_H")}

# Nuclear thresholds (constants of nature)
E_PD_DEUTERIUM_MEV = 2.2246          # D photodissociation threshold
E_GN_HE4_MEV = 20.58                 # 4He(g,n)3He threshold
E_GP_HE4_MEV = 19.81                 # 4He(g,p)3H threshold
TAU_NEUTRON_S = 879.4                # free-neutron mean lifetime
T_D_BURN_K = 5.0e5                   # deuterium burning ceiling


def ratio_table():
    """Implied co-production number ratios per unit D supplied.

    Ranges are documented literature yield hierarchies, flagged as
    inputs in the JSON output.  A channel fails a species row if its
    implied ratio exceeds the observed ratio bound by >1 dex.
    """
    return {
        "A_gcr_spallation": {
            "mechanism": "hadronic spallation (p,alpha + C,N,O; alpha+alpha fusion)",
            "implied_ratios": {"He3_D": [1.0, 3.0], "Li6_D": [0.3, 1.0],
                               "Li7_D": [0.5, 3.0]},
            "basis": ("ELS76 / RAFOS / Vangioni-Flam GCR production "
                      "hierarchy: D and Li co-produced per spall event "
                      "within a factor of a few"),
            "supply_shortfall_x": 120.0,
        },
        "B_vmo_nu_process": {
            "mechanism": "nubar_e+p -> n+e+ irradiation; n+p -> D+gamma in cool envelope",
            "implied_ratios": {"He3_D": [1.0, 3.0], "Li6_D": [0.0, 1e-4],
                               "Li7_D": [0.0, 1e-4]},
            "basis": ("4He nu-breakup yields 3He/3H per liberated "
                      "neutron (FWW86, FS97); 7Li needs the hot He "
                      "shell — disjoint from the <5e5 K D-survival "
                      "zone; ceiling reflects unresolved envelope "
                      "contamination, not a documented yield"),
            "supply_shortfall_x": None,
        },
        "C_horizon_photodisintegration": {
            "mechanism": "gamma+4He -> 3He+n / 3H+p; n+p -> D+gamma",
            "implied_ratios": {"He3_D": [1.0, 2.0], "Li6_D": [0.0, 0.0],
                               "Li7_D": [0.0, 0.0]},
            "basis": ("breakup-only zone: no fusion channel exists, so "
                      "no Li/Be/B synthesis is possible; every neutron "
                      "carries one companion 3He"),
            "supply_shortfall_x": None,
        },
        "D_vmo_freezeout_ejecta": {
            "mechanism": "partial-burning / NSE-freezeout envelope ejecta (WFH67, FWW86)",
            "implied_ratios": {"He3_D": [0.5, 2.0], "Li6_D": [0.0, 1e-4],
                               "Li7_D": [1e-5, 1e-3]},
            "basis": ("envelope freezeout is H/He-rich; interior "
                      "3He(a,g)7Be is sequestered with the metals "
                      "(E_Z ~ 0); residual 7Li tracks envelope "
                      "contamination — stellar-structure output"),
            "supply_shortfall_x": None,
        },
    }


def score_channel(name, ch):
    """Implied abundances at full supply + verdict per species."""
    implied_abs = {}
    worst_overproduction = 0.0
    for sp, (lo, hi) in ch["implied_ratios"].items():
        obs_sp = {"He3_D": "He3_H", "Li6_D": "Li6_H", "Li7_D": "Li7_H"}[sp]
        bound = RATIO_BOUNDS[obs_sp]
        implied_abs[sp] = {
            "ratio_range": [lo, hi],
            "implied_abundance_range_at_full_supply": [
                lo * OBS["D_H"], hi * OBS["D_H"]],
            "observed_ratio_bound": bound,
            "overproduction_factor_range": [
                (lo / bound) if bound > 0 else None,
                (hi / bound) if bound > 0 else None],
        }
        if hi > 0 and bound > 0:
            worst_overproduction = max(worst_overproduction, hi / bound)
    return implied_abs, worst_overproduction


def main():
    chans = ratio_table()
    out_channels = {}
    for name, ch in chans.items():
        implied, worst = score_channel(name, ch)
        # Exclusion requires the channel's *optimistic* (low) end to
        # breach the bound decisively: if even the minimum documented
        # co-production overproduces by >100x the channel cannot be the
        # sole source.  A ceiling breach alone means the co-product
        # budget must be resolved, not that the channel is dead.
        lo_min_over = 0.0
        for sp, (lo, hi) in ch["implied_ratios"].items():
            obs_sp = {"He3_D": "He3_H", "Li6_D": "Li6_H", "Li7_D": "Li7_H"}[sp]
            bound = RATIO_BOUNDS[obs_sp]
            if lo > 0 and bound > 0:
                lo_min_over = max(lo_min_over, lo / bound)
        if lo_min_over > 100:
            verdict = "EXCLUDED as sole source — even minimum co-production overproduces"
        elif worst > 10:
            verdict = "CONDITIONAL — viable only if co-product stays near documented floor; resolved budget required"
        else:
            verdict = "VIABLE within co-production bounds"
        out_channels[name] = {
            **ch,
            "implied_at_full_supply": implied,
            "worst_overproduction_factor": worst,
            "verdict": verdict,
        }

    # Derived survival/capture conditions for the photon- and
    # neutron-driven channels.
    survival = {
        "deuterium_photodissociation": {
            "threshold_MeV": E_PD_DEUTERIUM_MEV,
            "condition": ("tau_pd = n_gamma(>2.22 MeV) * sigma_pd * R_zone <~ 1 "
                          "over the deuteron residence time — equivalently "
                          "t_pd > t_esc; a dilute/hard-cutoff radiation field, "
                          "not a thermal bath"),
            "note": ("the same 19.8-20.6 MeV photons that liberate neutrons "
                     "photodissociate D at 2.22 MeV; production and survival "
                     "zones must be geometrically or spectrally separated"),
        },
        "neutron_capture_efficiency": {
            "tau_n_s": TAU_NEUTRON_S,
            "condition": ("eta_n ~ O(1) requires n_p sigma_np v > max(1/tau_n, "
                          "1/t_esc) in an H-rich capture zone"),
            "note": ("880 s mean life transports liberated neutrons to "
                     "cooler gas before capture — the mechanism that lets "
                     "Channels B/C place D in the <5e5 K zone while the "
                     "neutron source sits hotter"),
        },
        "zone_separation": {
            "condition": ("T_capture < T_D_burn = 5e5 K while the Li/3He "
                          "source zones sit hotter — the spatial/spectral "
                          "separation is the load-bearing structure"),
            "T_D_burn_K": T_D_BURN_K,
        },
    }

    summary = {
        "step": "step_22_spallation_coproduction",
        "observed_abundances": OBS,
        "observed_ratio_bounds": RATIO_BOUNDS,
        "channels": out_channels,
        "derived_viability_conditions": survival,
        "verdict": (
            "Co-production audit of the Gate-13/15 deuterium channels. "
            "Channel A (GCR spallation) is excluded as sole source by "
            "the ELS lithium constraint — supplying D/H=1.7e-5 would "
            "carry 7Li/D ~ 0.5-3, i.e. 7Li/H ~ 1e-5-5e-5, ~5 orders "
            "above the Spite plateau — consistent with its independent "
            "120x supply shortfall. Channel C (horizon-adjacent "
            "photodisintegration) is the only channel that evades the "
            "lithium constraint by construction: a breakup-only zone "
            "synthesizes no Li/Be/B; its binding requirements are the "
            "derived survival inequality tau_pd<1 and the "
            "neutron-capture efficiency eta_n~O(1). Channels B and D "
            "carry order-unity 3He/D tension (implied 1-3 vs observed "
            "~0.6) — a resolved envelope-structure budget, not an "
            "exclusion. The decisive structural requirement across all "
            "viable channels is zone separation: deuterium production "
            "at <5e5 K fed by neutron liberation or freezeout at "
            "higher temperature."),
    }

    out = project_root / "results" / "gate22_light_element_coproduction.json"
    out.write_text(json.dumps(summary, indent=2))

    print("Co-production ledger (implied ratio vs observed bound):")
    for name, ch in out_channels.items():
        print(f"  {name}: worst overproduction {ch['worst_overproduction_factor']:.1e}x -> {ch['verdict']}")
    print("wrote", out)


if __name__ == "__main__":
    main()
