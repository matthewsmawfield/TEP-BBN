#!/usr/bin/env python3
"""TEP-BBN complete isotopic analysis pipeline runner.

Runs all gates and analyses that validate the Temporal Equivalence Principle.
Each step writes outputs to results/ and logs to logs/.

Pipeline phases:
  Phase 1 — Core Gates (1–8 + 8B): atomic embedding, spectroscopic fit, MC
            calibration, TEP sign closure, amplitude, thermodynamics, helium,
            opacity, light elements, Gate 8B true-D injection calibration
  Phase 2 — Disformal Transport (Gate 4B mechanistic/transport family,
            Gate 8C systematics, Gate 9/9B, Gate 10 solvers)
  Phase 3 — Core Ledgers & Audits (Gates 11–24, all sightline-independent;
            never skipped by --skip-disformal)
  Phase 4 — Global Downstream Stages (Gate 8 evidence, Gate 8D systematics,
            Gate 5 population prediction, Gate 6 orphan search)
  Phase 5 — Secondary Robustness Analyses (C2 scaffold, C3 perturbed MC, C4 kinematic)
  Phase 6 — Manuscript Number Finalization + SHA-256 checksum manifest

Sightline-dependent steps (step_02, step_03, step_08b, secondary_analyses)
receive the per-sightline config; all other steps are sightline-independent.
--all-sightlines runs the sightline-dependent steps once per ingested
sightline, then a single shared global pass so the checksum manifest locks
the union of all sightline outputs.

Supports multiple sightlines via per-sightline configs in configs/sightlines/.
By default, runs the Q1009+2956 sightline (backward compatible).
Use --sightline to specify a different sightline, or --all-sightlines to
run all available sightlines that have ingested data.

Usage:
    python scripts/run_pipeline.py                    # Full pipeline (Q1009, 1000 MC)
    python scripts/run_pipeline.py --quick            # Quick mode (50 MC, skip C3)
    python scripts/run_pipeline.py --sightline PKS1937-101
    python scripts/run_pipeline.py --all-sightlines
    python scripts/run_pipeline.py --skip-secondary   # Skip C2/C3/C4
"""

import argparse
import hashlib
import json
import sys
import time
import traceback
from datetime import datetime
from pathlib import Path

# Add project root to path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from scripts.utils.logger import print_status, setup_step_logger
from scripts.lib.sightline_config import load_sightline_config, list_sightlines, SightlineConfigError

# ─── Pipeline Definition ───────────────────────────────────────────────────

# Steps that are sightline-dependent (accept sightline parameter)
SIGHTLINE_STEPS = {"step_02_q1009", "step_03_significance", "step_08b_calibration", "secondary_analyses"}

# Phase 1: Core Gates (sightline-dependent steps get sightline kwarg)
CORE_STEPS = [
    ("step_01_embedding", "run_gate1", "Gate 1R: Physical Atomic-Data Embedding", "core"),
    ("step_02_q1009", "run_gate2", "Gate 2R: Spectroscopic Fit Verification", "core"),
    ("step_03_significance", "run_gate3", "Gate 3R: Genuine Monte Carlo Calibration", "core"),
    ("step_04_prior", "run_gate4", "Gate 4: TEP Absorber Field Sign Closure", "core"),
    ("step_04b_amplitude", "run_gate4b", "Gate 4B: TEP Absorber Amplitude Test", "core"),
    ("step_05_thermodynamics", "run_gate5", "Gate 5: Matter-Frame Temporal Thermodynamics", "core"),
    ("step_06_helium", "run_gate6", "Gate 6: Primordial Helium Synthesis", "core"),
    ("step_07_global_opacity", "run_step_07", "Gate 7: Global Opacity Boundary", "core"),
    ("step_08_light_elements", "run_gate8", "Gate 8: Light-Element Network", "core"),
    ("step_08b_calibration", "run_gate8_calibration", "Gate 8B: True-D Injection Calibration (per sightline)", "core"),
]

# Phase 3: Core ledgers and audits (sightline-independent; never skipped by --skip-disformal)
LEDGER_STEPS = [
    ("step_11_steady_state_budget", "run_step_11", "Gate 11: Steady-State Timescale & Thermalization Budget", "core"),
    ("step_11b_qed_planck_thermalization", "main", "Gate 11B: Pure QED Multi-Frequency Planckian Thermalization", "core"),
    ("step_12_vmo_ionization_budget", "run_step_12", "Gate 12: VMO-Branch Ionization-Equilibrium Budget", "core"),
    ("step_13_deuterium_production_ledger", "main", "Gate 13: Deuterium Production Ledger", "core"),
    ("step_14_opacity_three_point", "run_step_14", "Gate 14: Species-Resolved Opacity Three-Point Test", "core"),
    ("step_15_deuterium_extended_channels", "run_step_15", "Gate 15: Extended Deuterium Channels", "core"),
    ("step_16_boundary_transport", "run_step_16", "Gate 16: Eternal-Native Boundary Transport", "core"),
    ("step_17_inversion_and_channel_budgets", "run_step_17", "Gate 17: Literature Inversion + D Channel Budgets", "core"),
    ("step_18_boundary_selfconsistency", "run_step_18", "Gate 18: Boundary Self-Consistency Solve", "core"),
    ("step_19_eternal_surface_reconciliation", "run_step_19", "Gate 19: Eternal-Surface Reconciliation vs TEP-TH Kernel", "core"),
    ("step_20_ambient_bath_front", "run_step_20", "Gate 20: Ambient-Bath Ionization Front", "core"),
    ("step_21_canonical_projection", "main", "Step 21: Canonical Screening-Projection Audit (Paper 0 sec.7 operator)", "core"),
    ("step_22_spallation_coproduction", "main", "Gate 22: Light-Element Co-Production Ledger (ELS constraint)", "core"),
    ("step_23_vmo_massband_remnant", "main", "Gate 23: VMO Mass-Band & Remnant Budget Audit", "core"),
    ("step_24_gate9_dh_plateau", "main", "Gate 9: D/H Plateau Structure Test", "core"),
]

# Phase 2: Disformal Transport (only steps whose computation is disformal-sector)
DISFORMAL_STEPS = [
    ("step_04c_amplitude_mechanism", "run_gate4b_mechanism", "Gate 4B-II: Amplitude Mechanism", "disformal"),
    ("step_04d_edge_transition_calc", "run_edge_transition_calc", "Gate 4B-III: Edge Transition Calculation", "disformal"),
    ("step_04e_cavity_loop_profile", "run_cavity_loop_profile", "Gate 4B-0: Cavity-Loop Screening Profile", "disformal"),
    ("step_04e_differential_transport", "run_differential_transport", "Gate 4B-0: Differential Transport", "disformal"),
    ("step_04f_ct_transport_closure", "run_ct_transport_closure", "Gate 4B-0-II: CT Transport Closure", "disformal"),
    ("step_04g_honest_transport", "run_honest_transport", "Gate 4B-0-III: Honest Transport (manuscript-cited)", "disformal"),
    ("step_09_disformal_transport", "run_gate4b_closure", "Gate 4B Closure: Disformal Transport Solver", "disformal"),
    ("step_04h_disformal_clock", "run_disformal_clock", "Gate 4B-IV: Disformal Clock Closure (cosmological d0phi)", "disformal"),
    ("step_09b_screening_plot", "main", "Gate 4B: Screening Function Plot", "disformal"),
    ("step_08c_wavelength_systematics", "main", "Gate 8C: Wavelength-Systematics Sensitivity (literature-calibrated)", "disformal"),
    ("step_10_covariant_transport", "run_covariant_transport", "Gate 10: Full Covariant Transport Solver (omega = -u^mu k_mu)", "disformal"),
    ("step_10b_disformal_gate_test", "main", "Gate 10-b: Environment-Activated Disformal Gate Test", "disformal"),
    ("step_10c_ambient_lapse_margin", "main", "Gate 10-c: Ambient-Lapse Margin Bound", "disformal"),
]

# Phase 3: Global downstream stages (read all sightline outputs, no per-sightline kwarg)
GLOBAL_STEPS = [
    ("step_08_evidence", "run_gate8", "Gate 8: Multi-Pronged TEP Evidence (all sightlines)", "global"),
    ("step_08d_parent_centroid_systematics", "main", "Gate 8D: Parent-Centroid Systematics", "global"),
    ("step_05_population_prediction", "run_population_prediction", "Gate 5-Pop: Population Prediction (Gate 6 forecast)", "global"),
    ("step_06_orphan_search", "run_orphan_search", "Gate 6: Orphan-Feature Search", "global"),
]

# Phase 3b: Secondary Robustness Analyses
SECONDARY_STEPS = [
    ("secondary_analyses", "run_all_secondary_analyses", "Secondary Analyses (C2 + C3 + C4)", "secondary"),
]

# Phase 4: Finalization
FINALIZE_STEPS = [
    ("finalize_manuscript_numbers", "main", "Manuscript Number Finalization", "finalize"),
]


def _run_step(step_module, func_name, description, phase, sightline, quick, n_sims, n_free):
    """Execute a single pipeline step with timing and error handling.

    Returns (success: bool, elapsed: float, output_json: str or None).
    """
    print_status(f"[RUN] {step_module}: {description}", "PROCESS")
    start = time.time()

    try:
        module_path = f"scripts.steps.{step_module}"
        if step_module == "finalize_manuscript_numbers":
            module_path = "scripts.finalize_manuscript_numbers"
        module = __import__(module_path, fromlist=[func_name])
        run_func = getattr(module, func_name)

        # Build kwargs based on step type
        kwargs = {}
        if step_module in SIGHTLINE_STEPS:
            kwargs["sightline"] = sightline

        # MC simulation count: --n-sims overrides, else quick=50, else full=1000
        if step_module == "step_03_significance":
            kwargs["n_sims"] = n_sims
        if step_module == "secondary_analyses":
            kwargs["n_sims"] = n_sims
            kwargs["n_free_components"] = n_free

        # Execute
        result = run_func(**kwargs)
        elapsed = time.time() - start
        print_status(f"  [OK] {elapsed:.1f}s", "SUCCESS")
        return True, elapsed, result

    except Exception as exc:
        elapsed = time.time() - start
        print_status(f"  [FAIL] {elapsed:.1f}s: {str(exc)}", "ERROR")
        print_status(traceback.format_exc(), "ERROR")
        return False, elapsed, None


def _generate_checksum_manifest():
    """Generate SHA-256 checksum manifest for all results and atomic data.

    Recursively covers .json, .jsonl, and .png artifacts under results/,
    plus the two atomic input files. Excludes both checksum manifests from
    their own hash set (no circular references).
    """
    project_root = Path(__file__).resolve().parent.parent
    out_dir = project_root / "results"
    manifest_data = {}

    # Atomic input files
    raw_files = [
        project_root / "data" / "raw" / "atomic" / "H_I" / "H_I_lines.txt",
        project_root / "data" / "raw" / "atomic" / "D_I" / "D_I_lines.txt",
    ]
    for f in raw_files:
        if f.exists():
            with open(f, "rb") as fb:
                manifest_data[str(f.relative_to(project_root))] = hashlib.sha256(fb.read()).hexdigest()

    # Recursive scan of all result artifacts
    in_scope_extensions = {".json", ".jsonl", ".png"}
    for f in sorted(out_dir.rglob("*")):
        if not f.is_file():
            continue
        if f.name in ("checksums_sha256.json", "checksum_manifest.json"):
            continue  # exclude manifests from their own hash set
        if f.suffix.lower() not in in_scope_extensions:
            continue
        rel = f.relative_to(project_root)
        with open(f, "rb") as fb:
            manifest_data[f"{rel.as_posix()}"] = hashlib.sha256(fb.read()).hexdigest()

    manifest_path = out_dir / "checksums_sha256.json"
    with open(manifest_path, "w") as jf:
        json.dump(manifest_data, jf, indent=2)

    print_status(f"SHA-256 manifest: {manifest_path} ({len(manifest_data)} files)", "SUCCESS")
    return manifest_path


def _generate_pipeline_summary(sightline, completed, failed, skipped, step_timings, quick):
    """Write a comprehensive pipeline summary JSON to results/."""
    project_root = Path(__file__).resolve().parent.parent
    out_dir = project_root / "results"

    # Collect all result JSON files
    result_files = {}
    for f in sorted(out_dir.glob("*.json")):
        if f.name in ("checksums_sha256.json", "pipeline_summary.json"):
            continue
        try:
            with open(f) as fh:
                data = json.load(fh)
            result_files[f.name] = {
                "size_bytes": f.stat().st_size,
                "keys": list(data.keys()) if isinstance(data, dict) else f"<{type(data).__name__}>",
            }
        except (json.JSONDecodeError, Exception):
            result_files[f.name] = {"size_bytes": f.stat().st_size, "keys": "<unreadable>"}

    summary = {
        "pipeline_run": {
            "timestamp": datetime.now().isoformat(),
            "sightline": sightline or "Q1009+2956",
            "mode": "quick" if quick else "full",
            "total_steps": len(completed) + len(failed) + len(skipped),
            "completed": len(completed),
            "failed": len(failed),
            "skipped": len(skipped),
            "all_passed": len(failed) == 0,
        },
        "step_results": {
            "completed": completed,
            "failed": failed,
            "skipped": skipped,
        },
        "step_timings": step_timings,
        "result_files": result_files,
    }

    summary_path = out_dir / "pipeline_summary.json"
    with open(summary_path, "w") as f:
        json.dump(summary, f, indent=2)
    print_status(f"Pipeline summary: {summary_path}", "SUCCESS")
    return summary_path


def run_pipeline(sightline=None, quick=False, skip_secondary=False, skip_disformal=False,
                 n_sims=None, n_free=5, run_sightline=True, run_global=True):
    """Run the complete TEP-BBN pipeline.

    Args:
        sightline: Sightline ID (default: Q1009+2956)
        quick: If True, use reduced MC (50 sims) for faster testing
        skip_secondary: If True, skip C2/C3/C4 robustness checks
        skip_disformal: If True, skip Gate 4B closure and screening plot
        n_sims: Override MC simulation count (default: from config or 1000)
        n_free: C2 number of freed components (default: 5)
        run_sightline: If False, skip all sightline-dependent steps (used by
            --all-sightlines for the shared global pass)
        run_global: If False, skip all sightline-independent steps, global
            stages, finalization, summary, and manifest (used by
            --all-sightlines for each per-sightline pass)
    """
    setup_step_logger("run_pipeline")

    sightline_label = sightline if sightline else "Q1009+2956 (default)"
    mode_label = "QUICK" if quick else "FULL"
    print_status(
        f"TEP-BBN ISOTOPIC ANALYSIS PIPELINE — Sightline: {sightline_label} — Mode: {mode_label}",
        "TITLE",
    )

    completed = []
    failed = []
    skipped = []
    step_timings = {}

    # Determine MC simulation count
    if n_sims is None:
        n_sims = 50 if quick else 1000

    # ─── Phase 1: Core Gates ───────────────────────────────────────────────
    print_status("PHASE 1: CORE GATES", "TITLE")

    for step_module, func_name, description, phase in CORE_STEPS:
        is_sightline_step = step_module in SIGHTLINE_STEPS
        if is_sightline_step and not run_sightline:
            continue
        if not is_sightline_step and not run_global:
            continue
        success, elapsed, _ = _run_step(
            step_module, func_name, description, phase, sightline, quick, n_sims, n_free
        )
        step_timings[step_module] = {"elapsed": elapsed, "status": "OK" if success else "FAIL"}
        if success:
            completed.append(step_module)
        else:
            failed.append(step_module)
            print_status(f"Pipeline stopped at {step_module}", "ERROR")
            _generate_pipeline_summary(sightline, completed, failed, skipped, step_timings, quick)
            print_status(f"PIPELINE FAILED: {', '.join(failed)}", "ERROR")
            sys.exit(1)

    # ─── Phase 2: Disformal Transport ──────────────────────────────────────
    if not run_global:
        print_status("PHASE 2: DISFORMAL TRANSPORT — DEFERRED TO GLOBAL PASS", "TITLE")
    elif skip_disformal:
        print_status("PHASE 2: DISFORMAL TRANSPORT — SKIPPED", "TITLE")
        for step_module, _, description, _ in DISFORMAL_STEPS:
            skipped.append(step_module)
            step_timings[step_module] = {"elapsed": 0, "status": "SKIPPED"}
            print_status(f"  [SKIP] {step_module}: {description}", "PROCESS")
    else:
        print_status("PHASE 2: DISFORMAL TRANSPORT", "TITLE")
        for step_module, func_name, description, phase in DISFORMAL_STEPS:
            success, elapsed, _ = _run_step(
                step_module, func_name, description, phase, sightline, quick, n_sims, n_free
            )
            step_timings[step_module] = {"elapsed": elapsed, "status": "OK" if success else "FAIL"}
            if success:
                completed.append(step_module)
            else:
                failed.append(step_module)
                print_status(f"Pipeline stopped at {step_module}", "ERROR")
                _generate_pipeline_summary(sightline, completed, failed, skipped, step_timings, quick)
                print_status(f"PIPELINE FAILED: {', '.join(failed)}", "ERROR")
                sys.exit(1)

    # ─── Phase 3: Core Ledgers & Audits (sightline-independent) ───────────
    if run_global:
        print_status("PHASE 3: CORE LEDGERS & AUDITS (GATES 11–24)", "TITLE")
        for step_module, func_name, description, phase in LEDGER_STEPS:
            success, elapsed, _ = _run_step(
                step_module, func_name, description, phase, sightline, quick, n_sims, n_free
            )
            step_timings[step_module] = {"elapsed": elapsed, "status": "OK" if success else "FAIL"}
            if success:
                completed.append(step_module)
            else:
                failed.append(step_module)
                print_status(f"Ledger step {step_module} failed, continuing...", "WARNING")
    else:
        print_status("PHASE 3: CORE LEDGERS & AUDITS — DEFERRED TO GLOBAL PASS", "TITLE")

    # ─── Phase 4: Global Downstream Stages (reads all sightline outputs) ────
    if run_global:
        print_status("PHASE 4: GLOBAL DOWNSTREAM STAGES", "TITLE")
        for step_module, func_name, description, phase in GLOBAL_STEPS:
            success, elapsed, _ = _run_step(
                step_module, func_name, description, phase, sightline, quick, n_sims, n_free
            )
            step_timings[step_module] = {"elapsed": elapsed, "status": "OK" if success else "FAIL"}
            if success:
                completed.append(step_module)
            else:
                failed.append(step_module)
                print_status(f"Global stage {step_module} failed, continuing...", "WARNING")
    else:
        print_status("PHASE 4: GLOBAL DOWNSTREAM STAGES — DEFERRED TO GLOBAL PASS", "TITLE")

    # ─── Phase 5: Secondary Robustness Analyses (sightline-dependent) ──────
    if not run_sightline:
        print_status("PHASE 5: SECONDARY ROBUSTNESS — PER-SIGHTLINE, DEFERRED", "TITLE")
    elif skip_secondary:
        print_status("PHASE 5: SECONDARY ROBUSTNESS — SKIPPED", "TITLE")
        for step_module, _, description, _ in SECONDARY_STEPS:
            skipped.append(step_module)
            step_timings[step_module] = {"elapsed": 0, "status": "SKIPPED"}
            print_status(f"  [SKIP] {step_module}: {description}", "PROCESS")
    else:
        print_status("PHASE 5: SECONDARY ROBUSTNESS ANALYSES (C2 + C3 + C4)", "TITLE")
        for step_module, func_name, description, phase in SECONDARY_STEPS:
            success, elapsed, _ = _run_step(
                step_module, func_name, description, phase, sightline, quick, n_sims, n_free
            )
            step_timings[step_module] = {"elapsed": elapsed, "status": "OK" if success else "FAIL"}
            if success:
                completed.append(step_module)
            else:
                failed.append(step_module)
                print_status(f"Secondary analysis {step_module} failed, continuing...", "WARNING")

    if not run_global:
        print_status(
            "PER-SIGHTLINE PASS COMPLETE — finalization, summary, and manifest "
            "deferred to the shared global pass",
            "TITLE",
        )
        if failed:
            sys.exit(1)
        return

    # ─── Phase 6: Finalization ─────────────────────────────────────────────
    print_status("PHASE 6: MANUSCRIPT FINALIZATION", "TITLE")
    for step_module, func_name, description, phase in FINALIZE_STEPS:
        success, elapsed, _ = _run_step(
            step_module, func_name, description, phase, sightline, quick, n_sims, n_free
        )
        step_timings[step_module] = {"elapsed": elapsed, "status": "OK" if success else "FAIL"}
        if success:
            completed.append(step_module)
        else:
            failed.append(step_module)
            print_status(f"Finalization {step_module} failed, continuing to checksums...", "WARNING")

    # ─── Pipeline Summary (written BEFORE manifest so its final bytes are locked)
    print_status("GENERATING PIPELINE SUMMARY", "TITLE")
    _generate_pipeline_summary(sightline, completed, failed, skipped, step_timings, quick)

    # ─── Checksum Manifest (after summary, so summary is included in the lock)
    print_status("GENERATING SHA-256 CHECKSUM MANIFEST", "TITLE")
    _generate_checksum_manifest()

    # ─── Final Report ──────────────────────────────────────────────────────
    total = len(completed) + len(failed) + len(skipped)
    print_status(
        f"PIPELINE COMPLETE: {len(completed)}/{total} succeeded, "
        f"{len(failed)} failed, {len(skipped)} skipped",
        "TITLE",
    )

    # Print timing table
    print_status("", "INFO")
    print_status("Step Timings:", "INFO")
    print_status(f"  {'Step':<40} {'Status':<10} {'Time':>10}", "INFO")
    print_status(f"  {'-'*40} {'-'*10} {'-'*10}", "INFO")
    for step, info in step_timings.items():
        print_status(
            f"  {step:<40} {info['status']:<10} {info['elapsed']:>8.1f}s",
            "INFO",
        )
    total_time = sum(info["elapsed"] for info in step_timings.values())
    print_status(f"  {'-'*40} {'-'*10} {'-'*10}", "INFO")
    print_status(f"  {'TOTAL':<40} {'':<10} {total_time:>8.1f}s", "INFO")

    if not failed:
        print_status(
            "All gates and analyses passed. Repository is fully locked.",
            "SUCCESS",
        )
    else:
        print_status(
            f"Completed with failures: {', '.join(failed)}",
            "WARNING",
        )

    if failed:
        sys.exit(1)


def _is_valid_sightline_config(name):
    """Return True if a configs/sightlines/*.json file is a real sightline config.

    Excludes noise-model files (``*_noise_model.json``) and duplicate test
    configs (``J1332_test_bturb*``) that share the same output prefix.
    """
    if name.endswith("_noise_model.json"):
        return False
    if "test_bturb" in name:
        return False
    return True


def run_all_sightlines(quick=False, skip_secondary=False, skip_disformal=False):
    """Run the pipeline for all sightlines that have ingested data.

    Two-pass structure: sightline-dependent steps run once per sightline
    (run_global=False), then all sightline-independent core/disformal/global
    steps, finalization, the pipeline summary, and the checksum manifest run
    exactly once (run_sightline=False) so the manifest locks the union of all
    sightline outputs rather than only the last sightline's.
    """
    all_files = list_sightlines()
    # Filter to valid sightline configs only
    available = sorted([f for f in all_files if _is_valid_sightline_config(f)])
    if not available:
        print_status("No valid sightline configs found.", "ERROR")
        sys.exit(1)

    print_status(f"Valid sightlines: {available}", "TITLE")

    all_ok = True
    # ─── Pass 1: sightline-dependent steps for each ingested sightline ──────
    for sl in available:
        try:
            cfg = load_sightline_config(sl)
            if cfg["_data_available"]:
                print_status(f"\n{'='*60}", "TITLE")
                print_status(f"Sightline-dependent pass for: {sl}", "TITLE")
                print_status(f"{'='*60}", "TITLE")
                run_pipeline(
                    sightline=sl,
                    quick=quick,
                    skip_secondary=skip_secondary,
                    skip_disformal=skip_disformal,
                    run_global=False,
                )
            else:
                print_status(f"Skipping '{sl}' — data not yet ingested", "PROCESS")
        except SightlineConfigError as e:
            print_status(f"Config error for '{sl}': {e}", "ERROR")
            all_ok = False

    if not all_ok:
        sys.exit(1)

    # ─── Pass 2: shared sightline-independent + global + finalize + manifest ─
    print_status(f"\n{'='*60}", "TITLE")
    print_status("SHARED GLOBAL PASS — all sightline-independent steps, "
                 "finalization, summary, and checksum manifest", "TITLE")
    print_status(f"{'='*60}", "TITLE")
    run_pipeline(
        sightline=None,
        quick=quick,
        skip_secondary=skip_secondary,
        skip_disformal=skip_disformal,
        run_sightline=False,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="TEP-BBN Pipeline Runner — Complete analysis pipeline",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python scripts/run_pipeline.py                    # Full pipeline (Q1009, 1000 MC)
  python scripts/run_pipeline.py --quick            # Quick mode (50 MC, faster testing)
  python scripts/run_pipeline.py --sightline PKS1937-101
  python scripts/run_pipeline.py --all-sightlines
  python scripts/run_pipeline.py --skip-secondary   # Skip C2/C3/C4
  python scripts/run_pipeline.py --skip-disformal   # Skip Gate 4B closure/plot
  python scripts/run_pipeline.py --n-sims 500       # Custom MC count
        """,
    )
    parser.add_argument(
        "--sightline",
        default=None,
        help="Sightline ID (default: Q1009+2956)",
    )
    parser.add_argument(
        "--all-sightlines",
        action="store_true",
        help="Run pipeline for all sightlines with ingested data",
    )
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Quick mode: reduced MC (50 sims) for faster testing",
    )
    parser.add_argument(
        "--skip-secondary",
        action="store_true",
        help="Skip C2/C3/C4 robustness analyses",
    )
    parser.add_argument(
        "--skip-disformal",
        action="store_true",
        help="Skip Gate 4B closure and screening plot",
    )
    parser.add_argument(
        "--n-sims",
        type=int,
        default=None,
        help="Override MC simulation count (default: 1000, or 50 in --quick)",
    )
    parser.add_argument(
        "--n-free",
        type=int,
        default=5,
        help="C2: Number of H I components to free (default: 5)",
    )
    args = parser.parse_args()

    if args.all_sightlines:
        run_all_sightlines(
            quick=args.quick,
            skip_secondary=args.skip_secondary,
            skip_disformal=args.skip_disformal,
        )
    else:
        run_pipeline(
            sightline=args.sightline,
            quick=args.quick,
            skip_secondary=args.skip_secondary,
            skip_disformal=args.skip_disformal,
            n_sims=args.n_sims,
            n_free=args.n_free,
        )
