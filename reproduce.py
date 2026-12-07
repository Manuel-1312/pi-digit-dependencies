#!/usr/bin/env python3
"""Master reproduction script (added post-audit, A-06).

Runs every step of v1.0 and v2.0 in order, from a single, explicit
working directory (RUN_DIR), so that every script's relative file I/O
(np.load('pi_digits.npy'), etc.) resolves consistently regardless of
where this file itself lives. This does not change any script's logic;
it only fixes the ambiguity the external audit flagged in A-06 ("scripts
leen y escriben respecto al directorio de trabajo actual").

Usage:
    python reproduce.py /path/to/empty/run/dir

Prerequisites:
    - pi-billion.txt already placed in RUN_DIR by you (this script does
      NOT download it -- see data/SOURCE.md for the source and expected
      SHA-256). check_pi_billion() below verifies the hash before any
      step runs, but you should not rely on that check alone for
      anything you intend to publish from -- verify the source yourself.
    - requirements.txt installed (numpy, scipy, cryptography).

Known resource requirements (order-of-magnitude ESTIMATES, not measured
with a profiler -- see README.md "Entorno de ejecución original"):
    - Disk: ~6 GB for pi_digits.npy + all synthetic control .npy arrays,
      plus pi-billion.txt itself (~1 GB).
    - RAM: several GB at peak for the T3/T6 steps (large int64 index
      arrays over ranges of ~10^8-10^9).
    - Wall time: the T2 permutation calibration steps (step3, step3b)
      are the slowest, ~15-20 minutes combined on a single core; every
      other step finishes in well under a minute.

Second audit (A-05/A-06, round 2): the ORIGINAL frozen
v2_step2_T6_design_and_calibration.py builds three Python `set` objects of
111,111,111 ints each (can push peak RAM into the tens of GB on CPython).
It is kept in src/v2/ byte-identical to its historical hash in
manifests/MANIFEST_V2_PREREG.json for the historical record, but this
default reproduction path no longer calls it: it calls
v2_step2c_T6_design_and_calibration_OPTIMIZED.py instead, which reproduces
every field of the same v2_T6_design.json (verified identical: candidates,
MI controls, log-linear df) using the O(1)-memory algebraic disjointness
check. If you want to run the original memory-heavy script yourself for
historical verification, add 'src/v2/v2_step2_T6_design_and_calibration.py'
back into V2_STEPS below and make sure the machine has the RAM for it.
"""
import sys, os, subprocess, pathlib, shutil, hashlib

REPO_ROOT = pathlib.Path(__file__).resolve().parent

V1_STEPS = [
    'src/v1/step1_sieve_and_load.py',
    'src/v1/step2_e1_e2_pi.py',
    'src/v1/step3_controls.py',
    'src/v1/step4_champernowne_thue_morse.py',
    'src/v1/step5_audit_A.py',
    'src/v1/step6_graduated_controls.py',
    'src/v1/step7_aggregate_results.py',  # third audit round: explicit generator for results_FINAL_ALL.json (merge of step1/2's and step3/4's JSON outputs)
]

V2_STEPS = [
    'src/v2/v2_step1_index_design_v2.py',
    'src/v2/v2_step2c_T6_design_and_calibration_OPTIMIZED.py',  # A-05/A-06 fix, O(1) memory (replaces the giant-set original in this default path; see docstring above)
    'src/v2/v2_step2b_T6_disjointness_O1_memory.py',   # addendum A-05, O(1) memory (standalone disjointness re-check)
    'src/v2/v2_step3_T2_permutation_calibration.py',    # slow (~16 min), synthetic only
    'src/v2/v2_step3b_T2_calibration_full_pvalues.py',  # slow (~8 min), synthetic only
    'src/v2/v2_step4_loglinear_IPF_validation.py',      # synthetic only
    'src/v2/v2_step5_null_bias_scaling_check.py',       # synthetic only
    'src/v2/v2_audit_verification.py',                  # synthetic/combinatorial only
    'src/v2/v2_audit3_overlap_fixed.py',                # addendum A-01 (round 2 fix), needs primes.npy
    'src/v2/v2_step08_09_discovery_validation.py',      # reads real pi digits (T1,T2,T3,T4,T5)
    'src/v2/v2_step08_09_T6_trivariate.py',              # reads real pi digits (T6)
    'src/v2/v2_audit2_export_raw_data.py',              # addendum A-03, re-derives + saves raw arrays
    'src/v2/v2_step08_09b_T6_ipf_with_convergence_guard.py',  # addendum A-07
    'src/v2/v2_step10_holm_summary.py',
    'src/v2/v2_step11_master_table.py',
]


def run_step(script_rel_path: str, run_dir: pathlib.Path):
    script_abs = REPO_ROOT / script_rel_path
    print(f"\n=== {script_rel_path} ===", flush=True)
    result = subprocess.run([sys.executable, str(script_abs)], cwd=str(run_dir))
    if result.returncode != 0:
        print(f"!!! {script_rel_path} FAILED (exit {result.returncode}) -- stopping.", flush=True)
        sys.exit(result.returncode)


def check_pi_billion(run_dir: pathlib.Path):
    target = run_dir / 'pi-billion.txt'
    expected_sha256 = 'f5b642520190fea7f15589a6dc2d364aa7dac4c70f8b02685ed75d3c4b64e03e'
    if not target.exists():
        print(f"pi-billion.txt not found in {run_dir}.")
        print("Download it yourself from the source in data/SOURCE.md and place it there, then rerun.")
        print("(This script does not download it automatically -- verify the source and hash yourself.)")
        sys.exit(1)
    h = hashlib.sha256()
    with open(target, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    got = h.hexdigest()
    print(f"pi-billion.txt SHA-256: {got}")
    if got != expected_sha256:
        print(f"MISMATCH: expected {expected_sha256}. Refusing to proceed with an unverified data file.")
        sys.exit(1)
    print("Hash verified OK.")


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)
    run_dir = pathlib.Path(sys.argv[1]).resolve()
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"Run directory: {run_dir}")
    check_pi_billion(run_dir)
    for step in V1_STEPS:
        run_step(step, run_dir)
    for step in V2_STEPS:
        run_step(step, run_dir)
    print("\nAll steps completed. Compare your JSON outputs in", run_dir,
          "against results/v1 and results/v2 in this repository.")


if __name__ == '__main__':
    main()
