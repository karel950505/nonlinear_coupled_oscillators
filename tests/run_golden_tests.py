#!/usr/bin/env python3
"""Run golden comparison tests for nonlinear_coupled_oscillators.

This script executes each wrapper (and optionally the unified CLI) against
predefined parameters and asserts that generated outputs match golden reference
files. Legacy cases are byte-exact; chaotic cases compare with a tolerance.
"""

import argparse
import filecmp
import os
import shutil
import subprocess
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
GOLDEN_DIR = os.path.join(TESTS_DIR, "golden")
REF_DIR = os.path.join(GOLDEN_DIR, "ref")
PARAM_INPUT = os.path.join(GOLDEN_DIR, "param_input.dat")
GRAPH_INPUT = os.path.join(GOLDEN_DIR, "graph_input.dat")
ADJ_FILE = os.path.join(GOLDEN_DIR, "adj.dat")

CASES = {
    "alz_sin": {
        "bin": "alz",
        "positional": True,
        "input": PARAM_INPUT,
        "args": ["sin"],
        "ref": os.path.join(REF_DIR, "alz_sin"),
    },
    "alz_cos": {
        "bin": "alz",
        "positional": True,
        "input": PARAM_INPUT,
        "args": ["cos"],
        "ref": os.path.join(REF_DIR, "alz_cos"),
    },
    "alz_phase": {
        "bin": "alz",
        "positional": True,
        "input": PARAM_INPUT,
        "args": ["phase"],
        "ref": os.path.join(REF_DIR, "alz_phase"),
    },
    "ck_sin": {
        "bin": "closed_kuramoto",
        "positional": True,
        "input": PARAM_INPUT,
        "args": ["sin"],
        "ref": os.path.join(REF_DIR, "ck_sin"),
    },
    "ck_cos": {
        "bin": "closed_kuramoto",
        "positional": True,
        "input": PARAM_INPUT,
        "args": ["cos"],
        "ref": os.path.join(REF_DIR, "ck_cos"),
    },
    "ck_phase": {
        "bin": "closed_kuramoto",
        "positional": True,
        "input": PARAM_INPUT,
        "args": ["phase"],
        "ref": os.path.join(REF_DIR, "ck_phase"),
    },
    "krg": {
        "bin": "kuramoto_random_graph",
        "positional": True,
        "input": GRAPH_INPUT,
        "args": [],
        "ref": os.path.join(REF_DIR, "krg"),
    },
    "alz_noinput": {
        "bin": "alz_no_input_needed",
        "positional": False,
        "args": [
            "-N", "6", "-T", "2", "-d", "0.1", "-r", "2",
            "-w", "0.4", "-g", "0.3", "-k", "0.6",
            "-a", "sin", "-b", "True", "-t", "True", "-s", "True",
            "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "alz_noinput"),
    },
    "ck_noinput": {
        "bin": "closed_kuramoto_no_input_needed",
        "positional": False,
        "args": [
            "-N", "6", "-T", "2", "-d", "0.1", "-r", "2",
            "-w", "0.4", "-g", "0.3", "-k", "0.6",
            "-a", "sin", "-b", "True", "-t", "True", "-s", "True",
            "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "ck_noinput"),
    },
    "alz_graph": {
        "bin": "alz_graph",
        "positional": False,
        "args": [
            "-N", "5", "-T", "1", "-d", "0.1", "-r", "1",
            "-w", "0.4", "-g", "0.3", "-k", "0.6",
            "-a", "sin", "-b", "True", "-t", "True",
            "-A", ADJ_FILE,
            "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "alz_graph"),
    },
    "ck_graph": {
        "bin": "closed_kuramoto_graph",
        "positional": False,
        "args": [
            "-N", "5", "-T", "1", "-d", "0.1", "-r", "1",
            "-w", "0.4", "-g", "0.3", "-k", "0.6",
            "-a", "sin", "-b", "True", "-t", "True",
            "-A", ADJ_FILE,
            "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "ck_graph"),
    },
    "alz_cu": {
        "bin": "alz_control_units",
        "positional": False,
        "args": [
            "-N", "6", "-T", "2", "-d", "0.1", "-r", "2",
            "-w", "0.4", "-g", "0.3", "-k", "0.6",
            "-a", "sin", "-c", "2", "-m", "Influential", "-e", "False",
            "-b", "True", "-t", "True",
            "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "alz_cu"),
    },
    "ck_cu": {
        "bin": "closed_kuramoto_control_units",
        "positional": False,
        "args": [
            "-N", "6", "-T", "2", "-d", "0.1", "-r", "2",
            "-w", "0.4", "-g", "0.3", "-k", "0.6",
            "-a", "sin", "-c", "2", "-m", "Influential", "-e", "False",
            "-b", "True", "-t", "True",
            "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "ck_cu"),
    },
    "sk_sin": {
        "bin": "sakaguchi_kuramoto",
        "positional": False,
        "args": [
            "-N", "4", "-T", "1", "-d", "0.1", "-r", "1",
            "-w", "0.5", "-g", "0.2", "-k", "0.3",
            "-a", "sin", "-b", "True", "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "sk_sin"),
    },
    "winfree_sin": {
        "bin": "winfree",
        "positional": False,
        "args": [
            "-N", "4", "-T", "1", "-d", "0.1", "-r", "1",
            "-w", "0.5", "-k", "0.3",
            "-a", "sin", "-b", "True", "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "winfree_sin"),
    },
    "theta_sin": {
        "bin": "theta_neuron",
        "positional": False,
        "args": [
            "-N", "4", "-T", "1", "-d", "0.1", "-r", "1",
            "-w", "0.5", "-k", "0.3",
            "-a", "sin", "-b", "True", "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "theta_sin"),
    },
    "sl_amp": {
        "bin": "stuart_landau",
        "positional": False,
        "args": [
            "-N", "4", "-T", "1", "-d", "0.1", "-r", "1",
            "-w", "0.5", "-k", "0.3",
            "-a", "amplitude", "-b", "True", "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "sl_amp"),
    },
    "fhn_v": {
        "bin": "fitzhugh_nagumo",
        "positional": False,
        "args": [
            "-N", "4", "-T", "1", "-d", "0.1", "-r", "1",
            "-k", "0.3", "-a", "v", "-b", "True", "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "fhn_v"),
    },
    "vdp_x": {
        "bin": "van_der_pol",
        "positional": False,
        "args": [
            "-N", "4", "-T", "1", "-d", "0.1", "-r", "1",
            "-k", "0.3", "-a", "x", "-b", "True", "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "vdp_x"),
    },
    "sl_graph_cu": {
        "bin": "stuart_landau",
        "positional": False,
        "args": [
            "-Z", "graph", "-A", ADJ_FILE,
            "-N", "5", "-T", "1", "-d", "0.1", "-r", "1", "-k", "0.3",
            "-a", "amplitude", "-b", "True", "-t", "True",
            "-c", "2", "-m", "influential", "-e", "True",
            "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "sl_graph_cu"),
    },
    "rossler_x": {
        "bin": "rossler",
        "positional": False,
        "args": [
            "-N", "4", "-T", "1", "-d", "0.05", "-r", "1",
            "-k", "0.1", "-a", "x", "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "rossler_x"),
        "comparison": "tolerance",
        "rtol": 1e-6,
        "atol": 1e-8,
    },
    "lorenz_x": {
        "bin": "lorenz",
        "positional": False,
        "args": [
            "-N", "4", "-T", "1", "-d", "0.05", "-r", "1",
            "-k", "0.1", "-a", "x", "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "lorenz_x"),
        "comparison": "tolerance",
        "rtol": 1e-6,
        "atol": 1e-8,
    },
    "gr_lambda0": {
        "bin": "nco",
        "positional": False,
        "args": [
            "-M", "kuramoto", "-Gr", "0.0", "-r", "2", "-N", "8",
            "-T", "2", "-d", "0.1", "-w", "0.4", "-g", "0.3", "-k", "0.6",
            "-a", "sin", "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "gr_lambda0"),
    },
    "gr_lambda05": {
        "bin": "nco",
        "positional": False,
        "args": [
            "-M", "kuramoto", "-Gr", "0.5", "-r", "2", "-N", "8",
            "-T", "2", "-d", "0.1", "-w", "0.4", "-g", "0.3", "-k", "0.6",
            "-a", "sin", "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "gr_lambda05"),
    },
    "gr_lambda1": {
        "bin": "nco",
        "positional": False,
        "args": [
            "-M", "kuramoto", "-Gr", "1.0", "-r", "2", "-N", "8",
            "-T", "2", "-d", "0.1", "-w", "0.4", "-g", "0.3", "-k", "0.6",
            "-a", "sin", "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "gr_lambda1"),
    },
    "rossler_gr": {
        "bin": "nco",
        "positional": False,
        "args": [
            "-M", "rossler", "-Gr", "0.5", "-r", "2", "-N", "6",
            "-T", "1", "-d", "0.05", "-k", "0.1", "-a", "x", "-S", "1234567890",
        ],
        "ref": os.path.join(REF_DIR, "rossler_gr"),
        "comparison": "tolerance",
        "rtol": 1e-6,
        "atol": 1e-8,
    },
}


def compare_tolerance(reference_path, output_path, rtol, atol):
    try:
        with open(reference_path, "r", encoding="utf-8") as reference:
            expected = [float(value) for value in reference.read().split()]
        with open(output_path, "r", encoding="utf-8") as output:
            actual = [float(value) for value in output.read().split()]
    except (OSError, ValueError):
        return False

    if len(expected) != len(actual):
        return False
    for exp, act in zip(expected, actual):
        if abs(exp - act) > atol + rtol * abs(exp):
            return False
    return True


def run_case(name, spec, build_dir):
    exe = os.path.join(build_dir, spec["bin"])
    if not os.path.exists(exe):
        print(f"FAIL {name}: executable not found at {exe}")
        return False

    with tempfile.TemporaryDirectory(prefix=f"nco_test_{name}_") as tmp:
        out_dir = os.path.join(tmp, "out") + os.sep
        os.makedirs(out_dir, exist_ok=True)

        if spec.get("positional", False):
            # Positional wrappers append the input path string to output filenames;
            # symlink or copy input into tmp so relative path is simple.
            inp_base = os.path.basename(spec["input"])
            local_inp = os.path.join(tmp, inp_base)
            shutil.copyfile(spec["input"], local_inp)
            cmd = [exe, inp_base, "out" + os.sep] + spec["args"]
            cwd = tmp
        else:
            cmd = [exe, "-p", out_dir] + spec["args"]
            cwd = tmp

        proc = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE, text=True)
        if proc.returncode != 0:
            print(f"FAIL {name}: process exited with code {proc.returncode}")
            print("STDERR:", proc.stderr)
            return False

        ref_dir = spec["ref"]
        ref_files = sorted(os.listdir(ref_dir))
        out_files = sorted(os.listdir(out_dir))

        if ref_files != out_files:
            print(f"FAIL {name}: file list mismatch")
            print(f"  expected: {ref_files}")
            print(f"  got:      {out_files}")
            return False

        comparison = spec.get("comparison", "exact")
        for fname in ref_files:
            rpath = os.path.join(ref_dir, fname)
            opath = os.path.join(out_dir, fname)
            if comparison == "tolerance":
                if not compare_tolerance(
                    rpath,
                    opath,
                    spec.get("rtol", 1e-6),
                    spec.get("atol", 1e-8),
                ):
                    print(f"FAIL {name}: tolerance mismatch for {fname}")
                    return False
            elif not filecmp.cmp(rpath, opath, shallow=False):
                print(f"FAIL {name}: file content mismatch for {fname}")
                return False

    print(f"PASS {name}")
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", default=os.path.join(TESTS_DIR, "..", "build"),
                        help="Path to build directory containing compiled binaries")
    parser.add_argument("--case", choices=list(CASES.keys()), default=None,
                        help="Run only the specified test case")
    args = parser.parse_args()

    build_dir = os.path.abspath(args.build_dir)
    cases = [args.case] if args.case else list(CASES.keys())

    all_passed = True
    for c in cases:
        if not run_case(c, CASES[c], build_dir):
            all_passed = False

    sys.exit(0 if all_passed else 1)


if __name__ == "__main__":
    main()
