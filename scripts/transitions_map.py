#!/usr/bin/env python3
"""Spatial LZ complexity maps for Adler-Kuramoto-family oscillator models.

Sweeps a (omega, gamma) grid for each ring-reconnection probability lambda,
runs the bundled nco simulator, writes the final binarized sin-activity, and
estimates spatial h and E. h is averaged over the last snapshots; E is taken
from either the final snapshot (--e-mode final, default) or the same average
(--e-mode mean). Per-lambda CSV checkpoints are kept under runs/ after a
successful run.

Supported models
----------------
kuramoto
    Adler-Kuramoto phase model (aliases: ck, adler-kuramoto).
alz
    Adler-Alonso-Zanette phase model (aliases: alonso, adler-alonso).
sakaguchi-kuramoto
    Kuramoto model with phase lag alpha (aliases: sakaguchi, sk).

Usage
-----
    python3 transitions_map.py --model kuramoto --grid-size 30
    python3 transitions_map.py --model alz --grid-size 20 --lambdas 0 0.5 1
    python3 transitions_map.py --model sakaguchi-kuramoto --phase-lag 0.2 \\
        --grid-size 20 --lambdas 0 0.5 1

`--grid-size N` means N x N points per lambda, not N points total. The total
number of simulations is n_omega * n_gamma * number_of_lambdas. `--last` must
be smaller than T/dt. Checkpoint CSVs are retained after successful plotting;
LZ scratch files are removed unless --keep-intermediate is given. Checkpoints
allow resuming interrupted runs.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time
from collections import deque
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
TWO_PI = 2.0 * math.pi
DEFAULT_LAMBDAS = (0.0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.25, 0.5, 1.0)
DEFAULT_MODEL = "kuramoto"
DEFAULT_E_MODE = "final"
E_MODES = ("mean", "final")
GAMMA_MODELS = ("kuramoto", "alz", "sakaguchi-kuramoto")
MODEL_ALIASES = {
    "kuramoto": "kuramoto",
    "ck": "kuramoto",
    "adler-kuramoto": "kuramoto",
    "alz": "alz",
    "alonso": "alz",
    "adler-alonso": "alz",
    "sakaguchi-kuramoto": "sakaguchi-kuramoto",
    "sakaguchi": "sakaguchi-kuramoto",
    "sk": "sakaguchi-kuramoto",
}
PIP_REQUIREMENTS = ("numpy>=1.23", "matplotlib>=3.6")
MIN_PYTHON = (3, 9)
BOOTSTRAP_ENV = "TRANSITIONS_MAP_BOOTSTRAPPED"
USAGE_EPILOG = """
usage examples
--------------
  # Default Kuramoto map; 30 x 30 points for each lambda
  python3 transitions_map.py --model kuramoto --grid-size 30

  # Average spatial E over the last snapshots instead of using only the last
  python3 transitions_map.py --model kuramoto --grid-size 30 --e-mode mean

  # ALZ map with three reconnection probabilities
  python3 transitions_map.py --model alz --grid-size 20 --lambdas 0 0.5 1

  # Sakaguchi-Kuramoto map with phase lag alpha=0.2
  python3 transitions_map.py --model sakaguchi-kuramoto --phase-lag 0.2 \\
      --grid-size 20 --lambdas 0 0.5 1

model notes
-----------
  Supported models are the gamma-using phase models: kuramoto (aliases ck,
  adler-kuramoto), alz (aliases alonso, adler-alonso), and
  sakaguchi-kuramoto (aliases sakaguchi, sk). Other nco models do not use
  gamma and therefore cannot be used with this h(omega, gamma) workflow.

grid and time notes
-------------------
  --grid-size N creates an N x N (omega, gamma) grid for every lambda.
  Total points = n_omega * n_gamma * len(lambdas). The default 100x100 grid
  therefore launches 90,000 simulations with the default nine lambdas.
  --last must satisfy 0 < last < T/dt.

files and dependencies
----------------------
  Plots are prefixed by model and, for Sakaguchi-Kuramoto, nonzero alpha.
  Checkpoint CSVs are kept in runs/run_<signature>/ after success. Raw lz
  scratch files are removed unless --keep-intermediate is used. Missing
  numpy/matplotlib can be installed into a private venv with --install-deps
  or --auto-install-deps.
"""

np = None
plt = None


class HelpFormatter(
    argparse.ArgumentDefaultsHelpFormatter,
    argparse.RawDescriptionHelpFormatter,
):
    pass


def normalize_model(text: str) -> str:
    key = text.strip().lower().replace("_", "-")
    try:
        return MODEL_ALIASES[key]
    except KeyError as exc:
        raise argparse.ArgumentTypeError(
            f"unsupported model '{text}'; choose from "
            f"{', '.join(GAMMA_MODELS)} or their aliases"
        ) from exc


@dataclass(frozen=True)
class RunConfig:
    nco: Path
    lz: Path
    runs_dir: Path
    lempel_dir: Path
    plots_dir: Path
    run_root: Path
    tmp_root: Path
    lz_root: Path
    N: int
    T: int
    dt: float
    r: int
    K: float
    seed: int
    model: str
    phase_lag: float
    n_omega: int
    n_gamma: int
    omega_min: float
    omega_max: float
    gamma_min: float
    gamma_max: float
    lambdas: tuple[float, ...]
    last: int
    emc_max_block: int
    log_base: int
    emc_method: str
    e_mode: str
    zero_constant: bool
    timeout: float
    jobs: int
    keep_intermediate: bool


def lambda_tag(value: float) -> str:
    return f"{value:.6f}"


def model_tag(cfg: RunConfig) -> str:
    tag = cfg.model.replace("-", "_")
    if cfg.model == "sakaguchi-kuramoto" and cfg.phase_lag != 0.0:
        tag += f"_alpha_{lambda_tag(cfg.phase_lag)}"
    return tag


def model_title(cfg: RunConfig) -> str:
    if cfg.model == "sakaguchi-kuramoto":
        return rf"sakaguchi-kuramoto ($\alpha={cfg.phase_lag:.6g}$)"
    return cfg.model


def build_signature(args: argparse.Namespace, lambdas: tuple[float, ...]) -> str:
    payload = {
        "N": args.N,
        "T": args.T,
        "dt": args.dt,
        "r": args.r,
        "K": args.K,
        "seed": args.seed,
        "n_omega": args.n_omega,
        "n_gamma": args.n_gamma,
        "omega_min": args.omega_min,
        "omega_max": args.omega_max,
        "gamma_min": args.gamma_min,
        "gamma_max": args.gamma_max,
        "lambdas": lambdas,
        "last": args.last,
        "emc_max_block": args.emc_max_block,
        "log_base": args.log_base,
        "emc_method": args.emc_method,
        "e_mode": args.e_mode,
        "zero_constant": not args.no_zero_constant,
    }
    if args.model != DEFAULT_MODEL:
        payload["model"] = args.model
    if args.model == "sakaguchi-kuramoto" and args.phase_lag != 0.0:
        payload["phase_lag"] = args.phase_lag
    blob = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha1(blob).hexdigest()[:12]


def make_config(args: argparse.Namespace, lambdas: tuple[float, ...], signature: str) -> RunConfig:
    runs_dir = Path(args.runs_dir).resolve()
    lempel_dir = Path(args.lempel_dir).resolve()
    plots_dir = Path(args.plots_dir).resolve()
    run_root = runs_dir / f"run_{signature}"
    lz_root = lempel_dir / f"lz_{signature}"
    return RunConfig(
        nco=Path(args.nco).resolve(),
        lz=Path(args.lz).resolve(),
        runs_dir=runs_dir,
        lempel_dir=lempel_dir,
        plots_dir=plots_dir,
        run_root=run_root,
        tmp_root=run_root / "tmp",
        lz_root=lz_root,
        N=args.N,
        T=args.T,
        dt=args.dt,
        r=args.r,
        K=args.K,
        seed=args.seed,
        model=args.model,
        phase_lag=args.phase_lag,
        n_omega=args.n_omega,
        n_gamma=args.n_gamma,
        omega_min=args.omega_min,
        omega_max=args.omega_max,
        gamma_min=args.gamma_min,
        gamma_max=args.gamma_max,
        lambdas=lambdas,
        last=args.last,
        emc_max_block=args.emc_max_block,
        log_base=args.log_base,
        emc_method=args.emc_method,
        e_mode=args.e_mode,
        zero_constant=not args.no_zero_constant,
        timeout=args.timeout,
        jobs=args.jobs,
        keep_intermediate=args.keep_intermediate,
    )


def checkpoint_path(cfg: RunConfig, lam: float) -> Path:
    return cfg.run_root / f"checkpoint_lambda_{lambda_tag(lam)}.csv"


def load_checkpoint(cfg: RunConfig, path: Path) -> dict[tuple[int, int], tuple[float, float]]:
    done: dict[tuple[int, int], tuple[float, float]] = {}
    if not path.exists():
        return done
    with path.open("r") as handle:
        header = handle.readline()
        if not header.startswith("i,j,"):
            return done
        for line in handle:
            parts = line.strip().split(",")
            if len(parts) < 6:
                continue
            try:
                i = int(parts[0])
                j = int(parts[1])
                h = float(parts[4])
                e = float(parts[5])
            except ValueError:
                continue
            if 0 <= i < cfg.n_omega and 0 <= j < cfg.n_gamma:
                done[(i, j)] = (h, e)
    return done


def append_checkpoint(path: Path, i: int, j: int, omega: float, gamma: float,
                      h: float, e: float) -> None:
    with path.open("a") as handle:
        handle.write(f"{i},{j},{omega:.12g},{gamma:.12g},{h:.12g},{e:.12g}\n")
        handle.flush()


def run_process(command: list[str], timeout: float, cwd: Path | None = None) -> None:
    try:
        proc = subprocess.run(
            command,
            cwd=str(cwd) if cwd is not None else None,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=timeout,
        )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(
            f"command timed out after {timeout:g}s: {' '.join(command)}"
        ) from exc
    if proc.returncode != 0:
        stderr = (proc.stderr or "").strip()
        stdout = (proc.stdout or "").strip()
        detail = stderr if stderr else stdout
        raise RuntimeError(
            f"command failed ({proc.returncode}): {' '.join(command)}\n{detail}"
        )


def python_dependency_status() -> dict[str, tuple[bool, str]]:
    status: dict[str, tuple[bool, str]] = {}
    for name in ("numpy", "matplotlib"):
        try:
            module = __import__(name)
            status[name] = (True, getattr(module, "__version__", "unknown"))
        except Exception as error:
            detail = str(error).splitlines()[0] if str(error) else type(error).__name__
            status[name] = (False, detail)
    return status


def load_python_dependencies() -> None:
    global np, plt
    import numpy as numpy_module
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as pyplot_module
    np = numpy_module
    plt = pyplot_module


def probe_executable(path: Path) -> tuple[bool, str]:
    if not path.is_file():
        return False, "not found"
    if not os.access(path, os.X_OK):
        return False, "not executable"
    try:
        proc = subprocess.run(
            [str(path), "--version"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=20,
        )
    except Exception as error:
        return False, str(error)
    if proc.returncode != 0:
        detail = (proc.stderr or proc.stdout or "").strip()
        return False, detail or f"exit status {proc.returncode}"
    detail = (proc.stdout or proc.stderr or "").strip().splitlines()
    return True, detail[0] if detail else "ok"


def report_dependencies(args: argparse.Namespace) -> int:
    print("Runtime dependency check")
    python_ok = sys.version_info >= MIN_PYTHON
    print(
        f"  Python: {platform.python_version()} "
        f"({'ok' if python_ok else 'need >= 3.9'})"
    )
    status = python_dependency_status()
    modules_ok = True
    for name in ("numpy", "matplotlib"):
        present, detail = status[name]
        modules_ok = modules_ok and present
        print(f"  {name}: {detail} ({'ok' if present else 'missing'})")
    executables_ok = True
    for label, path in (("nco", Path(args.nco)), ("lzcomplexity", Path(args.lz))):
        ok, detail = probe_executable(path)
        executables_ok = executables_ok and ok
        print(f"  {label}: {detail} ({'ok' if ok else 'unusable'})")
    if platform.system().lower() != "linux" or platform.machine().lower() not in (
        "x86_64",
        "amd64",
    ):
        print(
            "  note: the bundled executables target Linux x86-64; "
            "replace them if this machine differs"
        )
    print(f"  auto-install venv: {desired_venv_dir(args)}")
    return 0 if python_ok and modules_ok and executables_ok else 1


def desired_venv_dir(args: argparse.Namespace) -> Path:
    if args.deps_dir:
        return Path(args.deps_dir).expanduser().resolve()
    cache = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache"))
    return cache / "transitions_map" / (
        f"venv-py{sys.version_info.major}.{sys.version_info.minor}"
    )


def venv_python(venv_dir: Path) -> Path:
    if os.name == "nt":
        return venv_dir / "Scripts" / "python.exe"
    return venv_dir / "bin" / "python"


def bootstrap_dependencies(args: argparse.Namespace) -> None:
    venv_dir = desired_venv_dir(args)
    venv_dir.mkdir(parents=True, exist_ok=True)
    python_path = venv_python(venv_dir)

    if not python_path.exists():
        print(f"Creating virtual environment at {venv_dir}", flush=True)
        proc = subprocess.run([sys.executable, "-m", "venv", str(venv_dir)])
        if proc.returncode != 0 or not python_path.exists():
            raise SystemExit(
                "Could not create a virtual environment. Install the venv module "
                "or create one manually, for example:\n"
                "  sudo apt install python3-venv python3-pip\n"
                "  python3 -m venv ~/venvs/transitions\n"
                "then re-run with --deps-dir ~/venvs/transitions"
            )

    probe = subprocess.run(
        [str(python_path), "-c", "import numpy, matplotlib"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if probe.returncode != 0:
        pip_probe = subprocess.run(
            [str(python_path), "-m", "pip", "--version"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        if pip_probe.returncode != 0:
            subprocess.run([str(python_path), "-m", "ensurepip", "--upgrade"])
        requirements = " ".join(PIP_REQUIREMENTS)
        print(f"Installing Python dependencies: {requirements}", flush=True)
        proc = subprocess.run(
            [
                str(python_path),
                "-m",
                "pip",
                "install",
                "--disable-pip-version-check",
                "--upgrade-strategy",
                "only-if-needed",
                *PIP_REQUIREMENTS,
            ]
        )
        if proc.returncode != 0:
            raise SystemExit(
                "Dependency installation failed. Check network/proxy settings or "
                "install numpy and matplotlib manually, then re-run."
            )
        probe = subprocess.run(
            [str(python_path), "-c", "import numpy, matplotlib"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        if probe.returncode != 0:
            raise SystemExit(
                "Dependencies were installed but still cannot be imported:\n"
                + (probe.stderr or probe.stdout).strip()
            )

    environment = os.environ.copy()
    environment[BOOTSTRAP_ENV] = "1"
    print(f"Re-executing with {python_path}", flush=True)
    os.execve(
        str(python_path),
        [str(python_path), str(Path(__file__).resolve()), *sys.argv[1:]],
        environment,
    )


def ensure_runtime_dependencies(args: argparse.Namespace) -> None:
    if sys.version_info < MIN_PYTHON:
        raise SystemExit("Python 3.9 or newer is required")
    status = python_dependency_status()
    missing = [name for name, (present, _) in status.items() if not present]
    if not missing:
        load_python_dependencies()
        return
    if os.environ.get(BOOTSTRAP_ENV) == "1":
        details = "; ".join(f"{name}: {status[name][1]}" for name in missing)
        raise SystemExit(f"Dependencies remain unavailable after bootstrap: {details}")
    packages = " ".join(PIP_REQUIREMENTS)
    interactive = sys.stdin.isatty() and sys.stdout.isatty()
    if not (args.install_deps or args.auto_install_deps):
        if not interactive:
            raise SystemExit(
                f"Missing Python dependencies: {', '.join(missing)}.\n"
                f"Re-run with --install-deps or --auto-install-deps to install "
                f"{packages} into {desired_venv_dir(args)}."
            )
        answer = input(
            f"Missing Python dependencies: {', '.join(missing)}.\n"
            f"Install {packages} into {desired_venv_dir(args)}? [y/N] "
        )
        if answer.strip().lower() not in ("y", "yes"):
            raise SystemExit(
                "Dependencies not installed. Re-run with --install-deps when ready."
            )
    bootstrap_dependencies(args)


def analyse_point(cfg: RunConfig, lam: float, li: int, i: int, omega: float,
                  j: int, gamma: float) -> tuple[int, int, int, float, float]:
    task_name = f"l{li}_o{i}_g{j}"
    task_dir = Path(tempfile.mkdtemp(prefix=task_name + "_", dir=str(cfg.tmp_root)))
    lz_input = cfg.lz_root / f"{task_name}.txt"
    lz_output = cfg.lz_root / f"{task_name}.json"
    time_steps = int(round(cfg.T / cfg.dt))
    transient = time_steps - cfg.last
    try:
        command = [
            str(cfg.nco),
            "-M", cfg.model,
            "-Gr", f"{lam:.12g}",
            "-N", str(cfg.N),
            "-T", str(cfg.T),
            "-d", f"{cfg.dt:.12g}",
            "-r", str(cfg.r),
            "-w", f"{omega:.12g}",
            "-g", f"{gamma:.12g}",
            "-k", f"{cfg.K:.12g}",
            "-a", "sin",
            "-b", "True",
            "-t", "Only",
            "-x", str(transient),
            "--seed", str(cfg.seed),
            "-p", f"{task_dir}{os.sep}",
        ]
        if cfg.model == "sakaguchi-kuramoto":
            command.extend(["--phase-lag", f"{cfg.phase_lag:.12g}"])
        run_process(command, cfg.timeout, task_dir)

        files = sorted(task_dir.glob("transposed_binarized_*.dat"))
        if len(files) != 1:
            raise RuntimeError(f"expected one nco output file, found {len(files)}")
        rows = files[0].read_text().splitlines()
        if len(rows) != cfg.N:
            raise RuntimeError(f"expected {cfg.N} oscillator rows, found {len(rows)}")

        spatial: list[str] = []
        for t in range(cfg.last):
            chars = []
            for row in rows:
                if len(row) != cfg.last:
                    raise RuntimeError(
                        f"expected {cfg.last} timesteps per oscillator, found {len(row)}"
                    )
                chars.append(row[t])
            spatial.append("".join(chars))

        if cfg.zero_constant:
            analysed = [seq for seq in spatial if "0" in seq and "1" in seq]
        else:
            analysed = spatial

        h_values: list[float] = []
        e_values: list[float] = []
        if analysed:
            lz_input.write_text("\n".join(analysed) + "\n")
            lz_command = [
                str(cfg.lz),
                str(lz_input),
                "-F", "TXT",
                "-m",
                "-l", str(cfg.log_base),
                f"-e={cfg.emc_max_block}",
                "--emc-method", cfg.emc_method,
                "-j", "1",
                "-o", str(lz_output),
            ]
            run_process(lz_command, cfg.timeout, cfg.lz_root)
            try:
                report = json.loads(lz_output.read_text())
            except json.JSONDecodeError as exc:
                raise RuntimeError(f"invalid lzcomplexity JSON: {lz_output}") from exc
            sequences = report.get("sequences")
            if not isinstance(sequences, list) or len(sequences) != len(analysed):
                raise RuntimeError(
                    f"lzcomplexity returned "
                    f"{len(sequences) if isinstance(sequences, list) else 'no'} "
                    f"sequences for {len(analysed)} inputs"
                )
            for entry in sequences:
                h_values.append(float(entry["lz76EntropyDensity"]))
                e_values.append(float(entry["emc"]["value"]))

        per_time: list[tuple[float, float]] = []
        cursor = 0
        for seq in spatial:
            is_mixed = "0" in seq and "1" in seq
            if cfg.zero_constant and not is_mixed:
                per_time.append((0.0, 0.0))
            else:
                per_time.append((h_values[cursor], e_values[cursor]))
                cursor += 1

        h_mean = float(np.mean([pair[0] for pair in per_time]))
        if cfg.e_mode == "final":
            e_mean = float(per_time[-1][1])
        else:
            e_mean = float(np.mean([pair[1] for pair in per_time]))
        return li, i, j, h_mean, e_mean
    finally:
        shutil.rmtree(task_dir, ignore_errors=True)
        if not cfg.keep_intermediate:
            lz_input.unlink(missing_ok=True)
            lz_output.unlink(missing_ok=True)


class ProgressReporter:
    def __init__(self, total: int, n_lambdas: int, interval: float | None,
                 enabled: bool) -> None:
        self.total = max(1, total)
        self.n_lambdas = max(1, n_lambdas)
        self.enabled = enabled
        self.stream = sys.stdout
        self.tty = self.stream.isatty()
        self.interval = interval if interval is not None else (0.1 if self.tty else 10.0)
        self.use_color = bool(self.tty and not os.environ.get("NO_COLOR"))
        encoding = (self.stream.encoding or "").lower()
        self.unicode = encoding == "" or "utf" in encoding
        self.width = max(40, shutil.get_terminal_size((120, 20)).columns)
        self.start = time.monotonic()
        self.last_draw = 0.0
        self.samples: deque[tuple[float, int]] = deque()
        self.closed = False

    def _bar(self, fraction: float, width: int) -> str:
        fraction = min(1.0, max(0.0, fraction))
        filled = int(round(width * fraction))
        full = "█" if self.unicode else "#"
        empty = "░" if self.unicode else "-"
        return full * filled + empty * (width - filled)

    @staticmethod
    def _time_text(seconds: float) -> str:
        if not math.isfinite(seconds) or seconds < 0:
            return "--:--:--"
        total = int(round(seconds))
        hours, remainder = divmod(total, 3600)
        minutes, seconds_left = divmod(remainder, 60)
        if hours >= 100:
            return f"{hours}h{minutes:02d}m"
        return f"{hours:02d}:{minutes:02d}:{seconds_left:02d}"

    @staticmethod
    def _value(value: float | None, spec: str) -> str:
        if value is None or (isinstance(value, float) and not math.isfinite(value)):
            return "-"
        return format(value, spec)

    def _format(self, global_done: int, lam_idx: int, lam: float, lam_done: int,
                lam_total: int, omega: float | None, gamma: float | None,
                h: float | None, e: float | None, elapsed: float,
                rate: float, eta: float) -> str:
        overall_fraction = global_done / self.total
        lambda_fraction = lam_done / lam_total if lam_total > 0 else 1.0
        overall_bar = self._bar(overall_fraction, 20)
        lambda_bar = self._bar(lambda_fraction, 10)
        segments = [
            f"[{overall_bar}] {overall_fraction * 100:5.1f}% "
            f"{global_done}/{self.total}",
            f"lambda {lam_idx}/{self.n_lambdas}={lam:.6g} "
            f"[{lambda_bar}] {lam_done}/{lam_total}",
            f"omega={self._value(omega, '.4f')} "
            f"gamma={self._value(gamma, '.4f')} "
            f"h={self._value(h, '.4f')} E={self._value(e, '.4f')}",
            f"{rate:.2f} pt/s elapsed={self._time_text(elapsed)} "
            f"ETA={self._time_text(eta)}",
        ]
        while len(" | ".join(segments)) > self.width and len(segments) > 1:
            segments.pop()
        line = " | ".join(segments)
        if len(line) > self.width:
            line = line[: max(0, self.width - 3)] + "..."
        if self.use_color:
            line = line.replace(
                f"[{overall_bar}]", f"[\x1b[32m{overall_bar}\x1b[0m]", 1
            )
            line = line.replace(
                f"[{lambda_bar}]", f"[\x1b[36m{lambda_bar}\x1b[0m]", 1
            )
        return line

    def update(self, global_done: int, lam_idx: int, lam: float, lam_done: int,
               lam_total: int, omega: float | None, gamma: float | None,
               h: float | None, e: float | None, force: bool = False) -> None:
        if not self.enabled:
            return
        now = time.monotonic()
        self.samples.append((now, global_done))
        while len(self.samples) > 1 and now - self.samples[0][0] > 30.0:
            self.samples.popleft()
        if not force and now - self.last_draw < self.interval:
            return
        self.last_draw = now
        if len(self.samples) >= 2:
            first_time, first_done = self.samples[0]
            rate = (
                (global_done - first_done) / (now - first_time)
                if now > first_time
                else 0.0
            )
        else:
            rate = 0.0
        remaining = max(0, self.total - global_done)
        eta = remaining / rate if rate > 0 else float("inf")
        elapsed = now - self.start
        line = self._format(
            global_done,
            lam_idx,
            lam,
            lam_done,
            lam_total,
            omega,
            gamma,
            h,
            e,
            elapsed,
            rate,
            eta,
        )
        if self.tty:
            self.stream.write("\r" + line + "\x1b[K")
        else:
            self.stream.write(line + "\n")
        self.stream.flush()

    def finish(self) -> None:
        if self.closed:
            return
        self.closed = True
        if self.enabled and self.tty:
            self.stream.write("\n")
            self.stream.flush()


def compute_maps(cfg: RunConfig, progress_interval: float | None,
                 progress_enabled: bool) -> tuple[list[np.ndarray], list[np.ndarray]]:
    omegas = np.linspace(cfg.omega_min, cfg.omega_max, cfg.n_omega)
    gammas = np.linspace(cfg.gamma_min, cfg.gamma_max, cfg.n_gamma)
    h_maps: list[np.ndarray] = []
    e_maps: list[np.ndarray] = []

    preloaded = {
        lam: load_checkpoint(cfg, checkpoint_path(cfg, lam)) for lam in cfg.lambdas
    }
    global_done = sum(len(done) for done in preloaded.values())
    global_total = len(cfg.lambdas) * cfg.n_omega * cfg.n_gamma
    reporter = ProgressReporter(
        global_total, len(cfg.lambdas), progress_interval, progress_enabled
    )
    try:
        for li, lam in enumerate(cfg.lambdas):
            checkpoint = checkpoint_path(cfg, lam)
            if not checkpoint.exists():
                checkpoint.write_text("i,j,omega,gamma,h,E\n")
            done = preloaded[lam]
            h_map = np.full((cfg.n_gamma, cfg.n_omega), np.nan, dtype=float)
            e_map = np.full((cfg.n_gamma, cfg.n_omega), np.nan, dtype=float)
            for (i, j), (h, e) in done.items():
                h_map[j, i] = h
                e_map[j, i] = e

            pending = []
            for j, gamma in enumerate(gammas):
                for i, omega in enumerate(omegas):
                    if (i, j) not in done:
                        pending.append((i, float(omega), j, float(gamma)))

            total = len(pending)
            lam_total = cfg.n_omega * cfg.n_gamma
            lam_done = len(done)
            if not reporter.enabled:
                print(
                    f"[lambda={lam:.6g}] {lam_done}/{lam_total} points already "
                    f"done; {total} pending",
                    flush=True,
                )
            reporter.update(
                global_done, li + 1, lam, lam_done, lam_total,
                None, None, None, None, force=True,
            )
            last_omega = None
            last_gamma = None
            last_h = None
            last_e = None
            if total:
                pool = ThreadPoolExecutor(max_workers=cfg.jobs)
                futures = {
                    pool.submit(analyse_point, cfg, lam, li, i, omega, j, gamma):
                    (i, omega, j, gamma)
                    for i, omega, j, gamma in pending
                }
                try:
                    for future in as_completed(futures):
                        i, omega, j, gamma = futures[future]
                        _, ri, rj, h_mean, e_mean = future.result()
                        h_map[rj, ri] = h_mean
                        e_map[rj, ri] = e_mean
                        done[(ri, rj)] = (h_mean, e_mean)
                        append_checkpoint(
                            checkpoint, ri, rj, omega, gamma, h_mean, e_mean
                        )
                        global_done += 1
                        lam_done += 1
                        last_omega = omega
                        last_gamma = gamma
                        last_h = h_mean
                        last_e = e_mean
                        reporter.update(
                            global_done, li + 1, lam, lam_done, lam_total,
                            omega, gamma, h_mean, e_mean,
                        )
                except BaseException:
                    for future in futures:
                        future.cancel()
                    pool.shutdown(wait=False, cancel_futures=True)
                    raise
                else:
                    pool.shutdown(wait=True)
                reporter.update(
                    global_done, li + 1, lam, lam_done, lam_total,
                    last_omega, last_gamma, last_h, last_e, force=True,
                )

            if np.isnan(h_map).any() or np.isnan(e_map).any():
                missing = int(np.isnan(h_map).sum())
                raise RuntimeError(
                    f"lambda={lam:.6g}: {missing} grid points remain uncomputed"
                )
            h_maps.append(h_map)
            e_maps.append(e_map)
    finally:
        reporter.finish()

    return h_maps, e_maps


def map_limits(maps: list[np.ndarray], robust: bool) -> tuple[float, float]:
    stacked = np.stack(maps)
    if robust:
        vmin, vmax = np.nanpercentile(stacked, [1.0, 99.0])
    else:
        vmin = float(np.nanmin(stacked))
        vmax = float(np.nanmax(stacked))
    if not np.isfinite(vmin) or not np.isfinite(vmax) or vmin == vmax:
        return 0.0, 1.0
    return float(vmin), float(vmax)


def draw_reference(ax: plt.Axes, cfg: RunConfig) -> None:
    x = np.linspace(cfg.omega_min, cfg.omega_max, 400)
    ax.plot(x, x, color="0.65", linestyle=":", linewidth=0.9, label=r"$\gamma=\omega$")
    y = np.sqrt(x * x + (2.0 * cfg.K) ** 2)
    mask = (y >= cfg.gamma_min) & (y <= cfg.gamma_max)
    if mask.any():
        ax.plot(x[mask], y[mask], color="0.35", linestyle="--", linewidth=0.9,
                label="ring stability")


def plot_single(values: np.ndarray, label: str, cmap: str, vmin: float, vmax: float,
                lam: float, cfg: RunConfig, stem: Path, dpi: int,
                reference_lines: bool) -> None:
    fig, ax = plt.subplots(figsize=(6.4, 5.4))
    image = ax.imshow(
        values,
        origin="lower",
        extent=[cfg.omega_min, cfg.omega_max, cfg.gamma_min, cfg.gamma_max],
        aspect="equal",
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        interpolation="nearest",
    )
    ax.set_xlabel(r"$\omega$")
    ax.set_ylabel(r"$\gamma$")
    ax.set_title(f"{model_title(cfg)}  " + rf"$\lambda={lam:.6g}$")
    if reference_lines:
        draw_reference(ax, cfg)
        ax.legend(loc="upper left", fontsize=7, framealpha=0.75)
    fig.colorbar(image, ax=ax, label=label)
    fig.tight_layout()
    fig.savefig(Path(f"{stem}.png"), dpi=dpi)
    fig.savefig(Path(f"{stem}.pdf"))
    plt.close(fig)


def plot_combined(maps: list[np.ndarray], label: str, cmap: str, vmin: float, vmax: float,
                  cfg: RunConfig, stem: Path, dpi: int, reference_lines: bool) -> None:
    n_panels = len(maps)
    ncols = 3
    nrows = int(math.ceil(n_panels / ncols))
    fig, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(4.1 * ncols, 3.6 * nrows),
        sharex=True,
        sharey=True,
        constrained_layout=True,
    )
    axes_flat = np.atleast_1d(axes).ravel()
    for ax, lam, values in zip(axes_flat, cfg.lambdas, maps):
        image = ax.imshow(
            values,
            origin="lower",
            extent=[cfg.omega_min, cfg.omega_max, cfg.gamma_min, cfg.gamma_max],
            aspect="equal",
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
            interpolation="nearest",
        )
        ax.set_title(rf"$\lambda={lam:.6g}$", fontsize=10)
        if reference_lines:
            draw_reference(ax, cfg)
        ax.set_xlabel(r"$\omega$")
        ax.set_ylabel(r"$\gamma$")
    for ax in axes_flat[n_panels:]:
        ax.set_visible(False)
    fig.suptitle(model_title(cfg))
    fig.colorbar(image, ax=axes_flat.tolist(), label=label, shrink=0.9)
    fig.savefig(Path(f"{stem}.png"), dpi=dpi)
    fig.savefig(Path(f"{stem}.pdf"))
    plt.close(fig)


def make_plots(cfg: RunConfig, h_maps: list[np.ndarray], e_maps: list[np.ndarray],
               dpi: int, robust_scale: bool, reference_lines: bool) -> None:
    cfg.plots_dir.mkdir(parents=True, exist_ok=True)
    h_min, h_max = map_limits(h_maps, robust_scale)
    e_min, e_max = map_limits(e_maps, robust_scale)

    e_label = (
        r"$E$ (final snapshot)"
        if cfg.e_mode == "final"
        else rf"$E$ (mean of last {cfg.last})"
    )
    e_stack = np.stack(e_maps)
    e_spread = float(np.nanmax(e_stack) - np.nanmin(e_stack))
    if e_stack.size > 1 and (not math.isfinite(e_spread) or e_spread == 0.0):
        print(
            "Warning: E is constant across all selected points; E maps will be "
            "uniform. Try --e-mode mean or --emc-method shuffle.",
            flush=True,
        )

    tag = model_tag(cfg)
    for lam, h_map, e_map in zip(cfg.lambdas, h_maps, e_maps):
        lam_tag = lambda_tag(lam)
        plot_single(h_map, r"$h$", "viridis", h_min, h_max, lam, cfg,
                    cfg.plots_dir / f"h_{tag}_lambda_{lam_tag}", dpi, reference_lines)
        plot_single(e_map, e_label, "magma", e_min, e_max, lam, cfg,
                    cfg.plots_dir / f"E_{tag}_lambda_{lam_tag}", dpi, reference_lines)

    plot_combined(h_maps, r"$h$", "viridis", h_min, h_max, cfg,
                  cfg.plots_dir / f"h_maps_{tag}_by_lambda", dpi, reference_lines)
    plot_combined(e_maps, e_label, "magma", e_min, e_max, cfg,
                  cfg.plots_dir / f"E_maps_{tag}_by_lambda", dpi, reference_lines)
    print(f"Plots written to {cfg.plots_dir}", flush=True)


def parse_args(argv: list[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Spatial LZ h/E maps of Adler-Kuramoto-family phase models "
            "on rewired rings."
        ),
        formatter_class=HelpFormatter,
        epilog=USAGE_EPILOG,
    )
    parser.add_argument("--nco", default=str(SCRIPT_DIR / "executables" / "nco"),
                        help="path to the nco executable")
    parser.add_argument(
        "--lz",
        default=str(SCRIPT_DIR / "executables" / "lzcomplexity-v3.0.0-linux-x86_64"),
        help="path to the lzcomplexity executable",
    )
    parser.add_argument("--runs-dir", default=str(SCRIPT_DIR / "runs"),
                        help="checkpoint directory; per-lambda CSVs are kept here")
    parser.add_argument("--lempel-dir", default=str(SCRIPT_DIR / "lempel"),
                        help="temporary lzcomplexity input/output directory")
    parser.add_argument("--plots-dir", default=str(SCRIPT_DIR / "plots"),
                        help="final plot directory")
    parser.add_argument("--N", type=int, default=500, help="number of oscillators")
    parser.add_argument("--T", type=int, default=2000, help="total integration time")
    parser.add_argument("--dt", type=float, default=1.0, help="integration step")
    parser.add_argument("--r", type=int, default=1, help="ring coupling range")
    parser.add_argument("--K", type=float, default=1.0, help="coupling strength")
    parser.add_argument("--seed", type=int, default=1, help="random seed")
    parser.add_argument("--model", type=normalize_model, default=DEFAULT_MODEL,
                        metavar="NAME",
                        help="oscillator model: kuramoto (ck, adler-kuramoto), "
                             "alz (alonso, adler-alonso), or sakaguchi-kuramoto "
                             "(sakaguchi, sk)")
    parser.add_argument("--phase-lag", type=float, default=0.0,
                        help="Sakaguchi-Kuramoto phase lag alpha; only valid with "
                             "--model sakaguchi-kuramoto")
    parser.add_argument("--grid-size", type=int, default=None,
                        help="N x N grid per lambda; overridden per axis by "
                             "--n-omega/--n-gamma")
    parser.add_argument("--n-omega", type=int, default=None,
                        help="omega grid points; overrides --grid-size")
    parser.add_argument("--n-gamma", type=int, default=None,
                        help="gamma grid points; overrides --grid-size")
    parser.add_argument("--omega-min", type=float, default=0.0, help="minimum omega")
    parser.add_argument("--omega-max", type=float, default=TWO_PI, help="maximum omega")
    parser.add_argument("--gamma-min", type=float, default=0.0, help="minimum gamma")
    parser.add_argument("--gamma-max", type=float, default=TWO_PI, help="maximum gamma")
    parser.add_argument("--lambdas", type=float, nargs="+", default=list(DEFAULT_LAMBDAS),
                        help="ring-reconnection probabilities")
    parser.add_argument("--last", type=int, default=100,
                        help="number of final time steps used for spatial h/E")
    parser.add_argument("--emc-max-block", type=int, default=8,
                        help="maximum block size for the Chao-Shen E estimator")
    parser.add_argument("--log-base", type=int, default=2, help="logarithm base")
    parser.add_argument("--emc-method", default="chao-shen",
                        choices=("chao-shen", "shuffle"),
                        help="effective measure complexity estimator")
    parser.add_argument("--e-mode", default=DEFAULT_E_MODE, choices=E_MODES,
                        help="E aggregation: 'final' uses the last spatial "
                             "snapshot; 'mean' averages over --last snapshots")
    parser.add_argument("--jobs", type=int, default=max(1, min(32, os.cpu_count() or 1)),
                        help="number of concurrent parameter points")
    parser.add_argument("--timeout", type=float, default=600.0,
                        help="per-command timeout in seconds")
    parser.add_argument("--dpi", type=int, default=300, help="PNG resolution")
    parser.add_argument("--fresh", action="store_true",
                        help="discard an existing checkpoint for this configuration")
    parser.add_argument("--keep-intermediate", action="store_true",
                        help="keep LZ input/output files after success; "
                             "checkpoint CSVs are always kept")
    parser.add_argument("--robust-scale", action="store_true",
                        help="use 1st/99th percentiles for shared color limits")
    parser.add_argument("--no-reference-lines", action="store_true",
                        help="do not draw the CK-ring reference curves")
    parser.add_argument("--no-zero-constant", action="store_true",
                        help="use raw LZ values for spatially constant snapshots")
    parser.add_argument("--no-progress", action="store_true",
                        help="disable the live progress display")
    parser.add_argument("--progress-interval", type=float, default=None,
                        help="progress refresh interval in seconds")
    parser.add_argument("--check-deps", action="store_true",
                        help="report Python and executable dependencies, then exit")
    parser.add_argument("--install-deps", action="store_true",
                        help="install missing Python dependencies into a venv")
    parser.add_argument("--auto-install-deps", action="store_true",
                        help="install missing Python dependencies without prompting")
    parser.add_argument("--deps-dir", default=None,
                        help="virtual-environment directory for auto-installed packages")
    return parser.parse_args(argv)


def resolve_grid(args: argparse.Namespace) -> None:
    if args.grid_size is not None:
        if args.grid_size <= 0:
            raise SystemExit("--grid-size must be positive")
        base = args.grid_size
    else:
        base = 100
    if args.n_omega is None:
        args.n_omega = base
    if args.n_gamma is None:
        args.n_gamma = base


def validate(args: argparse.Namespace, lambdas: tuple[float, ...]) -> None:
    if args.model not in GAMMA_MODELS:
        raise SystemExit(
            f"unsupported model '{args.model}'; choose from "
            f"{', '.join(GAMMA_MODELS)}"
        )
    if not math.isfinite(args.phase_lag):
        raise SystemExit("--phase-lag must be finite")
    if args.model != "sakaguchi-kuramoto" and args.phase_lag != 0.0:
        raise SystemExit(
            "--phase-lag is only valid with --model sakaguchi-kuramoto"
        )
    if args.N <= 0 or args.T <= 0 or args.dt <= 0:
        raise SystemExit("N, T and dt must be positive")
    if args.n_omega <= 0 or args.n_gamma <= 0:
        raise SystemExit("grid sizes must be positive")
    if args.last <= 0:
        raise SystemExit("--last must be positive")
    if args.progress_interval is not None and args.progress_interval < 0:
        raise SystemExit("--progress-interval must be non-negative")
    steps = int(round(args.T / args.dt))
    if args.last >= steps:
        raise SystemExit("--last must be smaller than T/dt")
    if any(lam < 0.0 or lam > 1.0 for lam in lambdas):
        raise SystemExit("all lambdas must lie in [0, 1]")
    if not Path(args.nco).is_file():
        raise SystemExit(f"nco executable not found: {args.nco}")
    if not os.access(args.nco, os.X_OK):
        raise SystemExit(f"nco is not executable: {args.nco}")
    if not Path(args.lz).is_file():
        raise SystemExit(f"lzcomplexity executable not found: {args.lz}")
    if not os.access(args.lz, os.X_OK):
        raise SystemExit(f"lzcomplexity is not executable: {args.lz}")


def main(argv: list[str] | None = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    if args.check_deps:
        return report_dependencies(args)
    ensure_runtime_dependencies(args)
    resolve_grid(args)
    lambdas = tuple(dict.fromkeys(float(lam) for lam in args.lambdas))
    validate(args, lambdas)
    signature = build_signature(args, lambdas)
    cfg = make_config(args, lambdas, signature)

    if args.fresh:
        shutil.rmtree(cfg.run_root, ignore_errors=True)
        shutil.rmtree(cfg.lz_root, ignore_errors=True)
    cfg.tmp_root.mkdir(parents=True, exist_ok=True)
    cfg.lz_root.mkdir(parents=True, exist_ok=True)
    cfg.plots_dir.mkdir(parents=True, exist_ok=True)

    total_points = len(cfg.lambdas) * cfg.n_omega * cfg.n_gamma
    print(
        f"grid={cfg.n_omega}x{cfg.n_gamma} lambdas={len(cfg.lambdas)} "
        f"points={total_points} N={cfg.N} T={cfg.T} dt={cfg.dt} "
        f"last={cfg.last} jobs={cfg.jobs} model={cfg.model} "
        f"alpha={cfg.phase_lag:g} e_mode={cfg.e_mode} emc={cfg.emc_method}",
        flush=True,
    )
    print(
        f"nco={cfg.nco}\nlz={cfg.lz}\nrun={cfg.run_root}\nplots={cfg.plots_dir}",
        flush=True,
    )

    reference_lines = not args.no_reference_lines and cfg.model == "kuramoto"
    if not args.no_reference_lines and cfg.model != "kuramoto":
        print(
            f"Reference lines are CK-ring specific; skipped for model "
            f"{cfg.model}.",
            flush=True,
        )

    started = time.monotonic()
    h_maps, e_maps = compute_maps(
        cfg, args.progress_interval, not args.no_progress
    )
    make_plots(cfg, h_maps, e_maps, args.dpi, args.robust_scale,
               reference_lines)

    if args.keep_intermediate:
        print(
            f"Intermediate files kept: {cfg.run_root} and {cfg.lz_root}",
            flush=True,
        )
    else:
        shutil.rmtree(cfg.tmp_root, ignore_errors=True)
        shutil.rmtree(cfg.lz_root, ignore_errors=True)
        print(
            f"CSV checkpoints kept in {cfg.run_root}; LZ scratch removed.",
            flush=True,
        )

    elapsed = time.monotonic() - started
    print(f"Finished in {elapsed:.1f}s.", flush=True)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        print("\nInterrupted; checkpoints were kept for resuming.", file=sys.stderr)
        sys.exit(130)
    except Exception as error:
        print(f"Error: {error}", file=sys.stderr)
        sys.exit(1)
