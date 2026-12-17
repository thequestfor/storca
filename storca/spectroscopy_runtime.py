"""Durable, single-process local spectroscopy campaign execution.

Reservation is written before launch. Unknown/interrupted attempts are never
silently retried or refunded. This runner is opt-in and does not alter unrelated
stability calculations. It launches no process merely by constructing a budget.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from contextlib import ExitStack
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import signal
import shutil
import subprocess
import time

import psutil


@dataclass(frozen=True)
class SpectroscopyBudget:
    maximum_invocations: int = 24
    maximum_cores: int = 8
    maximum_memory_bytes: int = 16 * 1024**3
    process_seconds: float = 6 * 3600
    total_seconds: float = 48 * 3600
    initial_free_bytes: int = 20 * 1024**3
    minimum_free_bytes: int = 10 * 1024**3
    allowed_kinds: tuple[str, ...] = ("gradient_dipole",)

    def __post_init__(self):
        for key in ("maximum_invocations", "maximum_cores", "maximum_memory_bytes"):
            value = getattr(self, key)
            if not isinstance(value, int) or isinstance(value, bool) or value < 1:
                raise ValueError(f"Invalid {key}")
        for key in ("process_seconds", "total_seconds", "initial_free_bytes", "minimum_free_bytes"):
            value = getattr(self, key)
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"Invalid {key}")
        if self.initial_free_bytes < self.minimum_free_bytes or not self.allowed_kinds:
            raise ValueError("Invalid disk thresholds or allowed kinds")


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class SpectroscopyRuntime:
    def __init__(self, path: Path, *, campaign_id: str, budget: SpectroscopyBudget | None = None,
                 allocation_id: str | None = None):
        self.path = Path(path).resolve()
        self.campaign_id = campaign_id
        self.budget = budget or SpectroscopyBudget()
        self.allocation_id = allocation_id
        self._root_payload = None
        if not campaign_id:
            raise ValueError("A persistent campaign identity is required")
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with self._lock():
            if not self.path.exists():
                if allocation_id:
                    raise RuntimeError("Additional allocation requires an existing campaign ledger")
                if shutil.disk_usage(self.path.parent).free < self.budget.initial_free_bytes:
                    raise RuntimeError("Insufficient initial campaign disk space")
                self._write({"schema_version": 1, "campaign_id": campaign_id,
                             "budget": self._policy(), "attempts": []})
            self._read()

    def _policy(self):
        return json.loads(json.dumps(asdict(self.budget)))

    def _lock(self):
        # Never unlink a flock file: competing opens must share one inode.
        class Lock:
            def __enter__(inner):
                inner.file = self.path.with_suffix(self.path.suffix + ".lock").open("a+")
                try:
                    fcntl.flock(inner.file, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    inner.file.close()
                    raise RuntimeError("Spectroscopy campaign already has an active executor")
            def __exit__(inner, *args):
                inner.file.close()
        return Lock()

    def _read(self):
        payload = json.loads(self.path.read_text())
        self._root_payload = None
        if self.allocation_id:
            if payload.get("campaign_id") != self.campaign_id:
                raise RuntimeError("Campaign identity differs")
            self._root_payload = payload
            payload = payload.get("additional_allocations", {}).get(self.allocation_id, {})
        if (payload.get("schema_version") != 1 or payload.get("campaign_id") != self.campaign_id
                or payload.get("budget") != self._policy()):
            raise RuntimeError("Campaign identity or immutable budget differs")
        if not isinstance(payload.get("attempts"), list):
            raise RuntimeError("Invalid campaign attempts")
        return payload

    def _write(self, payload):
        if self.allocation_id and self._root_payload is not None:
            self._root_payload["additional_allocations"][self.allocation_id] = payload
            payload = self._root_payload
        temporary = self.path.with_suffix(self.path.suffix + ".tmp")
        with temporary.open("w") as handle:
            json.dump(payload, handle, indent=2, sort_keys=True, allow_nan=False)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        temporary.replace(self.path)

    def register_allocation(self, allocation_id: str, budget: SpectroscopyBudget, *, authorization: dict):
        """Append a separately user-approved allowance without resetting spending."""
        if self.allocation_id or not allocation_id or not authorization:
            raise ValueError("Register additional allocations on the primary campaign with explicit authorization")
        with self._lock():
            state = self._read()
            policy = json.loads(json.dumps(asdict(budget)))
            allocations = state.setdefault("additional_allocations", {})
            if allocation_id in allocations:
                retained = allocations[allocation_id]
                if retained["budget"] != policy or retained["authorization"] != authorization:
                    raise RuntimeError("Additional authorization or immutable budget differs")
                return
            allocations[allocation_id] = {"schema_version": 1, "campaign_id": self.campaign_id,
                                          "budget": policy, "authorization": authorization, "attempts": []}
            self._write(state)

    def snapshot(self):
        with self._lock():
            payload = self._read()
            charged = sum(a.get("elapsed_seconds", a["timeout_seconds"]) for a in payload["attempts"])
            return {**payload, "invocations_used": len(payload["attempts"]),
                    "charged_seconds": charged,
                    "remaining_seconds": max(0, self.budget.total_seconds - charged)}

    def require_capacity(self, invocations: int):
        state = self.snapshot()
        if (invocations < 0 or len(state["attempts"]) + invocations > self.budget.maximum_invocations
                or state["remaining_seconds"] <= 0
                or any(a["status"] == "running" for a in state["attempts"])):
            raise RuntimeError("Campaign budget exhausted or unresolved process attempt")

    def run(self, command: list[str], *, cwd: Path, output: Path, kind: str,
            ncores: int, input_files: list[Path], stdin_file: Path | None = None,
            sidecars: tuple[Path, ...] = (), available_before: int = 0,
            available_during: int = 0, max_swap_growth: int = 0) -> dict:
        """Run a process group with watchdogs; return an auditable process receipt.

        No cache inference is made here. Callers must verify their scientific
        outputs separately. A successful process is not scientific validation.
        """
        if kind not in self.budget.allowed_kinds:
            raise RuntimeError(f"Campaign does not authorize {kind}")
        if not isinstance(ncores, int) or isinstance(ncores, bool) or not 1 <= ncores <= self.budget.maximum_cores:
            raise RuntimeError("Campaign core limit exceeded")
        cwd, output = Path(cwd).resolve(), Path(output).resolve()
        if not command or not input_files:
            raise ValueError("Command and source-bound inputs are required")
        # Verify process-tree visibility before charging or launching a job.
        # A monitor that cannot inspect children cannot enforce the memory cap.
        try:
            psutil.pids()
        except (PermissionError, psutil.AccessDenied) as error:
            raise PermissionError("Cannot monitor the native process tree on this host; no job was launched") from error
        sources = {str(Path(p).resolve()): _sha(p) for p in input_files}
        if stdin_file is not None:
            stdin_file = Path(stdin_file).resolve()
            sources[str(stdin_file)] = _sha(stdin_file)
        if str(output) in sources:
            raise ValueError("Native output cannot overwrite a source input")
        executable = Path(command[0])
        if not executable.is_absolute() or not executable.is_file():
            raise ValueError("Use an existing absolute executable path")
        sources[str(executable.resolve())] = _sha(executable)
        with self._lock():
            state = self._read()
            attempts = state["attempts"]
            root = self._root_payload or state
            all_attempts = root["attempts"] + [a for allocation in root.get("additional_allocations", {}).values()
                                               for a in allocation["attempts"]]
            if any(a["status"] == "running" for a in all_attempts):
                raise RuntimeError("Unresolved campaign attempt; inspect its recorded process before continuing")
            charged = sum(a.get("elapsed_seconds", a["timeout_seconds"]) for a in attempts)
            timeout = min(self.budget.process_seconds, self.budget.total_seconds - charged)
            if len(attempts) >= self.budget.maximum_invocations or timeout <= 0:
                raise RuntimeError("Spectroscopy campaign budget exhausted")
            if shutil.disk_usage(cwd).free < self.budget.minimum_free_bytes:
                raise RuntimeError("Campaign minimum disk space reached")
            if available_before and psutil.virtual_memory().available < available_before:
                raise RuntimeError("Insufficient available memory before launch")
            initial_swap = psutil.swap_memory().used if max_swap_growth else 0
            attempt = {"number": len(attempts) + 1, "kind": kind, "command": command,
                       "cwd": str(cwd), "output": str(output), "input_hashes": sources,
                       "ncores": ncores, "timeout_seconds": timeout, "status": "running",
                       "started_epoch": time.time(), "pid": None, "owner_pid": os.getpid()}
            if available_before or available_during or max_swap_growth:
                attempt["memory_guards"] = dict(available_before=available_before,
                    available_during=available_during, max_swap_growth=max_swap_growth,
                    initial_swap_bytes=initial_swap)
            attempts.append(attempt)
            self._write(state)
            started, proc, failure = time.monotonic(), None, None
            try:
                output.parent.mkdir(parents=True, exist_ok=True)
                with ExitStack() as stack:
                    stream = stack.enter_context(output.open("wb"))
                    native_stdin = stack.enter_context(stdin_file.open("rb")) if stdin_file else subprocess.DEVNULL
                    env = {**os.environ, "OMP_NUM_THREADS": str(ncores),
                           "OPENBLAS_NUM_THREADS": str(ncores), "MKL_NUM_THREADS": str(ncores)}
                    proc = subprocess.Popen(command, cwd=cwd, stdout=stream,
                                            stderr=subprocess.STDOUT, stdin=native_stdin,
                                            env=env, start_new_session=True)
                    try:
                        created = psutil.Process(proc.pid).create_time()
                    except psutil.NoSuchProcess:
                        if proc.poll() is None:
                            raise
                        created = None
                    attempt.update(pid=proc.pid, process_create_time=created)
                    self._write(state)
                    while proc.poll() is None:
                        elapsed = time.monotonic() - started
                        if elapsed >= timeout:
                            raise RuntimeError("Campaign process timeout")
                        if shutil.disk_usage(cwd).free < self.budget.minimum_free_bytes:
                            raise RuntimeError("Campaign minimum disk space reached during process")
                        try:
                            parent = psutil.Process(proc.pid)
                            processes = [parent] + parent.children(recursive=True)
                            memory = 0
                            for process in processes:
                                try:
                                    memory += process.memory_info().rss
                                except psutil.NoSuchProcess:
                                    # ORCA routinely creates short-lived workers.
                                    # An exited child consumes no current RSS;
                                    # its disappearance is not a failed parent.
                                    continue
                        except psutil.NoSuchProcess:
                            if proc.poll() is not None:
                                break
                            # Re-observe the same live Popen handle; do not
                            # terminate/restart on a transient inspection race.
                            continue
                        attempt["peak_sampled_rss"] = max(attempt.get("peak_sampled_rss", 0), memory)
                        if available_during and psutil.virtual_memory().available < available_during:
                            raise RuntimeError("Available system memory below reserve")
                        if max_swap_growth and psutil.swap_memory().used - initial_swap > max_swap_growth:
                            raise RuntimeError("System swap growth limit exceeded")
                        if memory > self.budget.maximum_memory_bytes:
                            raise RuntimeError("Campaign process-tree memory limit exceeded")
                        time.sleep(min(0.1, max(0.001, timeout - elapsed)))
                    if proc.returncode:
                        raise RuntimeError(f"Native process failed with exit code {proc.returncode}")
                if any(_sha(p) != digest for p, digest in sources.items()):
                    raise RuntimeError("Campaign input changed during execution")
            except BaseException as error:
                failure = str(error) or type(error).__name__
                if proc is not None:
                    # Only signal the process group created by this invocation.
                    try:
                        os.killpg(proc.pid, signal.SIGTERM)
                        proc.wait(timeout=2)
                    except subprocess.TimeoutExpired:
                        os.killpg(proc.pid, signal.SIGKILL)
                        proc.wait()
                    except ProcessLookupError:
                        proc.wait()
                raise
            finally:
                attempt.update(status="failed" if failure else "process_completed",
                               error=failure, finished_epoch=time.time(),
                               elapsed_seconds=time.monotonic() - started)
                attempt["allocated_core_seconds"] = attempt["elapsed_seconds"] * ncores
                if sidecars:
                    attempt["sidecar_hashes"] = {str(p.resolve()): _sha(p) for p in sidecars if p.is_file()}
                if output.is_file():
                    attempt["output_sha256"] = _sha(output)
                self._write(state)
            return dict(attempt)

    def run_orca_gradient(self, inp: Path, *, ncores: int):
        """Only authorize explicit single-gradient ORCA inputs in this tranche."""
        from src.orca_runner import find_orca, validate_orca_output
        inp = Path(inp).resolve()
        text = inp.read_text()
        keywords = " ".join(line[1:] for line in text.splitlines() if line.strip().startswith("!"))
        if (not re.search(r"\bEnGrad\b", keywords, re.I)
                or re.search(r"\b(?:Opt\w*|Freq|AnFreq|NumFreq|Hess|VPT2|GOAT|MD)\b", keywords, re.I)
                or re.search(r"\$new_job|^\s*%md\b", text, re.I | re.M)):
            raise RuntimeError("Pilot allocation authorizes gradient/dipole inputs only")
        counts = re.findall(r"\bnprocs\s+(\d+)", text, re.I)
        if len(counts) != 1 or int(counts[0]) != ncores:
            raise RuntimeError("ORCA core declaration differs from campaign request")
        memory = re.findall(r"%maxcore\s+(\d+)", text, re.I)
        if (len(memory) != 1 or int(memory[0]) < 1
                or int(memory[0]) * ncores * 1_000_000 > 0.75 * self.budget.maximum_memory_bytes):
            raise RuntimeError("ORCA input needs explicit maxcore with campaign memory headroom")
        # Bind xyz and embedding files as well as the input text.
        files = [inp]
        for match in re.finditer(r'(?:xyzfile\s+[-+]?\d+\s+\d+\s+|%pointcharges\s+)["\']?([^\s"\']+)', text, re.I):
            files.append(inp.parent / match[1])
        receipt = self.run([find_orca(), inp.name], cwd=inp.parent,
                           output=inp.with_suffix(".out"), kind="gradient_dipole",
                           ncores=ncores, input_files=files)
        if not validate_orca_output(inp.with_suffix(".out"))["normal_termination"]:
            raise RuntimeError("ORCA process completed without normal termination; call remains charged")
        return receipt


def gradient_runtime(run_dir: Path, name: str, invocations: int, cores: int) -> SpectroscopyRuntime:
    """Use one persistent resource budget for a run's supplemental gradients."""
    return SpectroscopyRuntime(
        Path(run_dir) / f"{name}-runtime.json", campaign_id=name,
        budget=SpectroscopyBudget(maximum_invocations=invocations, maximum_cores=cores),
    )
