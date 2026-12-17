from pathlib import Path
import hashlib
import json
import os
import re
import signal
import shutil
import subprocess
import sys
import time
import queue
import threading
from collections.abc import Callable


def _write_process_lease(path: Path, payload: dict) -> None:
    temporary = Path(path).with_suffix(Path(path).suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def _is_gnome_orca(executable: Path) -> bool:
    """Recognize the Ubuntu GNOME screen-reader command also named ``orca``.

    Quantum Chemistry ORCA is commonly installed outside the system PATH.  On
    Debian/Ubuntu, ``/usr/bin/orca`` can instead be GNOME Orca, which accepts
    a very different command line and otherwise produces a confusing failure
    only after a calculation has been started.
    """
    try:
        with executable.open("rb") as stream:
            header = stream.read(4096)
    except OSError:
        return False
    return b"gi.require_version(\"Atspi\"" in header and b"from orca import" in header


def find_orca() -> str:
    """Return the ORCA executable from STORCA_ORCA_BIN or PATH."""
    configured = os.environ.get("STORCA_ORCA_BIN")
    if configured:
        executable = Path(configured).expanduser()
        if executable.is_file() and os.access(executable, os.X_OK):
            if _is_gnome_orca(executable):
                raise RuntimeError(
                    f"STORCA_ORCA_BIN points to GNOME Orca, not the ORCA quantum-chemistry executable: {executable}"
                )
            return str(executable.resolve())
        raise RuntimeError(f"STORCA_ORCA_BIN is not an executable file: {executable}")
    orca = shutil.which("orca")
    if orca is None:
        raise RuntimeError("ORCA executable not found in PATH")
    if _is_gnome_orca(Path(orca)):
        raise RuntimeError(
            f"Found GNOME Orca at {orca}, not the ORCA quantum-chemistry executable. "
            "Set STORCA_ORCA_BIN to the real ORCA binary."
        )
    return orca


def find_xtb() -> str:
    """Return xTB from an override, the active Python environment, or PATH."""
    configured = os.environ.get("STORCA_XTB_BIN")
    if configured:
        executable = Path(configured).expanduser()
        if executable.is_file() and os.access(executable, os.X_OK):
            return str(executable.resolve())
        raise RuntimeError(f"STORCA_XTB_BIN is not an executable file: {executable}")
    # Do not resolve the Python symlink first: virtual environments commonly
    # link ``bin/python`` to the system interpreter while keeping tools such as
    # xTB beside the symlink in the environment's own ``bin`` directory.
    environment_executable = Path(sys.executable).parent / "xtb"
    if environment_executable.is_file() and os.access(environment_executable, os.X_OK):
        return str(environment_executable.resolve())
    executable = shutil.which("xtb")
    if executable:
        return str(Path(executable).resolve())
    raise RuntimeError(
        "xTB executable not found beside the active Python interpreter or in PATH; "
        "set STORCA_XTB_BIN if it is installed elsewhere"
    )


def validate_orca_output(out_file: Path) -> dict:
    """Require ORCA's own normal-termination marker, not just process status."""
    out_file = Path(out_file)
    if not out_file.is_file():
        raise RuntimeError(f"ORCA did not write an output file: {out_file}")
    text = out_file.read_text(errors="replace")
    normal = "ORCA TERMINATED NORMALLY" in text
    return {"normal_termination": normal, "output": str(out_file)}


def run_orca(
    inp_file: Path,
    capture_out: bool = True,
    stream_output: Callable[[str], bool | None] | None = None,
    stdout_file: Path | None = None,
    extra_env: dict[str, str] | None = None,
    timeout_seconds: float | None = None,
    live_output: bool | None = None,
) -> dict:
    """
    Run ORCA (or GOAT) on the given input file.

    Args:
        inp_file: ORCA/GOAT input file
        capture_out: write a .out file (default True)
        stream_output: optional callable(line) for real-time output monitoring.
            Returning true requests a graceful early stop after that line.  A
            supplied callback takes precedence over ``live_output``.
        stdout_file: optional path to write stdout (default is inp_file.with_suffix('.out'))
        extra_env: environment variables required by this specific calculation
        live_output: mirror ORCA's native ``.out`` stream to this process's
            standard output.  Defaults to true; set ``STORCA_ORCA_LIVE_OUTPUT=0``
            to suppress it globally, or pass ``False`` for one job.

    Returns:
        dict with keys: gbw, xyz, out
    """

    inp_file = Path(inp_file).resolve()
    ORCA_CMD = find_orca()
    runtime_env = os.environ.copy()
    runtime_env.update(extra_env or {})

    out_file = stdout_file or (inp_file.with_suffix(".out") if capture_out else None)
    if live_output is None:
        live_output = os.environ.get("STORCA_ORCA_LIVE_OUTPUT", "1").strip().lower() not in {
            "0", "false", "no", "off",
        }

    # ORCA output is the most useful progress indicator for expensive jobs.
    # Retain the full file *and* mirror the exact stream to the calling
    # terminal by default.  The reader thread lets us continue enforcing a
    # timeout even when ORCA is temporarily quiet.
    if stream_output is None and live_output:
        stream_output = lambda line: print(line, end="", flush=True)

    if stream_output is None:
        # Buffered mode
        if out_file:
            with open(out_file, "w") as f:
                result = subprocess.run(
                    [ORCA_CMD, inp_file.name],
                    stdout=f,
                    stderr=subprocess.STDOUT,
                    cwd=inp_file.parent,
                    env=runtime_env,
                    timeout=timeout_seconds,
                )
        else:
            result = subprocess.run(
                [ORCA_CMD, inp_file.name],
                cwd=inp_file.parent,
                env=runtime_env,
                timeout=timeout_seconds,
            )

        if result.returncode != 0:
            raise RuntimeError(f"ORCA failed: check {out_file if out_file else 'terminal output'}")
        if out_file and not validate_orca_output(out_file)["normal_termination"]:
            raise RuntimeError(f"ORCA exited without normal-termination marker: check {out_file}")

    else:
        # Streaming mode
        if out_file is None:
            raise ValueError("stdout_file must be provided when using stream_output")

        with open(out_file, "w") as f:
            proc = subprocess.Popen(
                [ORCA_CMD, inp_file.name],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
                cwd=inp_file.parent,
                env=runtime_env,
                start_new_session=True,
            )
            lease_path = inp_file.with_suffix(".process.json")
            lease = {
                "schema_version": 1,
                "kind": "storca_external_process_lease",
                "engine": "orca",
                "status": "running",
                "pid": proc.pid,
                "process_group_id": os.getpgid(proc.pid),
                "input": str(inp_file),
                "input_sha256": hashlib.sha256(inp_file.read_bytes()).hexdigest(),
                "ncores": max(1, int((re.search(
                    r"(?im)^\s*nprocs\s+(\d+)\s*$",
                    inp_file.read_text(errors="replace"),
                ) or [None, "1"])[1])),
                "output": str(out_file),
                "started_at_epoch": time.time(),
            }
            _write_process_lease(lease_path, lease)

            assert proc.stdout is not None
            lines: queue.Queue[str | None] = queue.Queue()

            def _read_output() -> None:
                try:
                    for line in proc.stdout:
                        lines.put(line)
                finally:
                    lines.put(None)

            reader = threading.Thread(target=_read_output, name="storca-orca-output", daemon=True)
            reader.start()
            deadline = time.monotonic() + timeout_seconds if timeout_seconds is not None else None
            ended = False
            stopped_early = False

            def _stop_process_group() -> None:
                """Stop ORCA and all image workers without orphaning children."""
                try:
                    process_group = os.getpgid(proc.pid)
                    os.killpg(process_group, signal.SIGINT)
                except (ProcessLookupError, PermissionError):
                    pass
                try:
                    proc.wait(timeout=15)
                except subprocess.TimeoutExpired:
                    try:
                        os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
                    except (ProcessLookupError, PermissionError):
                        pass
                    proc.wait()

            try:
                while not ended:
                    if deadline is not None and time.monotonic() > deadline:
                        _stop_process_group()
                        raise subprocess.TimeoutExpired([ORCA_CMD, inp_file.name], timeout_seconds)
                    try:
                        line = lines.get(timeout=0.2)
                    except queue.Empty:
                        continue
                    if line is None:
                        ended = True
                        continue
                    f.write(line)
                    f.flush()
                    if stream_output(line):
                        stopped_early = True
                        _stop_process_group()
                        ended = True
                if not stopped_early:
                    proc.wait()
                reader.join(timeout=5)
                if proc.returncode != 0 and not stopped_early:
                    raise RuntimeError(f"ORCA failed: check {out_file}")
            except BaseException:
                _stop_process_group()
                raise
            finally:
                returncode = proc.poll()
                _write_process_lease(lease_path, {
                    **lease,
                    "status": (
                        "terminated" if returncode is not None
                        else "runner_detached_process_may_be_active"
                    ),
                    "returncode": returncode,
                    "ended_at_epoch": time.time(),
                })
        if stopped_early:
            return {
                "gbw": inp_file.with_suffix(".gbw"),
                "xyz": inp_file.with_suffix(".xyz"),
                "out": out_file,
                "stopped_early": True,
            }
        if not validate_orca_output(out_file)["normal_termination"]:
            raise RuntimeError(f"ORCA exited without normal-termination marker: check {out_file}")

    return {
        "gbw": inp_file.with_suffix(".gbw"),
        "xyz": inp_file.with_suffix(".xyz"),
        "out": out_file
    }
