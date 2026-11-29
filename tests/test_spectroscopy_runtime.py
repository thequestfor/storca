from dataclasses import replace
import json
from pathlib import Path
import sys

import pytest

from storca.spectroscopy_runtime import SpectroscopyBudget, SpectroscopyRuntime


def runtime(tmp_path, **updates):
    budget = replace(SpectroscopyBudget(), initial_free_bytes=1, minimum_free_bytes=1,
                     process_seconds=2, total_seconds=10, **updates)
    return SpectroscopyRuntime(tmp_path / "campaign.json", campaign_id="test-pilot", budget=budget)


def run(rt, tmp_path, script):
    inp = tmp_path / "source.txt"
    inp.write_text("source contract")
    return rt.run([sys.executable, "-c", script], cwd=tmp_path, output=tmp_path / "process.out",
                  kind="gradient_dipole", ncores=1, input_files=[inp])


def test_success_failure_and_reopening_share_one_budget(tmp_path):
    rt = runtime(tmp_path, maximum_invocations=2)
    receipt = run(rt, tmp_path, 'import time; print("ok"); time.sleep(.02)')
    assert receipt["status"] == "process_completed"
    assert receipt["input_hashes"] and receipt["output_sha256"]
    with pytest.raises(RuntimeError, match="exit code"):
        run(rt, tmp_path, 'raise SystemExit(3)')
    reopened = runtime(tmp_path, maximum_invocations=2)
    state = reopened.snapshot()
    assert state["invocations_used"] == 2 and state["charged_seconds"] > 0
    with pytest.raises(RuntimeError, match="budget exhausted"):
        run(reopened, tmp_path, 'print("must not start")')
    with pytest.raises(RuntimeError, match="immutable budget"):
        runtime(tmp_path, maximum_invocations=3)


def test_time_memory_and_forbidden_work_are_charged_or_prevented(tmp_path):
    rt = runtime(tmp_path, maximum_memory_bytes=1)
    with pytest.raises(RuntimeError, match="memory limit"):
        run(rt, tmp_path, 'import time; time.sleep(5)')
    assert rt.snapshot()["attempts"][0]["status"] == "failed"
    with pytest.raises(RuntimeError, match="does not authorize"):
        rt.run([sys.executable], cwd=tmp_path, output=tmp_path/"no", kind="hessian",
               ncores=1, input_files=[tmp_path/"source.txt"])
    assert rt.snapshot()["invocations_used"] == 1


def test_total_time_clips_process_timeout(tmp_path):
    budget = replace(SpectroscopyBudget(), initial_free_bytes=1, minimum_free_bytes=1,
                     process_seconds=10, total_seconds=.15)
    rt = SpectroscopyRuntime(tmp_path/"campaign.json", campaign_id="timeout", budget=budget)
    with pytest.raises(RuntimeError, match="timeout"):
        run(rt, tmp_path, 'import time; time.sleep(10)')
    attempt = rt.snapshot()["attempts"][0]
    assert attempt["timeout_seconds"] == .15 and attempt["elapsed_seconds"] < 3
    with pytest.raises(RuntimeError, match="budget exhausted"):
        run(rt, tmp_path, 'print("must not start")')


def test_executor_lock_and_unresolved_crash_prevent_duplicate_launch(tmp_path):
    rt = runtime(tmp_path)
    with rt._lock():
        with pytest.raises(RuntimeError, match="active executor"):
            rt.snapshot()
    payload = json.loads(rt.path.read_text())
    payload["attempts"] = [{"status": "running", "timeout_seconds": 2,
                            "pid": None, "owner_pid": 99999999}]
    rt.path.write_text(json.dumps(payload))
    with pytest.raises(RuntimeError, match="Unresolved campaign attempt"):
        run(rt, tmp_path, 'print("must not start")')
    assert rt.snapshot()["invocations_used"] == 1


def test_orca_preflight_binds_gradient_kind_cores_and_memory(tmp_path):
    rt = runtime(tmp_path)
    inp = tmp_path/"job.inp"
    inp.write_text('! B3LYP Freq\n%pal nprocs 8 end\n%maxcore 1000\n')
    with pytest.raises(RuntimeError, match="gradient/dipole"):
        rt.run_orca_gradient(inp, ncores=8)
    inp.write_text('! B3LYP EnGrad\n%pal nprocs 8 end\n%maxcore 4000\n')
    with pytest.raises(RuntimeError, match="memory headroom"):
        rt.run_orca_gradient(inp, ncores=8)
    assert rt.snapshot()["invocations_used"] == 0


def test_disk_and_input_mutation_stop_the_process_without_refunding_calls(tmp_path, monkeypatch):
    from collections import namedtuple
    import storca.spectroscopy_runtime as module
    rt = runtime(tmp_path)
    usage = namedtuple("Usage", "total used free")
    monkeypatch.setattr(module.shutil, "disk_usage", lambda _: usage(100, 100, 0))
    with pytest.raises(RuntimeError, match="disk space"):
        run(rt, tmp_path, 'print("must not start")')
    assert rt.snapshot()["invocations_used"] == 0
    monkeypatch.undo()
    with pytest.raises(RuntimeError, match="input changed"):
        run(rt, tmp_path, 'from pathlib import Path; Path("source.txt").write_text("changed")')
    assert rt.snapshot()["invocations_used"] == 1


def test_missing_process_visibility_refuses_before_launch(tmp_path, monkeypatch):
    import storca.spectroscopy_runtime as module
    rt = runtime(tmp_path)
    def denied():
        raise PermissionError("process tree unavailable")
    monkeypatch.setattr(module.psutil, "pids", denied)
    with pytest.raises(PermissionError, match="Cannot monitor the native process tree"):
        run(rt, tmp_path, 'print("must not start")')
    assert not (tmp_path / "process.out").exists()
    assert rt.snapshot()["invocations_used"] == 0


def test_additional_user_allocation_preserves_primary_budget_and_shares_lock(tmp_path):
    primary = runtime(tmp_path)
    budget = replace(primary.budget, maximum_invocations=2, allowed_kinds=("optimization", "full_hessian"))
    primary.register_allocation("control", budget, authorization={"user_reply": "approved two control calculations"})
    control = SpectroscopyRuntime(primary.path, campaign_id="test-pilot", budget=budget, allocation_id="control")
    run(primary, tmp_path, 'print("primary")')
    assert primary.snapshot()["invocations_used"] == 1
    assert control.snapshot()["invocations_used"] == 0
    with primary._lock():
        with pytest.raises(RuntimeError, match="active executor"):
            control.snapshot()
    source=tmp_path/'source.txt';source.write_text('control')
    control.run([sys.executable,'-c','print("control")'],cwd=tmp_path,output=tmp_path/'control.out',
                kind='optimization',ncores=1,input_files=[source])
    assert primary.snapshot()["invocations_used"] == 1
    assert control.snapshot()["invocations_used"] == 1


def test_exiting_worker_during_memory_inspection_does_not_kill_parent(tmp_path,monkeypatch):
    import psutil
    rt=runtime(tmp_path)
    original=psutil.Process.children
    class ExitedWorker:
        def memory_info(self):
            raise psutil.NoSuchProcess(99999999)
    def children(parent,recursive=False):
        return original(parent,recursive=recursive)+[ExitedWorker()]
    monkeypatch.setattr(psutil.Process,'children',children)
    receipt=run(rt,tmp_path,'import time; print("worker race"); time.sleep(.2)')
    assert receipt['status']=='process_completed'


def test_retained_stdin_is_consumed_hashed_and_cannot_be_output(tmp_path):
    rt=runtime(tmp_path)
    source=tmp_path/'selection.txt';source.write_text('Potential\nTemperature\n0\n')
    receipt=rt.run([sys.executable,'-c','import sys; print(sys.stdin.read())'],cwd=tmp_path,
                   output=tmp_path/'stdout.log',kind='gradient_dipole',ncores=1,
                   input_files=[source],stdin_file=source)
    assert (tmp_path/'stdout.log').read_text().startswith(source.read_text())
    assert str(source.resolve()) in receipt['input_hashes']
    with pytest.raises(ValueError,match='overwrite a source'):
        rt.run([sys.executable,'-c','print(1)'],cwd=tmp_path,output=source,
               kind='gradient_dipole',ncores=1,input_files=[source],stdin_file=source)
    assert rt.snapshot()['invocations_used']==1
