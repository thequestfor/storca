import json
from pathlib import Path

import numpy as np
import pytest

from storca.ir_change import write_ir_change


def test_signed_difference_on_different_grids_and_mask(tmp_path):
    root = Path(__file__).resolve().parents[1] / "examples/ir-change"
    a, b = root / "before.json", root / "after.json"
    result = write_ir_change(a, b, tmp_path, window=(1640., 1800.))
    assert result["changed_conditions"] == ["solvent"]
    assert not result["cause_established"]
    change = result["after_minus_before"]
    assert change["peak_cm-1"] == -18
    assert change["fwhm_cm-1"] == pytest.approx(12, abs=.1)
    x, y, z, delta = np.loadtxt(tmp_path/"change.csv", delimiter=",", skiprows=1).T
    assert np.allclose(delta, z-y)
    assert np.trapezoid(delta, x) == pytest.approx(change["integrated_signal_times_cm-1"])
    masked = json.loads(a.read_text())
    masked["spectrum"]["path"] = str(root / "before.csv")
    masked["masked_regions_cm-1"] = {"water": [1690., 1691.]}
    path = tmp_path / "masked.json"
    path.write_text(json.dumps(masked))
    with pytest.raises(ValueError, match="masked"):
        write_ir_change(path, b, tmp_path, window=(1640., 1800.))
