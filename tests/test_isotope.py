"""Analytic diatomic control independent of the polyatomic eigensolver."""

import math

import pytest

from storca.isotope import isotope_report


def test_diatomic_mass_substitution_and_parent_check(tmp_path):
    # Two masses of 1 u, bond parallel to x. Equal and opposite point charges.
    hess = tmp_path / "analytic.hess"
    k = .2
    lines = ["$atoms", "2", "H 1 0 0 0", "H 1 1 0 0", "$frequency_scale_factor", "1",
             "$hessian", "6", "0 1 2 3 4 5"]
    for i in range(6):
        row = [0.] * 6
        if i in (0, 3):
            row[i], row[3-i] = k, -k
        lines.append(f"{i} " + " ".join(map(str, row)))
    nu = 219474.63 * math.sqrt(2*k / 1822.88849)
    lines.extend(["$dipole_derivatives", "6", "1 0 0", "0 0 0", "0 0 0", "-1 0 0", "0 0 0", "0 0 0",
                  "$ir_spectrum", "6", *(["0 0 0"] * 5), f"{nu} 0 1949.76", "$end"])
    hess.write_text("\n".join(lines))
    result = isotope_report(hess, ["2=2"])
    pair, = result["modes"]
    factor = (1 + 1/2.0141)/2
    assert pair["isotope_cm_1"] / nu == pytest.approx(math.sqrt(factor))
    assert pair["isotope_km_mol"] / pair["parent_km_mol"] == pytest.approx(factor)
    with pytest.raises(ValueError, match="repeated"):
        isotope_report(hess, ["2=2", "2=2"])
    hess.write_text(hess.read_text().replace("1949.76", "10"))
    with pytest.raises(ValueError, match="replay"):
        isotope_report(hess, ["2=2"])
