"""Exercise the no-compute bridge with analytic optical fixtures."""

from dataclasses import asdict
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import tempfile
import unittest

import numpy as np

from storca.ir_contracts import ExperimentalCondition, MeasurementCondition
from storca.ir_evaluation import OBSERVABLE
from storca.ir_render import write_ir_render
from storca.ir_report import evaluate_ir_report


def save_json(path, payload):
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def csv_source(root, name, columns, rows):
    path = root / name
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        writer.writerows(rows)
    return {"path": name, "sha256": sha256(path.read_bytes()).hexdigest(), "wavenumber_column": columns[0]}


def transmission(source, *, resolution=None, quantity=OBSERVABLE):
    return {
        "schema_version": 1,
        "spectrum": {**source, "value_column": "signal", "quantity": quantity},
        "condition": asdict(ExperimentalCondition(
            phase="gas", temperature_K=300., pressure_bar=1., composition={"CCO": 1.},
            measurement=MeasurementCondition("gas-cell", path_length_mm=2., resolution_cm_1=resolution,
                                             apodization="gaussian" if resolution is not None else None),
        )),
    }


class RenderIRTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.wave = np.arange(990., 1111.)
        self.alpha = 2 * np.exp(-0.5*((self.wave - 1050)/6)**2)
        self.source = csv_source(self.root, "input.csv", ["wave", "signal"], zip(self.wave, self.alpha))

    def test_absolute_transmission_and_source_replay_without_fitting(self):
        manifest = save_json(self.root / "manifest.json", transmission(self.source))
        output = self.root / "render"
        report = write_ir_render(manifest, output)
        self.assertEqual(report["status"], "rendered_physical_trace")
        self.assertFalse(report["fitting_performed"])
        self.assertFalse(report["predictor_qualified"])
        with (output / report["outputs"]["trace"]).open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        peak = max(rows, key=lambda row: float(row["absorbance"]))
        self.assertAlmostEqual(float(peak["measured_ratio"]), math.exp(-.4))
        self.assertAlmostEqual(float(peak["absorbance"]), .4 / math.log(10))
        self.assertEqual(report["comparison_trace"]["spectrum"]["intensity_basis"], "absolute")
        self.assertEqual(report, write_ir_render(manifest, output))

    def test_checker_consumes_trimmed_guard_band_trace_with_its_condition(self):
        comparison = {}
        for label, factor in (("predicted", 1.0), ("observed", .95)):
            source = csv_source(self.root, label+".csv", ["wave", "signal"], zip(self.wave, self.alpha*factor))
            manifest = save_json(self.root / (label+".json"), transmission(source, resolution=4.))
            report = write_ir_render(manifest, self.root / label)
            self.assertLess(report["measurement"]["trusted_points"], len(self.wave))
            handoff = report["comparison_trace"]
            handoff["spectrum"]["path"] = f"{label}/{handoff['spectrum']['path']}"
            comparison[label] = handoff
        result = evaluate_ir_report(save_json(self.root / "compare.json", {
            "schema_version": 1, **comparison, "regions_cm-1": {"band": [1020., 1080.]},
            "prominent_band_tolerance_cm-1": 10.,
        }))
        self.assertEqual(result["conditions"]["status"], "compatible")
        self.assertEqual(result["envelopes"][0]["comparison"]["status"], "supports")
        self.assertTrue(result["envelopes"][0]["comparison"]["absolute_area_comparison"])

    def test_strength_density_needs_explicit_population_and_keeps_missing_weight(self):
        payload = transmission(self.source, quantity="napierian_strength_density")
        payload["spectrum"].update(normalization="unit_area_profiles_per_molecule",
                                   concentration={"concentration_mol_L": .01},
                                   population_weight_mode="absolute_recorded", represented_population_fraction=.6)
        manifest = save_json(self.root / "strength.json", payload)
        output = self.root / "render"
        report = write_ir_render(manifest, output)
        self.assertEqual(report["represented_population_fraction"], .6)
        self.assertIsNone(report["comparison_trace"])
        self.assertEqual(report["comparison_unavailable_reason"], "incomplete_recorded_population")
        self.assertFalse((output / "comparison.csv").exists())
        with (output / "spectrum.csv").open(newline="") as handle:
            peak = max(csv.DictReader(handle), key=lambda row: float(row["absorbance"]))
        # At .01 mol/L, the unit conversion gives alpha=2 cm^-1 here.
        # The .6 coverage is already represented in source strengths. No rescale.
        self.assertAlmostEqual(float(peak["absorbance"]), .4 / math.log(10))
        payload["spectrum"]["population_weight_mode"] = "conditional_display"
        bad = save_json(self.root / "conditional.json", payload)
        with self.assertRaisesRegex(ValueError, "absolute recorded"):
            write_ir_render(bad, self.root / "no")
        self.assertFalse((self.root / "no").exists())

    def test_optical_constants_atr_preserves_standard_role(self):
        source = csv_source(self.root, "optical.csv", ["wave", "n", "k"],
                            zip(self.wave, np.full_like(self.wave, 1.3), .05*self.alpha))
        manifest = {
            "schema_version": 1,
            "spectrum": {**source, "quantity": "optical_constants", "n_column": "n", "k_column": "k"},
            "condition": asdict(ExperimentalCondition(
                phase="liquid", temperature_K=300., pressure_bar=1., composition={"optical_standard": 1.},
                measurement=MeasurementCondition("atr", atr_crystal="example crystal",
                                                 atr_incidence_angle_degrees=45., sample_refractive_index=1.3),
            )),
            "atr": {"crystal_n": 2.4, "incidence_angle_degrees": 45., "reflections": 1,
                    "p_power_fraction": .5, "reference_n": 1., "optical_response_role": "independent_optical_standard"},
        }
        report = write_ir_render(save_json(self.root / "atr.json", manifest), self.root / "render")
        self.assertEqual(report["measurement"]["optical_response_role"], "independent_optical_standard")
        self.assertEqual(report["measurement"]["measurement_geometry"], "atr")
        self.assertFalse(report["predictor_qualified"])
        manifest["atr"]["incidence_angle_degrees"] = 50.
        with self.assertRaisesRegex(ValueError, "angle disagrees"):
            write_ir_render(save_json(self.root / "bad-atr.json", manifest), self.root / "no")

    def test_refuses_relative_or_conflicting_artifacts_and_changed_source(self):
        output = self.root / "render"
        relative = save_json(self.root / "relative.json", transmission(self.source, quantity="relative_intensity"))
        with self.assertRaisesRegex(ValueError, "Napierian"):
            write_ir_render(relative, output)
        self.assertFalse(output.exists())

        manifest = save_json(self.root / "manifest.json", transmission(self.source))
        write_ir_render(manifest, output)
        (output / "spectrum.csv").write_text("different content")
        with self.assertRaisesRegex(ValueError, "Refusing to replace"):
            write_ir_render(manifest, output)
        (self.root / self.source["path"]).write_text("changed source")
        with self.assertRaisesRegex(ValueError, "Source hash changed"):
            write_ir_render(manifest, self.root / "no")
