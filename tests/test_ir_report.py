import copy
import csv
import hashlib
import json
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

from storca.ir_report import evaluate_ir_report, write_ir_report


class IRReportTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.x = np.arange(900, 1111, 1)
        self.condition = {"phase": "gas", "temperature_K": 298.15, "pressure_bar": 1,
                          "composition": {"analyte": 1}, "measurement": {"geometry": "gas-cell",
                          "resolution_cm_1": 2, "apodization": "gaussian", "path_length_mm": 1}}

    def _spectrum(self, name, x, y, *, quantity="absorbance", condition=None, absolute=False):
        path = self.root / f"{name}.csv"
        with path.open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["wavenumber_cm-1", "signal"])
            writer.writerows(zip(x, y))
        descriptor = {"path": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                      "quantity": quantity, "wavenumber_column": "wavenumber_cm-1", "value_column": "signal"}
        if absolute:
            descriptor["intensity_basis"] = "absolute"
        return {"spectrum": descriptor, "condition": copy.deepcopy(self.condition if condition is None else condition)}

    def _manifest(self, observed, predicted, **values):
        path = self.root / "manifest.json"
        path.write_text(json.dumps({"schema_version": 1, "observed": observed, "predicted": predicted,
                                    "regions_cm-1": {"main": [920, 1100]},
                                    "prominent_band_tolerance_cm-1": 10, **values}))
        return path

    def _gaussian(self, center, amplitude=1):
        return amplitude * np.exp(-0.5 * ((self.x - center) / 12) ** 2)

    def test_gaussian_values_ascending_wavenumbers_and_explicit_transmission(self):
        measured = self._spectrum("measured", self.x, self._gaussian(1000), absolute=True)
        predicted = self._spectrum("predicted", self.x[::-1], (100 * 10 ** -self._gaussian(1001, 1.5))[::-1],
                                   quantity="transmittance_percent", absolute=True)
        report = evaluate_ir_report(self._manifest(measured, predicted))
        result, = report["envelopes"]
        self.assertEqual(result["comparison"]["status"], "supports")
        self.assertEqual(len(result["comparison"]["band_matches"]["matches"]), 1)
        envelope = result["observed"]
        self.assertAlmostEqual(envelope["centroid_cm-1"], 1000, places=6)
        self.assertAlmostEqual(envelope["fwhm_cm-1"], 2 * math.sqrt(2 * math.log(2)) * 12, places=2)
        self.assertAlmostEqual(envelope["integrated_signal_times_cm-1"], 12 * math.sqrt(2 * math.pi), places=7)
        self.assertAlmostEqual(envelope["asymmetry"], 0, places=10)
        self.assertTrue(result["comparison"]["absolute_area_comparison"])
        self.assertAlmostEqual(result["comparison"]["predicted_minus_observed"]["integrated_signal_times_cm-1"],
                               6 * math.sqrt(2 * math.pi), places=6)
        self.assertEqual(report["predicted"]["spectrum"]["analysis_quantity"], "absorbance")
        self.assertFalse(report["identity_established"])

    def test_shifted_envelope_conflicts_and_window_truncation_withholds_fwhm(self):
        measured = self._spectrum("measured", self.x, self._gaussian(1000))
        predicted = self._spectrum("predicted", self.x, self._gaussian(1030))
        report = evaluate_ir_report(self._manifest(measured, predicted,
            **{"regions_cm-1": {"main": [920, 1100], "edge": [995, 1090], "outside": [890, 950]}}))
        main, edge, outside = report["envelopes"]
        self.assertEqual([row["label"] for row in (main, edge, outside)], ["main", "edge", "outside"])
        self.assertEqual(main["comparison"]["status"], "conflicts")
        self.assertNotIn("integrated_signal_times_cm-1", main["comparison"]["predicted_minus_observed"])
        self.assertEqual(edge["comparison"]["status"], "unassessable")
        self.assertEqual(edge["observed"]["width_status"], "missing_half_height_edge")
        self.assertNotIn("fwhm_cm-1", edge["observed"])
        self.assertEqual(outside["observed"]["status"], "incomplete_coverage")

    def test_conditions_and_masks_block_cross_trace_metrics(self):
        measured = self._spectrum("measured", self.x, self._gaussian(1000))
        changed = {**self.condition, "temperature_K": 320}
        predicted = self._spectrum("predicted", self.x, self._gaussian(1015), condition=changed)
        report = evaluate_ir_report(self._manifest(measured, predicted))
        result, = report["envelopes"]
        self.assertEqual(result["observed"]["status"], "characterized")
        self.assertEqual(result["comparison"], {"status": "unassessable", "reason": "incompatible"})
        self.assertIn("temperature_K", report["conditions"]["mismatches"])
        predicted["condition"] = copy.deepcopy(self.condition)
        report = evaluate_ir_report(self._manifest(measured, predicted,
            **{"masked_regions_cm-1": {"detector_saturation": [990, 997]}}))
        result, = report["envelopes"]
        self.assertEqual(result["observed"]["intersecting_masks"], ["detector_saturation"])
        self.assertNotIn("predicted_minus_observed", result["comparison"])

    def test_intrinsic_optical_k_conversion_and_unresolved_disjoint_envelope(self):
        quantities = {"phase": "liquid", "temperature_K": 299.15, "pressure_bar": 1,
                      "composition": {"analyte": 1}, "resolution_cm_1": 2, "apodization": "gaussian"}
        alpha = self._gaussian(970) + self._gaussian(1050)
        observed = self._spectrum("measured", self.x, alpha/(4*np.pi*self.x), quantity="absorption_index_k",
                                  condition={**quantities, "observable": "absorption_index_k"})
        coefficient = "napierian_absorption_coefficient_cm-1"
        predicted = self._spectrum("predicted", self.x, alpha, quantity=coefficient,
                                   condition={**quantities, "observable": coefficient})
        report = evaluate_ir_report(self._manifest(observed, predicted))
        result, = report["envelopes"]
        self.assertEqual(report["conditions"]["status"], "compatible")
        self.assertEqual(result["observed"]["width_status"], "multiple_half_height_intervals")
        self.assertEqual(result["comparison"]["status"], "unassessable")

    def test_deterministic_immutable_write_and_hash_rejection(self):
        measured = self._spectrum("measured", self.x, self._gaussian(1000))
        predicted = self._spectrum("predicted", self.x, self._gaussian(1002))
        manifest = self._manifest(measured, predicted)
        output = self.root / "report.json"
        report = write_ir_report(manifest, output)
        original_bytes = output.read_bytes()
        self.assertEqual(write_ir_report(manifest, output), report)
        self.assertEqual(output.read_bytes(), original_bytes)
        output.write_text("{}")
        with self.assertRaisesRegex(ValueError, "Refusing to replace"):
            write_ir_report(manifest, output)
        self.assertEqual(output.read_text(), "{}")
        (self.root / "measured.csv").write_text("changed")
        with self.assertRaisesRegex(ValueError, "hash changed"):
            evaluate_ir_report(manifest)
