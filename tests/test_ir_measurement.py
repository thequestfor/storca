import math
import unittest

import numpy as np

from storca.ir_measurement import (InstrumentConfig, fresnel_reflectance,
    render_atr_from_optical_constants, render_strength_density_transmission,
    render_transmission)


class PhysicalIRMeasurementTests(unittest.TestCase):
    def setUp(self):
        self.wave = np.linspace(800, 1200, 4001)
        self.instrument = InstrumentConfig(gaussian_fwhm_cm_1=4)

    def test_blank_and_uniform_absorption_preserve_edges(self):
        for alpha in (0, 3):
            result = render_transmission(self.wave, np.full_like(self.wave, alpha),
                path_length_cm=0.2, instrument=self.instrument)
            np.testing.assert_allclose(result.measured_ratio, math.exp(-alpha * .2), atol=1e-14)
            self.assertFalse(result.trusted_window[0])
            self.assertTrue(result.trusted_window[len(self.wave) // 2])

    def test_convolution_precedes_log_for_saturated_band(self):
        alpha = 1000 * np.exp(-.5 * ((self.wave - 1000) / .5) ** 2)
        result = render_transmission(self.wave, alpha, path_length_cm=.1, instrument=self.instrument)
        center = len(self.wave) // 2
        self.assertGreater(result.intrinsic_absorbance[center], 40)
        self.assertLess(result.measured_absorbance[center], 1)
        # Convolution directly in absorbance would preserve its integrated area;
        # the physical unresolved saturated band loses apparent absorbance area.
        self.assertLess(np.trapezoid(result.measured_absorbance, self.wave),
                        .2 * np.trapezoid(result.intrinsic_absorbance, self.wave))

    def test_incident_baseline_is_convolved_in_both_beams(self):
        incident = np.exp((self.wave - 1000) / 200)
        alpha = np.full_like(self.wave, 2.0)
        result = render_transmission(self.wave, alpha, path_length_cm=.1,
            incident_intensity=incident, instrument=self.instrument)
        np.testing.assert_allclose(result.measured_ratio, np.exp(-.2), atol=1e-14)

    def test_quantitative_strength_route_preserves_concentration_and_path(self):
        strengths = np.exp(-.5 * ((self.wave - 1000) / 10) ** 2)
        kwargs = dict(path_length_cm=.001, concentration_mol_L=1)
        a = render_strength_density_transmission(self.wave, strengths, **kwargs)
        b = render_strength_density_transmission(self.wave, strengths, path_length_cm=.002, concentration_mol_L=1)
        np.testing.assert_allclose(b.measured_ratio, a.measured_ratio ** 2)
        self.assertIn("napierian_strength_density", a.provenance["array_hashes"])

    def test_immutable_arrays_and_condition_provenance(self):
        condition = {"phase": "liquid", "measurement": {"geometry": "transmission", "path_length_mm": 1}}
        result = render_transmission(self.wave, np.ones_like(self.wave), path_length_cm=.1, condition=condition)
        before = result.provenance_json
        condition["phase"] = "gas"
        result.provenance["condition"]["phase"] = "solid"
        self.assertEqual(before, result.provenance_json)
        with self.assertRaises(ValueError):
            result.measured_ratio[0] = 0
        with self.assertRaises(ValueError):
            result.measured_ratio.setflags(write=True)
        other = render_transmission(self.wave, np.full_like(self.wave, 2), path_length_cm=.1)
        self.assertNotEqual(result.provenance["array_hashes"]["alpha_cm_1"], other.provenance["array_hashes"]["alpha_cm_1"])

    def test_opaque_points_are_flagged_not_floored(self):
        result = render_transmission(self.wave, np.full_like(self.wave, 1000), path_length_cm=1)
        np.testing.assert_array_equal(result.measured_ratio, 0)
        self.assertTrue(np.isinf(result.measured_absorbance).all())
        self.assertTrue(np.isfinite(result.intrinsic_absorbance).all())
        self.assertEqual(result.provenance["zero_measured_ratio_points"], len(self.wave))

    def test_fresnel_analytic_normal_incidence_and_brewster_angle(self):
        n = np.full(3, 1.5)
        k = np.zeros(3)
        s, p = fresnel_reflectance(n, k, crystal_n=1, incidence_angle_degrees=0)
        np.testing.assert_allclose(s, .04)
        np.testing.assert_allclose(p, .04)
        _, p = fresnel_reflectance(n, k, crystal_n=1, incidence_angle_degrees=math.degrees(math.atan(1.5)))
        np.testing.assert_allclose(p, 0, atol=1e-30)
        # Conducting/absorbing halfspace normal-incidence expression.
        s, p = fresnel_reflectance(n, np.full(3, .3), crystal_n=1, incidence_angle_degrees=0)
        np.testing.assert_allclose(s, ((1.5 - 1) ** 2 + .3 ** 2) / ((1.5 + 1) ** 2 + .3 ** 2))
        np.testing.assert_allclose(p, s)

    def test_atr_lossless_and_absorbing_limits(self):
        n = np.full_like(self.wave, 1.3)
        kwargs = dict(crystal_n=2.4, incidence_angle_degrees=45, reflections=1,
            p_power_fraction=.5, reference_n=1, optical_response_role="modeled_sample")
        blank = render_atr_from_optical_constants(self.wave, n, np.zeros_like(n), **kwargs)
        np.testing.assert_allclose(blank.measured_ratio, 1, atol=1e-14)
        absorbing = render_atr_from_optical_constants(self.wave, n, np.full_like(n, .1), **kwargs)
        self.assertTrue(np.all((absorbing.measured_ratio > 0) & (absorbing.measured_ratio < 1)))
        # For pure s polarization, two independent reflections square R.
        one = render_atr_from_optical_constants(self.wave, n, np.full_like(n, .1), **{**kwargs, "p_power_fraction": 0})
        two = render_atr_from_optical_constants(self.wave, n, np.full_like(n, .1), **{**kwargs, "p_power_fraction": 0, "reflections": 2})
        np.testing.assert_allclose(two.measured_ratio, one.measured_ratio ** 2)

    def test_invalid_measurement_contract_and_grid_fail_closed(self):
        for grid in (self.wave[::-1], [1000, 1001, 1003]):
            with self.assertRaises(ValueError):
                render_transmission(grid, np.ones(len(grid)), path_length_cm=.1)
        with self.assertRaises(ValueError):
            render_transmission(self.wave, np.ones_like(self.wave), path_length_cm=.1,
                condition={"measurement": {"geometry": "atr"}})
        with self.assertRaises(ValueError):
            render_transmission(self.wave, np.ones_like(self.wave), path_length_cm=.1,
                condition={"measurement": {"path_length_mm": 2}})
        with self.assertRaises(ValueError):
            render_transmission([1000, 1001, 1002], np.ones(3), path_length_cm=.1,
                instrument=InstrumentConfig(gaussian_fwhm_cm_1=1))
        for measurement in ({"resolution_cm_1": 2}, {"apodization": "norton-beer-medium"}):
            with self.assertRaises(ValueError):
                render_transmission(self.wave, np.ones_like(self.wave), path_length_cm=.1,
                    instrument=self.instrument, condition={"measurement": measurement})


if __name__ == "__main__":
    unittest.main()
