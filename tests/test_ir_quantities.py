"""Dimensional and Beer--Lambert invariants for physical IR quantities."""

import math
import unittest

import numpy as np

from storca.ir_quantities import (
    AVOGADRO_MOL_1, absorbance_from_absorption_coefficient,
    concentration_from_density, integrated_intensity_to_cross_section,
    napierian_to_decadic_coefficient, optical_k_to_absorption_coefficient,
    strength_density_to_absorption_coefficient,
    strength_density_to_cross_section, strength_density_to_molar_absorptivity,
    transmission_from_absorption_coefficient,
    frame_class_concentrations,
)


class PhysicalIRQuantityTests(unittest.TestCase):
    def test_variable_volume_class_weights_keep_density_correlations(self):
        result=frame_class_concentrations([.5,1.],[{'A':1},{'B':1}],molecules_per_frame=1,
                                         molar_mass_g_mol=10,frame_times_ps=[0,2])
        self.assertEqual(result['mean_total_concentration_mol_L'],75)
        self.assertEqual(result['classes']['A']['mean_concentration_mol_L'],25)
        self.assertEqual(result['classes']['B']['mean_concentration_mol_L'],50)
        self.assertEqual(result['classes']['A']['observed_molecule_fraction'],.5)
        self.assertAlmostEqual(result['classes']['A']['coefficient_weight_fraction'],1/3)
        assembled=sum(float(strength_density_to_absorption_coefficient(strength,concentration_mol_L=
            result['classes'][label]['mean_concentration_mol_L'])) for label,strength in [('A',1),('B',2)])
        direct=np.mean([float(strength_density_to_absorption_coefficient(1,concentration_mol_L=50)),
                        float(strength_density_to_absorption_coefficient(2,concentration_mol_L=100))])
        self.assertEqual(assembled,direct)
        self.assertNotEqual(assembled,100*75*1.5)

    def test_missing_class_population_is_not_renormalized(self):
        result=frame_class_concentrations([1,1],[{'A':1},{'A':1}],molecules_per_frame=2,
                                         molar_mass_g_mol=10,frame_times_ps=[0,2])
        self.assertEqual(result['classes']['A']['mean_concentration_mol_L'],50)
        self.assertEqual(result['unrepresented_concentration_mol_L'],50)
        self.assertEqual(result['represented_coefficient_fraction'],.5)
        self.assertFalse(result['renormalization_performed'])
        self.assertFalse(result['equilibrium_population_validated'])

    def test_class_concentrations_refuse_bad_population_or_frame_weights(self):
        valid=dict(densities_g_cm3=[1,1,1],class_counts=[{'A':1}]*3,molecules_per_frame=2,
                   molar_mass_g_mol=10,frame_times_ps=[0,2,4])
        for change in (dict(frame_times_ps=[0,1,4]),dict(class_counts=[{'A':3}]*3),
                       dict(class_counts=[{'A':-1}]*3),dict(class_counts=[{'A':True}]*3),
                       dict(densities_g_cm3=[1,float('nan'),1]),dict(molecules_per_frame=True)):
            with self.assertRaises(ValueError):frame_class_concentrations(**{**valid,**change})

    def test_integrated_area_survives_linewidth_and_unit_conversion(self):
        grid = np.linspace(500.0, 1500.0, 20001)
        intensity = 120.0
        for sigma in (5.0, 30.0):
            density = intensity * np.exp(-0.5 * ((grid - 1000.0) / sigma) ** 2) / (sigma * math.sqrt(2 * math.pi))
            cross_section = strength_density_to_cross_section(density)
            epsilon = strength_density_to_molar_absorptivity(density)
            self.assertAlmostEqual(float(np.trapezoid(cross_section, grid)), intensity * 1e5 / AVOGADRO_MOL_1, delta=1e-28)
            self.assertAlmostEqual(float(np.trapezoid(epsilon, grid)), intensity * 100 / math.log(10), places=8)
        self.assertAlmostEqual(float(integrated_intensity_to_cross_section(1.0)), 1e5 / AVOGADRO_MOL_1)

    def test_molecular_molar_and_density_routes_agree(self):
        strengths = np.array([0.0, 0.2, 3.0])
        density, mass = 0.791, 32.04
        concentration = concentration_from_density(density, mass)
        alpha = strength_density_to_absorption_coefficient(strengths, density_g_cm3=density, molar_mass_g_mol=mass)
        np.testing.assert_allclose(alpha, strength_density_to_absorption_coefficient(strengths, concentration_mol_L=concentration))
        np.testing.assert_allclose(alpha, strength_density_to_cross_section(strengths) * concentration * AVOGADRO_MOL_1 / 1000)
        np.testing.assert_allclose(alpha / math.log(10), strength_density_to_molar_absorptivity(strengths) * concentration)

    def test_concentration_and_path_set_actual_absorbance(self):
        alpha = strength_density_to_absorption_coefficient([0.0, 1.0, 2.0], concentration_mol_L=0.1)
        transmission = transmission_from_absorption_coefficient(alpha, path_length_cm=0.01)
        doubled_path = transmission_from_absorption_coefficient(alpha, path_length_cm=0.02)
        doubled_concentration = transmission_from_absorption_coefficient(
            strength_density_to_absorption_coefficient([0.0, 1.0, 2.0], concentration_mol_L=0.2), path_length_cm=0.01)
        np.testing.assert_allclose(doubled_path, transmission ** 2)
        np.testing.assert_allclose(doubled_path, doubled_concentration)
        np.testing.assert_allclose(-np.log10(transmission), absorbance_from_absorption_coefficient(alpha, path_length_cm=0.01))
        np.testing.assert_allclose(transmission_from_absorption_coefficient(alpha, path_length_cm=0.01, percent=True), transmission * 100)

    def test_optical_constants_and_decadic_convention(self):
        # Choose k so that a one-centimeter sample has exactly one absorbance.
        wavenumber = np.array([1000.0, 2000.0])
        optical_k = math.log(10) / (4 * math.pi * wavenumber)
        alpha = optical_k_to_absorption_coefficient(wavenumber, optical_k)
        np.testing.assert_allclose(napierian_to_decadic_coefficient(alpha), [1.0, 1.0])
        np.testing.assert_allclose(transmission_from_absorption_coefficient(alpha, path_length_cm=1), [0.1, 0.1])

    def test_vacuum_and_optically_thick_limits(self):
        alpha = strength_density_to_absorption_coefficient([5.0, 10.0], concentration_mol_L=0)
        np.testing.assert_array_equal(transmission_from_absorption_coefficient(alpha, path_length_cm=1), [1.0, 1.0])
        self.assertEqual(float(transmission_from_absorption_coefficient(1000, path_length_cm=1)), 0)
        self.assertTrue(np.isfinite(absorbance_from_absorption_coefficient(1000, path_length_cm=1)))

    def test_invalid_and_ambiguous_inputs_fail_closed(self):
        for invalid in ([], [-1], [float("nan")], [[1, 2]], [float("inf")]):
            with self.assertRaises(ValueError):
                strength_density_to_molar_absorptivity(invalid)
        for arguments in ({}, {"density_g_cm3": 1.0}, {"concentration_mol_L": -1},
                          {"concentration_mol_L": 1, "density_g_cm3": 1, "molar_mass_g_mol": 20}):
            with self.assertRaises(ValueError):
                strength_density_to_absorption_coefficient([1], **arguments)
        for wave, k in (([0], [1]), ([1000, 2000], [0.1]), ([1000], [-0.1])):
            with self.assertRaises(ValueError):
                optical_k_to_absorption_coefficient(wave, k)
        for path in (0, -1, float("nan")):
            with self.assertRaises(ValueError):
                transmission_from_absorption_coefficient([1], path_length_cm=path)


if __name__ == "__main__":
    unittest.main()
