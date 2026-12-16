# STORCA methods

## Molecule reports

RDKit parses the supplied structure and computes the reported descriptors. Functional groups are explicit substructure matches, and the XYZ is a seeded starting geometry. The PubChem lookup admits a single exact RDKit isomeric structure match before associating third-party records. The report records request outcomes, source URLs and identities. Spectral links use a technique-specific, attributed PubChem annotation or an exact canonical-structure match against the curated NIST index.

Reaction cards match explicitly reviewed functional-group roles to a published example. They distinguish the documented pair from a structural analogue. The example's product identities and conditions belong to the cited experiment.

## Ideal vapor association

`predict` resolves the monomer's canonical isomeric identity against a
[versioned model](storca/data/acetic_acid.json). This file also serves as
the template for other two-species studies. Supply documented reference
and theoretical formation enthalpies (kcal/mol of dimer), entropies
(cal/mol/K), standard pressure (Torr), allowed domain and positive paired
line strengths. Coordinate files for the bundled system illustrate the
species. The harmonic lines are separately sourced.

For each condition, compute ΔG° = ΔH° − TΔS° and K° = exp(−ΔG°/RT).
For r = pD/pM, solve r(1 + r) = K°P/p° with P = pM + pD. For a loading in
mmol/L of acid units, the ideal-gas equivalent pressure is pM + 2pD and
the left side is r(1 + 2r). In both cases use the rationalized positive
root. Report the dimer mole fraction r/(1 + r) and fraction of units
paired 2r/(1 + 2r) separately. A and B hold composition fixed. C and D
apply equilibrium at the requested temperature.

For a mode of strength I in km/mol and species concentration c in mol/L,
integrated Napierian absorption is 100 c I in cm⁻². Multiply by path in cm
and divide by ln 10 for integrated decadic absorbance in cm⁻¹ before
instrument effects. The line-pair centroid uses integrated strengths.
The plot separates the change per mole of monomer units from the CSV's
change in total column absorption. Optional molecular Gaussians have unit
area. They pass through the same transmission operator as `ir-render`.

The [two-pressure derivation](docs/physics.md) gives the inverse, its
physical interval and conditions for failure. For equal fractional precision
and cost, compare the magnitude of the change in ∂ln r/∂ln K = 1/(1 + xD)
between pressures, where xD is dimer mole fraction. Maximize the smaller
sensitivity under C and D. Unknown common strength cancels. Fractional
error bounds propagate through the ratio and then the monotone inverse.
For the bundled C fit propagate var(H) + T² var(S) − 2T cov(H,S) into
ln K. Vary the **same** ln K across pressures. No uncertainty is assigned
to D by this calculation.

## Perturbations and experiment design

- `ir-change` subtracts on the union of both traces' knots inside a
  complete unmasked window. It reports changes in conditions and uses
  separate window maxima for relative shapes. Width and asymmetry changes
  require one resolved band per trace with sample gaps at most a quarter
  of the width. Differences preserve the original frequency axes.
- `isotope` uses RDKit isotope masses with a complete unscaled ORCA
  Hessian and Cartesian dipole derivatives. For each mass set project the
  translations and rotations out of the mass-weighted Hessian, diagonalize
  and transform the dipole derivatives into the new modes. Require positive
  internal curvatures, agreement with parent frequencies within 0.2 cm⁻¹
  and intensities within 0.1 km/mol plus 0.5%. Match modes by displacement
  overlap. Check degeneracies jointly. The substitution uses one-based atom
  indices in the original Hessian. Isotopic SMILES in `spectrum` are rejected
  because an ordinary XYZ handoff loses mass labels.
- `ir-design` compares a specified replacement fraction against any
  nonnegative host loading. After whitening transmission noise and removing
  nuisance directions, the fixed score threshold bounds the **nonlinear**
  pure-host curve. No resolvable direction gives no proposed test. See the
  [bound, assumptions and worked example](examples/ir-design/README.md).

## Computed IR

STORCA uses retained ORCA optimization and vibrational evidence for its harmonic conformer spectra. The calculation records the method profile, conformer selection, temperature, frequency scaling and width convention. In the raw model the Gaussian FWHM is a rendering input. Gas, liquid, solution and solid measurement metadata describe the requested sample. Selecting a phase by itself does not generate an equilibrium ensemble for that phase.

The experimental FTIR workflow can model a measurement response and explore sampled local environments for eligible small systems. Native frequencies, model components and rendered outputs remain distinguishable. The sampled environment weights and gates have the scope described in [the IR roadmap](ROADMAP.md).

The default GOAT search uses xTB. RDKit seeds are available with
`--conformer-engine rdkit`. Read the recorded energy basis and weights before
interpreting a Boltzmann sum. Solvent labels are metadata. Explicit
`--cpcm water` (also ethanol, methanol or acetonitrile) supplies
[ORCA continuum polarization](https://www.faccts.de/docs/orca/6.1/tutorials/prop/cpcm.html)
to optimization and frequencies. Method keywords enter the calculation
reuse check. Seeds lack solvent and explicit first-shell contacts. Compare
matched molecular modes before attributing changes to polarization.

## Physical IR and measurement

Finite Gaussian response needs at least four grid samples per instrument
FWHM. The default kernel reaches eight standard deviations. The excluded
Gaussian mass times the range of each intensity bounds the truncation
error for endpoint-extended sampled data. Withhold finite absorbance
when that bound exceeds 0.1% of either convolved intensity. This protects
nearly opaque model bands. Experimental detection limits require separate
measurements. Edge guards exclude convolution outside the supplied grid.

For the isolated-gas calculation with declared concentration, positive line strengths and modeled populations are converted to a Napierian absorption coefficient. The modeled population is assigned only if all selected conformer calculations supply usable minimum and frequency evidence. The report records coverage of that modeled ensemble separately from real-sample population coverage. The Gaussian molecular linewidth remains an assumption. A declared optical path allows STORCA to calculate transmission, apply the instrument's Gaussian line spread to sample and reference intensities, then form their ratio and take the absorbance logarithm.

Use `storca ir-render MANIFEST --output DIRECTORY` with [the physical example](examples/ir-physical/render.json) as a template. Transmission accepts a Napierian absorption coefficient and a positive path length. It also accepts `napierian_strength_density` with `normalization: "unit_area_profiles_per_molecule"`, `population_weight_mode: "absolute_recorded"`, a `represented_population_fraction`, and `concentration` containing either `concentration_mol_L` or `density_g_cm3` and `molar_mass_g_mol` for a pure sample. ATR needs a CSV with `quantity: "optical_constants"`, `n_column` and `k_column`, and an `atr` object with `crystal_n`, `incidence_angle_degrees`, `reflections`, `p_power_fraction`, `reference_n` and `optical_response_role` (`modeled_sample` or `independent_optical_standard`). Both use explicit sample conditions and source hashes. A physical ATR trace with supplied optical constants represents the declared optical inputs.

The `ir-evaluate-physical` manifest has `schema_version: 1` and a `reference` containing `spectrum` and an intrinsic `condition` whose observable is `napierian_absorption_coefficient_cm-1`. Use `--prediction RUN_DIRECTORY/spectrum-report.json` for a modeled physical coefficient, or put a separately prepared `prediction` descriptor with the same syntax and its recorded `represented_population_fraction` inside the manifest. Add `regions_cm-1` to select windows. The evaluator retains diagnostic comparisons when real-sample coverage or condition metadata is missing.

## Numerical IR comparisons

Use one CSV per trace with monotonic positive wavenumbers in cm⁻¹. The manifest binds each input's original bytes by SHA-256 and states its quantity separately from the column names. Measured trace quantities are decadic `absorbance`, `transmittance_fraction`, `transmittance_percent` and `relative_intensity`. For transmission, STORCA applies the appropriate scale and uses \(A=-\log_{10}T\). Intrinsic input quantities are `napierian_absorption_coefficient_cm-1` and `absorption_index_k`. The latter converts to absorption coefficient as \(\alpha=4\pi\tilde\nu k\).

For a measured trace, `condition` states the phase and a `measurement` object with geometry and corresponding instrument settings. Fill known temperature, composition, solvent, pressure or concentration and measurement details as appropriate to the phase. Use the [example](examples/ir-check/manifest.json) for the field names and units. Intrinsic comparisons use the separate intrinsic condition contract, including the observable.

The comparison uses the zero baseline and windows supplied by the caller. It integrates piecewise-linear traces, computes the centroid, and interpolates between samples to find half-height crossings. Asymmetry is the higher-wavenumber half-width minus the lower-wavenumber half-width divided by FWHM. Declared masked regions, clipped windows and unresolved crossings suppress conclusions. The numerical integrated signal is in input analysis units times cm⁻¹. A difference in integrated signal requires compatible quantities and `intensity_basis: "absolute"` on both inputs.

The declared positional tolerance and sampling or instrumental resolution determine whether an isolated band's peak and centroid support or conflict with positional agreement. Width and asymmetry differences are reported as diagnostics where resolved. No baseline, intensity, frequency shift or width is fitted to the observed trace.

## Reproducibility

The CLI writes structured JSON, binds local artifacts to content hashes where applicable and keeps native inputs and outputs for quantum runs. Historical reference coverage and the calibration and holdout definitions are described in [the spectroscopy benchmark notes](benchmarks/README.md). Experimental qualification of physical line shapes requires independently measured condition changes scored against predictions frozen before measurement access.
