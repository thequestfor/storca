# STORCA methods

## Molecule reports

RDKit parses the supplied structure and computes the reported descriptors. Functional groups are explicit substructure matches, and the XYZ is a seeded starting geometry. The PubChem lookup admits a single exact RDKit isomeric structure match before associating third-party records. The report records request outcomes, source URLs and identities. Spectral links use a technique-specific, attributed PubChem annotation or an exact canonical-structure match against the curated NIST index.

Reaction cards match explicitly reviewed functional-group roles to a published example. They distinguish the documented pair from a structural analogue. The example's product identities and conditions belong to the cited experiment.

## Ideal vapor association

With supplied parameters, `predict` resolves the monomer's canonical isomeric identity against a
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

## Automatic gas association

The separate computational path has four stages. [Physical choices and
references](docs/physics.md#association-from-structure) explain the assumptions.

1. [Search](storca/gas_search.py) canonicalizes one stereospecified molecular graph.
   Fixed-seed ETKDGv3 generates at most 24 embeddings including donor torsion
   alternatives. MMFF94 or UFF ranks conformers. Two distinct conformers
   may seed a round-robin search over self and mixed conformer pairs.
   Direct donor–acceptor targeting, reciprocal contacts with free twist,
   Gasteiger dipole orientations and random van der Waals approaches give up
   to 512 trials. Orientations use molecular vectors. No acid-specific
   coordinates enter this process. The screen retains at most eight pairs.
   Trial counts supply no statistical weights.
2. [Native checks](storca/gas_native.py) use unrestrained GFN2-xTB, then
   r²SCAN-3c TightSCF TightOpt and a separate analytic Freq at the same level.
   Graph distances must be 0.70–1.26 times summed covalent radii for bonds
   and at least 1.18 for nonbonds. The closest intermolecular van der Waals
   ratio must be 0.48–1.18. Hydrogen-bond labels need H···A < 2.5 Å and
   D–H···A > about 135°. Check stereochemistry, all explicit atom permutations
   and identical-fragment exchange with proper rotations. Duplicate RMSD
   thresholds are 0.24 Å for dimer starts and 0.12 Å for optimized structures.
   Reject ambiguous proper rotation counts across 0.01, 0.025 and 0.05 Å.
   Require negative dimer electronic energy relative to two copies of the
   lowest admitted monomer. This comparison includes monomer deformation.
3. Check convergence, method echo, geometry, state and normal termination.
   Compare every echoed input line, accounting for ORCA's terminal marker.
   Compare Hessian and optimization coordinates after one translation and
   proper rotation of the whole system, with at most 0.00002 Å displacement
   per atom. Preserve atom order and relative fragment arrangement.
   Require a full Cartesian Hessian, six projected zeros, positive internal
   modes, unscaled frequencies, a complete IR table and an independent
   mass-weighted Hessian and dipole replay. Use the same tolerances as isotope
   replay, plus squared overlap ≥0.99 within each 0.2 cm⁻¹ frequency neighborhood.
   The native frequency job uses the first temperature and 1 atm,
   QuasiRRHO disabled and a 1 cm⁻¹ cutoff. ORCA 6.1.0 included the six
   projected zeros at a zero cutoff, making the vibrational energy undefined.
   Check the echoed cutoff and match the actual thermal oscillator list to
   all 3N − 6 internal modes. Reject the minimum if any internal frequency
   lies at or below the cutoff. No mode is raised or silently discarded.
   See the ORCA [frequency](https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/frequencies.html)
   and [thermochemistry](https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/thermochemistry.html)
   documentation. Require independent H, G and zero point energy to agree
   with ORCA within 0.05 kJ/mol at its
   printed symmetry number. Recompute with the accepted geometric symmetry.
4. [Thermodynamics](storca/gas_thermo.py) evaluates each temperature from the
   same unscaled modes, masses and rotational moments. Use molecular partition
   functions at volume kT/p° for translation and the nonlinear classical
   rigid rotor divided by the proper rotation count. Add zero point energy,
   thermal oscillator energy and 4RT for translation including pV and rotation.
   Subtract T times translational, rotational and vibrational entropies.
   Electronic degeneracy is one. Native totals are checks only. An optional
   library-level electronic energy substitution must cover the full set.
   Within each stoichiometry compute G° = −RT ln Σᵢ gᵢ exp(−Gᵢ°/RT) by
   subtracting the largest log weight. Each explicitly unique geometry gets
   gᵢ = 1. Fragment exchange is already accounted for in the graph and
   rotational treatment. No additional 1/2 factor is applied. Use
   ΔG° = G°D − 2G°M and solve mass action above in log space with a 10⁻⁹
   conservation tolerance and an analytical check where representable.

**Mirror coverage.** For structures with no specified stereochemistry or
preassigned multiplicity of wells, invert the entire assembly and compare it
against all admitted minima of the same composition under proper rotations
and graph permutations, including fragment exchange. A unique match within
0.01 Å is covered. Multiple matches or a nearest match between 0.01 and
0.12 Å remain ambiguous. When no match exists within 0.12 Å, a separate
sensitivity calculation represents a second well at the same energy and
ordinary IR strength for each unmatched image, simultaneously for both
species. It reports changes in ln K, conformer weights, pairing and band area.
The original explicit-minimum count and rotational symmetry remain fixed.
This diagnostic cannot establish a barrier between configurations.

[Observation](storca/gas_study.py) weights each IR line by the concentration
of that conformer in mol/L. Dimer intensities are per mole of **whole
complexes**. The per-monomer plotting convention of selected cluster workflows
does not apply. Internal-coordinate fingerprints label modes heuristically when
a component contributes at least 20%. For dimer modes, align each fragment to
the closest admitted monomer under graph permutations. Report mass-weighted
squared overlaps, with many dimer modes allowed to correspond to one parent.
Withhold individual shifts for ambiguous character, near degeneracy, best
squared overlap below 0.2 or fragment RMSD above 0.3 Å. Low total internal
projection (<0.2) flags predominantly intermolecular motion. Neither these
labels nor the plots establish experimental resolution. Signed line changes
are relative to the first condition including column changes. Optional
Gaussian profiles pass through the existing transmission operator before
taking logarithms. Use the stick table for full areas near zero wavenumber.

[Allocation](storca/gas_decisions.py) first keeps the lowest screen energy.
Reserve a different interaction motif for the second slot if possible.
Within this choice, for energy gap E in kJ/mol, score
(1 + relevant contacts) × [0.75 exp(−max(E−5,0)/RT) + 0.25 exp(−E/RT)].
Use consistent energy units and the original first temperature. A requested
donor stretch counts the corresponding donors, a carbonyl request uses oxygen
acceptors as a proxy, other named bands have no contact bonus. Ties prefer a
new parent pair. Compare equal-cost alternatives within each stoichiometry.
This is a screening heuristic. The weights do not represent probabilities.
Leave-one-out area changes per refinement core-hour describe influence only.

**Measurement choice.** For a pressure pair and resolved M and D areas
A₁…A₄, independent absolute errors with common SD s give a first-order SD of
the log ratio change equal to √Σ(s/Aᵢ)². Divide the log K sensitivity above by
this SD. Reject any area below 5s or above the specified linear range.
With supplied thermochemical models use the smaller score from C and D.
A single computed ensemble gives a local design at each temperature. Path
length affects absolute area. Without noise use equal fractional precision.
Unknown widths, overlap, correlated baselines and detector saturation need
separate checks. This calculation makes no nonlinear nuisance or power claim.

[Recovery](storca/gas_workflow.py) fixes the initial plan and budget by hash.
Each job has a separate attempt directory and process receipt including
executable, deck, output and product hashes. Replay validates original files
and rereads the physical evidence. Analysis changes write separate reports.
A reported interruption can be retried within the original caps. A forcibly
killed owner with an outstanding reservation requires inspection before any
further work. Jobs are serial within a locked campaign. Keep separate studies
serial on memory-limited machines.

An explicit ORCA error termination can accompany a zero process exit code.
The ledger preserves that process result. The report counts the failed
calculation separately and a retry uses a new charged slot. An ordinary
reader failure or a changed receipt cannot trigger this retry. Check the
frequency of each admitted candidate before optimizing the next. When the
frequency allowance is spent, skip new optimizations. On replay, still
verify all existing optimization records and retain their costs.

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
