# STORCA methods

## Molecule reports

RDKit parses the supplied structure and computes the reported descriptors. Functional groups are explicit substructure matches, and the XYZ is a seeded starting geometry. The PubChem lookup admits a single exact RDKit isomeric structure match before associating third-party records. The report records request outcomes, source URLs and identities. Spectral links use a technique-specific, attributed PubChem annotation or an exact canonical-structure match against the curated NIST index.

Reaction cards match explicitly reviewed functional-group roles to a published example. They distinguish the documented pair from a structural analogue. The example's product identities and conditions belong to the cited experiment.

## Computed IR

STORCA uses retained ORCA optimization and vibrational evidence for its harmonic conformer spectra. The calculation records the method profile, conformer selection, temperature, frequency scaling and width convention. In the raw model the Gaussian FWHM is a rendering input. Gas, liquid, solution and solid measurement metadata describe the requested sample. Selecting a phase by itself does not generate an equilibrium ensemble for that phase.

The experimental FTIR workflow can model a measurement response and explore sampled local environments for eligible small systems. Native frequencies, model components and rendered outputs remain distinguishable. The sampled environment weights and gates have the scope described in [the IR roadmap](ROADMAP.md).

## Numerical IR comparisons

Use one CSV per trace with monotonic positive wavenumbers in cm⁻¹. The manifest binds each input's original bytes by SHA-256 and states its quantity separately from the column names. Measured trace quantities are decadic `absorbance`, `transmittance_fraction`, `transmittance_percent` and `relative_intensity`. For transmission, STORCA applies the appropriate scale and uses \(A=-\log_{10}T\). Intrinsic input quantities are `napierian_absorption_coefficient_cm-1` and `absorption_index_k`. The latter converts to absorption coefficient as \(\alpha=4\pi\tilde\nu k\).

For a measured trace, `condition` states the phase and a `measurement` object with geometry and corresponding instrument settings. Fill known temperature, composition, solvent, pressure or concentration and measurement details as appropriate to the phase. Use the [example](examples/ir-check/manifest.json) for the field names and units. Intrinsic comparisons use the separate intrinsic condition contract, including the observable.

The comparison uses the zero baseline and windows supplied by the caller. It integrates piecewise-linear traces, computes the centroid, and interpolates between samples to find half-height crossings. Asymmetry is the higher-wavenumber half-width minus the lower-wavenumber half-width divided by FWHM. Declared masked regions, clipped windows and unresolved crossings suppress conclusions. The numerical integrated signal is in input analysis units times cm⁻¹. A difference in integrated signal requires compatible quantities and `intensity_basis: "absolute"` on both inputs.

The declared positional tolerance and sampling or instrumental resolution determine whether an isolated band's peak and centroid support or conflict with positional agreement. Width and asymmetry differences are reported as diagnostics where resolved. No baseline, intensity, frequency shift or width is fitted to the observed trace.

## Reproducibility

The CLI writes structured JSON, binds local artifacts to content hashes where applicable and keeps native inputs and outputs for quantum runs. Historical reference coverage and the calibration and holdout definitions are described in [the spectroscopy benchmark notes](benchmarks/README.md). Experimental qualification of physical line shapes requires independently measured condition changes scored against predictions frozen before measurement access.
