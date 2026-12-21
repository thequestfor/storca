# What can a change in an IR spectrum establish?

A measured band can change because the species populations, molecular response or
instrument transfer changed. STORCA separates those three contributions. This
reference explains the model choices and tests that could overturn them. The
[roadmap](../ROADMAP.md) tracks implementation.

## A pressure experiment that cancels an unknown intensity

For an ideal gas with only monomer M and dimer D, let P = pM + pD, r = pD/pM
and K = pD p° / pM². The standard pressure p° must match the thermochemistry.
Then r(1 + r) = KP/p°. A loading expressed in monomer equivalents counts each
dimer twice. Inert carrier pressure belongs outside P.

Suppose resolved, unsaturated intrinsic areas give a dimer/monomer ratio
R = b r, with unknown per-species strength ratio b constant across pressures
at fixed temperature. For two pressures, s = P₂/P₁ > 1 and q = R₂/R₁ eliminate b.
[association.py](../storca/association.py) solves r₁ = (s − q)/(q² − s).
The interval √s < q < s is essential. At either limit even highly precise
ratios can leave K unresolved. Pressure-dependent strength changes, additional
species, saturation or an incorrect pressure convention can invalidate the
inversion. Varying optical path at fixed P provides a control for instrumental
nonlinearity. A centroid shift alone cannot establish association.

The [acetic acid model](../storca/data/acetic_acid.json) separates published
[harmonic calculations in Table 5](https://limbach.userpage.fu-berlin.de/denisov/193.pdf#page=9)
from [vapor NMR and computed thermochemistry](https://doi.org/10.3390/molecules25092150).
[Goubet and colleagues](https://pubmed.ncbi.nlm.nih.gov/25704312/) used
jet spectra for assignments and 298 K static-cell spectra for equilibrium.
Preserve that experimental distinction. The [retrospective protocol](../benchmarks/association/protocol.json)
can check summary quantities. Independent raw pressure series would be needed
to test inversion accuracy and the choice of measurement.

## What sets each molecule's response?

**Intramolecular motions.** [spectrum.py](../storca/spectrum.py) provides
harmonic conformers. Track stretches, bends and torsions by
[mode character](../storca/mode_character.py) across geometries. Near
degeneracy, compare a coupled subspace and its summed intensity. A combination
band near a fundamental can borrow intensity through Fermi resonance.
[Generalized vibrational perturbation theory](https://pubmed.ncbi.nlm.nih.gov/36322968/)
treats strong couplings by diagonalization. Reuse
[ORCA's VPT2 implementation](https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/vpt2.html)
for suitable isolated minima if this discrepancy matters. Preserve the
resonance list and mixed intensities. Large-amplitude torsions and
proton-sharing modes require separate checks. The
[NEARIR approximation](https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/vibrations.html)
alone leaves frequencies uncorrected. Neither option currently establishes
a liquid linewidth in STORCA.

**Local environment.** Continuum polarization can test sensitivity to bulk
dielectric response. An explicit first shell becomes important when the
hypothesis depends on donor geometry, as in
[2D IR experiments on methanol around amides](https://pubmed.ncbi.nlm.nih.gov/41885524/).
[bulk_embedding.py](../storca/bulk_embedding.py) extracts shells and
[local_mode_fd.py](../storca/local_mode_fd.py) computes projected response.
Test shell size and outer charges independently. Separate the geometry
contribution by repeating the projection at the same geometry with charges
removed. Compare donor and acceptor counts, angular distributions, density
and temperature across independent trajectories before weighting the results.
The retained methanol pilot established a conditional response for one
environment. Its failed sampling checks preclude equilibrium weights.

**Frequency maps and cost.** [Water frequency maps](https://pubmed.ncbi.nlm.nih.gov/15267730/)
use the field along a bond. [Transfer tests](https://pubmed.ncbi.nlm.nih.gov/26583990/)
also assess dipoles and coupling. Recalibrate by chemical environment before
transferring to alcohols. [Liquid methanol line-shape calculations](https://pubmed.ncbi.nlm.nih.gov/21063605/)
already combine electronic structure and dynamics. Assess the value of
[adaptive acquisition](../storca/environment_acquisition.py) and
[xTB-to-DFT transfer](../storca/frequency_transfer.py) on excluded coordination
classes, independent trajectories and compounds. Check frequency and intensity
separately. Abstain outside the sampled domain. Recent
[structured corrections between DFT levels](https://pubmed.ncbi.nlm.nih.gov/43070933/)
illustrate how the training target limits the claim. Agreement with DFT
still requires an experimental test.

## Where does the width come from?

A distribution of static frequencies loses temporal ordering. Hydrogen-bond
exchange changes frequency correlations and can narrow a line. Population
relaxation and phase loss also broaden it. [Ultrafast alcohol measurements](https://pubmed.ncbi.nlm.nih.gov/25531023/)
probe OD relaxation, while [dephasing theory](https://pubmed.ncbi.nlm.nih.gov/31990552/)
addresses coherence. Assigning the entire measured width to one lifetime
would confound these effects.

A dynamical comparator can transform the
[total dipole autocorrelation](https://pubmed.ncbi.nlm.nih.gov/31188595/)
with the chosen response prefactor and quantum approximation. Retain
intermolecular cross terms and check sampling interval, trajectory length,
windowing and replicate variance. A 4,000 cm⁻¹ upper frequency requires
sampling faster than 4.17 fs even at the Nyquist limit. Sparse equilibrium
snapshots cannot recover these dynamics. A learned potential also needs
a validated [dipole model](https://pubmed.ncbi.nlm.nih.gov/29147518/).
For periodic systems check polarization continuity before differentiation.

## Measurement, estimation and uncertainty

[ir_measurement.py](../storca/ir_measurement.py) convolves sample and reference
intensities before taking their ratio and logarithm. This order matters for
unresolved absorption. [NIST quantitative spectra](https://www.nist.gov/mml/csd/chemical-process-and-nuclear-measurements/nist-srd-79-quantitative-infrared-database)
include multiple resolutions and apodizations. Avoid applying the same
processing twice or counting variants as independent experiments. For ATR
use complex optical constants, polarization and incidence angle.
[Effective path length](https://pubmed.ncbi.nlm.nih.gov/18341357/) depends
on the optical configuration.

[Finite-resolution identifiability research](https://arxiv.org/abs/2608.02637)
and [path optimization](https://amt.copernicus.org/articles/18/2537/2025/index.html)
motivate evaluating competing explanations through the same instrument.
The [gas-cell detector](../examples/ir-design/README.md) bounds all pure-host
loadings for a fixed score. Its false alarm model assumes known covariance.
The pressure-pair criterion instead assumes equal fractional precision of
resolved area ratios. Test both assumptions with replicate blanks and
standards across the working range.

For a difference spectrum Δ = Y₂ − Y₁, propagate the two measurement
covariances **and** subtract both cross-covariances. Shared theory errors can
cancel. A change in mode identity can destroy that advantage. Separate
numerical error, sampling, thermochemistry, molecular model discrepancy
and instrument error. [Conformal calibration in mid-IR](https://pubmed.ncbi.nlm.nih.gov/40602133/)
motivates checking interval coverage and width on independent samples. Split
by compound and instrument before calibration. Exchangeability across a
new solvent or phase needs fresh evidence.

## Upstream software boundaries

Upstream activity checked in December 2026. Release links show maintenance.
The deployed version still needs its own compatibility check.

| Upstream | Reuse | STORCA responsibility |
| --- | --- | --- |
| [ORCA 6.1.1](https://www.faccts.de/orca-6-1-1/) and [xTB 6.8.0](https://github.com/grimme-lab/xtb/releases) | Conformers, molecular derivatives, screening | Validate state, geometry and mode correspondence. Separate cheap screening weights from thermodynamics. |
| [GROMACS 2026.4](https://manual.gromacs.org/) | Bulk trajectories | Check force-field domain, independence, shell selection and weights. |
| [CP2K 2026.2](https://github.com/cp2k/cp2k/releases) and [periodic moments](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/DFT/PRINT/MOMENTS.html) | Optional independent dynamics comparator | Verify the installed build supports the required observable and polarization convention. |
| [RADIS 0.17.1](https://github.com/radis/radis/releases) and [line-by-line solver](https://radis.readthedocs.io/en/develop/lbl/lbl.html) | Optional gas standards with suitable line lists | Check species, broadener, temperature range and source rights. Acetic acid dimer coverage remains unestablished. |

## Falsifiable experiments

These are proposed research tests. They carry no release or validation claim.

1. **Can two pressures recover K more accurately?** Blind a pressure series,
   compare the selected pair against the median feasible pair at equal
   acquisition time, and score absolute log K error against independent
   thermochemistry. Reject the advantage if error fails to decrease or the
   unresolved fraction rises. Use a third pressure to test the constant-b assumption.
2. **Does targeting molecular calculations help?** Compare adaptive sampling
   against stratified random and diversity-only selection at equal core-hours.
   Score held-out changes in centroid and integrated area, then compare to
   independent measurements. Reject the efficiency gain if either error
   increases without reducing cost. Count failed jobs.
3. **Does temporal information matter?** Compare a time-ordered frequency
   and dipole model with a static mixture built from the same snapshots.
   Freeze optical settings and compare changes in width and asymmetry across
   temperatures. Reject the added complexity if errors fail to improve beyond
   repeatability. Independent relaxation or 2D IR data can test the mechanism.

## Association from structure

**Search versus equilibrium.** A few well-chosen intermolecular orientations can
reach basins that repeated monomer embedding misses. [ETKDG](https://pubmed.ncbi.nlm.nih.gov/32155061/)
supplies a reproducible small starting set. STORCA aligns two generic donor
arms and acceptor targets, then rotates about their common target axis.
One-sided, electrostatic and surface starts hedge against this bias. Relax
each retained seed without constraints using [GFN2-xTB](https://pubmed.ncbi.nlm.nih.gov/30741547/).
Its multipole and dispersion model makes it useful for triage. Its energy order
can miss the strongest absorber. Repeated visits by a generator or a restrained
trajectory have no equilibrium interpretation here. [GOAT](https://pubmed.ncbi.nlm.nih.gov/39959942/)
would be a useful independent search for missed basins on flexible systems.
Run such a comparison separately with matched computational spending.

**Choice of Hamiltonian.** [r²SCAN-3c](https://pubmed.ncbi.nlm.nih.gov/33588555/)
combines a tailored triple-zeta basis, dispersion and geometrical counterpoise.
Use the [complete ORCA composite](https://www.faccts.de/docs/orca/6.1/manual/contents/modelchemistries/3cmethods.html).
Do not add a second empirical dispersion or counterpoise term. Residual basis
superposition, density and correlation errors remain. Compare same-geometry
monomer and dimer differences with a larger-basis independent calculation if
the observable changes appreciably under the ±5 kJ/mol stress. Never select a
method by fitting the observed equilibrium.

**Counting states.** [Rotation and permutation symmetry](https://pubmed.ncbi.nlm.nih.gov/21141931/)
and [conformational entropy](https://pubmed.ncbi.nlm.nih.gov/33759518/) enter at
different steps. Swapping the two molecules in a coordinate file supplies no
new well. An actual proper rotation that exchanges fragments does reduce the
rotational partition function. A second independent, equal-free-energy
monomer conformer doubles the monomer partition sum and reduces K by four
when the dimer set is unchanged. This is why a dimer-only search can be
misleading. An unresolved internal rotor or a pair of torsional wells sampled
as both separate conformers and one free rotor requires dedicated treatment.

**Soft motions and reference state.** Follow the [ORCA frequency controls](https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/frequencies.html)
and check the printed [thermochemistry](https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/thermochemistry.html).
Alongside harmonic entropy, use a [Grimme-type interpolation](https://pubmed.ncbi.nlm.nih.gov/22782805/)
between harmonic and free-rotor entropy with weight 1/[1+(100 cm⁻¹/ν)⁴] on
the harmonic term and limiting inertia 10⁻⁴⁴ kg m². Keep energies unchanged.
This tests sensitivity to very weak intermolecular modes. It cannot recover a
barrier, tunneling splitting or dissociation continuum. If influential, use
relaxed torsional potentials, symmetry-consistent hindered-rotor state sums
and an explicit check for overlap with the conformer ensemble.

For a gas reference change, K° scales with the new standard pressure for this
reaction, leaving physical populations invariant. The [standard-state
conversion](https://onlinelibrary.wiley.com/doi/full/10.1002/anie.202205735)
to a concentration reference adds ΔnRT ln(RTc°/p°) to ΔG° with Δn = −1.
This conversion alone supplies no solvation, activity coefficient or competing
solvent structure. Liquid calculations require their own experimental test.

**Value per calculation.** Formal [multifidelity allocation](https://kiwi.oden.utexas.edu/papers/multi-fidelity-uncertainty-quantification-peherstorfer-beran-willcox.pdf)
needs measured costs and useful cross-level relationships. The currently
bounded screen records its choices alongside energy and diversity baselines.
Until held-out measurements or larger independent ensembles establish an
improvement, treat the contact score as a hypothesis. Compare absolute area
changes as well as normalized fractions. A lost band and a missing minimum
must remain visible even when the remaining weights sum to one.
