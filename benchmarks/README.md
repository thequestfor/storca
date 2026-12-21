# Testing a predicted change in absorption

## Acetic acid in the gas phase

Run the [offline study](../README.md#install-and-try-it) and then run
`python benchmarks/association/score.py` with the installed package. The
script checks the [input digest and rules](association/protocol.json),
computes the model predictions and reads the [IR summaries](association/observations.json)
separately. The papers were available during development. This is a
retrospective test with no fitted spectral shifts or thermodynamic tuning.
[Sources, licensing and extraction](association/SOURCES.md) identify the
measurements and the calculated quantities that enter the comparison.

At 298 K, pressures of 0.004 and 1.5 Torr refer to monomer plus dimer.
The percentages count **monomer units**. The last three columns compare
with the static-cell IR result at the paper's 750 Torr standard pressure.

| Model | Low P | High P | K° | ln(K°/K°IR) | Absolute ΔG° error (kJ/mol) |
| --- | ---: | ---: | ---: | ---: | ---: |
| A · isolated monomer | 0% | 0% | — | — | — |
| B · fixed at C's 0.1 Torr composition | 29.36% | 29.36% | — | — | — |
| C · vapor NMR fit | 1.95% | 75.05% | 1,883 | +0.283 | 0.701 |
| D · published theory | 1.72% | 73.53% | 1,659 | +0.156 | 0.387 |

[Goubet et al.](https://doi.org/10.1039/C4CP05684A) report 1,419 ± 540.
Their inference also depends on calculated band strengths. Both predictions
fall in that reported range. A single summary with this uncertainty cannot
rank the methods. The simulation uses a 760 Torr standard internally, where
D gives 1,681. The 130 mm default cell is a common model path. The
experimental study varied path with pressure.

**Band assignments.** A common harmonic calculation puts the selected
carbonyl lines at 1,822 and 1,764 cm⁻¹. The corresponding jet-assisted
assignments are 1,792 and 1,733 cm⁻¹. Errors of +30 and +31 cm⁻¹ almost
cancel in the splitting (58 vs 59 cm⁻¹). Test that cancellation again on
other modes and species before relying on it. A has no dimer line.

**Population versus strength.** At 0.01 Torr, D predicts that heating from
298 to 340 K reduces the fraction of units in dimers from 4.2% to 0.2%.
The dimer share of the selected O–H area falls from 55.2% to 4.8%. The
per-dimer strength of this harmonic mode is 57 times the monomer's. No
coupled O–H envelope or absolute experimental accuracy follows from this.

**A narrower experimental check.** The [linearity protocol](association/linearity-protocol.json)
uses eight digitized monomer points from [Berasategui et al.](https://doi.org/10.5194/acp-20-13541-2020).
After division by the highest-density point, the remaining seven give
dimensionless RMSE 0.00919 and maximum absolute residual 0.0164 against
linear response. These are ratios to the anchor. Reported densities depend
on an equilibrium model. This tests consistency of the concentration trend.

## What measurement would matter?

1. Obtain replicated raw transmissions and blanks at 298 K with pressure,
   calibrated optical path, resolution, processing and pressure uncertainty
   recorded. Prefer resolved carbonyl areas. First verify area proportionality
   with path at fixed pressure and check baseline drift and interfering bands.
   Reject saturation and unresolved overlap before scoring.
2. If fractional precision and acquisition costs are equal, 0.004 and 1.5 Torr
   maximize worst-case sensitivity to ln K across C and D on this grid. At
   130 mm, D predicts a **0.000898 cm⁻¹** dimer carbonyl area at the low end
   and **22.52 cm⁻¹** at the high end before the instrument. Verify usable
   dynamic range first. Vary path as required and rerank feasible pairs
   using measured errors. Pressure error matters at the low endpoint.
3. The predicted change in dimer/monomer area ratio is 1 for B, 151.26 for
   C and 158.36 for D. Separating C and D as exact point hypotheses requires
   less than 1.1465% bounded fractional error per ratio and exact pressures.
   Varying the shared NMR-fit ln K by one fit standard deviation gives
   140.25–162.80. It includes D. First test whether the **pressure law**
   holds. Discriminating the two thermochemical models requires independent
   constraints on their uncertainties.
4. Freeze the endpoints and hold 0.1 Torr aside. Infer K and the common
   strength ratio from the endpoints, then predict the middle ratio without
   refitting. D predicts 0.4439 there. Compare the blind error with fixed
   composition and measurement repeatability. Check other bands for
   consistency. Archive unresolved cases. A systematic residual can signal
   further species, nonlinearity or changing strengths.

The inversion checks in the scorer use simulated ratios and a common
rescaling. The largest relative numerical error was below 10⁻¹⁴ in the
development run. The README's rounded ratios give K ≈ 1,681 at 760 Torr
with a conditional range of 1,264–2,210 if both ratios have 5% bounded
errors. A suitable independent series of paired experimental areas or raw
spectra with metadata and replicate errors is still missing. It is needed
to score the inversion, pressure response and measurement choice.

## Earlier spectral comparisons

The [legacy manifest](manifest.json) records digitized spectra of different
compounds and phases. The retained [B3LYP/def2-SVP](b3lyp_def2_svp_baseline_report.json)
and [r²SCAN-3c](r2scan_3c_candidate_report.json) reports cover eight and
three entries. On their three common entries mean Pearson correlation is
about 0.529 and 0.479 respectively. This small development set has mixed
conditions and a shared calibration history. It cannot select a general
winner or validate widths. Keep old references and their original units
separate from the pressure experiment.

## Automatic association from SMILES

The [frozen native protocol](association/native-protocol.json) covers acetic
acid first and formic acid second. See the [native results](#native-results)
below. The following are **offline** checks. Reproduce them
with `python benchmarks/association/controls.py`.

| Molecule | RDKit 2026.09.3 geometry check | Still to test |
| --- | --- | --- |
| Acetic acid | Two monomer starts, 198 rigid trials, eight retained pairs including reciprocal contacts | Independent pressure series with replicate area errors |
| Formic acid | Two monomer starts, 198 trials and reciprocal contacts from the same algorithm | Resolved area series matched to the same experimental conditions |
| Methanol | One monomer start and directed or other contacts among 36 trials | Soft modes, weak binding and missing oligomers |
| Ethanol | Two conformer starts, 108 trials, mixed conformer pairs | Changes in conformer weights on association |
| Ethane | Surface contacts without an inferred hydrogen bond | Binding or unresolved search, never automatic zero population |
| OH radical, methylammonium, disconnected methanols | Rejected before execution | Outside the physical model |

The recovery test runs a Python fixture with synthetic spring constants, an
intentional failure, a restart, a second temperature series and a changed
Hessian. The unbound control suppresses both the dimer frequency job and the
equilibrium estimate. Separate local replays of previously retained isolated
methanol and acetaldehyde force fields, using their original quasi-harmonic
treatment, reproduced printed Gibbs energies within 0.001 kJ/mol. This is a
numerical check only. Original private data are outside this distribution.

**Ethanol control.** [Rotational spectroscopy work on ethanol](https://www.sciencedirect.com/science/article/abs/pii/S0022285217300735)
describes trans and two mirror-related gauche configurations of its monomer.
The offline seed screen found a trans start and one unmatched gauche start.
The control checks a reflected partner explicitly and guards against counting
it twice. For intuition, if the two sampled wells had equal Gibbs energies,
the gauche fraction would change from 1/2 to 2/3 with the extra mirror well.
Holding the dimer partition sum fixed would multiply K by (2/3)². The actual
dimer set can also be incomplete. The mirror scenario leaves the frozen
prediction unchanged.

**Allocation test.** With two equal-cost selections from four hypothetical
dimer wells, the fraction of a synthetic target area covered depends on which
well is bright. The three rows deliberately use different intensity assignments
with the same screen. No native speedup or experimental gain follows.

| Bright well | Contact-aware | Energy | Diversity |
| --- | ---: | ---: | ---: |
| Double contact | 76.8% | 21.8% | 29.6% |
| Other contact | 3.8% | 98.4% | 4.7% |
| Single contact | 5.5% | 7.8% | 96.8% |

**Feasibility test.** For the supplied C=O model at 298 K and 130 mm the
equal-fractional-precision pair is 0.004 and 1.5 Torr. Under D, its smallest
and largest areas are 0.000898 and 22.52 cm⁻¹. Assuming independent absolute
area SD 0.001 cm⁻¹, five SD minimum and 12 cm⁻¹ upper linear limit, neither
extreme qualifies. The best worst-case C/D score selects 0.1 and 0.3 Torr.
Under D the weakest area is now 0.406 cm⁻¹ and log sensitivity falls from
0.359 to 0.103. These are hypothetical measurement limits. Confirm resolution,
saturation, pressure calibration and correlated errors before choosing a cell.

### Native results

The paired test used RDKit 2026.09.3, GFN2-xTB 6.7.1 and ORCA 6.1.0 on
macOS arm64. Both SMILES went through the [same search and validation](../METHODS.md).
The references were available during development. Only the scorer used
their answers. The two acids share a binding motif, so transfer within
this pair says little about alcohols or other functional groups.

**Acetic acid.** Three of eight xTB starts reached the same cyclic
structure. The r²SCAN-3c minimum retained two O–H···O contacts with
H···O distances of 1.63 Å. All 42 internal modes were positive, the
lowest at 54.3 cm⁻¹. Electronic binding was −72.76 kJ/mol relative to two
isolated lowest monomers. With both monomer conformers and this one
verified dimer, ΔG° at 1 atm was −21.33 kJ/mol at 298 K and −14.67 at
340 K. A singly hydrogen-bonded pair optimized 51.33 kJ/mol above the
ring. No frequency slot remained for it. It contributes no weight to this
conditional prediction and remains unverified.

At the [static-cell reference](association/SOURCES.md) of 750 Torr and
298 K, the automatic K° was **5,408** against **1,419 ± 540** from IR.
The signed ln K error was +1.338 and the absolute ΔG° error was 3.31 kJ/mol.
The supplied C and D models above both had smaller errors. Harmonic C=O
frequencies of 1813.54 and 1749.46 cm⁻¹ exceeded the assigned fundamentals
by 21.54 and 16.46 cm⁻¹. The predicted splitting was 64.08 cm⁻¹, 5.08 cm⁻¹
above the observed 59. The two projections onto the monomer carbonyl
mode each carried about 0.486 squared overlap.

At 0.1 Torr the paired fraction of acetic acid units fell from 49.26% at
298 K to 4.41% at 340 K. The dimer share of the harmonic O–H area fell
from 97.00% to 60.55%. The area can be large because the intense dimer
mode carries about 3,640 km/mol per pair against 54.7 km/mol for the main
monomer. Neither the coupled O–H envelope nor measured absolute areas
have been validated. Using the same hypothetical limits as the feasibility
test, the automatic 298 K C=O calculation also chooses 0.1 and 0.3 Torr.

The prespecified 100 cm⁻¹ soft-mode entropy scenario moves the acetic acid
K° to 1,620 (750 Torr, 298 K) and the 0.1 Torr paired fraction to 26.75%.
Its closer agreement does not identify the source of the original error.
The primary score retains harmonic thermochemistry.

An exploratory check against the [vapor NMR fit](https://pmc.ncbi.nlm.nih.gov/articles/PMC7248931/)
shows why. At 298.15 K, ensemble-weighted ΔH° was −68.71 kJ/mol and
ΔS° = (ΔH° − ΔG°)/T was −159.0 J/(mol K), compared with the fit's
−64.35 kJ/mol and −153.1 J/(mol K). The soft-mode scenario left ΔH°
close to −68.71 and moved ΔS° to −169.0 J/(mol K). A larger entropy
penalty can compensate for overly favorable enthalpy. This comparison
uses local model values against a joint fit across four temperatures.
It cannot isolate the electronic energy error.

**Formic acid.** Two monomers and two dimers passed. The cyclic and singly
hydrogen-bonded minima bound electronically by −69.78 and −24.70 kJ/mol.
The latter contributed about two parts per million of the calculated
dimer population at 298 K. Its mirror classification was ambiguous.
The paired fraction of formic acid units at 0.1 Torr fell from 20.19%
at 298 K to 1.10% at 340 K.

Reweighting the same minima at the [experimental 296 K](association/SOURCES.md#formic-acid-transfer-check)
gave pM²/pD = **78.37 Pa** versus **361 ± 45 Pa**. The corresponding
formation constant at 1 atm was 1,293 versus 281, an overestimate by
4.61×. The signed ln K error was +1.527 and the absolute ΔG° error was
3.76 kJ/mol. With soft-mode entropy the predicted dissociation quantity
was 113.94 Pa, still a 3.17× overestimate of association. The result
argues against treating the closer acetic acid scenario as a general fix.

**Numerical and selection checks.** All 28 temperature and pressure points
closed mass balance and log mass action to within 2 × 10⁻¹⁵. Converting
back from monomer-equivalent loading reproduced species pressure to
within 10⁻¹⁵ relative error. For the seven admitted minima, native and
independently reconstructed H, G and zero point energy agreed within
0.001 kJ/mol at the native symmetry numbers. The screen and energy-only
rule selected the same two dimers for both acids. Diversity alone differed
for formic acid. The unselected structures lack comparable quantum
calculations, so there is no demonstrated native ranking advantage here.

**Recovery and cost.** The first acetic acid frequency input used a zero
cutoff. ORCA counted six projected zeros as thermal vibrations, wrote
nonfinite energies and reported a properties error despite a zero process
exit status. Four valid earlier jobs were reused. Changing only the
cutoff to 1 cm⁻¹ reproduced the identical Hessian and gave exactly 18
internal thermal modes for that monomer. The failed job stayed charged.
The second dimer optimization cost 585 s out of 1,147 s. The scheduler
now checks each selected structure before spending on another when the
remaining frequency budget could run out. Historical costs are retained.
Both studies spent 10 xTB jobs, four optimizations and four frequency
attempts each on one core. Formic acid took 345 s without a failed call.
Combined measured time was 1,491.43 native seconds, with 426 MiB peak
sampled process-tree memory. No production rate or liquid inference follows.
The [calculation code](https://github.com/thequestfor/storca/tree/cdec5dc0e2b35ab56978bcfb316a13b712d86e2a)
includes the corrected frequency input and predates the scheduling change.

### Native execution and scoring

For each molecule run the following **once** with working xTB and ORCA.
Use a separate output directory per molecule. A new directory starts a new
budget. Never use a new directory to resume.

```sh
storca predict 'CC(=O)O' --temperature 298,340 --pressure-torr 0.004,0.01,0.03,0.1,0.3,1,1.5 --compute --output gas-acetic
storca predict 'O=CO' --temperature 298,340 --pressure-torr 0.004,0.01,0.03,0.1,0.3,1,1.5 --compute --output gas-formic
```

For example, continue the original study using
`storca predict 'CC(=O)O' --compute --resume gas-acetic`.
Score the printed study path with
`python benchmarks/association/score_native.py path/to/study.json`.
The scorer separately reads reference targets and checks the manifest,
receipts, artifacts, temperatures, pressures, balance and ensemble calculation.
Use the strongest 298 K weighted assigned C=O line per species between
1500 and 2100 cm⁻¹. Withhold assignments if absent or if the runner-up
has at least 90% of the leading weighted strength. Compare splitting as
monomer minus dimer. See [measurement sources](association/SOURCES.md).
Report unselected candidates and unavailable comparisons. Check absolute
areas with independent data before interpreting any forecast as calibrated.
