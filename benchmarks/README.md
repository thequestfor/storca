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
acid first and formic acid second. No fresh xTB or ORCA result is included
in this release record. The following are **offline** checks. Reproduce them
with `python benchmarks/association/controls.py`.

| Molecule | RDKit 2026.09.3 geometry check | Still to test |
| --- | --- | --- |
| Acetic acid | Two monomer starts, 198 rigid trials, eight retained pairs including reciprocal contacts | Whether the cyclic minimum survives, K, pressure response, C=O assignments |
| Formic acid | Two monomer starts, 198 trials and reciprocal contacts from the same algorithm | Transfer to an independent gas measurement |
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
