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
