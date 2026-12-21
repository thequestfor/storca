# Acetic acid vapor benchmark sources

This is a retrospective comparison. The [prediction inputs](../../storca/data/acetic_acid.json)
and [scoring protocol](protocol.json) describe a two-species model of
2 M ⇌ D, with trans monomer M and cyclic dimer D. The pressure series is a
model study. The available measurements support separate checks of
thermodynamics, band assignments and relative absorption.

## Population models and molecular structures

[Ondřej Socha and Martin Dračínský (2020)](https://doi.org/10.3390/molecules25092150),
Table 2 and [supplement](https://mdpi-res.com/d_attachment/molecules/molecules-25-02150/article_deploy/molecules-25-02150-s001.pdf),
use 1 atm (760 Torr) as the standard pressure. Values are per mole of dimer
formed. Thermodynamic inputs and reformatted coordinates are adapted under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), © 2020 the authors.

* **C, experimental reference.** Table S2 reports the joint vapor NMR fit in
  FEP inserts at 25, 60, 80 and 100 °C. ΔH = −15.38 ± 0.54 kcal/mol and
  ΔS = −36.6 ± 1.5 cal/(mol K). With both quantities in kcal units the
  covariance is +0.00080 kcal²/(mol² K). The variance of ΔH − TΔS includes
  the term −2T cov(H,S). This gives a standard deviation of 0.121 kcal/mol
  at 298.15 K, consistent with the reported ΔG° = −4.48 ± 0.12 kcal/mol.
  The printed H and S yield −4.468 kcal/mol. Rounding matters. The authors'
  Monte Carlo errors describe fit uncertainty. Their lowest-temperature data
  show deviations that may reflect noise or further association.
* **D, computational estimate.** Table 2 gives ΔH = −15.46 kcal/mol for
  composite CCSD(T) with a complete-basis estimate from MP2 and ΔS = −37.12
  cal/(mol K) from the common MP2/aug-cc-pVTZ thermal calculation. STORCA
  reuses the published results and holds H and S constant over the study.
  Neither model supplies a calibrated error for a new temperature. At 298 K
  the NMR fit is evaluated 0.15 K below its lowest measurement temperature.
* **Geometry.** The [monomer](../../storca/data/acetic_monomer.xyz) and
  [dimer](../../storca/data/acetic_dimer.xyz) reproduce Tables S5 and S6,
  page 12, in XYZ format. All 24 rows retain the original order and Å units.
  These MP2/aug-cc-pVQZ structures illustrate the two species. The IR
  calculations below used a different electronic structure method.

The NMR paper infers loading from concentration and calls the quantity
`p_M + 2 p_D` total pressure in Eq. 3. A manometer measuring pure acid
vapor instead reads `P = p_M + p_D`. Carrier gas pressure is separate.
For ideal gases, `K° = p_D p° / p_M²`. Change a dimensionless K° from a
760 Torr to a 750 Torr standard by multiplying it by 750/760.

## Vibrational predictions and independent IR checks

[Castaneda et al. (2003)](https://doi.org/10.1016/j.molstruc.2003.07.010),
[Table 5, p. 33](https://limbach.userpage.fu-berlin.de/denisov/193.pdf#page=9),
supplies four calculated B3LYP/6-31++G(d,p) frequencies and integrated
intensities. The two IR-active dimer modes have Bᵤ symmetry and their
strengths apply per mole of dimers. The table's experimental dimer values
refer to dichloromethane solution and are excluded. The sticks alone cannot
supply measured widths, rotational contours or coupled O–H resonances.

[Goubet et al. (2015)](https://doi.org/10.1039/C4CP05684A) provide two
different checks. See also the [SOLEIL experiment summary](https://www.synchrotron-soleil.fr/en/news/infrared-support-thermodynamics).

* Table 3 gives gas-phase C=O fundamentals of 1792 and 1733 cm⁻¹ for M and D.
  The assignments use jet cooling to reduce hot bands at 0.5 cm⁻¹ survey
  resolution. They test assigned positions and splitting. A 298 K peak
  maximum can differ. The broad dimer O–H region contains multiple coupled
  features and lacks a single comparable center.
* Figure 5 summarizes 18 static-cell pressures at 298 K, 0.004–1.5 Torr.
  The slope of `x_D / x_M²` versus P gives K° = 1419 ± 540 at p° = 750 Torr.
  The final ΔG° estimate including sensitivity to calculated intensities is
  −18.0 ± 1.4 kJ/mol. These are related summaries of one analysis. The
  inferred fractions depend on B98 and RI-MP2 band strengths. The authors
  varied path with pressure, using the 13 cm cell only over 0.2–1.5 Torr.
  Extrapolating that path across the model grid does not reproduce the
  measurement series.

[Yuan Fang (2018)](https://escholarship.org/uc/item/4wn282rd), §4.3 and
Fig. 4.1, also shows gas-phase features near 1790 and 1733 cm⁻¹ at 296 ± 1 K
and 5, 55 and 117 mTorr. The gas was probed through the blank half of a
grid in a cell containing oxide samples, at 4 cm⁻¹ resolution. Neither
source furnished a directly reusable numerical series with paired absolute
band areas, full path and processing metadata and replicate errors. No
published figures or reconstructed pressure traces are bundled.

## Secondary monomer linearity check

[Matias Berasategui, Damien Amedro, Luc Vereecken, Jos Lelieveld and John N.
Crowley (2020)](https://doi.org/10.5194/acp-20-13541-2020), §§2.3 and 4.1.1,
measured acetic acid in an 86.3 m cell at room temperature with nitrogen
to 700 Torr total. [monomer_oh.csv](monomer_oh.csv) is a digitized adaptation
of all eight square markers in the upper panel of [Supplement Fig. S1, p. 5](https://acp.copernicus.org/articles/20/13541/2020/acp-20-13541-2020-supplement.pdf#page=5)
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/),
© 2020 the authors. The columns give reported monomer number density in
molecules/cm³ and integrated absorbance of the 3583 cm⁻¹ band in cm⁻¹.
The initial dose calculation used a literature dimerization constant.
The authors considered dimerization negligible after dilution. The separate
dimer panel is excluded because the paper also describes a 15 cm dimer cell.

**Extraction.** Supplement SHA-256
`91f1abfbb6240a48f15f40137482f3606a2cc8801b62fabd3d6d35b715d618f7`.
Render the PDF media box at 2389 × 3380 pixels. Use zero-based pixel centers
with the top left as origin and subtract (530, 260) from the coordinates.
The top plot runs from x = 256.5 to 1149.5 and from y = 452.5 up to 55.5.
Find the centroid of each square's dark interior after retaining pixels
with all 13 × 13 neighbors including the center below 128 on an 8-bit
gray scale. This suppresses the thin trend line. Convert with
`n = (x − 256.5) × 6e14 / 893` and `area = (452.5 − y) × 25 / 397`.
Round n to 10¹² molecules/cm³ and area to 0.01 cm⁻¹. Repeating at thresholds
55 and 210 with recalibrated axis centers moved unrounded readings by less
than 6 × 10¹¹ molecules/cm³ and 0.09 cm⁻¹. These differences describe
digitization sensitivity only. Individual measurement errors are unavailable.

The [secondary protocol](linearity-protocol.json) uses ratios within this
single panel. The common path and logarithm convention cancel. The check
cannot establish absolute intensities, molecular populations or the
accuracy of a predicted pressure-dependent spectrum.

## Formic acid transfer check

An [independent infrared study](https://pubmed.ncbi.nlm.nih.gov/17411127/)
reports eleven spectra at 296.0(5) K, 14.28(25)–314.0(24) Pa and path
19.7(2) cm. Its reported dissociation quantity pM²/pD is 361(45) Pa.
Keep the reported uncertainties as printed without inferring a confidence
level. The comparison uses dimensionless formation K° = 101325/361 at 1 atm.
The scoring addendum reweights the frozen minima at 296 K offline, separately
from the native 298 and 340 K study. No new force fields are calculated.
The published summary alone cannot test detailed absolute line intensities
or establish a matched experimental pressure series at the model path.
