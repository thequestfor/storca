# Can a gas cell distinguish an impurity from more of the host?

Run from the repository root with the toolbox installed.

```sh
storca ir-design examples/ir-design/manifest.json --output design.json
```

The example asks whether replacing 1% of a fixed total analyte concentration
with a known impurity can be detected at a nominal 5% false alarm probability.
The competing explanation is pure host at unknown concentration.

| Cell | Modeled detection power, lower bound |
|---|---:|
| 1 mm | 22.1% |
| 10 mm | 99.1% |
| 20 mm | 58.3% |

Only the 10 mm cell clears the chosen 90% minimum. The shortest cell produces
little contrast. In the longest cell the host absorbs much of the radiation
where the impurity differs. These numbers exercise the model on synthetic data.
They establish no laboratory detection limit.

## Using standards

Supply absolute Napierian absorption coefficients in cm⁻¹ on one common,
ascending uniform wavenumber grid (cm⁻¹). Use intrinsic or properly
deconvolved data. Instrument broadening is applied once to transmitted
intensities. Each source needs a SHA-256 digest and compatible temperature,
pressure and broadening gas. Record the calibration analyte concentration
in mol/L. Use `target_total_concentration_mol_L` for host plus impurity
at the alternative. The assumed model requires dilute additive gas absorption,
linear scaling of each coefficient with concentration and invariant line shapes.

The minimum transmission and any `excluded_regions_cm_1` or `channel_stride`
apply before looking at a measurement. The mask also excludes convolution
edges and predicted low transmission at nominal host and every tested fraction.
The noise model assumes additive Gaussian noise in transmission fraction with
constant marginal SD and correlation exp(−|Δν|/ℓ). Set ℓ to zero for
independent channels. Estimate noise separately for each setting from
independent replicates. Declare assumed settings as `planning_assumption`.
The bound requires independently confirmed detector operation in this range.
Clipping, stray light, other interferents and uncertain standards require
additional modeling. Do not choose a different mask or test after acquisition.

## How the bound works

For each setup and fraction STORCA whitens the predicted transmission
contrast, then removes a baseline offset, slope and the host-loading tangent.
The resulting direction gives score weights w of unit noise variance. A tangent
alone misses finite Beer–Lambert changes. The threshold therefore uses an upper
bound M on the maximum expected score over the **entire** host-only curve

```text
sup over s ≥ 0 of wᵀ K exp(−s L α_host)
```

where K is Gaussian instrument blur and channel selection, L is the path in
cm, and s scales host concentration. This mathematical envelope includes
extreme loadings to keep the bound conservative. The physical assumptions
above still limit which experiments can use the result.

After applying Kᵀ to w the objective is a signed sum of exponentials.
Convex terms lie below their chords. Each concave term's excess above
its chord is bounded by the smaller of its amplitude at the left endpoint
and h² max |curvature| / 8 on an interval of width h. On the infinite tail,
its full remaining rise bounds that excess. STORCA bisects the interval
with the largest upper bound until the search gap is below 0.0001 score SD
or 128 refinements are spent. It retains the upper bound and reports any
remaining gap plus a floating-point guard.

For one preselected setup and target, the modeled test rejects pure host
when the dot product of the reported weights and transmission fractions
exceeds M + Φ⁻¹(1−p), where p is the false alarm probability and Φ the
standard normal CDF. The target score vector follows the listed wavenumbers.
Power uses the alternative's mean under this threshold. With no resolved
direction STORCA proposes no test and reports a zero lower bound. An
unresolved result can reflect a conservative direction or bound. It does
not rule out a better experiment. The optional fraction grid describes
separate hypothetical tests, never a simultaneous scan or a continuous limit.

## Fixture definition

For G(c,s) = exp(−(ν−c)²/(2s²)), the example samples 900–1100 cm⁻¹ at
1 cm⁻¹ spacing and rounds the following synthetic coefficients to ten
decimal places.

- Host = 0.15 + 1.4 G(1000,15) + 0.5 G(1050,9)
- Impurity = 0.15 + 3 G(1003,10) + 0.08 G(1058,6)
