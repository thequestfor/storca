# STORCA scientific roadmap

**Decide which change in a spectrum a proposed molecular model can predict,
what uncertainty remains and which measurement would reveal an error.**
The first quantitative case is association in an ideal vapor. The longer
research problem is the line shape of a hydrogen-bonded liquid.

This file is the active roadmap. The [earlier plan](https://github.com/thequestfor/storca/blob/a0bddd09f360986dbbb01a3f1da136e5fa09252a/ROADMAP.md)
preserves the original milestones. See [methods](METHODS.md) for equations,
[research context](docs/physics.md) for literature and falsification tests
and [benchmarks](benchmarks/README.md) for scores.

## Evidence today

A calculation can pass a numerical check while its physical interpretation
remains unresolved. The paired acid study used fresh xTB and ORCA jobs.
The published-input pressure experiment still runs offline.

| Component | Access and verification | Remaining scientific limit |
| --- | --- | --- |
| Identity and reference records | `molecule`, offline RDKit, optional exact-identity PubChem enrichment | Availability, licensing, phase and comparability of each source |
| Conformer IR | `spectrum`, GOAT/xTB or RDKit seeds, ORCA optimization and frequency checks, cache and resume. Retained native calculations and earlier comparisons | Conformer completeness, energy model and scale factors |
| Clusters and transfer | Eligible liquid `spectrum` runs use small hydrogen-bonded clusters, restrained xTB sampling, mode-based selection, adaptive acquisition and frequency-transfer checks | Conditional sampling and chemical domain. No equilibrium liquid claim |
| Mode identity and convergence | Internal coordinates for equal-size systems, local X–H matching across sizes, overlap, center, width and new-class checks. Numerical tests | Mixed and degenerate modes, fingerprint transfer, convergence across independent ensembles |
| Bulk sampling and embedding | Research modules for GROMACS, shell extraction, point charges and local finite differences. Native methanol diagnostics. Separate from routine prediction | Temperature and sampling checks failed. No admissible bulk weights |
| Automatic vapor association | `predict --plan`, `--compute` and `--resume`. Two acids, seven verified minima, pressure and temperature series, conditional IR and charged recovery | [Native results](benchmarks/README.md#native-results) overestimate association by 3.81× and 4.61×. One optimized acetic acid pair lacks a frequency check. Transfer beyond acids remains open |
| Vapor populations and absorption | `predict` and `infer-association`, conservation and inverse checks, published thermochemical and harmonic inputs, retrospective IR comparison | Experimental pressure response, other species and absolute areas remain unverified |
| Solvent and mass perturbations | `spectrum --cpcm` plan and input tests. `isotope` analytic check and retained native parent replay | Fresh solvent runs, matched standards, isotope-dependent populations and anharmonicity |
| Physical optics | `ir-render`, gas `spectrum` and pressure scenarios. Area conservation, transmission, Fresnel and saturation controls. Retained gas data replay | Absolute molecular response, actual instrument line spread and independent optical standards |
| Measurement comparison | `ir-check`, `ir-change` and `ir-evaluate-physical`, synthetic controls and earlier digitized references | Prospective tests on matched independent measurements |
| Measurement choice | `ir-design`, dense covariance and nonlinear loading checks. Pressure-pair sensitivity tested against finite perturbations | Replicated noise, real standards and observed error rates |

### Preserve the useful failures

- The earlier cluster pipeline collapses unsupported ensemble spreads to
  weighted centers. Inspect coverage, stationarity, independent sample count
  and order sensitivity before trusting any width. Two consecutive passing
  representative comparisons use center changes below 5 cm⁻¹, width changes
  below 10 cm⁻¹ or 10%, spectral overlap above 0.98, mode overlap at least
  0.45 and no new important class. Passing these software criteria only
  establishes stability within a sampled model.
- A single retained embedded methanol O–H projection gave 3,653.37 cm⁻¹,
  down 165.51 cm⁻¹ from its matched isolated projection. Two finite-difference
  steps differed by 0.94 cm⁻¹. Its source ensemble failed admission.
  The later sampling validation stopped at 785 ps during a wall-time
  overrun. Keep the failed evidence. A separate isotope replay changes the
  isolated full harmonic mode from 3,819.40 to 2,780.82 cm⁻¹. The two
  isolated calculations use different mode definitions.
- A local linear correction once assigned high power to an impurity
  proportional to the host. Bound the entire host-loading curve and check
  baseline leakage. Repeating the counterexample now gives no resolved test.

## Next scientific decisions, in order

1. **Separate binding energy error from entropy error.** Keep the
   [paired gas protocol](benchmarks/association/native-protocol.json)
   and both primary scores frozen. The entropy scenario reduces the
   formation error to 1.14× for acetic acid and 3.17× for formic acid.
   First compare calculated enthalpy and entropy separately against
   independent temperature series. Then design an equal-geometry test
   of improved relative electronic energies across all admitted minima,
   holding thermal terms fixed. Test low-frequency torsions separately.
   Require improvement on independent compounds and temperatures before
   changing defaults. An agreement caused by cancelling errors will not
   establish transfer to gas methanol or ethanol.
2. **Test the pressure law.** Obtain the replicated, unsaturated carbonyl series
   described in the [benchmark](benchmarks/README.md#what-measurement-would-matter).
   Verify the dynamic range before selecting pressures. Predict an interior
   ratio blind and compare to fixed composition at the same measurement
   budget. Require improvement beyond repeatability and consistent K across
   bands. Investigate residuals before changing the quantum method.
3. **Check transfer to a new perturbation.** Freeze a second temperature
   and a second associating compound before accessing targets. Track relative
   errors, absolute areas, unresolved fraction and acquisition time.
   Demonstrate that comparing changes improves over predicting absolute
   positions alone. Verify the gas-cell decision on separately measured
   blanks and standards at several host concentrations. Check empirical
   false alarms and power against the declared model.
4. **Spend quantum work where it affects the result.** A common intensity
   factor cancels in the inverse. For that observable, prioritize the test
   of its constancy. For absolute absorption, rank uncertain responses by
   propagated impact on the requested area or centroid per core-hour.
   Compare with stratified and diversity-only acquisition at equal budgets.
   Keep an exploration allocation for unsampled classes. Require improvement
   on held-out compounds and report failed work, wall time and abstention.
   Stop when further precision cannot change the measurement decision.
5. **Admit a liquid ensemble before predicting a liquid width.** Check
   independent temperatures, density, hydrogen-bond distributions, trajectory
   continuity and block stability under the frozen methanol protocol.
   Separately test shell radius, point-charge effects, stationarity and
   transfer on excluded environments. Reject any apparent advantage lost
   across independent seeds. Keep direct local DFT diagnostic until then.
6. **Test the origins of band shape.** Compare a static mixture with a
   time-ordered frequency and dipole response using identical sampling and
   optics. Test resonances and anharmonic intensities on tractable molecules
   first. Require changes in width, asymmetry and integrated absorption to
   improve over simple controls beyond replicate scatter. Validate uncertainty
   coverage on independent compounds, conditions and instruments before
   publishing calibrated intervals.

## Compute boundary

The paired acid budget is spent. Reweighting retained minima and
comparing with independent thermodynamic data require no new native jobs.
Further electronic or torsional calculations need a separate budget.
The next optional solvent
engineering check is a single ethanol seed. Preview without running ORCA.

```sh
storca spectrum --smiles CCO --cpcm water --conformer-engine rdkit \
  --initial-conformers 1 --max-conformers 1 --max-orca-jobs 1 --cores 1 --dry-run
```

After separate approval only, omit `--dry-run` to execute. One conformer can
require **two** ORCA invocations, optimization and frequency. Proposed external
limits are one core, 4 GiB memory, 2 GiB scratch and one hour total, with
no automatic retries. These are planning limits, with actual resource use
unmeasured. Enforce them with the execution environment. Verify the intended
charge, connectivity, CPCM keywords, normal termination, optimized minimum,
frequencies and continuum report. On interruption, inspect the retained
directory and remaining allowance before `storca spectrum-resume RUN_DIRECTORY`.
Only compatible completed work may be reused. `storca spectrum-finalize
RUN_DIRECTORY` rebuilds products from retained data. A matched gas control
and independent solution measurements would require their own study.

Methanol recovery is a separate private, source-bound experiment. Keep the
original ledger and checkpoint. The prepared allocation needs explicit
approval, an awake workstation and at least 20 GiB free at startup. It
allows 15 sequential native calls, four cores, 16 GiB, a combined liquid
ceiling of 12 hours and about 4.5 hours remaining. The first call checks
checkpoint compatibility. No automatic retries or new quantum work.
The public toolbox does not distribute private trajectories or authorize
this recovery.
