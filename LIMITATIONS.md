# STORCA limitations

| Result | Interpretation |
| --- | --- |
| Molecule report | Describes the supplied structure. Its 3D artifact is a calculation seed. |
| PubChem annotation | Exact structure lookup with third-party attribution. Availability depends on PubChem and its contributors. |
| Reference spectrum link | A source for inspection. Confirm technique, sample and conditions at the source before comparing it. |
| Reaction card | A literature example or explicitly labeled analogue. The catalog has one family and provides no product, rate or lifetime forecast for a new mixture. |
| Harmonic IR spectrum | An electronic-structure model with a stated scaling and broadening convention. Its rendered widths are controlled by that convention. |
| Condition-aware FTIR model | A development capability. Physical linewidth, dynamic hydrogen bonding, anharmonic resonances, and bulk or solid ensembles require applicability and benchmark evidence. |
| Physical rendering | Propagates typed absorption or optical constants through a stated measurement model. Accuracy depends on the molecular inputs and instrument assumptions. |
| IR comparison | A local comparison of specified regions. Positional agreement neither establishes sample identity nor validates the underlying physical model. |

The product computes vibrational IR. Raman and NMR links from source records are lookup results. The toolbox supplies no general unknown-structure identification or experimental safety assessment. Native quantum calculations require a locally installed compatible ORCA, and selected sampling workflows also need xTB.

## How far the new predictions travel

- **Vapor association.** The bundled system is ideal acetic acid vapor with
  one monomer and one cyclic dimer, 298–373.15 K and a maximum modeled species
  pressure of 1.5 Torr. This is a study domain, with limited experimental
  checks. Other aggregates, condensation, wall losses, kinetic trapping,
  temperature-dependent molecular strengths and pressure broadening are
  absent. The response consists of four published harmonic lines. Reference
  structures and line calculations come from different methods. A custom
  model supplies inputs, with scientific applicability left to the user.
- **Uncertainty.** Reference-fit sensitivity includes correlated H and S.
  It omits incomplete speciation, electronic-structure error and experimental
  systematics. Variation between models is a diagnostic. No calibrated
  prediction interval is available. Reported experimental summaries and
  synthetic recovery have different evidential roles.
- **Inference.** The two-pressure inversion assumes equilibrium, exact
  species pressures, one common temperature and resolved intrinsic areas
  with constant strength ratio. A changing path cancels in each ratio only
  if the areas scale linearly. Detector saturation, limited resolution or
  other species can break that assumption. Either limiting pressure law
  can make the constant unidentifiable.
- **Solvent and isotopes.** CPCM input generation has software checks only.
  It lacks specific solvation, exchange, solvent absorption and validated
  populations. The isotope calculation reuses a fixed Born–Oppenheimer
  surface and geometry. Mode mixing can obscure assignments. It supplies
  no isotope-dependent free energies or measured shifts.
- **Condensed phases.** Cluster occupancy is conditional on the sampling
  protocol. One embedded methanol response survives as a local diagnostic.
  Bulk sampling failed quantitative checks and the later validation stopped
  early. Static spreads do not establish dephasing, exchange or vibrational
  lifetimes. Crystal packing and solid phonons are outside the model.
- **Signed changes.** Unspecified conditions, different normalization,
  missing components and baseline errors can dominate. A difference can
  reveal model failure without identifying its cause. Modeled Gaussian
  widths, measured FWHM and the physical origins of broadening are distinct.
- **Gas-cell design.** Power bounds are conditional on pure standards,
  additive absorption, stationary known Gaussian noise in transmission,
  the specified baseline model and one preselected test. Noise estimated
  from the same scan, clipping, model errors or scanning several candidates
  require new calibration. An unresolved contrast leaves open the possibility
  that a different experiment would work.

## Automatic association

- The computational path assumes a single, connected, neutral, closed-shell
  nonlinear monomer with 3–24 atoms including H, drawn from H, C, N, O, F,
  Cl and S. It rejects formal charges, radicals, isotope labels, ambiguous
  stereochemistry and more than 128 monomer permutations. A singlet SMILES
  cannot establish the ground state. Avoid electronically unusual molecules.
- Only ideal vapor 2 M ⇌ D is represented. Verify the vapor phase and
  equilibrium independently. Numerical limits on the inputs do not establish
  physical applicability. No higher aggregates, carrier effects, liquids,
  solution standard states, proton exchange, tautomers or chemical reactions.
- Geometry checks catch many collisions, fragment losses and reactions.
  Distances cannot establish bond order or rule out all electronic changes.
  Geometric symmetry, conformer equivalence and the small candidate budget
  can bias entropy. An unmatched mirror image triggers a sensitivity test.
  It can represent another conformer or a motion already represented within
  one well. The check excludes stereospecified inputs. Shallow wells can
  dissociate after zero point effects.
  A negative electronic binding energy alone establishes neither a stable
  finite-temperature pair nor a large population.
- A conditional estimate covers the admitted set only. Missing minima,
  assignment errors, hindered motions, dispersion and basis errors can
  dominate. The energy, intensity, entropy and omission scenarios are
  sensitivity tests. No coverage probability or calibrated interval is known.
  A successful optimization alone never supplies a population. The paired
  acid benchmark shows a material population error even when the cyclic
  geometry is recovered. The harmonic model can be especially sensitive to
  how the entropy of low-frequency internal motions is treated. A mode at
  or below the native thermal cutoff (1 cm⁻¹) prevents admission.
- Planning and recovery tests include deterministic and synthetic inputs.
  See the [benchmark record](benchmarks/README.md#automatic-association-from-smiles)
  for actual execution status. No silent fallback to a reference model.
