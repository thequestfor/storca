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
