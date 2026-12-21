# STORCA

**Predict how an infrared measurement changes when you change the sample.**
Start with a known molecule. Calculate how pressure redistributes absorption
between molecular species, compare two measured spectra, or design a measurement
that can distinguish two explanations. Each result identifies the assumptions
behind it.

## Install and try it

Use Python 3.11 or 3.12 on macOS or Linux. Start in a clean checkout.
If upgrading from an earlier research tree, use a fresh clone or move
old generated `build/` and `storca.egg-info/` directories aside first.
A virtual environment alone cannot exclude stale files from a local build.

From this checkout, run

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
storca doctor
storca predict 'CC(=O)O' --output acid
```

This example runs offline on a laptop, with zero quantum jobs. Open
`acid/association.png` or the vector PDF. The folder also contains molecular
coordinates in XYZ format, CSVs of populations and line areas, and
`study.json` with the inputs, predictions and source hashes. Use a fresh output
folder for each study or omit `--output` for a timestamped run.

### Why can a small population dominate an IR band?

At **298 K and 0.01 Torr** the computational model puts about **4.2%** of
the acetic acid units in dimers. Those dimers contribute about **55%** of
the integrated area of the two selected O–H modes. Their modeled O–H
stretch is very intense. An area fraction can therefore give a misleading
impression of the amount present.

The demonstration uses [published computational inputs](benchmarks/association/SOURCES.md).
It compares an isolated monomer, a fixed mixture, a vapor NMR equilibrium
fit and a computed equilibrium. The equilibrium, absorption and experimental
design are calculated locally. Four harmonic lines describe selected C=O
and O–H responses. No experimental widths are inferred. See the
[benchmark and its errors](benchmarks/README.md).

```sh
storca predict 'CC(=O)O' --temperature 340 --pressure-torr 0.01,0.1,1
storca predict 'CC(=O)O' --loading-mM 0.001,0.01,0.05
python benchmarks/association/score.py
```

Acetic acid has a bundled [model](storca/data/acetic_acid.json). Use `--model`
for other supplied association data. To test how measurement limits change
the design, try `storca predict 'CC(=O)O' --area-sd 0.001 --max-area 12`.
These illustrative limits are in integrated decadic absorbance units (cm⁻¹).

## Start from SMILES alone

**Experimental workflow for ideal vapors.** A plan needs only the Python
installation. Inspect the monomer and dimer seeds before spending quantum
time. A reciprocal contact means each fragment donates a hydrogen bond
according to a geometric test. Only the later checks can establish a minimum.

```sh
storca predict 'O=CO' --plan --temperature 298,340 --pressure-torr 0.01,0.1,1 --output formic
```

With working local xTB and ORCA installations, choose **one** command per study.
The first continues the formic acid plan. The second starts a separate
acetic acid calculation directly. Each can take up to two native hours,
using one core, up to 10 xTB optimizations, four ORCA optimizations and four
analytic frequency jobs. The monitor needs access to child processes, 12 GiB
free disk initially and 4 GiB available RAM before each job.

```sh
storca predict 'O=CO' --compute --resume formic
storca predict 'CC(=O)O' --temperature 298 --pressure-torr 0.1 --compute --output acetic
```

Keep the run directory in place. Use the same `--compute --resume` command
after a clean interruption. Failed attempts count. A stale running record,
changed inputs, changed outputs or a missing ledger block new spending.
Once the minima are available, replay a new series **without launching jobs**.

```sh
storca predict 'O=CO' --resume formic --temperature 310 --loading-mM 0.001,0.01
```

Look under `reports/analysis-*/` for `study.json`, verified XYZs, plots,
populations and mode-by-mode changes. Add `--assume-width 6 --resolution 0.5`
for a Gaussian scenario. Widths in cm⁻¹ are assumptions. The default output
uses integrated sticks. `--band 'O-H stretch'` targets an assigned stretch.
A new band on replay changes the analysis only.

The automatic path never substitutes the published answers. Missing or
inadmissible minima mean association remains unresolved. Check the
[domain and assumptions](LIMITATIONS.md#automatic-association) and
[validation status](benchmarks/README.md#automatic-association-from-smiles)
before interpreting an estimate.

**What happened from SMILES alone?** For acetic acid, STORCA found a
cyclic dimer and predicted a 64 cm⁻¹ drop in the carbonyl frequency.
The measured assignments differ by 59 cm⁻¹. The same calculation
overestimated the association constant by a factor of 3.8 against the
298 K infrared estimate. A plausible spectral shift can coexist with a
large population error. See the [native comparison](benchmarks/README.md#native-results).

## From a sample to a measurement

| I want to… | Start with |
| --- | --- |
| See structures, descriptors and reference links | `storca molecule 'CCO' --output ethanol` |
| Calculate an IR spectrum from a structure | `storca spectrum --smiles 'CCO' --phase gas --dry-run` |
| Test a solvent approximation | `storca spectrum --smiles 'CCO' --cpcm water --dry-run` |
| Reuse an unscaled ORCA minimum to test an isotope at atom 3 | `storca isotope parent.hess --replace 3=2` |
| Model transmission or planar ATR | [Physical measurement inputs](METHODS.md#physical-ir-and-measurement) |
| Compare a prediction with a measurement | [IR comparison manifest](examples/ir-check/manifest.json) |
| Find which gas cell can distinguish an impurity from extra host | [Experiment design](examples/ir-design/README.md) |

### Compare two conditions

Supply a molecular width **only** to explore an assumed line shape. These
commands use an illustrative 6 cm⁻¹ molecular Gaussian and a 0.5 cm⁻¹
Gaussian instrument. They calculate a signed absorbance difference for the
theoretical model D, including the changing column amount.

```sh
storca predict 'CC(=O)O' --pressure-torr 0.1,1 --assume-width 6 --output cell
storca ir-change cell/D-01.json cell/D-02.json --window 1740,1860 --output change
```

Open `change/change.pdf` to see the two traces and their difference. A
moving centroid can result from changing populations even with **fixed**
molecular frequencies. For measured spectra, use two
[trace descriptors](examples/ir-change/README.md). These other offline examples
use synthetic data.

```sh
storca ir-render examples/ir-physical/render.json --output gas-cell
storca ir-check examples/ir-check/manifest.json --output comparison.json
storca ir-design examples/ir-design/manifest.json --output design.json
```

To compare against your own prediction, replace the observed input and
windows, omit `predicted` from the comparison manifest and pass
`--prediction RUN_DIRECTORY/spectrum-report.json` or a physical `render.json`.
Use `--relative-shape` for relative predictions against measured transmission
or absorbance. This forfeits absolute strength comparisons.

### Learn from two pressures

If both band areas can be resolved at each pressure, the change in their ratio
can cancel an unknown but constant relative intensity. Try these **simulated**
dimer/monomer ratios and a hypothetical 5% error bound per ratio.

```sh
storca infer-association 0.004,1.5 0.0208814,3.3067304 --temperature 298 --relative-bound .05
```

The result includes the feasible range of the equilibrium constant under
the assumptions. Measurements too close to a limiting law can leave it
unresolved. The [physical reasoning](docs/physics.md) explains when this works.

## Molecular calculations and data sources

`molecule` includes a 2D image and an initial XYZ where RDKit supports it.
Add `--lookup` to send the structure to PubChem for exact-identity enrichment,
attributed descriptions and available IR, Raman or NMR reference links.
The offline index links to NIST IR records for three molecules. A small
catalog labels literature reaction examples and structural analogues.

ORCA and xTB are separate installations for native calculations. Set
`STORCA_ORCA_BIN` and `STORCA_XTB_BIN` when needed. Check `storca doctor`.
ORCA has its own licensing and MPI requirements. Add `'.[trajectory]'` for
optional trajectory readers. The bundled literature study runs offline.

`spectrum` without a phase requests a relative harmonic spectrum. A declared
phase selects the condition-aware route. Gas concentration in mol/L permits
conditional absolute absorption and a path in mm permits gas-cell rendering.
For eligible neat liquids, xTB samples possible local environments and ORCA
can refine selected responses. Preview the work with `--dry-run` before
committing compute. `spectrum-resume RUN_DIRECTORY` continues compatible native
work and `spectrum-finalize RUN_DIRECTORY` rebuilds outputs from retained results.

## Scientific scope

Read [methods](METHODS.md), [limitations](LIMITATIONS.md) and the
[scientific roadmap](ROADMAP.md). Reaction discovery, kinetics and
chemical fate are separate research. The [historical source](https://github.com/thequestfor/storca/tree/550f38c)
retains the earlier combined project.

For development, install with `python -m pip install '.[dev]'` and run
`python -m pytest`. The default suite uses offline fixtures. GitHub checks
build the wheel and exercise it outside the checkout.
