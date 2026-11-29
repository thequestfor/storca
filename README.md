# STORCA

STORCA is a command-line toolbox for investigating a known molecular structure and its infrared spectrum. Start with a SMILES string to generate a molecule report, find links to available reference spectra, or run an optional quantum IR calculation. If you already have numerical traces, compare their bands under declared sample and measurement conditions.

## Install

Use Python 3.11 or 3.12 on macOS or Linux. Run these commands inside a checkout of the repository.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
storca doctor
```

The molecule and comparison commands work offline after installation. ORCA and xTB are separate programs used by the quantum workflows. If you have them outside your shell's search path, set `STORCA_ORCA_BIN` or `STORCA_XTB_BIN` to the corresponding executable and run `storca doctor` again. The version of ORCA you install determines its own platform and MPI requirements.

## Describe a molecule

```sh
storca molecule 'CCO' --output ethanol
storca molecule 'CCO' --lookup --output ethanol-with-references
```

The report includes the formula, charge, functional-group patterns, a 2D PNG, and an initial XYZ where RDKit can generate one. `--lookup` submits the structure to PubChem and records exact-identity metadata, attributed descriptions and technique-specific reference links when available. The links may lead to IR, Raman, or NMR records. A small curated index also links to NIST IR records for ethanol, acetaldehyde and dimethylamine without a lookup. Reference data stay at the source.

The report also shows examples from a small literature-backed reaction catalog. The initial catalog covers esterification for a narrow set of alcohols and carboxylic acids. Add `--partner 'CC(=O)O'` to the ethanol command to match the documented pair. The report identifies the reactive site and conditions of the precedent and labels analogues explicitly.

## Calculate or compare IR

```sh
# Prepare a calculation plan without ORCA.
storca spectrum --smiles 'CCO' --dry-run

# Run a small harmonic calculation using ORCA.
storca spectrum --smiles 'CCO' --conformer-engine rdkit --max-conformers 3

# Compare the bundled synthetic traces without ORCA.
storca ir-check examples/ir-check/manifest.json --output comparison.json
```

`spectrum` retains inputs, outputs and calculated traces in a run directory. Its default is a conformer-weighted harmonic spectrum with declared broadening. `storca spectrum-resume RUN_DIRECTORY` continues compatible retained work.

`ir-check` reports the peak, centroid, FWHM, integrated signal and asymmetry of usable windows, along with conditional positional evidence and reasons for abstaining. The example has one consistent band, one shifted band and one masked band. It is a software demonstration using synthetic signals.

For your own traces, copy the [example manifest](examples/ir-check/manifest.json) and point it at the two numerical CSVs. Declare their column names, quantity, SHA-256 hashes, conditions and named wavenumber windows. Generate hashes with `shasum -a 256 observed.csv predicted.csv` or `sha256sum observed.csv predicted.csv`. Where conditions or resolution are insufficient, the report records which comparison cannot be assessed. [Methods](METHODS.md) describes the units, supported quantities and report rules.

## Scope and development

[Limitations](LIMITATIONS.md) describes what each result can support. [The IR roadmap](ROADMAP.md) tracks the work needed to predict physical band shapes across conditions. [The spectroscopy benchmarks](benchmarks/README.md) describe the retained development evidence.

The reaction-network, kinetics and lifetime workflows are a separate research effort. Their previously committed implementation is available in [the historical STORCA research tree](https://github.com/thequestfor/storca/tree/550f38c).

To run the software checks, install `'.[dev]'` and run `python -m pytest`. The default suite does not launch external chemistry calculations.
