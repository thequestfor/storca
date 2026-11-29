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
# Calculate an ordinary relative harmonic spectrum using ORCA.
storca spectrum --smiles 'CCO'

# Preview the condition-aware route for neat liquid methanol.
storca spectrum --smiles 'CO' --phase liquid --dry-run
```

With an explicit phase, STORCA selects its condition-aware workflow. For eligible neat liquids, it uses xTB to sample local environments and ORCA to resolve selected vibrational responses. It reports whether their widths are supported by the sampled environments and keeps the monomer result available. Solution and solid calculations report the scope of the molecular approximation. Each run writes a `spectrum-report.json` alongside the plots and CSVs, with settings, evidence paths and any comparison-ready trace. `storca spectrum-resume RUN_DIRECTORY` continues compatible work. `storca spectrum-finalize RUN_DIRECTORY` rebuilds outputs from completed conformers.

For an isolated-gas model, provide concentration in mol/L to get an absolute absorption coefficient. Add path length in mm to get modeled gas-cell absorbance through the physical transmission renderer.

```sh
storca spectrum --smiles 'CO' --phase gas --pressure 0.01 \
  --concentration 0.0004034 --path-length 10
```

This assumes the analyte is distributed among the selected isolated conformers. Harmonic line positions, the assumed linewidth and the modeled conformer distribution remain visible in the report.

Two offline examples exercise rendering and comparison without ORCA.

```sh
storca ir-render examples/ir-physical/render.json --output gas-cell
storca ir-check examples/ir-check/manifest.json --output comparison.json
```

Both examples use synthetic traces. For your own data, copy the [comparison manifest](examples/ir-check/manifest.json) and declare the observed CSV columns, quantity, conditions and wavenumber windows. If you have a STORCA prediction, omit the manifest's `predicted` object and pass `--prediction RUN_DIRECTORY/spectrum-report.json`. A physical render's `render.json` also works. Use `--relative-shape` when comparing a relative trace with measured absorbance or transmittance. That mode compares positions and shapes after independently normalizing each trace and cannot score absolute strength.

`storca ir-evaluate-physical` compares absorption coefficients in physical units. [Methods](METHODS.md) describes its input and the optional transmission and ATR input contracts.

## Scope and development

[Limitations](LIMITATIONS.md) describes what each result can support. [The IR roadmap](ROADMAP.md) tracks the work needed to predict physical band shapes across conditions. [The spectroscopy benchmarks](benchmarks/README.md) describe the retained development evidence.

The reaction-network, kinetics and lifetime workflows are a separate research effort. Their previously committed implementation is available in [the historical STORCA research tree](https://github.com/thequestfor/storca/tree/550f38c).

To run the software checks, install `'.[dev]'` and run `python -m pytest`. The default suite does not launch external chemistry calculations.
