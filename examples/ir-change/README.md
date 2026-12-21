# Signed change between spectra

From the repository root, run

```sh
storca ir-change examples/ir-change/before.json examples/ir-change/after.json \
  --window 1640,1800 --output change
```

The synthetic band in solvent B is centered 18 cm⁻¹ lower and is 12 cm⁻¹
wider. These are constructed inputs. Their labels alone cannot predict a
solvent effect. Inspect `change.json`, the signed CSV and the vector PDF.

For your own measurement, copy [before.json](before.json) and
[after.json](after.json), use `role` equal to `measured`, update the conditions
and provide the CSV location and its byte digest (`shasum -a 256 FILE.csv`).
Use `intensity_basis` equal to `absolute` only with a documented common scale.
Give both traces complete coverage of the chosen window in cm⁻¹. Declare
excluded intervals in `masked_regions_cm-1` as a mapping of names to pairs
of bounds. The command rejects windows intersecting a mask.
