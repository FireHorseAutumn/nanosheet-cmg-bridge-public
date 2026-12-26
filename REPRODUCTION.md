# Reproduction record

Checked 2026-12-25 against the corrected charge-voltage regression. The
scientific conclusions and coverage limits are in `FINDINGS.md`.

## Toolchain and inputs

- ngspice-47, package creation date 2026-08-11, OSDI enabled
- OpenVAF 23.5.0 for the pinned source-identification path
- Python 3.15.3
- NumPy 2.5.5
- Matplotlib 3.11.2
- `7nfet.pm` SHA-256:
  `9f241a14b561b3361a669e3d247dcbf037d9d5753e23444407d0ad902baa9aef`
- `bsimcmg.osdi` SHA-256:
  `4ff86057862a51e555640535031fa7b39dff0877b3511e09a18d249751df179a`
- `nanosheet-sp/data/results_ref.csv` SHA-256:
  `06a71fae5505b68ac1c8543329d54bd083ae45c3b4e8f0fbbcae86d35cbceae0`

The three generated base cards matched every hash in `prepare_models.py` and
`PROVENANCE.md`. The run used the preserved original OSDI. No sibling source or
artifact was changed.

## Actual regeneration

From the repository root:

```sh
export BSIMCMG_OSDI=/absolute/path/to/bsimcmg.osdi
export NGSPICE=/path/to/ngspice
export NANOSHEET_RESULTS=/path/to/nanosheet-sp/data/results_ref.csv
systemd-run --user --scope -p MemoryMax=20G \
  python3 run_regression.py --ptm-card .external/7nfet.pm
systemd-run --user --scope -p MemoryMax=20G python3 run_cv.py
```

Both commands completed under the 20 GB scope. There was no memory-cap kill.
The regression passed 79/79 assertions. It covered 12 CMG cases and 366
converged Poisson-reference points. Each CMG case completed 603 operating
points, 61 AC points, and a high-bias diagnostic that was rejected by the
charge/AC consistency guard.

The legacy runner printed:

```text
7nfet_va: Cgg(0.7V) = 0.086003 F/m^2 gated
nanosheet_classical: Cgg(0.7V) = 0.031519 F/m^2 gated, intrinsic 0.041008 F/m^2 planar
nanosheet_qm: Cgg(0.7V) = 0.031270 F/m^2 gated, intrinsic 0.040511 F/m^2 planar
Cox: nanosheet stack 0.0230 F/m^2, 7nm card 0.0557 F/m^2
```

## Artifact hashes

| Artifact | SHA-256 |
|---|---|
| `cv_7nfet_va.csv` | `59a10d69db83cdc2232ab5a643de3acf3db08a9e6f4480829503b432364c6e0c` |
| `cv_nanosheet_classical.csv` | `29dc57463b9e0d92efe8c5cf7ef03b74a19cdec31517b01ac2382006aa4e4e2b` |
| `cv_nanosheet_qm.csv` | `12a9e95ca698c5b101fb0a19923ffb212d14e5119a9bd678cd23dad02cc9ca40` |
| `bridge_cv.png` | `7ec5a95e8446f590d3647958c7e3a2c63589186b9cab7ea54bb8c058e67e08ae` |
| `results/cmg_cv.csv` | `7945a069c03b4c0469b498ebc7b0e9abc79b7ae97bbd3f7ea19ffa0c9baa29d9` |
| `results/pb_cv.csv` | `ea2aa879662da3ed295df3b31bcae3a81d0286d576d4db955cc1517e226131e5` |
| `results/consistency.csv` | `9e9c99d0258b41086cdc073594f79e4b0c255c55b0d7b3e3a40d177e51ec7ec1` |
| `results/limits.csv` | `147ec89a438494b683271c4bef6f5bf4b86c73b95f98d8c391edc889c2ad1a35` |
| `results/assertions.csv` | `7cde41a8fb64ce60c67c7c82f5aa6ee514e985a5ff78cb88d7a82723ce3bca02` |
| `results/summary.json` | `42356a072ff0516b8bd0af757532b0fd0814ce1cc113151fb191112c91faea30` |
| `results/regression_cv.png` | `86cb3ccb1d6b6cd8ee389672f7598ed32efd6b3dc0b3f7c94da448b8e9219a2f` |

The three legacy CSVs have a new schema. They retain AC Cgg and add
operating-point Cgg, intrinsic Cggi, both area normalizations, and the reported
C-V geometry. Earlier CSV hashes belong to the superseded three-column schema.
The earlier renderer investigation and baseline hashes remain in commit
`5f3b672`.

## Fresh candidate checkout

The fresh test starts from a local clone. It applies the exact candidate diff,
copies only untracked files that are eligible for the deliverable, and leaves
all ignored PTM cards, OSDI libraries, audit output, and private build output
outside the clone. External inputs are supplied again by absolute path.

```sh
export BSIMCMG_OSDI=/absolute/path/to/bsimcmg.osdi
export NGSPICE=/path/to/ngspice
export NANOSHEET_RESULTS=/path/to/nanosheet-sp/data/results_ref.csv
systemd-run --user --scope -p MemoryMax=20G \
  python3 run_regression.py --ptm-card /path/to/unmodified/7nfet.pm \
  --output-dir .reproduction/regression
systemd-run --user --scope -p MemoryMax=20G \
  python3 run_cv.py --output-dir .reproduction/legacy
```

The comparison gate covers every legacy CSV and PNG, every top-level regression
CSV and JSON file, both figures, and every parsed raw regression CSV. Raw logs
are retained but are not byte-compared because their circuit titles contain
checkout-specific absolute paths. The numerical CSVs are the reproduction gate.

Fresh-checkout result: both commands completed under the 20 GB scope with no
memory-cap kill. The regression again passed 79/79 assertions and rejected every
high-bias diagnostic. All 59 compared artifacts matched byte-for-byte: four
legacy artifacts, seven top-level regression artifacts, and 48 parsed raw
regression CSVs. All 12 raw logs were present. The fresh run created no new
unignored files beyond the candidate changes.
