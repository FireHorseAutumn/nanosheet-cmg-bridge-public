# nanosheet-cmg-bridge

The first version of this comparison was wrong by 28%. The mistake was in the
extraction, not the transistor model: I divided CMG charge by total gated area
and the nanosheet result by planar sheet area, then left overlap and fringe
capacitance in the total gate charge. This repository keeps that mistake visible
and shows the corrected comparison.

The 2026-12-25 regression closes the old classical-core discrepancy within the
accepted numerical coverage. A small model-formulation difference remains.

This is C-V and Q-V research code, not a validated compact model. There are no
I-V, transport, transconductance, device-size-scaling, or production-node
claims. The 7nm PTM-MG card supplies starting parameters, not a production PDK.

## Main findings

All values below are at Vg = 0.7 V for the 5 nm double-gate sheet.

| Extraction | Cgg (F/m²) | Area and charge convention |
|---|---:|---|
| Legacy total CMG AC | 0.0315187 | Total gated area, parasitics retained |
| Legacy intrinsic CMG | 0.0410079 | Planar sheet area |
| Matched intrinsic CMG classical | 0.0411274 | Planar sheet area |
| Poisson-Boltzmann | 0.0436526 | Planar sheet area |
| Poisson-Fermi-Dirac | 0.0410019 | Planar sheet area |

`WeffCV = 2*hfin` already includes both gates. Division by `WeffCV*LeffCV`
therefore gives a one-Cox strong-inversion reference. The nanosheet reference
uses planar sheet area, `hfin*Leff`, where the same two-gate charge gives a
two-Cox reference. The old comparison divided CMG by the first area and the
nanosheet result by the second. It also used total CMG charge with nonzero
overlap and fringe terms.

The corrected classical CMG result is 0.31% above the Fermi-Dirac control at
0.7 V. Poisson-Boltzmann overestimation at high bias is a separate statistics
effect. It is not evidence for an inversion-centroid correction. The available
CMG centroid controls remain small, and `qmfactor` was not retuned.

The full curves are not identical, especially near threshold. A 20 V
extrapolation failed direct-charge and AC consistency checks and was excluded.
The asymptotic two-Cox limit remains unverified within the accepted numerical
coverage. See [FINDINGS.md](FINDINGS.md) for the evidence and exact limits.

## Reproduce the regression

Requirements are Python 3 with NumPy and Matplotlib, `patch`, and ngspice with
OSDI support. OpenVAF is needed only to build the OSDI library. The recorded
run used Python 3.15.3, NumPy 2.5.5, Matplotlib 3.11.2, ngspice-47, and the
pinned OSDI in `PROVENANCE.md`.

### 1. Fetch the PTM input

The tree contains parameter patches, not full PTM cards. Fetch the exact
archived card and verify it through the preparation script:

```sh
mkdir -p .external
curl -fL 'https://web.archive.org/web/20121115015627id_/http://ptm.asu.edu/modelcard/PTM-MG/modelfiles/hp/7nfet.pm' \
  -o .external/7nfet.pm
```

### 2. Supply or build bsimcmg.osdi

To reuse an existing library, set `BSIMCMG_OSDI` to its absolute path. To build
the pinned VA-Models source with a user-supplied OpenVAF executable:

```sh
curl -fL 'https://github.com/dwarning/VA-Models/archive/1eaf90553d8b30cd584e33e987de6f0e4d13d73e.tar.gz' \
  -o .external/va-models.tar.gz
tar -xzf .external/va-models.tar.gz -C .external
OPENVAF=/path/to/openvaf
"$OPENVAF" --target_cpu generic \
  .external/VA-Models-1eaf90553d8b30cd584e33e987de6f0e4d13d73e/code/bsimcmg/vacode/bsimcmg.va \
  -o .external/bsimcmg.osdi
export BSIMCMG_OSDI="$PWD/.external/bsimcmg.osdi"
```

Every tracked circuit loads the library with `pre_osdi $BSIMCMG_OSDI`. Use an
absolute path without whitespace. Set `NGSPICE` if ngspice is not on `PATH`.

### 3. Run one command

By default, the runner reads `../nanosheet-sp/data/results_ref.csv`. A fresh
standalone checkout can point to another copy with `NANOSHEET_RESULTS`.

```sh
export NANOSHEET_RESULTS=/path/to/nanosheet-sp/data/results_ref.csv
systemd-run --user --scope -p MemoryMax=20G \
  python3 run_regression.py --ptm-card .external/7nfet.pm
```

This prepares and hash-checks the three base cards, runs 12 CMG cases and six
classical-reference sweeps, and writes `results/`. It preserves raw ngspice
logs, per-case CSVs, explicit convergence fields, assertions, a machine-readable
summary, and `results/regression_cv.png`. The command fails on any assertion.

To regenerate only the three legacy CSVs and `bridge_cv.png`:

```sh
systemd-run --user --scope -p MemoryMax=20G python3 run_cv.py
```

See [REPRODUCTION.md](REPRODUCTION.md) for regeneration and fresh-checkout
results.

## Extraction details

The legacy runner uses 61 biases from -0.2 V to 1.0 V in 0.02 V steps. With a
unit AC gate voltage, `Cgg = imag(-i(vg))/(2*pi*f)` at 1 MHz. The regression
also evaluates total `Qg`, intrinsic `Qgi`, `cgg`, `cggi`, `WeffCV`, and
`LeffCV` at explicit operating points.

The direct-charge check uses centered differences with a 0.002 V offset. Its
acceptance tolerance is 1% relative and `1.5e-4 F/m²` absolute per gated area.
The relative comparison uses a `1e-4 F/m²` denominator floor near zero
capacitance. The worst observed errors and every tolerance are in
`results/consistency.csv` and `results/assertions.csv`.

The nanosheet curves are `e*dNs/dVg` from the host FP64 reference. The local
Fermi-Dirac control uses the same grid, Poisson discretization, effective
density of states, and mixing rule. Its Boltzmann path reproduces the preserved
nanosheet charge to `1.27e-8` maximum relative error.

## Circuit files

- `cv_point.cir` is the single-bias template used by `run_cv.py`.
- `cv_7nfet_va.cir`, `cv_nanosheet_classical.cir`, and `cv_nanosheet_qm.cir`
  preserve standalone total-charge AC sweeps.
- `cv_template.cir` preserves the generic standalone sweep.
- `idvg.cir` and `idvg.csv` preserve the original toolchain shakedown. They do
  not establish an I-V model claim.

ngspice reports inherited PTM parameters that this OSDI build does not
recognize. The raw logs retain those warnings. Source and model-selector
limitations are recorded in `PROVENANCE.md`.

## License and provenance

Ian's original project code, circuit templates, documentation, and parameter
patches use MITNC-1.1 in `LICENSE`. Third-party models retain their own terms.
See `PROVENANCE.md` for exact sources, modifications, redistribution findings,
and the preserved private PTM history.
