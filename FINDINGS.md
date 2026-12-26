# Scientific findings

Checked 2026-12-25. The generated evidence is in [`results/summary.json`](results/summary.json).
All 79 regression assertions pass. Every one of the 366 Poisson-reference
points converged. Every CMG case completed 603 operating points, 61 AC points,
and the separately marked high-bias diagnostic.

This is a C-V and Q-V result. It is not a validated compact model or an I-V
result.

## 1. The AC extraction is consistent with direct gate charge

`run_regression.py` reads total `Qg`, intrinsic `Qgi`, `cgg`, `cggi`, `WeffCV`,
and `LeffCV` from explicit operating points. Centered differences use
`[Qg(Vg+0.002)-Qg(Vg-0.002)]/0.004`. The AC result uses the same 61 biases as
the legacy runner.

The acceptance limits are 1% relative and `1.5e-4 F/m²` absolute per gated
area. The relative denominator floor is `1e-4 F/m²` near zero capacitance.

- Worst total-charge DC versus AC relative error: 0.4083%.
- Worst total-charge DC versus AC absolute error: `1.0281e-4 F/m²`.
- Worst operating-point `cgg` versus AC relative error: 0.8324%.
- Worst intrinsic-charge derivative versus `cggi` relative error: 0.4206%.

The per-case values are in [`results/consistency.csv`](results/consistency.csv).
The raw ngspice output is in `results/raw/`. The old discrepancy is not an AC
sign error, a missed gate-current path, or a finite-difference artifact.

## 2. The old comparison mixed area conventions

For `geomod=0`, BSIM-CMG reports `WeffCV = 2*hfin = 2 um` and
`LeffCV = 11 nm`. The total gated area is `2.2e-14 m²`. The planar sheet area
is `1.1e-14 m²`.

One Cox per gated area and two Cox per planar sheet area are the same physical
limit. The old extraction used total gated area for CMG and planar sheet area
for the nanosheet reference. It also retained the card's `cfs`, `cfd`, `covs`,
and `covd` terms in total gate charge.

At Vg = 0.7 V:

| Result | Cgg (F/m² planar sheet) | Difference from Poisson-Boltzmann |
|---|---:|---:|
| Legacy total CMG, converted without removing parasitics | 0.0630374 | +44.41% |
| Legacy intrinsic CMG | 0.0410079 | -6.06% |
| Matched intrinsic CMG classical | 0.0411274 | -5.78% |
| Poisson-Boltzmann | 0.0436526 | reference |

The originally quoted comparison was `0.0315187` versus `0.0436526 F/m²`, a
27.80% gap, because the first number used gated area. Intrinsic charge and a
single area convention remove that extraction defect.

The matched CMG cards use `bulkmod=0`, zero overlap and fringe terms,
`phig=easub=4.05 eV`, `epsrsub=11.7`, the nanosheet effective density of states,
and T = 300 K. The inherited low body doping remains `nbody=1e21 m^-3`.
Geometry is `tfin=t_si`, with `eot=toxp=1.5 nm` except for the explicit physical
oxide probes.

Evidence: [`results/cmg_cv.csv`](results/cmg_cv.csv) and
[`results/raw`](results/raw).

## 3. Fermi-Dirac statistics explains the small 0.7 V residual

`classical_reference.py` keeps the nanosheet grid, arithmetic interface
permittivity, Poisson factorization, adaptive mixing, effective density of
states, and sheet-charge integration. It adds a Fermi-Dirac integral of order
1/2 with overflow-safe Gauss-Hermite quadrature.

The Boltzmann path reproduces `nanosheet-sp/data/results_ref.csv` with maximum
relative error `1.2687e-8`. The Fermi-Dirac value at zero chemical potential is
`0.7651470246254081`, and the negative-20-kT tail agrees with Boltzmann
statistics to better than `1e-8` relative.

At 0.7 V for the matched 5 nm sheet:

- CMG classical intrinsic: `0.0411273917 F/m²`.
- Poisson-Boltzmann: `0.0436526194 F/m²`.
- Poisson-Fermi-Dirac: `0.0410018860 F/m²`.

Matched CMG is 5.78% below Poisson-Boltzmann but 0.306% above the Fermi-Dirac
control. This closes the small high-inversion residual within the stated
extraction tolerance. It does not make the full curves identical. Near
threshold, the compact formulation and the 1D Poisson reference still differ.

The density-weighted centroid from the nearest interface is 0.5652 nm for
Poisson-Boltzmann and 0.7082 nm for Poisson-Fermi-Dirac at 0.7 V. Statistics
changes both charge and its spatial distribution. These distances are not a
direct measurement of the empirical CMG `Tcen` parameter.

Evidence: [`results/pb_cv.csv`](results/pb_cv.csv).

## 4. The centroid explanation is not established

The pinned BSIM-CMG source separates `qmfactor`, which shifts the charge
equation, from `qmtcencv`, which enables the finite-centroid oxide correction.
The classical case has both set to zero. Changing physical `toxp` with the
centroid correction disabled changes intrinsic Cgg by at most `2.24e-6`
relative. With the correction enabled, increasing physical `toxp` reduces Cgg
as the source formulation requires.

For the matched 5 nm case at 0.7 V:

| CMG control change | Intrinsic Cgg change |
|---|---:|
| `qmfactor=1` | -0.542% |
| `qmtcencv=1` | -0.607% |
| Both enabled | -1.168% |

These controls cannot explain the old 27.80% gap. The small residual does not
require selecting the centroid hypothesis. The quantum Schrödinger-Poisson
curve remains a separate comparison, not a validated CMG quantum model.

Evidence: [`results/cmg_cv.csv`](results/cmg_cv.csv),
[`results/limits.csv`](results/limits.csv), and the pinned source identified in
[`PROVENANCE.md`](PROVENANCE.md).

## 5. Matched geometry sweeps

Values are intrinsic Cgg per planar sheet area at 0.7 V. The last column is the
CMG value at 1.0 V divided by two Cox.

| `tfin = t_si` | CMG classical | Poisson-Boltzmann | Poisson-Fermi-Dirac | CMG / 2 Cox at 1 V |
|---|---:|---:|---:|---:|
| 3 nm | 0.0422143 | 0.0437628 | 0.0410841 | 0.93932 |
| 5 nm | 0.0411274 | 0.0436526 | 0.0410019 | 0.92187 |
| 8 nm | 0.0388376 | 0.0435974 | 0.0409403 | 0.88290 |

All three CMG geometries and both statistics sweeps converged. Thickness still
changes the finite-bias curves, so the regression does not claim a universal
geometry-independent compact model.

A separate 20 V probe was run to test the asymptotic limit. Direct charge,
operating-point capacitance, and AC capacitance disagree there. Every case is
marked `charge_ac_consistent=0` and `used_for_limit=0` in
[`results/limits.csv`](results/limits.csv). Those points support no asymptotic
claim. The accepted two-Cox statements are normalization identities, not a
validated high-bias extrapolation.

## 6. qmfactor was not retuned

The scan compared `qmfactor = 0, 0.5, 1, 2` against the Fermi-Dirac control.
Root-mean-square Cgg errors over the full sweep were
`0.0019876, 0.0018732, 0.0022878, 0.0039070 F/m²`. From 0.6 V to 1.0 V they
were `0.0004829, 0.0004346, 0.0004027, 0.0004139 F/m²`.

Different values prefer different bias ranges. `qmfactor` is a quantum
threshold correction, not a substitute for Fermi-Dirac statistics. The scan
does not justify a new physical value. The generated cards retain `qmfactor=0`
for the classical comparison and `qmfactor=1` only for the labeled QM controls.

Exact values and tolerances: [`results/summary.json`](results/summary.json) and
[`results/assertions.csv`](results/assertions.csv).
