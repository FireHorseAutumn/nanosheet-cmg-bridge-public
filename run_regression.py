#!/usr/bin/env python3
"""Run the CMG charge, geometry, and classical-statistics regression matrix."""

import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from classical_reference import effective_dos_nm3, fermi_dirac_half, solve_sweep
from prepare_models import CARD_SHA256

HERE = Path(__file__).resolve().parent
NGSPICE = os.environ.get("NGSPICE", "ngspice")
VGS = np.round(np.arange(-0.2, 1.001, 0.02), 2)
DC_MIN = -0.202
DC_STEP = 0.002
DC_ROWS = 603
AC_ROWS = 61
EPS0_VA = 8.8542e-12
EPSROX = 3.9
EOT_NM = 1.5
REL_TOL = 0.01
OP_AC_TOL = 0.01
ABS_TOL = 1.5e-4
REFERENCE_TOL = 2e-6


@dataclass(frozen=True)
class Case:
    name: str
    base: str = "nanosheet_classical"
    tsi_nm: float = 5.0
    qmfactor: float = 0.0
    qmtcencv: float = 0.0
    toxp_nm: float = EOT_NM
    matched: bool = True


CASES = [
    Case("legacy_classical", matched=False),
    Case("legacy_qm", base="nanosheet_qm", qmfactor=1.0, qmtcencv=1.0,
         matched=False),
    Case("classical_tsi_3", tsi_nm=3.0),
    Case("classical_tsi_5"),
    Case("classical_tsi_8", tsi_nm=8.0),
    Case("qmshift_tsi_5", qmfactor=1.0),
    Case("centroid_tsi_5", qmtcencv=1.0),
    Case("qm_tsi_5", qmfactor=1.0, qmtcencv=1.0),
    Case("classical_toxp_2", toxp_nm=2.0),
    Case("centroid_toxp_2", qmtcencv=1.0, toxp_nm=2.0),
    Case("qmfactor_0p5", qmfactor=0.5),
    Case("qmfactor_2", qmfactor=2.0),
]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def override_card(source, destination, case):
    text = source.read_text()
    replacements = {
        "tfin": f"{case.tsi_nm * 1e-9:.12e}",
        "toxp": f"{case.toxp_nm * 1e-9:.12e}",
        "qmfactor": f"{case.qmfactor:.12g}",
        "qmtcencv": f"{case.qmtcencv:.12g}",
    }
    if case.matched:
        nc = effective_dos_nm3(300.0) * 1e27 * (300.15 / 300.0) ** 1.5
        replacements.update({
            "bulkmod": "0",
            "phig": "4.05",
            "epsrsub": "11.7",
            "nc0sub": f"{nc:.12e}",
            "cfs": "0",
            "cfd": "0",
            "covs": "0",
            "covd": "0",
        })
    for parameter, value in replacements.items():
        pattern = rf"(?i)(\b{parameter}\s*=\s*)[-+0-9.eE]+"
        text, count = re.subn(pattern, rf"\g<1>{value}", text)
        if count == 0:
            raise RuntimeError(f"{parameter} was not found in {source}")
    destination.write_text(text)


def circuit(card, matched):
    temperature = ".option temp=26.85\n" if matched else ""
    return f"""* nanosheet-cmg-bridge regression
.include {card}
{temperature}vd dd 0 dc 0
vg gg 0 dc 0 ac 1
vs ss 0 dc 0
ve ee 0 dc 0
vt tt 0 dc 0
N1 dd gg ss ee tt nfet
.control
pre_osdi $BSIMCMG_OSDI
set numdgt = 12
let idx = 0
repeat 603
  let vgnow = -0.202 + idx*0.002
  alter vg = vgnow
  op
  print @n1[qg] @n1[qgi] @n1[cgg] @n1[cggi] @n1[weffcv] @n1[leffcv]
  let idx = idx + 1
  destroy op1
end
let idx = 0
repeat 61
  let vgnow = -0.2 + idx*0.02
  alter vg = vgnow
  ac lin 1 1e6 1e6
  print imag(i(vg))
  let idx = idx + 1
  destroy ac1
end
let idx = 0
repeat 3
  let vgnow = 19.998 + idx*0.002
  alter vg = vgnow
  op
  print @n1[qg] @n1[qgi] @n1[cgg] @n1[cggi] @n1[weffcv] @n1[leffcv]
  let idx = idx + 1
  destroy op1
end
alter vg = 20
ac lin 1 1e6 1e6
print imag(i(vg))
destroy ac1
quit
.endc
.end
"""


def parse_ngspice_values(log_text):
    values = re.findall(
        r"(?:@n1\[(?:qg|qgi|cgg|cggi|weffcv|leffcv)\]|imag\(i\(vg\)\))"
        r"\s*=\s*([-+0-9.eE]+)", log_text)
    expected = DC_ROWS * 6 + AC_ROWS + 19
    if len(values) != expected:
        raise RuntimeError(f"parsed {len(values)} ngspice values, expected {expected}")
    values = np.array(values, dtype=float)
    dc = values[:DC_ROWS * 6].reshape(DC_ROWS, 6)
    ac = values[DC_ROWS * 6:DC_ROWS * 6 + AC_ROWS]
    limit = values[DC_ROWS * 6 + AC_ROWS:DC_ROWS * 6 + AC_ROWS + 18].reshape(3, 6)
    limit_ac = values[-1]

    def columns(data):
        return {
            "vg": data[:, 0], "qg": data[:, 1], "qgi": data[:, 2],
            "cgg": data[:, 3], "cggi": data[:, 4],
            "weffcv": data[:, 5], "leffcv": data[:, 6],
        }

    dc = np.column_stack([DC_MIN + DC_STEP * np.arange(DC_ROWS), dc])
    limit = np.column_stack([[19.998, 20.0, 20.002], limit])
    return columns(dc), -ac / (2 * np.pi * 1e6), columns(limit), -limit_ac / (2 * np.pi * 1e6)


def write_dict_csv(path, fieldnames, rows):
    with Path(path).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def relative_errors(actual, reference, floor=1e-4):
    return np.abs(actual - reference) / np.maximum(np.abs(reference), floor)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ptm-card", type=Path,
                        help="unmodified upstream card; prepare hash-checked models first")
    parser.add_argument("--output-dir", type=Path, default=HERE / "results")
    args = parser.parse_args()
    output = args.output_dir.expanduser().resolve()
    raw = output / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    if any(char.isspace() for char in str(output)):
        raise SystemExit("the regression output path must not contain whitespace")

    if args.ptm_card:
        subprocess.run([sys.executable, str(HERE / "prepare_models.py"),
                        str(args.ptm_card.expanduser().resolve())], cwd=HERE, check=True)
    for card, expected in CARD_SHA256.items():
        path = HERE / "models" / f"{card}.pm"
        if not path.is_file() or sha256(path) != expected:
            raise SystemExit(f"prepare the hash-checked model card first: {path}")

    osdi = os.environ.get("BSIMCMG_OSDI")
    if not osdi:
        raise SystemExit("set BSIMCMG_OSDI to the absolute path of bsimcmg.osdi")
    osdi_path = Path(osdi).expanduser().resolve()
    if not osdi_path.is_file() or any(char.isspace() for char in str(osdi_path)):
        raise SystemExit("BSIMCMG_OSDI must name an existing path without whitespace")
    os.environ["BSIMCMG_OSDI"] = str(osdi_path)

    reference_path = Path(os.environ.get(
        "NANOSHEET_RESULTS", str(HERE.parent / "nanosheet-sp" / "data" / "results_ref.csv")
    )).expanduser().resolve()
    if not reference_path.is_file():
        raise SystemExit(f"nanosheet reference does not exist: {reference_path}")
    reference = np.genfromtxt(reference_path, delimiter=",", names=True, skip_header=6)
    if reference["Vg"].size != AC_ROWS or not np.allclose(reference["Vg"], VGS):
        raise SystemExit("nanosheet reference must contain the canonical 61 biases")

    generated = HERE / ".external" / "regression-models"
    generated.mkdir(parents=True, exist_ok=True)
    assertions = []

    def record(name, actual, tolerance, passed, evidence):
        assertions.append({
            "name": name, "actual": actual, "tolerance": tolerance,
            "passed": bool(passed), "evidence": evidence,
        })

    cmg_rows = []
    consistency_rows = []
    limit_rows = []
    case_data = {}

    for case in CASES:
        base_card = HERE / "models" / f"{case.base}.pm"
        if case.matched or case != CASES[0]:
            card = generated / f"{case.name}.pm"
            override_card(base_card, card, case)
        else:
            card = base_card
        dc_path = raw / f"{case.name}_dc.csv"
        ac_path = raw / f"{case.name}_ac.csv"
        limit_path = raw / f"{case.name}_limit.csv"
        log_path = raw / f"{case.name}.log"
        cir = circuit(card, case.matched)
        result = subprocess.run([NGSPICE, "-b", "/dev/stdin"], input=cir,
                                capture_output=True, text=True, cwd=HERE)
        log_text = result.stdout + result.stderr
        log_path.write_text(log_text)
        error_text = re.search(r"\b(error|fatal|singular)\b|non-?converg", log_text, re.I)
        if result.returncode or error_text:
            raise RuntimeError(f"ngspice failed for {case.name}; see {log_path}")

        dc, cgg_ac, limit, limit_ac = parse_ngspice_values(log_text)
        np.savetxt(dc_path, np.column_stack(list(dc.values())), delimiter=",",
                   header="Vg,Qg_C,Qgi_C,Cgg_op_F,Cggi_op_F,Weffcv_m,Leffcv_m", comments="")
        np.savetxt(ac_path, np.column_stack([VGS, cgg_ac]), delimiter=",",
                   header="Vg,Cgg_ac_F", comments="")
        np.savetxt(limit_path, np.column_stack(list(limit.values())), delimiter=",",
                   header="Vg,Qg_C,Qgi_C,Cgg_op_F,Cggi_op_F,Weffcv_m,Leffcv_m", comments="")
        np.savetxt(raw / f"{case.name}_limit_ac.csv", [[20.0, limit_ac]], delimiter=",",
                   header="Vg,Cgg_ac_F", comments="")
        finite = all(np.all(np.isfinite(values)) for values in dc.values())
        finite = (finite and np.all(np.isfinite(cgg_ac)) and
                  np.all(np.isfinite(limit["cggi"])) and np.isfinite(limit_ac))
        if not finite:
            raise RuntimeError(f"non-finite simulator output for {case.name}")

        indices = np.rint((VGS - DC_MIN) / DC_STEP).astype(int)
        if not np.allclose(dc["vg"][indices], VGS, atol=1e-9):
            raise RuntimeError(f"DC bias mapping failed for {case.name}")
        cgg_dc = (dc["qg"][indices + 1] - dc["qg"][indices - 1]) / (2 * DC_STEP)
        cggi_dc = (dc["qgi"][indices + 1] - dc["qgi"][indices - 1]) / (2 * DC_STEP)
        area = dc["weffcv"][indices] * dc["leffcv"][indices]
        ac_gated = cgg_ac / area
        dc_gated = cgg_dc / area
        op_gated = dc["cgg"][indices] / area
        dci_gated = cggi_dc / area
        opi_gated = dc["cggi"][indices] / area
        dc_ac_abs = float(np.max(np.abs(dc_gated - ac_gated)))
        dc_ac_rel = float(np.max(relative_errors(dc_gated, ac_gated)))
        op_ac_rel = float(np.max(relative_errors(op_gated, ac_gated)))
        dci_op_rel = float(np.max(relative_errors(dci_gated, opi_gated)))
        cox = EPSROX * EPS0_VA / (EOT_NM * 1e-9)
        cox_physical = EPSROX * EPS0_VA / (case.toxp_nm * 1e-9)
        limit_ratio = float(limit["cggi"][1] /
                            (limit["weffcv"][1] * limit["leffcv"][1] * cox))
        limit_dc = float((limit["qgi"][2] - limit["qgi"][0]) / (2 * DC_STEP))
        limit_area = float(limit["weffcv"][1] * limit["leffcv"][1])
        limit_dc_ratio = limit_dc / (limit_area * cox)
        limit_ac_ratio = float(limit_ac / (limit_area * cox))
        limit_dc_op_rel = float(abs(limit_dc - limit["cggi"][1]) / max(abs(limit["cggi"][1]), 1e-30))
        limit_ac_op_rel = float(abs(limit_ac - limit["cgg"][1]) / max(abs(limit["cgg"][1]), 1e-30))
        limit_consistent = limit_dc_op_rel <= REL_TOL and limit_ac_op_rel <= REL_TOL

        for i, vg in enumerate(VGS):
            cmg_rows.append({
                "case": case.name, "t_si_nm": case.tsi_nm, "toxp_nm": case.toxp_nm,
                "eot_nm": EOT_NM, "qmfactor": case.qmfactor,
                "qmtcencv": case.qmtcencv, "temperature_K": 300.0 if case.matched else 300.15,
                "Vg": f"{vg:.6f}", "Qg_C": f"{dc['qg'][indices[i]]:.12e}",
                "Qgi_C": f"{dc['qgi'][indices[i]]:.12e}",
                "Cgg_ac_F": f"{cgg_ac[i]:.12e}", "Cgg_op_F": f"{dc['cgg'][indices[i]]:.12e}",
                "Cgg_dc_F": f"{cgg_dc[i]:.12e}", "Cggi_op_F": f"{dc['cggi'][indices[i]]:.12e}",
                "Cggi_dc_F": f"{cggi_dc[i]:.12e}", "Weffcv_m": f"{dc['weffcv'][indices[i]]:.12e}",
                "Leffcv_m": f"{dc['leffcv'][indices[i]]:.12e}",
                "Cgg_ac_F_per_gated_m2": f"{ac_gated[i]:.12e}",
                "Cgg_dc_F_per_gated_m2": f"{dc_gated[i]:.12e}",
                "Cggi_op_F_per_gated_m2": f"{opi_gated[i]:.12e}",
                "Cggi_op_F_per_sheet_m2": f"{2 * opi_gated[i]:.12e}",
                "Cox_eot_F_per_m2": f"{cox:.12e}", "Cox_physical_F_per_m2": f"{cox_physical:.12e}",
                "converged": 1,
            })
        consistency_rows.append({
            "case": case.name, "dc_rows": DC_ROWS, "ac_rows": AC_ROWS,
            "ngspice_returncode": result.returncode, "finite": 1, "converged": 1,
            "dc_ac_max_abs_F_per_gated_m2": f"{dc_ac_abs:.12e}",
            "dc_ac_max_rel": f"{dc_ac_rel:.12e}", "op_ac_max_rel": f"{op_ac_rel:.12e}",
            "dc_cggi_op_max_rel": f"{dci_op_rel:.12e}", "raw_log": f"raw/{case.name}.log",
        })
        limit_rows.append({
            "case": case.name, "Vg": 20.0, "t_si_nm": case.tsi_nm,
            "Cggi_op_F": f"{limit['cggi'][1]:.12e}", "Cggi_dc_F": f"{limit_dc:.12e}",
            "Cgg_ac_F": f"{limit_ac:.12e}",
            "Cggi_per_gated_over_Cox_diagnostic": f"{limit_ratio:.12e}",
            "Cggi_per_sheet_over_2Cox_diagnostic": f"{limit_ratio:.12e}",
            "Cggi_dc_per_gated_over_Cox": f"{limit_dc_ratio:.12e}",
            "Cgg_ac_per_gated_over_Cox": f"{limit_ac_ratio:.12e}",
            "dc_op_rel": f"{limit_dc_op_rel:.12e}", "ac_op_rel": f"{limit_ac_op_rel:.12e}",
            "converged": 1, "charge_ac_consistent": int(limit_consistent),
            "used_for_limit": int(limit_consistent),
        })
        case_data[case.name] = {
            "ac_gated": ac_gated, "dc_gated": dc_gated, "opi_gated": opi_gated,
            "dci_gated": dci_gated, "area": area, "limit_ratio": limit_ratio,
            "limit_dc_ratio": limit_dc_ratio, "limit_consistent": limit_consistent,
            "limit_error": max(limit_dc_op_rel, limit_ac_op_rel), "cox": cox,
        }
        record(f"{case.name}_dc_ac_abs", dc_ac_abs, ABS_TOL,
               dc_ac_abs <= ABS_TOL, f"results/raw/{case.name}_dc.csv")
        record(f"{case.name}_dc_ac_rel", dc_ac_rel, REL_TOL,
               dc_ac_rel <= REL_TOL, f"results/consistency.csv")
        record(f"{case.name}_op_ac_rel", op_ac_rel, OP_AC_TOL,
               op_ac_rel <= OP_AC_TOL, f"results/raw/{case.name}_ac.csv")
        record(f"{case.name}_dc_cggi_rel", dci_op_rel, REL_TOL,
               dci_op_rel <= REL_TOL, f"results/raw/{case.name}_dc.csv")

    cmg_fields = list(cmg_rows[0])
    write_dict_csv(output / "cmg_cv.csv", cmg_fields, cmg_rows)
    write_dict_csv(output / "consistency.csv", list(consistency_rows[0]), consistency_rows)
    write_dict_csv(output / "limits.csv", list(limit_rows[0]), limit_rows)

    pb_rows = []
    pb_data = {}
    for tsi in (3.0, 5.0, 8.0):
        for statistics in ("boltzmann", "fermi_dirac"):
            points, cgg = solve_sweep(VGS, tsi_nm=tsi, statistics=statistics)
            pb_data[(tsi, statistics)] = (points, cgg)
            for point, capacitance in zip(points, cgg):
                pb_rows.append({
                    "statistics": statistics, "t_si_nm": tsi, "tox_nm": 1.5,
                    "temperature_K": 300.0, "Vg": f"{point.vg:.6f}",
                    "Ns_cm-2": f"{point.ns_cm2:.12e}",
                    "Cgg_F_per_sheet_m2": f"{capacitance:.12e}",
                    "centroid_nm": f"{point.centroid_nm:.12e}",
                    "scf_iterations": point.iterations, "residual_V": f"{point.residual_v:.12e}",
                    "max_eta": f"{point.max_eta:.12e}", "converged": int(point.converged),
                })
    write_dict_csv(output / "pb_cv.csv", list(pb_rows[0]), pb_rows)

    baseline = pb_data[(5.0, "boltzmann")][0]
    baseline_ns = np.array([point.ns_cm2 for point in baseline])
    reference_error = float(np.max(np.abs(baseline_ns - reference["Ns_classical"]) /
                                   np.maximum(np.abs(reference["Ns_classical"]), 1e-30)))
    record("pb_matches_nanosheet_sp", reference_error, REFERENCE_TOL,
           reference_error <= REFERENCE_TOL, "results/pb_cv.csv")
    fd_zero = float(fermi_dirac_half(np.array([0.0]))[0])
    record("fermi_dirac_half_at_zero", fd_zero, "0.765147 +/- 1e-8",
           abs(fd_zero - 0.765147024625) <= 1e-8, "classical_reference.py")
    fd_tail_ratio = float(fermi_dirac_half(np.array([-20.0]))[0] / np.exp(-20.0))
    record("fermi_dirac_boltzmann_tail", fd_tail_ratio, "1 +/- 1e-8",
           abs(fd_tail_ratio - 1.0) <= 1e-8, "classical_reference.py")
    record("all_pb_points_converged", sum(row["converged"] for row in pb_rows), len(pb_rows),
           all(row["converged"] for row in pb_rows), "results/pb_cv.csv")
    for tsi in (3.0, 5.0, 8.0):
        boltz = np.array([p.ns_cm2 for p in pb_data[(tsi, "boltzmann")][0]])
        fd = np.array([p.ns_cm2 for p in pb_data[(tsi, "fermi_dirac")][0]])
        record(f"fd_charge_not_above_boltzmann_tsi_{tsi:g}", float(np.max(fd - boltz)), 0.0,
               bool(np.all(fd <= boltz)), "results/pb_cv.csv")

    for case in CASES:
        if case.matched:
            geometry_ok = np.allclose(case_data[case.name]["area"], 2e-6 * 11e-9,
                                      rtol=1e-12, atol=1e-24)
            record(f"{case.name}_double_gate_area", float(case_data[case.name]["area"][0]),
                   "2.2e-14 m^2 gated; 1.1e-14 m^2 planar", geometry_ok,
                   f"results/raw/{case.name}_dc.csv")
        record(f"{case.name}_high_bias_extrapolation_rejected",
               case_data[case.name]["limit_error"], f"> {REL_TOL}; excluded",
               not case_data[case.name]["limit_consistent"], "results/limits.csv")

    classical_tox = case_data["classical_tsi_5"]["opi_gated"]
    classical_tox2 = case_data["classical_toxp_2"]["opi_gated"]
    tox_error = float(np.max(relative_errors(classical_tox2, classical_tox)))
    record("classical_toxp_has_no_centroid_effect", tox_error, 1e-5,
           tox_error <= 1e-5, "results/cmg_cv.csv")
    centroid_ratio = float(case_data["centroid_toxp_2"]["opi_gated"][45] /
                           case_data["centroid_tsi_5"]["opi_gated"][45])
    record("centroid_response_to_physical_toxp", centroid_ratio, "< 1 at Vg=0.7",
           centroid_ratio < 1.0, "results/cmg_cv.csv")
    fd_curve = pb_data[(5.0, "fermi_dirac")][1]
    qmfactor_rmse = {
        name: float(np.sqrt(np.mean((2 * case_data[name]["opi_gated"] - fd_curve)**2)))
        for name in ("classical_tsi_5", "qmfactor_0p5", "qmshift_tsi_5", "qmfactor_2")
    }

    key = {}
    for name in ("legacy_classical", "legacy_qm", "classical_tsi_5", "qmshift_tsi_5",
                 "centroid_tsi_5", "qm_tsi_5"):
        key[name] = {
            "Cgg_total_F_per_gated_m2_at_0p7": float(case_data[name]["ac_gated"][45]),
            "Cgg_intrinsic_F_per_sheet_m2_at_0p7": float(2 * case_data[name]["opi_gated"][45]),
            "Cggi_per_sheet_over_2Cox_at_1p0": float(case_data[name]["opi_gated"][60] /
                                                      case_data[name]["cox"]),
            "high_bias_20V_charge_AC_consistent": case_data[name]["limit_consistent"],
        }
    key["qmfactor_rmse_against_fd_F_per_sheet_m2"] = qmfactor_rmse
    key["qmfactor_rmse_against_fd_from_0p6_to_1p0"] = {
        name: float(np.sqrt(np.mean((2 * case_data[name]["opi_gated"][40:] - fd_curve[40:])**2)))
        for name in qmfactor_rmse
    }
    key["geometry_at_0p7"] = {}
    for tsi in (3.0, 5.0, 8.0):
        name = f"classical_tsi_{tsi:g}"
        key["geometry_at_0p7"][f"{tsi:g}_nm"] = {
            "cmg_classical_F_per_sheet_m2": float(2 * case_data[name]["opi_gated"][45]),
            "pb_boltzmann_F_per_sheet_m2": float(pb_data[(tsi, "boltzmann")][1][45]),
            "pb_fermi_dirac_F_per_sheet_m2": float(pb_data[(tsi, "fermi_dirac")][1][45]),
            "cmg_per_sheet_over_2Cox_at_1p0": float(case_data[name]["opi_gated"][60] /
                                                      case_data[name]["cox"]),
        }
    key["pb_boltzmann"] = {
        "Cgg_F_per_sheet_m2_at_0p7": float(pb_data[(5.0, "boltzmann")][1][45]),
        "Cgg_F_per_sheet_m2_at_1p0": float(pb_data[(5.0, "boltzmann")][1][60]),
        "centroid_nm_at_0p7": baseline[45].centroid_nm,
    }
    key["pb_fermi_dirac"] = {
        "Cgg_F_per_sheet_m2_at_0p7": float(pb_data[(5.0, "fermi_dirac")][1][45]),
        "Cgg_F_per_sheet_m2_at_1p0": float(pb_data[(5.0, "fermi_dirac")][1][60]),
        "centroid_nm_at_0p7": pb_data[(5.0, "fermi_dirac")][0][45].centroid_nm,
    }
    key["pb_boltzmann_reference_max_rel"] = reference_error

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].plot(VGS, pb_data[(5.0, "boltzmann")][1], label="Poisson-Boltzmann")
    axes[0].plot(VGS, pb_data[(5.0, "fermi_dirac")][1], label="Poisson-Fermi-Dirac")
    for name, label in (("classical_tsi_5", "CMG classical intrinsic"),
                        ("qmshift_tsi_5", "CMG qmfactor=1"),
                        ("centroid_tsi_5", "CMG qmtcencv=1"),
                        ("qm_tsi_5", "CMG both QM controls")):
        axes[0].plot(VGS, 2 * case_data[name]["opi_gated"], "--", label=label)
    axes[0].set(xlabel="Vg (V)", ylabel="Cgg (F/m² planar sheet)",
                title="Matched 5 nm double-gate core")
    axes[0].legend(fontsize=7)
    axes[1].plot(VGS, pb_data[(5.0, "boltzmann")][1] / (2 * case_data["classical_tsi_5"]["cox"]),
                 label="Poisson-Boltzmann")
    axes[1].plot(VGS, pb_data[(5.0, "fermi_dirac")][1] / (2 * case_data["classical_tsi_5"]["cox"]),
                 label="Poisson-Fermi-Dirac")
    for name, label in (("classical_tsi_3", "CMG 3 nm"),
                        ("classical_tsi_5", "CMG 5 nm"),
                        ("classical_tsi_8", "CMG 8 nm")):
        axes[1].plot(VGS, case_data[name]["opi_gated"] / case_data[name]["cox"], "--", label=label)
    axes[1].axhline(1.0, color="black", linewidth=0.8, label="two-Cox limit")
    axes[1].set(xlabel="Vg (V)", ylabel="Cgg / (2 Cox)",
                title="Planar-sheet normalization")
    axes[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(output / "regression_cv.png", dpi=150)

    failed = [item for item in assertions if not item["passed"]]
    summary = {
        "command": "python3 run_regression.py",
        "ngspice": "ngspice-47",
        "osdi_sha256": sha256(osdi_path),
        "reference_sha256": sha256(reference_path),
        "model_sha256": {name: sha256(HERE / "models" / f"{name}.pm") for name in CARD_SHA256},
        "tolerances": {"dc_relative": REL_TOL, "op_ac_relative": OP_AC_TOL,
                       "dc_absolute_F_per_gated_m2": ABS_TOL,
                       "pb_reference_relative": REFERENCE_TOL},
        "key_results": key, "assertions": assertions, "failed_assertions": len(failed),
    }
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    write_dict_csv(output / "assertions.csv", ["name", "actual", "tolerance", "passed", "evidence"],
                   assertions)
    print(json.dumps(key, indent=2))
    print(f"assertions: {len(assertions) - len(failed)}/{len(assertions)} passed")
    print(f"wrote {output}")
    if failed:
        for item in failed:
            print(f"FAIL {item['name']}: {item['actual']} (expected {item['tolerance']})")
        raise SystemExit(1)


if __name__ == "__main__":
    main()
