#!/usr/bin/env python3
"""Extract legacy CMG C-V cards and the nanosheet-sp reference curves.

Total Cgg comes from the 1 MHz gate current. Intrinsic Cggi and the actual
C-V geometry come from the operating point. Double-gate intrinsic charge is
reported per gated area and per planar sheet area; these differ by two gates.
"""
import argparse
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TEMPLATE = (HERE / "cv_point.cir").read_text()
NGSPICE = os.environ.get("NGSPICE", "ngspice")
F_AC = 1e6
Q_E = 1.602176634e-19
EPS0 = 8.8541878128e-12
EPS_OX = 3.9 * EPS0


def run_card(card: str, vgs: np.ndarray) -> dict[str, np.ndarray]:
    results = {name: [] for name in ("cgg", "cgg_op", "cggi", "weffcv", "leffcv")}
    for vg in vgs:
        cir = TEMPLATE.replace("$CARD", f"{card}.pm").replace("$VGB", f"{vg:.4f}")
        process = subprocess.run([NGSPICE, "-b", "/dev/stdin"], input=cir,
                                 capture_output=True, text=True, cwd=HERE)
        if process.returncode:
            sys.exit(f"ngspice failed at Vg={vg} card={card}:\n"
                     f"{process.stdout}\n{process.stderr}")

        def value(label):
            matches = re.findall(rf"{label}\s*=\s*([-+0-9.eE]+)", process.stdout)
            if len(matches) != 1:
                sys.exit(f"ngspice parse failure for {label} at Vg={vg} card={card}:\n"
                         f"{process.stdout}\n{process.stderr}")
            return float(matches[0])

        results["cgg"].append(-value(r"imag\(i\(vg\)\)") / (2 * np.pi * F_AC))
        results["cgg_op"].append(value(r"@n1\[cgg\]"))
        results["cggi"].append(value(r"@n1\[cggi\]"))
        results["weffcv"].append(value(r"@n1\[weffcv\]"))
        results["leffcv"].append(value(r"@n1\[leffcv\]"))
    return {name: np.array(values) for name, values in results.items()}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=HERE,
                        help="artifact directory (default: the repository root)")
    args = parser.parse_args()
    output_dir = args.output_dir.expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    osdi = os.environ.get("BSIMCMG_OSDI")
    if not osdi:
        raise SystemExit("set BSIMCMG_OSDI to the absolute path of bsimcmg.osdi")
    osdi_path = Path(osdi).expanduser().resolve()
    if not osdi_path.is_file():
        raise SystemExit(f"OSDI library does not exist: {osdi_path}")
    if any(char.isspace() for char in str(osdi_path)):
        raise SystemExit("ngspice pre_osdi requires an OSDI path without whitespace")
    os.environ["BSIMCMG_OSDI"] = str(osdi_path)

    default_ns = HERE.parent / "nanosheet-sp" / "data" / "results_ref.csv"
    results_path = Path(os.environ.get("NANOSHEET_RESULTS", str(default_ns)))
    results_path = results_path.expanduser().resolve()
    ns = np.genfromtxt(results_path, delimiter=",", names=True, skip_header=6)
    vg_ns = ns["Vg"]
    cq = Q_E * np.gradient(ns["Ns_quantum"] * 1e4, vg_ns)
    ccl = Q_E * np.gradient(ns["Ns_classical"] * 1e4, vg_ns)

    vgs = np.arange(-0.2, 1.001, 0.02)
    results = {}
    for card in ("7nfet_va", "nanosheet_classical", "nanosheet_qm"):
        extracted = run_card(card, vgs)
        area = extracted["weffcv"] * extracted["leffcv"]
        extracted["cgg_gated"] = extracted["cgg"] / area
        extracted["cggi_gated"] = extracted["cggi"] / area
        double_gate = card != "7nfet_va"
        extracted["cggi_sheet"] = (2 * extracted["cggi_gated"] if double_gate
                                   else np.full(vgs.shape, np.nan))
        results[card] = extracted
        point = np.argmin(abs(vgs - 0.7))
        sheet_text = (f", intrinsic {extracted['cggi_sheet'][point]:.6f} F/m^2 planar"
                      if double_gate else "")
        print(f"{card}: Cgg(0.7V) = {extracted['cgg_gated'][point]:.6f} F/m^2 gated"
              f"{sheet_text}")
        np.savetxt(
            output_dir / f"cv_{card}.csv",
            np.column_stack([
                vgs, extracted["cgg"], extracted["cgg_op"], extracted["cggi"],
                extracted["cgg_gated"], extracted["cggi_gated"],
                extracted["cggi_sheet"], extracted["weffcv"], extracted["leffcv"],
            ]),
            delimiter=",",
            header="Vg,Cgg_ac_F,Cgg_op_F,Cggi_op_F,Cgg_ac_F_per_gated_m2,"
                   "Cggi_op_F_per_gated_m2,Cggi_op_F_per_sheet_m2,Weffcv_m,Leffcv_m",
            comments="",
        )

    cox_ns = EPS_OX / 1.5e-9
    cox_7nm = EPS_OX / 0.62e-9
    print(f"Cox: nanosheet stack {cox_ns:.4f} F/m^2, 7nm card {cox_7nm:.4f} F/m^2")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ax[0].plot(vg_ns, cq, label="nanosheet-sp quantum (e·dNs/dVg)")
    ax[0].plot(vg_ns, ccl, label="nanosheet-sp Poisson-Boltzmann")
    for card, label in (("nanosheet_classical", "CMG classical intrinsic"),
                        ("nanosheet_qm", "CMG QM controls intrinsic")):
        ax[0].plot(vgs, results[card]["cggi_sheet"], "--", label=label)
    ax[0].plot(vgs, 2 * results["nanosheet_classical"]["cgg_gated"], ":",
               label="CMG classical total, parasitics retained")
    ax[0].set(xlabel="Vg (V)", ylabel="Cgg (F/m² planar sheet)",
              title="Double-gate planar-sheet area")
    ax[0].legend(fontsize=7)

    ax[1].plot(vg_ns, cq / (2 * cox_ns), label="nanosheet quantum")
    ax[1].plot(vg_ns, ccl / (2 * cox_ns), label="nanosheet Poisson-Boltzmann")
    for card, label in (("nanosheet_classical", "CMG classical"),
                        ("nanosheet_qm", "CMG QM controls")):
        ax[1].plot(vgs, results[card]["cggi_gated"] / cox_ns, "--", label=label)
    ax[1].plot(vgs, results["7nfet_va"]["cggi_gated"] / cox_7nm, ":",
               label="PTM 7nm intrinsic, gated area")
    ax[1].axhline(1.0, color="black", linewidth=0.8, label="strong-inversion reference")
    ax[1].set(xlabel="Vg (V)", ylabel="intrinsic Cgg / reference",
              title="Two Cox per sheet; one Cox per gated area")
    ax[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(output_dir / "bridge_cv.png", dpi=150)
    print(f"wrote {output_dir / 'bridge_cv.png'}")


if __name__ == "__main__":
    main()
