#!/usr/bin/env python3
"""Build the three local cards from the unmodified PTM-MG 7nm HP NFET card."""

import argparse
import hashlib
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
UPSTREAM_SHA256 = "9f241a14b561b3361a669e3d247dcbf037d9d5753e23444407d0ad902baa9aef"
CARD_SHA256 = {
    "7nfet_va": "1680d6a46720996d2869bd01e0bfbec35eee0511d48a379e287dab1b94072aa4",
    "nanosheet_classical": "83ae8e47c8c2e95d201abd352b3e8a97a369eaafa3fecf08953f9404425d06fb",
    "nanosheet_qm": "b52c5291be19e8ae2e6b212c70ca222130d7f4f8aca346b0530d31e1b41a4e25",
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ptm_card", type=Path, help="path to the unmodified upstream 7nfet.pm")
    parser.add_argument("--models-dir", type=Path, default=HERE / "models",
                        help="generated-card directory (default: models beside this script)")
    args = parser.parse_args()

    source = args.ptm_card.expanduser().resolve()
    models_dir = args.models_dir.expanduser().resolve()
    if not source.is_file():
        raise SystemExit(f"PTM card does not exist: {source}")
    actual = sha256(source)
    if actual != UPSTREAM_SHA256:
        raise SystemExit(
            f"unexpected PTM card SHA-256: {actual}\n"
            f"expected: {UPSTREAM_SHA256}\n"
            "Use the exact source described in PROVENANCE.md."
        )

    models_dir.mkdir(parents=True, exist_ok=True)
    for card, expected in CARD_SHA256.items():
        output = models_dir / f"{card}.pm"
        patch = HERE / "model_patches" / f"{card}.patch"
        try:
            result = subprocess.run(
                ["patch", "--batch", "--silent", "-o", str(output), str(source), str(patch)],
                capture_output=True, text=True,
            )
        except FileNotFoundError:
            raise SystemExit("the patch command is required") from None
        if result.returncode:
            raise SystemExit(
                f"failed to build {output}:\n{result.stdout}\n{result.stderr}"
            )
        actual = sha256(output)
        if actual != expected:
            raise SystemExit(f"generated {output} has SHA-256 {actual}, expected {expected}")
        print(f"{actual}  {output}")


if __name__ == "__main__":
    main()
