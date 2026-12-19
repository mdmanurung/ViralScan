#!/usr/bin/env python3
"""Install the pinned tchem release into a prefix (PLAN TCHEM-SOURCE-01).

tchem (https://github.com/Tussl-Co/TusslChemistry, Apache-2.0) has no conda or PyPI package.
The digests below are the release's published ``.sha256`` files, copied on 2026-11-26. The
archive is checked against them and never against a digest fetched at install time.

    python scripts/install_tchem.py --prefix "$CONDA_PREFIX"   # bin/tchem, opt/tchem/
    pixi run install-tchem                                       # the same, into the pixi env

Barcode lists are not installed: fetch them with ``opt/tchem/scripts/fetch_whitelists.sh DIR`` and
point ``--tchem-whitelists`` or ``$VIRALSCAN_TCHEM_WHITELISTS`` at DIR (docs/installation.md).
"""

import argparse
import sys
from pathlib import Path

from viralscan._internal.tchem import PINNED_VERSION, SHA256 as TCHEM_SHA256, install_tchem

VERSION = "0.1.0"
#: Rust target triple -> sha256 of ``tchem-v<VERSION>-<triple>.tar.gz``.
SHA256 = {
    "x86_64-unknown-linux-musl": "9112e5018c26868317fa6547490094b59915927ef1482bb361f0b60ce5fe488e",
    "aarch64-unknown-linux-musl": "df31fd49bfdc3c8ec64cdc54b4cf1c0e62e5078cb9a909234600891d7a19159f",
    "x86_64-apple-darwin": "98478f308a8bdbbc3472fdd625ef3cbc833bf1623fde01dac1975ca3a3802a09",
    "aarch64-apple-darwin": "05e3ed8c74a477b9ea9330cd1b69af1b914ece131b9cac49c01f8c7a432ca639",
}
assert VERSION == PINNED_VERSION and SHA256 == TCHEM_SHA256


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "--prefix",
        default=None,
        type=Path,
        help="Install into PREFIX/opt/tchem (default: $CONDA_PREFIX or sys.prefix)",
    )
    parser.add_argument("--target", default=None, choices=sorted(SHA256), help="default: this host")
    args = parser.parse_args()
    try:
        link = install_tchem(args.prefix, target=args.target)
    except Exception as exc:  # noqa: BLE001 — CLI entrypoint reports clean failure
        sys.exit(str(exc))
    print(f"tchem {VERSION} installed: {link}")


if __name__ == "__main__":
    main()
