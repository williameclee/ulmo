"""Download monthly GRACE RL06 and GRACE-FO RL06.3 Level-2 files from PO.DAAC.

    python tools/download_grace_l2.py CSR /path/to/GRACE/raw/RL06/CSR

Install podaac-data-subscriber and configure Earthdata Login before running.
Use a fresh directory for the full record. Repeat runs use the subscriber's
saved timestamps and may skip earlier files.
"""

import argparse
import subprocess


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("centre", choices=["CSR", "GFZ", "JPL"])
    parser.add_argument(
        "destination", help="Final directory for this processing centre."
    )
    args = parser.parse_args(argv)
    try:
        download_grace_l2(args.centre, args.destination)
    except subprocess.CalledProcessError as error:
        raise SystemExit(error.returncode) from error


def download_grace_l2(centre: str, dir: str):
    """Download both missions' monthly fields for one centre into destination."""
    # GRACE has one collection per field
    # GRACE-FO groups all fields by centre
    fields = ["GSM", "GAC", "GAD"]
    if centre in ("GFZ", "JPL"):
        fields.extend(["GAA", "GAB"])
    products = {f"GRACE_{field}_L2_GRAV_{centre}_RL06": "_0600" for field in fields}
    products[f"GRACEFO_L2_{centre}_MONTHLY_0063"] = "_0603"

    for name, suffix in products.items():
        subprocess.run(
            [
                "podaac-data-subscriber",
                *("-c", name, "-d", dir),
                *("-sd", "2002-01-01T00:00:00Z"),
                *("-e", suffix),
            ],
            check=True,
        )


if __name__ == "__main__":
    main()
