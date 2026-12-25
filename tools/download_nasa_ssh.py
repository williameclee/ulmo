"""Download weekly NASA-SSH Simple Grids v1 from PO.DAAC.

    python tools/download_nasa_ssh.py /path/to/NASA-SSH

Install podaac-data-subscriber and configure Earthdata Login before running.

Created by:
    2026/12/25, En-Chi Lee (williameclee@gmail.com)
"""

import argparse
import subprocess


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("destination", help="Final directory for the NASA-SSH grids.")
    args = parser.parse_args(argv)
    try:
        download_nasa_ssh(args.destination)
    except subprocess.CalledProcessError as error:
        raise SystemExit(error.returncode) from error


def download_nasa_ssh(destination: str):
    """Download the reference mission grids into the specified directory."""
    subprocess.run(
        [
            "podaac-data-subscriber",
            *("-c", "NASA_SSH_REF_SIMPLE_GRID_V1", "-d", destination),
            *("-sd", "1992-01-01T00:00:00Z"),
            *("-e", r"\.nc"),
        ],
        check=True,
    )


if __name__ == "__main__":
    main()
