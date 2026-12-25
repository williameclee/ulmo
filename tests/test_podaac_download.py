"""
Offline command checks for the GRACE Level-2 downloader.

Created by:
    2026/12/25, En-Chi Lee (williameclee@gmail.com)
"""

from pathlib import Path
from unittest.mock import patch

import pytest


@pytest.mark.parametrize(
    "centre, fields",
    [
        ("CSR", ["GSM", "GAC", "GAD"]),
        ("GFZ", ["GSM", "GAC", "GAD", "GAA", "GAB"]),
        ("JPL", ["GSM", "GAC", "GAD", "GAA", "GAB"]),
    ],
)
def test_grace_collections(centre, fields, tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    from download_grace_l2 import download_grace_l2

    destination = str(tmp_path / "raw data" / centre)
    with patch("subprocess.run") as run:
        download_grace_l2(centre, destination)

    expected = {f"GRACE_{field}_L2_GRAV_{centre}_RL06": "_0600" for field in fields}
    expected[f"GRACEFO_L2_{centre}_MONTHLY_0063"] = "_0603"
    for call in run.call_args_list:
        command = call.args[0]
        assert command[0] == "podaac-data-subscriber"
        assert command[command.index("-d") + 1] == destination
        name = command[command.index("-c") + 1]
        assert command[command.index("-e") + 1] == expected.pop(name)
    assert not expected
