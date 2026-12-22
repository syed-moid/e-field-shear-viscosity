"""Every file listed in provenance/inputs.csv exists and matches its recorded SHA-256 and size (copies and empty
digitisation templates alike)."""

import csv
import hashlib
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
TABLE = REPO / "provenance" / "inputs.csv"
COLUMNS = [
    "path", "source_repo", "source_tag", "source_commit", "source_path",
    "sha256", "bytes", "units_note", "role", "status",
]
STATUSES = {"unchanged copy", "template", "extracted"}
ROLES = {"zero-field anchor", "mode data", "control", "external measurement", "model input", "documentation"}


def _rows():
    with TABLE.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_header():
    with TABLE.open(newline="", encoding="utf-8") as handle:
        assert next(csv.reader(handle)) == COLUMNS


def test_unique_paths_and_vocabulary():
    rows = _rows()
    paths = [row["path"] for row in rows]
    assert len(paths) == len(set(paths))
    for row in rows:
        assert row["role"] in ROLES, row["path"]
        assert row["status"] in STATUSES, row["path"]


@pytest.mark.parametrize("row", _rows(), ids=lambda row: row["path"])
def test_checksum(row):
    path = REPO / row["path"]
    data = path.read_bytes()
    assert len(data) == int(row["bytes"])
    assert hashlib.sha256(data).hexdigest() == row["sha256"]
