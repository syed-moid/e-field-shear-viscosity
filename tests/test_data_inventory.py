"""data/README.md lists every input and processed file and is current."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import build_data_inventory as inv  # noqa: E402


def test_every_processed_file_has_a_producer_that_names_it():
    for f in inv.PROCESSED.glob("*.csv"):
        producer = ROOT / "scripts" / inv.PRODUCERS[f.name]
        assert producer.exists(), f.name
        text = producer.read_text(encoding="utf-8")
        assert f.name in text or f.stem in text, f.name


def test_every_input_has_a_licence_and_source():
    for row in inv.input_rows():
        assert row["source_repo"] in inv.LICENCE, row["path"]
        assert inv.source_of(row["path"]), row["path"]


def test_readme_is_current():
    assert (ROOT / "data" / "README.md").read_text(encoding="utf-8") == inv.render()
