"""Tests for the numbers ledger and the manuscript consistency checker (synthetic sources)."""

import importlib.util
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]
LEDGER = REPO / "data" / "processed" / "numbers_ledger.csv"


@pytest.fixture(scope="module")
def chk():
    spec = importlib.util.spec_from_file_location("check_manuscript_numbers",
                                                  REPO / "scripts" / "check_manuscript_numbers.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture()
def ledger():
    return pd.DataFrame({"key": ["eta300", "drop", "Tgrid", "nd"], "printed": ["0.475", "−34", "15",
                                                                                 "not determined"]})


def test_placeholders_and_literals_pass(chk, ledger):
    text = ("# 2. Theory\nAny 7 numbers here are not checked.\n"
            "# 5. Results\n## 5.1 Zero field\nThe value is {{eta300}} (Fig. 3, Eq. (8), Sects. 2 and 3) [@ref1].\n"
            "At 15 K the change is {{drop}} %, i.e. it lowers eta by 34 %; $\\eta\\times10^{-3}$, $\\Gamma_{12}$, "
            "xz is {{nd}}. [[note: edited from 42 to fit]]\n# 6. Discussion\nFree 99.\n")
    assert chk.check(text, ledger) == []
    assert "0.475" in chk.resolve(text, ledger) and "{{" not in chk.resolve(text, ledger)


def test_unknown_key_is_reported(chk, ledger):
    problems = chk.check("# 5. Results\nValue {{missing}}.\n", ledger)
    assert len(problems) == 1 and "missing" in problems[0]


def test_wrong_literal_is_reported(chk, ledger):
    problems = chk.check("# 5. Results\nThe value is 0.476 at 15 K.\n# 6. End\n0.476\n", ledger)
    assert len(problems) == 1 and "0.476" in problems[0]


def test_signed_literal_needs_ledger_value(chk, ledger):
    assert chk.check("# Results\nchange −34 %\n", ledger) == []
    assert len(chk.check("# Results\nchange −35 %\n", ledger)) == 1


def test_resolve_rejects_unknown(chk, ledger):
    with pytest.raises(KeyError):
        chk.resolve("{{nope}}", ledger)


def test_main_exit_status(chk, tmp_path):
    led = tmp_path / "l.csv"
    pd.DataFrame({"key": ["a"], "printed": ["1.5"]}).to_csv(led, index=False)
    good, bad = tmp_path / "g.md", tmp_path / "b.md"
    good.write_text("# Results\n{{a}} and 1.5\n", encoding="utf-8")
    bad.write_text("# Results\n2.5\n", encoding="utf-8")
    assert chk.main([str(good), "--ledger", str(led)]) == 0
    assert chk.main([str(bad), "--ledger", str(led)]) == 1


def test_committed_ledger_is_well_formed():
    led = pd.read_csv(LEDGER, comment="#", dtype={"printed": str})
    assert not led.key.duplicated().any()
    assert led.printed.notna().all()
    assert {"anchor_eta_250K", "anchor_eta_300K", "anchor_eta_350K", "anchor_eta_400K"} <= set(led.key)
    printed = dict(zip(led.key, led.printed))
    assert [printed[f"anchor_eta_{T}K"] for T in (250, 300, 350, 400)] == ["0.325", "0.475", "0.505", "0.504"]
    assert printed["repro_eta_300K"] == "4.749411"
    for _, r in led.iterrows():
        assert r.source_file.startswith(("data/processed/", "data/paper1/", "data/literature/", "scripts/")), r.key


def test_default_sections_cover_abstract_introduction_conclusions(chk, ledger):
    text = ("# Abstract\nA [001] field lowers it by 34 % at 15 K.\n# 1 Introduction\nWe find 12.\n"
            "# 2 Theory\nFree 99.\n# 7 Conclusions\nAbout 13.\n")
    problems = chk.check(text, ledger)
    assert len(problems) == 2 and any("'12'" in p for p in problems) and any("'13'" in p for p in problems)
    assert chk.check("# Results\nAlong [001] and [1-10].\n", ledger) == []




def test_abs_placeholder_prints_magnitude(chk, ledger):
    assert chk.resolve("{{drop}}", ledger) == "\u221234"
    assert chk.resolve("falls by {{ drop | abs }} %", ledger) == "falls by 34 %"
    assert chk.resolve("{{eta300|abs}}", ledger) == "0.475"
    assert chk.check("# 5. Results\nfalls by {{drop|abs}} %, i.e. 34 %\n", ledger) == []
    assert chk.check("# 5. Results\n{{missing|abs}}\n", ledger)
