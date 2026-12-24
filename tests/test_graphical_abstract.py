"""The graphical abstract script writes a 473 x 258 pixel schematic and a PDF."""
import importlib.util
from pathlib import Path

import matplotlib.image as mpimg

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "fig_graphical_abstract.py"


def test_graphical_abstract_size(tmp_path):
    spec = importlib.util.spec_from_file_location("fig_graphical_abstract", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    png = module.draw(tmp_path)
    assert mpimg.imread(png).shape[:2] == (258, 473)
    assert (tmp_path / "graphical_abstract.pdf").stat().st_size > 0
