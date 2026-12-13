import numpy as np
import pytest

matplotlib = pytest.importorskip("matplotlib")
from pyitu.antenna_patterns import AntennaPattern
from pyitu.plotting import plot_antenna_pattern_3d, plot_p676_reference


def test_p676_svg_outputs_for_selected_height(tmp_path):
    paths = plot_p676_reference(tmp_path, height_km=5.0, include_reference_figures=False)
    assert len(paths) == 2
    for path in paths:
        assert path.exists()
        assert path.suffix == ".svg"
        assert "<svg" in path.read_text(encoding="utf-8")[:1000]


def test_3d_antenna_svg_from_user_selected_npz(tmp_path):
    pattern = AntennaPattern(
        azimuth_deg=np.linspace(-180, 179, 36),
        elevation_deg=np.linspace(-90, 90, 19),
        co_polar_db=np.zeros((19, 36)),
        metadata={"name": "Test panel"},
    )
    source = tmp_path / "panel.npz"
    pattern.to_npz(source)
    target = plot_antenna_pattern_3d(source, tmp_path / "panel.svg", azimuth_samples=36,
                                    elevation_samples=19)
    assert target.exists()
    assert "<svg" in target.read_text(encoding="utf-8")[:1000]
