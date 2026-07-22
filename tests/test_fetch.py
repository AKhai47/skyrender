import numpy as np

from skyrender.fetch import fetch
from skyrender.resolve import resolve


def test_fetch_m51_returns_valid_2d_array():
    coord, _ = resolve("M51")
    data, header = fetch(coord, survey="DSS2 Red", size_arcmin=30, pixels=256)

    assert data.ndim == 2
    assert data.shape == (256, 256)
    assert np.isfinite(data).all()
    assert data.var() > 0
    assert header
