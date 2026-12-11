import numpy as np
import pytest
from astropy.io import fits
from galfitools.sky.SkyDs9 import SkyDs9


def test_region_statistics(tmp_path):
    image, mask, reg = [tmp_path / p for p in ("i.fits", "m.fits", "b.reg")]
    data = np.repeat([[8.0, 10.0, 12.0]], 5, axis=0).repeat(5, axis=1)
    data[2, 2] = 999
    data[2, 7] = np.nan
    fits.writeto(image, data, fits.Header({"EXPTIME": 2}))
    fits.writeto(mask, (data == 999).astype("i2"))
    reg.write_text(
        "image\nbox(3,3,3,3,0) # test\nellipse(8,3,2,2,0)\npolygon(11,1,15,1,15,5,11,5)"
    )
    sky = SkyDs9(image, reg, mask, scale=0.5, details=True)
    assert sky.region_means == (8, 10, 12)
    assert sky.region_std == 2
    assert sky.sem == pytest.approx(2 / np.sqrt(3))
    assert sky.mu == pytest.approx(25 - 2.5 * np.log10(20))
    assert sky.mu_err == pytest.approx(2.5 / np.log(10) * sky.sem / 10)
    assert SkyDs9(image, reg, mask, normalized=True, outliers=True)[2] == pytest.approx(
        22.5
    )
    reg.write_text("box(3,3,3,3,0)\n" * 2)
    with pytest.warns(UserWarning, match="Overlapping"):
        assert np.isnan(SkyDs9(image, reg, mask, details=True).sem)


def test_zero_sky(tmp_path):
    image, reg = tmp_path / "i.fits", tmp_path / "b.reg"
    fits.writeto(image, np.zeros((5, 5)))
    reg.write_text("box(3,3,3,3,0)")
    sky = SkyDs9(image, reg, None, details=True)
    assert sky.mean == 0
    assert np.isnan([sky.sem, sky.mu, sky.mu_err]).all()
