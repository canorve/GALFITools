import numpy as np
import pytest
from astropy.io import fits

from galfitools.galin.prepareHST import prepareHST, main


@pytest.fixture
def source(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    primary = fits.PrimaryHDU()
    primary.header.update(INSTRUME="WFC3", EXPTIME=100.0, NCOMBINE=4)
    sci = fits.ImageHDU(np.array([[2.0, -1.0, 0.0, np.nan]]), name="SCI")
    sci.header.update(BUNIT="ELECTRONS/S", PHOTFLAM=1e-19, PHOTPLAM=5000.0, CRPIX1=2.0)
    weight = fits.ImageHDU(np.array([[100.0, 50.0, 0.0, 1.0]]), name="WHT")
    fits.HDUList([primary, sci, weight]).writeto("test.fits")
    return "test.fits"


@pytest.mark.parametrize(
    "mode,var",
    [("exp", [300, 200]), ("sky-ivar", [300, 200]), ("total-ivar", [100, 200])],
)
def test_modes(source, mode, var):
    zp, files = prepareHST(source, sigma=mode, sky_rms=0.1 if mode == "exp" else None)
    data, h = fits.getdata(files["galaxy"], header=True)
    np.testing.assert_equal(data, [[200, -100, 0, 0]])
    np.testing.assert_equal(fits.getdata(files["mask"]), [[0, 0, 1, 1]])
    np.testing.assert_allclose(fits.getdata(files["sigma"])[0, :2] ** 2, var)
    assert h["GAIN"] == h["NCOMBINE"] == 1
    assert h["CRPIX1"] == 2 and h["EXPTIME"] == 100
    assert h["MAGZPT"] == zp == pytest.approx(26.59715)
    with fits.open(files["galaxy"]) as hdus:
        hdus.verify("exception")
        assert len(hdus) == 1


def test_cli(source, capsys):
    main([source])
    assert "C) none" in capsys.readouterr().out
    with pytest.raises(FileExistsError):
        prepareHST(source)


def test_wfpc2(source):
    with fits.open(source, mode="update") as hdus:
        hdus[0].header["INSTRUME"] = "WFPC2"
        hdus[1].header["BUNIT"] = "DN"
    with pytest.raises(ValueError):
        prepareHST(source)
    _, files = prepareHST(source, gain=7)
    assert fits.getdata(files["galaxy"])[0, 0] == 2
    assert fits.getheader(files["galaxy"])["GAIN"] == 7


def test_external(source):
    fits.writeto("w.fits", np.ones((2, 2)))
    with pytest.raises(ValueError, match="shapes"):
        prepareHST(source, wht="w.fits")
    with pytest.raises(ValueError, match="RMS"):
        prepareHST(source, sigma="exp")
