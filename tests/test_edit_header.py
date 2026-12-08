import numpy as np
import pytest
from astropy.io import fits

from galfitools.shell.commands_galin import mainEditHeader


def test_edit_primary_header_preserves_data_and_comments(tmp_path):
    image = tmp_path / "galaxy.fits"
    pixels = np.array([[0, 32768, 65535]], dtype=np.uint16)
    primary = fits.PrimaryHDU(pixels)
    primary.header["GAIN"] = (1.5, "Electrons per ADU")
    # Fill the first header block to exercise a rewrite when keywords are added.
    for index in range(26):
        primary.header[f"FILL{index:04d}"] = True
    extension = fits.ImageHDU(pixels, name="SCI")
    extension.header["GAIN"] = 3.2
    fits.HDUList([primary, extension]).writeto(image, checksum=True)

    assert (
        mainEditHeader(
            [
                str(image),
                "--gain",
                "2.1",
                "--exptime",
                "300",
                "--ncombine",
                "4",
                "--set",
                "OBJECT=NGC 4636",
                "--set",
                'OBS_ID="00123"',
                "--set",
                "PHOTCORR=T",
                "--set",
                "PSF_FWHM=9e-1",
                "--set",
                "CDELT1=-7.3e-5",
            ]
        )
        == 0
    )

    with fits.open(image) as hdus:
        header = hdus[0].header
        assert header["GAIN"] == 2.1
        assert header.comments["GAIN"] == "Electrons per ADU"
        assert header["EXPTIME"] == 300.0
        assert header["NCOMBINE"] == 4
        assert type(header["NCOMBINE"]) is int
        assert header["OBJECT"] == "NGC 4636"
        assert header["OBS_ID"] == "00123"
        assert header["PHOTCORR"] is True
        assert header["PSF_FWHM"] == 0.9
        assert header["CDELT1"] == -7.3e-5
        assert hdus[1].header["GAIN"] == 3.2
        for unit in hdus:
            assert unit.verify_checksum() == 1
            np.testing.assert_array_equal(unit.data, pixels)


def test_edit_tile_compressed_extension(tmp_path):
    image = tmp_path / "galaxy.fits.fz"
    pixels = np.arange(100, dtype=np.int16).reshape(10, 10)
    fits.HDUList([fits.PrimaryHDU(), fits.CompImageHDU(pixels)]).writeto(image)

    assert (
        mainEditHeader(
            [
                str(image),
                "--hdu",
                "1",
                "--set",
                "exptime=120",
                "--set",
                "OBJECT=NGC 4636",
            ]
        )
        == 0
    )

    with fits.open(image) as hdus:
        assert "EXPTIME" not in hdus[0].header
        assert isinstance(hdus[1], fits.CompImageHDU)
        assert hdus[1].header["EXPTIME"] == 120
        assert hdus[1].header["OBJECT"] == "NGC 4636"
        np.testing.assert_array_equal(hdus[1].data, pixels)


@pytest.mark.parametrize(
    ("options", "message"),
    [
        ([], "provide at least one"),
        (["--gain", "nan"], "GAIN must be a finite positive number"),
        (["--set", "NCOMBINE=2.5"], "NCOMBINE must be a positive integer"),
        (["--set", "EXPTIME=bad"], "EXPTIME must be a finite positive number"),
        (["--set", "OBJECT"], "expected KEY=VALUE"),
        (["--hdu", "2", "--gain", "2.1"], "HDU 2 is out of range"),
        (["--gain", "2.1", "--set", "NAXIS1=2"], "Cannot edit reserved"),
        (["--gain", "2.1", "--set", "OBJECT=ñ"], "printable ASCII"),
    ],
)
def test_invalid_edit_leaves_fits_file_unchanged(tmp_path, capsys, options, message):
    image = tmp_path / "galaxy.fits"
    fits.PrimaryHDU(np.ones((3, 3))).writeto(image)
    original = image.read_bytes()

    with pytest.raises(SystemExit) as error:
        mainEditHeader([str(image), *options])

    assert error.value.code == 2
    assert message in capsys.readouterr().err
    assert image.read_bytes() == original


def test_invalid_edit_leaves_gzip_file_unchanged(tmp_path):
    image = tmp_path / "galaxy.fits.gz"
    fits.PrimaryHDU(np.ones((3, 3))).writeto(image)
    original = image.read_bytes()

    with pytest.raises(SystemExit):
        mainEditHeader([str(image), "--gain", "2.1", "--set", "NAXIS1=2"])

    assert image.read_bytes() == original
