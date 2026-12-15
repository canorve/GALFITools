"""Prepare calibrated, drizzled HST images for GALFIT 3."""
import argparse
from pathlib import Path

import numpy as np
from astropy.io import fits


def positive(value, name):
    """Validate a calibration constant."""
    if value is None or not np.isfinite(float(value)) or float(value) <= 0:
        raise ValueError(f"Missing or invalid {name}")
    return float(value)


def prepareHST(
    image,
    prefix=None,
    *,
    wht=None,
    sigma="none",
    gain=None,
    units=None,
    sky_rms=None,
    overwrite=False,
):
    """Return the AB zero point and output paths. See --help for weight units."""
    image = Path(image)
    prefix = prefix or image.name.split(".fits")[0]
    if sigma not in ("none", "total-ivar", "sky-ivar", "exp"):
        raise ValueError("Unknown sigma mode")
    if sky_rms is not None and sigma != "exp":
        raise ValueError("sky_rms requires exp mode")
    with fits.open(image, memmap=False) as hdus:
        science = [h for h in hdus if h.name == "SCI"]
        if len(science) > 1:
            raise ValueError("Use a combined drizzled image with one SCI plane")
        sci = science[0] if science else hdus[0]
        if sci.data is None or sci.data.ndim != 2:
            raise ValueError("Expected a 2D SCI or primary image")
        data = sci.data.astype(float)
        header = hdus[0].header.copy()
        header.update(sci.header)
        weight = None
        if wht is not None:
            weight = fits.getdata(wht, memmap=False).astype(float)
        elif "WHT" in hdus:
            weight = hdus["WHT"].data.astype(float)

    instrument = header.get("INSTRUME", "").strip().upper()
    if instrument not in ("WFPC2", "WFC3"):
        raise ValueError("Expected INSTRUME = WFPC2 or WFC3")
    t = positive(header.get("EXPTIME"), "EXPTIME")
    flam = positive(header.get("PHOTFLAM"), "PHOTFLAM")
    pivot = positive(header.get("PHOTPLAM"), "PHOTPLAM")
    zp = -2.5 * np.log10(flam) - 5 * np.log10(pivot) - 2.408
    unit = (units or header.get("BUNIT", "")).upper().replace(" ", "")
    unit = unit.replace("/SEC", "/S")
    rate = unit.endswith("/S")
    base = unit[:-2] if rate else unit
    if base in ("ELECTRONS", "ELECTRON", "E-"):
        if gain is not None and gain != 1:
            raise ValueError("Electron images have unit gain")
        gain, base = 1.0, "ELECTRONS"
    elif base in ("DN", "ADU", "COUNTS", "COUNT"):
        gain = positive(gain, "effective electrons per count (--gain)")
    else:
        raise ValueError("Unknown BUNIT. Specify --units after checking calibration")
    scale = t if rate else 1.0
    data *= scale
    bad = ~np.isfinite(data)
    if weight is not None:
        if weight.shape != data.shape:
            raise ValueError("WHT and SCI shapes differ")
        bad |= ~np.isfinite(weight) | (weight <= 0)
    elif sigma != "none":
        raise ValueError("Sigma calculation requires WHT")
    if bad.all():
        raise ValueError("No valid science pixels")
    data[bad] = 0
    arrays = {"galaxy": (data, base), "mask": (bad.astype("uint8"), "1")}
    if sigma != "none":
        weight[bad] = 1
        if sigma == "exp":
            rms = positive(sky_rms, "full-depth sky RMS in input units")
            variance = ((scale * rms) ** 2 + np.maximum(data, 0) / gain) * t / weight
        else:
            variance = scale**2 / weight
            if sigma == "sky-ivar":
                variance += np.maximum(data, 0) / gain
        variance[bad] = 1
        if not np.isfinite(variance).all() or np.any(variance <= 0):
            raise ValueError("Invalid variance")
        arrays["sigma"] = (np.sqrt(variance), base)

    for key in (
        "EXTNAME",
        "EXTVER",
        "XTENSION",
        "PCOUNT",
        "GCOUNT",
        "NEXTEND",
        "CHECKSUM",
        "DATASUM",
        "BSCALE",
        "BZERO",
        "BLANK",
        "ATODGAIN",
        "DATAMIN",
        "DATAMAX",
        "FILENAME",
    ):
        header.remove(key, ignore_missing=True, remove_all=True)
    header["EXPTIME"] = t
    header["GAIN"] = (gain, "Effective electrons per output count")
    header["NCOMBINE"] = 1
    header["MAGZPT"] = (float(zp), "GALFIT J, AB magnitude for unit count rate")
    header["MAGSYS"] = "AB"
    header.add_history(f"prepareHST {image.name} input={unit} multiplier={scale}")
    header.add_history(
        f"Sigma mode={sigma} sky_rms={sky_rms} WHT={wht or 'internal/none'}"
    )
    paths = {k: Path(f"{prefix}_{k}.fits") for k in arrays}
    sources = {p.resolve() for p in (image, Path(wht) if wht else image)}
    for path in paths.values():
        if path.resolve() in sources or path.is_symlink():
            raise ValueError(f"Unsafe output path {path}")
        if path.exists() and not overwrite:
            raise FileExistsError(path)
    for key, (array, bunit) in arrays.items():
        h = header.copy()
        h["BUNIT"] = bunit
        h["FILENAME"] = paths[key].name
        h["GFTYPE"] = key
        fits.writeto(paths[key], array, h, overwrite=overwrite, checksum=True)
    return float(zp), paths


def main(argv=None):
    """Print the relevant GALFIT feedme settings."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("image")
    parser.add_argument("-o", "--prefix", help="Output path without suffix")
    parser.add_argument("--wht", help="Aligned external weight image")
    parser.add_argument("--units", help="Override BUNIT, e.g. ELECTRONS/S or DN/S")
    parser.add_argument("--gain", type=float, help="Electrons per native count or DN")
    parser.add_argument(
        "--sigma",
        choices=["none", "total-ivar", "sky-ivar", "exp"],
        default="none",
        help="IVAR in inverse input units squared. "
        "sky-ivar assumes uniform depth. exp requires seconds. "
        "Both approximations require sky-subtracted science.",
    )
    parser.add_argument(
        "--sky-rms", type=float, help="Full-depth blank sky RMS in input units"
    )
    parser.add_argument("--overwrite", action="store_true")
    try:
        zp, paths = prepareHST(**vars(parser.parse_args(argv)))
    except (ValueError, OSError, KeyError) as error:
        parser.error(str(error))
    print(
        f"A) {paths['galaxy']}\nC) {paths.get('sigma', 'none')}\n"
        f"F) {paths['mask']}\nJ) {zp:.8f}"
    )


if __name__ == "__main__":
    main()
