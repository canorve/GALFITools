"""Edit metadata in a FITS header."""

from __future__ import annotations

import math
import re
from collections.abc import Mapping
from os import PathLike
from pathlib import Path

from astropy.io import fits


_RESERVED_KEYWORD = re.compile(
    r"SIMPLE|XTENSION|BITPIX|NAXIS[0-9]*|EXTEND|PCOUNT|GCOUNT|GROUPS|"
    r"TFIELDS|THEAP|T(FORM|BCOL|DIM)[0-9]+|END|CONTINUE|CHECKSUM|DATASUM"
)


def editHeader(
    image: str | PathLike[str],
    updates: Mapping[str, str | bool | int | float],
    hdu: int = 0,
) -> None:
    """Add or update FITS keywords in one HDU in place.

    Parameters
    ----------
    image : str or path-like
        Path to the FITS file.
    updates : mapping
        FITS keyword names and values. Existing keyword comments are preserved.
    hdu : int, optional
        Zero-based HDU index. The default is 0, the primary HDU.

    Raises
    ------
    ValueError
        If the HDU index is negative, a keyword is reserved, or a GALFIT
        keyword has an invalid value.
    IndexError
        If the specified HDU does not exist.
    """
    if hdu < 0:
        raise ValueError("The HDU index must be nonnegative.")

    # Astropy's update-mode context manager flushes even when validation fails.
    with Path(image).resolve().open("r+b") as file:
        hdus = fits.open(file, mode="update", do_not_scale_image_data=True)
        try:
            header = hdus[hdu].header
        except IndexError as error:
            raise IndexError(f"HDU {hdu} is out of range.") from error

        edited = fits.Header(header.cards, copy=True)
        for keyword, value in updates.items():
            name = keyword.strip().upper().removeprefix("HIERARCH ")
            if not name or _RESERVED_KEYWORD.fullmatch(name):
                raise ValueError(f"Cannot edit reserved or empty keyword {keyword!r}.")
            if name in {"GAIN", "EXPTIME"} and not (
                type(value) in (int, float) and value > 0 and math.isfinite(value)
            ):
                raise ValueError(f"{name} must be a finite positive number.")
            if name == "NCOMBINE" and not (type(value) is int and value > 0):
                raise ValueError("NCOMBINE must be a positive integer.")
            edited[keyword] = value
        edited.tostring()

        for keyword, value in updates.items():
            header[keyword] = value
        hdus.close()
