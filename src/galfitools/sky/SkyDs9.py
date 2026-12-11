"""Sky statistics for DS9 regions in image pixel coordinates."""

import warnings
from typing import NamedTuple

import numpy as np
from astropy.io import fits
from galfitools.galin.std import GetSize, Ds9ell2Kronell
from matplotlib.path import Path


class SkyResult(NamedTuple):
    mean: float
    pixel_std: float
    mu: float
    mu_err: float
    region_std: float
    sem: float
    region_means: tuple


def _indices(line, shape):
    """Return flat pixel indices using one-based DS9 pixel centers."""
    name, raw = line.rstrip(")").split("(", 1)
    values = np.array([float(v) for v in raw.split(",")])
    if name == "polygon":
        vertices = values.reshape(-1, 2) - 1
        left, bottom = vertices.min(axis=0)
        right, top = vertices.max(axis=0)
    elif name in ("box", "ellipse"):
        if len(values) == 4:
            values = np.append(values, 0)
        x, y, a, b, angle = values
        x -= 1
        y -= 1
        if min(a, b) <= 0:
            raise ValueError("Region dimensions must be positive")
        radius = np.hypot(a, b)
        left, right = x - radius, x + radius
        bottom, top = y - radius, y + radius
    else:
        raise ValueError(f"Unsupported DS9 shape: {name}")
    rows, cols = shape
    yy, xx = np.mgrid[
        max(0, int(bottom)) : max(0, min(rows, int(top) + 1)),
        max(0, int(left)) : max(0, min(cols, int(right) + 1)),
    ]
    if name == "polygon":
        inside = (
            Path(vertices)
            .contains_points(np.column_stack((xx.ravel(), yy.ravel())))
            .reshape(xx.shape)
        )
    else:
        c, s = np.cos(np.deg2rad(angle)), np.sin(np.deg2rad(angle))
        u = (xx - x) * c + (yy - y) * s
        v = (yy - y) * c - (xx - x) * s
        if name == "box":
            inside = (u >= -a / 2) & (u < a / 2) & (v >= -b / 2) & (v < b / 2)
        else:
            inside = (u / a) ** 2 + (v / b) ** 2 <= 1
    return yy[inside] * cols + xx[inside]


def SkyDs9(
    ImageFile,
    RegFile,
    maskfile,
    outliers=False,
    mgzpt=25,
    scale=1,
    *,
    details=False,
    normalized=False,
):
    """Estimate a constant sky from independent DS9 regions.

    Parameters
    ----------
    ImageFile, RegFile, maskfile : path-like
        Primary FITS image, DS9 pixel regions and optional nonzero exclusion mask.
        Physical coordinates must coincide with image coordinates.
    outliers : bool
        Trim 20 percent from each tail within each region.
    mgzpt, scale : float
        Zero point for counts per second or calibrated flux, and arcsec/pixel.
    details, normalized : bool
        Return full statistics and ignore EXPTIME, respectively.

    Returns
    -------
    tuple or SkyResult
        Equal-weight mean of regional means, pooled pixel standard deviation,
        surface brightness and its linearized standard error. With details,
        also return sample scatter of regional means, SEM and regional means.
        SEM assumes independent, comparable regions. Overlap invalidates it.
    """
    with fits.open(ImageFile) as hdus:
        image = hdus[0].data.astype(float)
        header = hdus[0].header
    exposure = 1.0 if normalized else float(header.get("EXPTIME", 1))
    if not (
        np.isfinite(exposure) and exposure > 0 and np.isfinite(scale) and scale > 0
    ):
        raise ValueError("Exposure and pixel scale must be positive and finite")
    if maskfile and str(maskfile).lower() != "none":
        mask = fits.getdata(maskfile)
        if mask.shape != image.shape:
            raise ValueError("Mask and image dimensions differ")
        image[mask != 0] = np.nan

    samples = []
    used = np.zeros(image.size, dtype=bool)
    overlap = False
    with open(RegFile) as regions:
        for raw in regions:
            for line in raw.split("#")[0].strip().split(";"):
                line = line.strip()
                if not line or line.startswith("global") or line == "image":
                    continue
                if line == "physical":
                    if any(
                        header.get(k, default) != default
                        for k, default in [
                            ("LTM1_1", 1),
                            ("LTM2_2", 1),
                            ("LTV1", 0),
                            ("LTV2", 0),
                            ("LTM1_2", 0),
                            ("LTM2_1", 0),
                        ]
                    ):
                        raise ValueError("Save DS9 regions in image coordinates")
                    continue
                ids = _indices(line, image.shape)
                ids = ids[np.isfinite(image.flat[ids])]
                if not ids.size:
                    warnings.warn("Skipping empty DS9 region")
                    continue
                overlap |= bool(used[ids].any())
                used[ids] = True
                values = image.flat[ids]
                if outliers:
                    cut = round(0.2 * values.size)
                    values = np.sort(values)[cut : values.size - cut]
                samples.append(values)
    if not samples:
        raise ValueError("No valid sky pixels")
    means = tuple(float(np.mean(v)) for v in samples)
    mean = np.mean(means)
    std = np.std(np.concatenate(samples))
    scatter = np.std(means, ddof=1) if len(means) > 1 else np.nan
    sem = scatter / np.sqrt(len(means))
    if overlap:
        warnings.warn("Overlapping regions: SEM unavailable")
        sem = np.nan
    mu = err = np.nan
    if mean > 0:
        mu = mgzpt - 2.5 * np.log10(mean / (exposure * scale**2))
        err = (2.5 / np.log(10)) * sem / mean
    result = SkyResult(mean, std, mu, err, scatter, sem, means)
    return result if details else result[:4]


def SkyEllip(Image, xpos, ypos, rx, ry, angle, ncol, nrow):
    """Obtains the flux from  an ellipse region in an image"""

    xx, yy, Rkron, theta, e = Ds9ell2Kronell(xpos, ypos, rx, ry, angle)
    xmin, xmax, ymin, ymax = GetSize(xx, yy, Rkron, theta, e, ncol, nrow)
    flatimg = SkyKron(Image, xx, yy, Rkron, theta, e, xmin, xmax, ymin, ymax)

    return flatimg


def SkyPolygon(Image, tupVerts, ncol, nrow):
    """obtains the flux from a polygon region in an image"""

    x, y = np.meshgrid(
        np.arange(ncol), np.arange(nrow)
    )  # make a canvas with coordinates
    x, y = x.flatten(), y.flatten()
    points = np.vstack((x, y)).T
    p = Path(tupVerts)  # make a polygon

    grid = p.contains_points(points)
    mask = grid.reshape(nrow, ncol)  # now you have a mask with points inside a polygon

    # flux = Image[mask].sum()

    flatimg = Image[mask].flatten()

    return flatimg


def SkyBox(Image, xpos, ypos, rx, ry, angle, ncol, nrow):
    """Obtains the flux from a box region in an image"""

    anglerad = angle * np.pi / 180
    beta = np.pi / 2 - anglerad

    lx = (rx / 2) * np.cos(anglerad) - (ry / 2) * np.cos(beta)
    lx2 = (rx / 2) * np.cos(anglerad) + (ry / 2) * np.cos(beta)
    ly = (rx / 2) * np.sin(anglerad) + (ry / 2) * np.sin(beta)
    ly2 = (rx / 2) * np.sin(anglerad) - (ry / 2) * np.sin(beta)

    v1x = round(xpos - lx)
    v1y = round(ypos - ly)

    v2x = round(xpos - lx2)
    v2y = round(ypos - ly2)

    v3x = round(xpos + lx)
    v3y = round(ypos + ly)

    v4x = round(xpos + lx2)
    v4y = round(ypos + ly2)

    Verts = [(v1x, v1y), (v2x, v2y), (v3x, v3y), (v4x, v4y)]

    x, y = np.meshgrid(
        np.arange(ncol), np.arange(nrow)
    )  # make a canvas with coordinates
    x, y = x.flatten(), y.flatten()
    points = np.vstack((x, y)).T

    p = Path(Verts)  # make a polygon

    grid = p.contains_points(points)

    mask = grid.reshape(nrow, ncol)  # now you have a mask with points inside a polygon

    flatimg = Image[mask].flatten()

    return flatimg


def SkyKron(imagemat, x, y, R, theta, ell, xmin, xmax, ymin, ymax):
    """Obtains the flux from a Kron ellipse within
    a box defined by: xmin, xmax, ymin, ymax

    function called by SkyEllip

    """

    xmin = int(xmin)
    xmax = int(xmax)
    ymin = int(ymin)
    ymax = int(ymax)

    q = 1 - ell
    bim = q * R

    theta = theta * np.pi / 180  # Rads!!!

    ypos, xpos = np.mgrid[ymin - 1 : ymax + 1, xmin - 1 : xmax + 1]

    dx = xpos - x
    dy = ypos - y

    landa = np.arctan2(dy, dx)

    mask = landa < 0
    if mask.any():  # pragma: no cover
        landa[mask] = landa[mask] + 2 * np.pi

    landa = landa - theta

    angle = np.arctan2(np.sin(landa) / bim, np.cos(landa) / R)

    xell = x + R * np.cos(angle) * np.cos(theta) - bim * np.sin(angle) * np.sin(theta)
    yell = y + R * np.cos(angle) * np.sin(theta) + bim * np.sin(angle) * np.cos(theta)

    dell = np.sqrt((xell - x) ** 2 + (yell - y) ** 2)
    dist = np.sqrt(dx**2 + dy**2)

    mask = dist <= dell

    flatimg = imagemat[ypos[mask], xpos[mask]].flatten()

    return flatimg


#############################################################################
#    End of program  ###################################
#     ______________________________________________________________________
#    /___/___/___/___/___/___/___/___/___/___/___/___/___/___/___/___/___/_/|
#   |___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|__/|
#   |_|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|/|
#   |___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|__/|
#   |_|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|/|
#   |___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|__/|
#   |_|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|___|/
##############################################################################
