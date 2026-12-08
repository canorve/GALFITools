import argparse
from collections import Counter
import numpy as np
from astropy.io.fits.verify import VerifyError

from galfitools.galin.checkGalFile import checkFile
from galfitools.galin.editHeader import editHeader
from galfitools.galin.getBoxSizeDs9 import getBoxSizeDs9
from galfitools.galin.getSersic import getSersic
from galfitools.galin.getStar import getStar
from galfitools.galin.getGalaxy import getGalaxy
from galfitools.galin.imarith import imarith
from galfitools.galin.MakePSF import makePSF
from galfitools.galin.MaskDs9 import maskDs9
from galfitools.galin.MaskSky import maskSky
from galfitools.galin.xy2fits import xy2fits
from galfitools.shell.prt import printWelcome
from galfitools.galin.sersic2ferrer import Sersic2Ferrer
from galfitools.galin.exp2edge import Exp2Edge
from galfitools.galin.tosersic import toSersic


def mainGetStar(argv=None) -> int:
    printWelcome()
    parser = argparse.ArgumentParser(
        description="gets an image slice centered on the object peak"
    )
    parser.add_argument("image", help="the image file to obtain the slice")
    parser.add_argument(
        "Ds9regFile", help="the DS9 ellipse region file containing the star"
    )
    parser.add_argument("size", type=int, help="the size of the new image in pixels")
    parser.add_argument(
        "-c",
        "--center",
        action="store_true",
        help="use the center in DS9 region; else find x,y peak within DS9 ellipse",
    )
    parser.add_argument(
        "-s", "--sky", type=float, help="the sky background to be removed"
    )
    parser.add_argument(
        "-o", "--out", type=str, help="the image output.", default="star.fits"
    )
    parser.add_argument("-sig", "--sigma", type=str, help="introduce the sigma image")
    parser.add_argument(
        "-so",
        "--sigout",
        type=str,
        help="the sigma image output.",
        default="sigma.fits",
    )
    args = parser.parse_args(argv)

    getStar(
        args.image,
        args.Ds9regFile,
        args.size,
        args.center,
        args.sky,
        args.out,
        args.sigma,
        args.sigout,
    )
    print(f"Done. Object fits file: {args.out} created ")
    if args.sigma:  # pragma: no cover
        print(f"Done. sigma fits file: {args.sigout} created ")
    return 0


def mainGetGalaxy(argv=None) -> int:
    printWelcome()
    parser = argparse.ArgumentParser(
        description="gets an image slice centered on the object peak"
    )
    parser.add_argument("image", help="the image file to obtain the slice")
    parser.add_argument(
        "Ds9regFile", help="the DS9 ellipse region file containing the galaxy"
    )
    parser.add_argument(
        "-s",
        "--sky",
        default=0,
        type=float,
        help="the sky background to be removed. Default=0",
    )
    parser.add_argument(
        "-o", "--out", type=str, help="the image output.", default="galaxy.fits"
    )
    parser.add_argument("-sig", "--sigma", type=str, help="introduce the sigma image")
    parser.add_argument(
        "-so",
        "--sigout",
        type=str,
        help="the sigma image output.",
        default="sigma.fits",
    )

    parser.add_argument(
        "-sc",
        "--scale",
        default=6,
        type=float,
        help="factor to multiply galaxy size to enlarge image size. Default=6",
    )

    parser.add_argument(
        "-rg",
        "--regFile",
        type=str,
        help="New Ds9 Region file for the new image",
        default="ellipse_imout.reg",
    )
    parser.add_argument(
        "-i",
        "--idx",
        type=str,
        help="New obj id  for the new Ds9 Region file",
        default=1,
    )

    args = parser.parse_args(argv)

    (x_small, y_small, xcor, ycor) = getGalaxy(
        args.image,
        args.Ds9regFile,
        args.sky,
        args.out,
        args.sigma,
        args.sigout,
        args.scale,
        args.regFile,
        args.idx,
    )

    print("new (x,y) galaxy coordinates:")
    print(f"({x_small:.2f}, {y_small:.2f})")

    print(f"Done. Object fits file: {args.out} created ")
    if args.sigma:  # pragma: no cover
        print(f"Done. sigma fits file: {args.sigout} created ")
    return 0


def mainMaskDs9(argv=None) -> int:
    printWelcome()
    parser = argparse.ArgumentParser(
        description="creates/modifies a mask image for GALFIT using DS9 regions"
    )
    parser.add_argument("MaskFile", help="Mask image file to modify or create")
    parser.add_argument("RegFile", help="DS9 region file")
    parser.add_argument(
        "-f", "--fill", type=int, default=0, help="value to fill DS9 regions (0=remove)"
    )
    parser.add_argument("-i", "--image", type=str, help="image to obtain the size")
    parser.add_argument(
        "-b",
        "--border",
        action="store_true",
        help="mask borders when their value is zero",
    )
    parser.add_argument(
        "-bv",
        "--borValue",
        type=float,
        default=0,
        help="border value if different from zero",
    )
    parser.add_argument("-sm", "--skymean", type=float, help="sky mean for sky patch")
    parser.add_argument(
        "-sd", "--skystd", type=float, default=1, help="sky std for sky patch"
    )
    parser.add_argument(
        "-p",
        "--pixval",
        type=int,
        help="mask only the pixels with this value",
    )
    parser.add_argument(
        "-inv",
        "--invert",
        action="store_true",
        help="Invert the mask (i.e. it changes the values outside the DS9 region)",
    )

    args = parser.parse_args(argv)

    maskDs9(
        args.MaskFile,
        args.RegFile,
        args.fill,
        image=args.image,
        bor_flag=args.border,
        borValue=args.borValue,
        pixval=args.pixval,
        skymean=args.skymean,
        skystd=args.skystd,
        invert=args.invert,
    )
    print(f"Done. Mask {args.MaskFile} created (or modified)")
    return 0


def mainMaskSky(argv=None) -> int:
    printWelcome()
    parser = argparse.ArgumentParser(
        description="creates a mask using image and sky mean/sigma. It assumes the sky is plane along image"
    )
    parser.add_argument("ImageFile", help="original data image")
    parser.add_argument(
        "-o",
        "--output",
        type=str,
        default="mask.fits",
        help="output of the new Mask file",
    )

    parser.add_argument(
        "-sm", "--skymean", type=float, default=0, help="sky background mean"
    )
    parser.add_argument(
        "-ss", "--skysigma", type=float, default=0, help="sky background sigma"
    )
    parser.add_argument(
        "-ns",
        "--numbersig",
        type=float,
        default=1,
        help="multiplier for sigma to remove sky background",
    )
    parser.add_argument(
        "-r", "--region", type=str, help="DS9 regions file to remove from mask"
    )
    parser.add_argument(
        "-i", "--include", type=str, help="DS9 regions file to include into mask"
    )
    parser.add_argument(
        "-b",
        "--border",
        action="store_true",
        help="mask borders when their value is zero",
    )
    parser.add_argument(
        "-bv",
        "--borValue",
        type=float,
        default=0,
        help="border value if different from zero",
    )
    args = parser.parse_args(argv)

    maskSky(
        args.ImageFile,
        args.skymean,
        args.skysigma,
        args.numbersig,
        args.output,
        args.border,
        args.borValue,
    )
    if args.region:  # pragma: no cover
        maskDs9(
            args.output, args.region, 0, None, False, 0
        )  # remove ds9 region if provided
    if args.include:  # pragma: no cover
        maskDs9(
            args.output, args.include, 10, None, False, 0
        )  # remove ds9 region if provided

    print(f"Done. Mask file {args.output} created")
    return 0


def mainxy2fits(argv=None) -> int:
    printWelcome()
    parser = argparse.ArgumentParser(
        description="convert ASCII x,y positions to FITS mask"
    )
    parser.add_argument("ImageFile", help="The Image file")
    parser.add_argument("AsciiMask", help="The ASCII file with the x,y positions")
    parser.add_argument(
        "-c", "--val", type=int, default=1, help="value for masked pixels (counts)"
    )
    args = parser.parse_args(argv)

    xy2fits().MakeFits(args.ImageFile, args.AsciiMask, args.val)
    print("Ascii -> Fits done ")
    return 0


def maincheckFile(argv=None) -> int:
    printWelcome()
    parser = argparse.ArgumentParser(
        description="check parameters and file names inside a GALFIT input file"
    )
    parser.add_argument("GalfitFile", help="GALFIT input file")
    parser.add_argument(
        "-d",
        "--dis",
        type=int,
        default=10,
        help="maximum distance in pixels among components (Default=10)",
    )
    args = parser.parse_args(argv)

    headinfo, galax, mag, freepar = checkFile(args.GalfitFile, args.dis)

    testflag = False
    if not (headinfo.inputimageflag):  # pragma: no cover
        print(f"File {headinfo.inputimage} not found ")
        testflag = True
    if not (headinfo.sigimageflag):  # pragma: no cover
        print(f"File {headinfo.sigimage} not found ")
        print("GALFIT will create a sigma file ")
    if not (headinfo.psfimageflag):  # pragma: no cover
        print(f"File {headinfo.psfimage} not found ")
        testflag = True
    if headinfo.psfimageflag:  # pragma: no cover
        if not (headinfo.convxflag):  # pragma: no cover
            print("Warning: x-size of convolution is smaller than psf image x-axis")
            testflag = True
        if not (headinfo.convyflag):  # pragma: no cover
            print("Warning: y-size of convolution is smaller than psf image y-axis")
            testflag = True
    if not (headinfo.maskimageflag):  # pragma: no cover
        print(f"File {headinfo.maskimage} not found ")
        testflag = True
    if not (headinfo.constraintsflag):  # pragma: no cover
        print(f"File {headinfo.constraints} not found ")
        testflag = True
    if not (headinfo.xsizeflag):  # pragma: no cover
        print("format of size in x-axis not valid. xmax < xmin")
        testflag = True
    if not (headinfo.ysizeflag):  # pragma: no cover
        print("Format of size in y-axis not valid. ymax < ymin")
        testflag = True

    if not testflag:  # pragma: no cover
        print("No issues with the header information")
    else:
        print(
            "There are some issues with the header information. Check messages above."
        )

    print("Total number of model components: ", len(galax))
    print("Total number of galaxies: ", len(np.unique(galax)))
    print("Components per galaxy: ")

    cnt = Counter(galax)
    Flux = 10 ** ((25 - mag) / 2.5)
    for item in np.unique(galax):
        maskgal = galax == item
        totFlux = Flux[maskgal].sum()
        totmag = -2.5 * np.log10(totFlux) + 25
        print(
            f"galaxy {int(item)} has {cnt[item]} components and a total mag of: {totmag:.2f} "
        )

    print(f"Total number of free parameters: {freepar} ")
    return 0


def mainGetBoxSizeDs9(argv=None) -> int:
    printWelcome()
    parser = argparse.ArgumentParser(
        description="Compute Box size from a DS9 region file for GALFIT header"
    )
    parser.add_argument("RegFile", help="DS9 region file containing the box region")
    args = parser.parse_args(argv)

    xmin, xmax, ymin, ymax = getBoxSizeDs9(args.RegFile)
    print(f"xmin, xmax, ymin, ymax: {xmin} {xmax} {ymin} {ymax} ")
    return 0


def maingetSersic(argv=None) -> int:
    printWelcome()
    parser = argparse.ArgumentParser(
        description="prints the Sérsic function from a DS9 ellipse region"
    )
    parser.add_argument("Image", help="image FITS file")
    parser.add_argument("RegFile", help="DS9 ellipse region file")
    parser.add_argument(
        "-zp",
        "--zeropoint",
        type=float,
        default=22.5,
        help="photometric zero point. Default = 22.5",
    )
    parser.add_argument(
        "-sk", "--sky", type=float, default=0, help="sky background to subtract"
    )
    parser.add_argument(
        "-p", "--plate", type=float, default=0.262, help="plate scale. Default = .262"
    )
    parser.add_argument(
        "-bt",
        "--bulgetot",
        type=float,
        help="bulge-to-total ratio (prints two Sérsics: bulge and disk)",
    )
    parser.add_argument(
        "-c", "--center", action="store_true", help="take center from DS9 region file"
    )
    parser.add_argument(
        "-no",
        "--noprint",
        action="store_true",
        help="do not print Sérsic functions to stdout",
    )
    parser.add_argument("-m", "--mask", type=str, help="mask file")
    parser.add_argument(
        "-o", "--out", default="sersic.init", type=str, help="output GALFIT file"
    )
    parser.add_argument(
        "-b",
        "--bards9",
        type=str,
        help="DS9 ellipse region containing the bar (requires --bulgetot)",
    )
    parser.add_argument(
        "-g",
        "--galfit_out",
        type=str,
        help="name of the galfit output file (otherwise output will be name_fits_file-out.fits)",
    )

    parser.add_argument(
        "-f",
        "--freeser",
        action="store_true",
        help="keep Sersic index parameter of the bar (or the disk in case of bulge/disk) component as free",
    )

    parser.add_argument(
        "-cb",
        "--consbulge",
        action="store_true",
        help="add constraints to vary q between 0.6 to 1. Bar q from 0 to 0.6",
    )

    parser.add_argument(
        "-bbr",
        "--bulgebarat",
        type=float,
        default=1,
        help="bulge-to-bar flux ratio (divides magnitude between bulge and bar). Default=1",
    )

    parser.add_argument(
        "-n",
        "--nser",
        type=float,
        help=" Sersic index initial value. If None it will be estimated",
    )

    args = parser.parse_args(argv)

    getSersic(
        args.Image,
        args.RegFile,
        args.center,
        args.mask,
        args.zeropoint,
        args.sky,
        args.noprint,
        args.bulgetot,
        args.bards9,
        args.plate,
        args.out,
        args.galfit_out,
        args.freeser,
        args.consbulge,
        args.nser,
        args.bulgebarat,
    )
    return 0


def mainSersic2Ferrer(argv=None) -> int:
    printWelcome()
    parser = argparse.ArgumentParser(
        description="converts a Bar Sérsic function (2 component) to a Ferrer function"
    )
    parser.add_argument("galfile", help="GALFIT input file")
    parser.add_argument(
        "-a", "--alpha", action="store_true", help="keep Ferrer alpha parameter as free"
    )
    parser.add_argument(
        "-b", "--beta", action="store_true", help="keep Ferrer beta parameter as free"
    )
    parser.add_argument(
        "-o", "--out", default="ferrer.init", type=str, help="output GALFIT file"
    )

    args = parser.parse_args(argv)

    Sersic2Ferrer(
        args.galfile,
        args.alpha,
        args.beta,
        args.out,
    )

    return 0


def mainExp2Edge(argv=None) -> int:
    printWelcome()
    parser = argparse.ArgumentParser(
        description="converts an exponential disk model to a edgedisk function"
    )
    parser.add_argument("galfile", help="GALFIT input file")
    parser.add_argument(
        "-o", "--out", default="edge.init", type=str, help="output GALFIT file"
    )

    parser.add_argument(
        "-ne",
        "--numexp",
        type=int,
        default=2,
        help="component number of the exponential function in input file. Default=2",
    )

    args = parser.parse_args(argv)

    Exp2Edge(args.galfile, args.out, args.numexp)

    return 0


def mainToSersic(argv=None) -> int:
    printWelcome()
    parser = argparse.ArgumentParser(
        description="converts (gauss, de Vaucoulers, exponential) components to a Sersic component"
    )
    parser.add_argument("galfile", help="GALFIT input file")
    parser.add_argument(
        "-f", "--nfree", action="store_true", help="keep Sersic index parameter as free"
    )

    parser.add_argument(
        "-o", "--out", default="sersic.init", type=str, help="output GALFIT file"
    )

    args = parser.parse_args(argv)

    toSersic(args.galfile, args.out, args.nfree)

    return 0


def main_imarith(argv=None) -> int:
    printWelcome()
    parser = argparse.ArgumentParser(
        description="imarith: arithmetic operations on images"
    )
    parser.add_argument("ImageFile", help="the input image")
    parser.add_argument(
        "-o", "--output", type=str, default="output.fits", help="the output image"
    )
    parser.add_argument(
        "-i",
        "--image2",
        type=str,
        help=(
            "second input image; if provided, operations use ImageFile and image2; "
            "otherwise they use the given constants"
        ),
    )
    parser.add_argument("-a", "--add", type=float, help="add constant to image pixels")
    parser.add_argument("-d", "--div", type=float, help="divide all pixels by constant")
    parser.add_argument(
        "-m", "--mul", type=float, help="multiply all pixels by constant"
    )
    parser.add_argument(
        "-s", "--sub", type=float, help="subtract constant from all pixels"
    )
    args = parser.parse_args(argv)

    imarith(
        args.ImageFile, args.output, args.image2, args.add, args.mul, args.div, args.sub
    )
    print("done")
    return 0


def _parse_header_assignment(assignment):
    """Read a KEY=VALUE argument as a string, boolean, integer, or float."""
    keyword, separator, value = assignment.partition("=")
    keyword = keyword.strip()
    if not separator or not keyword:
        raise argparse.ArgumentTypeError("expected KEY=VALUE")

    if len(value) >= 2 and value[0] in ("'", '"') and value[-1] == value[0]:
        return keyword, value[1:-1]
    if value.upper() in {"T", "TRUE", "F", "FALSE"}:
        return keyword, value.upper() in {"T", "TRUE"}
    try:
        return keyword, int(value)
    except ValueError:
        pass
    try:
        return keyword, float(value)
    except ValueError:
        return keyword, value


def mainEditHeader(argv=None) -> int:
    """Run the editHeader command."""
    parser = argparse.ArgumentParser(description="Edit FITS header keywords in place.")
    parser.add_argument("image", help="FITS file to update")
    parser.add_argument("--gain", type=float, help="detector gain in electrons per ADU")
    parser.add_argument("--exptime", type=float, help="exposure time in seconds")
    parser.add_argument("--ncombine", type=int, help="number of images averaged")
    parser.add_argument(
        "--set",
        dest="assignments",
        action="append",
        type=_parse_header_assignment,
        default=[],
        metavar="KEY=VALUE",
        help="set a FITS keyword by name (repeatable)",
    )
    parser.add_argument(
        "--hdu", type=int, default=0, help="zero-based HDU index (default: 0)"
    )
    args = parser.parse_args(argv)

    updates = {
        keyword: value
        for keyword, value in (
            ("GAIN", args.gain),
            ("EXPTIME", args.exptime),
            ("NCOMBINE", args.ncombine),
        )
        if value is not None
    }
    updates.update(args.assignments)
    if not updates:
        parser.error("provide at least one of --gain, --exptime, --ncombine, or --set")
    try:
        editHeader(args.image, updates, args.hdu)
    except (OSError, ValueError, OverflowError, IndexError, VerifyError) as error:
        parser.error(str(error))

    print(f"Updated {args.image} (HDU {args.hdu}).")
    return 0


def mainMakePSF(argv=None) -> int:
    printWelcome()
    parser = argparse.ArgumentParser(
        description="Makes a PSF model of a star using MGE"
    )
    parser.add_argument("image", help="image containing the star to be modeled")
    parser.add_argument(
        "Ds9regFile", help="DS9 ellipse region file containing the star"
    )
    parser.add_argument(
        "-c",
        "--center",
        action="store_true",
        help="use DS9 center; else find (x,y) peak within DS9 ellipse",
    )
    parser.add_argument(
        "-is",
        "--imsize",
        type=int,
        default=100,
        help="image size of PSF output. Default =100",
    )
    parser.add_argument(
        "-s",
        "--sky",
        type=float,
        default=0,
        help="value of the sky background. Default = 0",
    )
    parser.add_argument(
        "-o", "--out", type=str, default="psf.fits", help="PSF model image"
    )
    parser.add_argument("-sig", "--sigma", type=str, help="sigma image")
    parser.add_argument(
        "-t", "--twist", action="store_true", help="use twist option for MGE"
    )
    parser.add_argument(
        "-ng", "--numgauss", type=int, help="number of Gaussians used for GALFIT"
    )

    parser.add_argument(
        "-fr",
        "--fracrad",
        type=float,
        default=0.95,
        help="fraction of light radius to keep light in psf_star.fits Default = 0.95",
    )

    args = parser.parse_args(argv)

    makePSF(
        args.image,
        args.Ds9regFile,
        args.center,
        args.out,
        args.sigma,
        args.imsize,
        args.sky,
        args.twist,
        args.numgauss,
        args.fracrad,
    )
    return 0
