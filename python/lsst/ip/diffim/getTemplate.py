# This file is part of ip_diffim.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
import collections
import dataclasses
import functools

import astropy.units
from astropy.stats import gaussian_sigma_to_fwhm
import numpy as np

import lsst.afw.detection as afwDetection
import lsst.afw.image as afwImage
import lsst.geom as geom
import lsst.afw.geom as afwGeom
from lsst.afw.image import VisitInfo
import lsst.afw.table as afwTable
from lsst.afw.math._warper import computeWarpedBBox
import lsst.afw.math as afwMath
from lsst.daf.base import DateTime
import lsst.pex.config as pexConfig
import lsst.pex.exceptions
import lsst.pipe.base as pipeBase

from lsst.images import (
    Box,
    DifferenceImage,
    DifferenceImageTemplateInfo,
    DifferenceImageTemplateInput,
    GeneralFrame,
    NoOverlapError,
    Polygon,
    Transform,
    get_legacy_optional_mask_planes,
    get_legacy_template_mask_planes,
)
from lsst.obs.base import MakeRawVisitInfoViaObsInfo
from lsst.skymap import BaseSkyMap
from lsst.ip.diffim.dcrModel import calculateDcr, calculateDcrTransfer
from lsst.ip.diffim.utils import (
    checkTemplateIsSufficient,
    evaluateMeanPsfFwhm,
    getPsfFwhm,
    psfShapeDeviation,
    record_from_obs_info,
    sampleCoaddPsfMoments,
)
from lsst.meas.algorithms import (CoaddPsf, CoaddPsfConfig, ScaleVarianceTask, SourceDetectionTask,
                                  SubtractBackgroundTask)
from lsst.utils.timer import timeMethod

__all__ = [
    "GetTemplateTask",
    "GetTemplateConfig",
]

_PSF_STAMP_SIGMAS = 5
"""Width, in N sigma, of the Gaussian approximation to the CoaddPsf."""

_UNKNOWN_INSTRUMENT = "UNKNOWN"
"""Instrument recorded for a coadd or template made from observations of an
unknown instrument.
"""

_FOOTPRINT_MARGIN = 32.0
"""Distance, in coadd pixels, by which the science image's footprint in a
coadd is grown before a coadd input is clipped to it.  It must exceed twice
the distance by which a distorted science image edge departs from a straight
line between its corners, and limits how far outside the science image its
WCS is evaluated.
"""


def _pixelTransform(fromWcs, toWcs):
    """Return a chainable transformation between two pixel frames.

    Parameters
    ----------
    fromWcs, toWcs : `lsst.afw.geom.SkyWcs`
        WCSs of the input and output pixels.

    Returns
    -------
    transform : `lsst.images.Transform`
        Transform from ``fromWcs`` pixels to ``toWcs`` pixels.
    """
    return Transform.from_legacy(afwGeom.makeWcsPairTransform(fromWcs, toWcs),
                                 GeneralFrame(unit=astropy.units.pix),
                                 GeneralFrame(unit=astropy.units.pix)
                                 )


def _getImageOverlap(record, coaddWcs, scienceFootprint, coaddToScienceTransform, scienceBox, border):
    """Return the region enclosing the overlap of the science image and one
    input image of the coadd.

    Note that there are three different WCS's involved here: the WCS of the
    original image that was warped to contribute to the coadd, the coadd WCS,
    and the current science image WCS that we are building a template for.

    Parameters
    ----------
    record : `lsst.afw.table.ExposureRecord`
        Input record of a coadd, with the input's WCS, bounding box and
        optional valid polygon.
    coaddWcs : `lsst.afw.geom.SkyWcs`
        WCS of the coadd.
    scienceFootprint : `lsst.images.Region`
        ``scienceBox`` in coadd pixels, grown by ``_FOOTPRINT_MARGIN``.
    coaddToScienceTransform : `lsst.images.Transform`
        Transform from coadd pixels to science image pixels.
    scienceBox : `lsst.images.Box`
        Bounding box of the science image.
    border : `float`
        Width, in input pixels, of the border of the input that warping left
        out of the coadd.

    Returns
    -------
    footprint : `lsst.images.Polygon` or `None`
        The part of ``scienceBox`` the input's warp covers, in science image
        pixels, or `None` if it covers none of it.
    """
    inputBox = geom.Box2D(record.getBBox())
    inputBox.grow(-border)
    inputBounds = Polygon.from_legacy(afwGeom.Polygon(inputBox))
    polygon = record.getValidPolygon()
    inputToCoadd = _pixelTransform(record.getWcs(), coaddWcs)
    try:
        if polygon is not None:
            inputBounds = inputBounds.intersection(Polygon.from_legacy(polygon))
        # Only vertices are transformed, so the edges of the input stay
        # straight.
        footprint = (
            inputBounds.transform(inputToCoadd)
            .intersection(scienceFootprint)
            .transform(coaddToScienceTransform)
        )
        # The convex hull keeps the footprint in one piece when it is clipped.
        footprint = footprint.convex_hull().intersection(scienceBox)
    except NoOverlapError:
        return None
    return Polygon.from_box(footprint) if isinstance(footprint, Box) else footprint


def _warpBorder(kernelName):
    """Return the width of the border of an image that warping leaves out.

    A warped pixel is computed only where the whole kernel lies on the image.

    Parameters
    ----------
    kernelName : `str`
        Name of the warping kernel, as `lsst.afw.math.Warper` takes it.

    Returns
    -------
    border : `float`
        Width of the border on each side, in pixels from the edge of the
        image's bounding box; 2.5 for ``lanczos3``.
    """
    kernel = afwMath.WarpingControl(kernelName).getWarpingKernel()
    return kernel.getCtr().getX() + 0.5


@functools.cache
def _warpKernelSumSq(kernelName, nPhase=100):
    """Compute the phase-averaged sum of squared values of a warping kernel.

    Warping with a kernel normalized to unit sum multiplies the variance by
    this sum, which is less than one. The power the warp took off the
    diagonal became covariance between neighboring pixels, which a variance
    plane cannot represent, so dividing by it restores the noise power: the
    variance of a flux measured over a region and not a single pixel.

    Parameters
    ----------
    kernelName : `str`
        Name of the warping kernel, as `lsst.afw.math.Warper` takes it.
    nPhase : `int`, optional
        Number of sub-pixel phases to average over.

    Returns
    -------
    sumSq : `float`
        Sum of the squared 2-D kernel values, averaged over sub-pixel
        phase. Converges with large ``nPhase`` to 0.798 for ``lanczos3``,
        4/9 for ``bilinear``, and 1 for no interpolation.

    Notes
    -----
    The kernels are separable and the phases of the two axes independent,
    so this is the square of the 1-D average. The warper normalizes the
    kernel to unit sum at each phase, which the analytic Lanczos integral
    does not include, so the average is computed from the kernel itself.
    """
    # Disable the cache since we are evaluating fewer phase points than the
    # default cache size.
    kernel = afwMath.Warper(kernelName, cacheSize=0).getWarpingKernel()
    image = afwImage.ImageD(kernel.getDimensions())
    total = 0.0
    for phase in (np.arange(nPhase) + 0.5)/nPhase:
        kernel.setKernelParameters((float(phase), 0.0))
        kernel.computeImage(image, doNormalize=True)
        total += float((image.array.sum(axis=0)**2).sum())
    return (total/nPhase)**2


class GetTemplateConnections(
    pipeBase.PipelineTaskConnections,
    dimensions=("instrument", "visit", "detector"),
    defaultTemplates={"coaddName": "goodSeeing", "warpTypeSuffix": "", "fakesType": ""},
):
    bbox = pipeBase.connectionTypes.Input(
        doc="Bounding box of exposure to determine the geometry of the output template.",
        name="{fakesType}calexp.bbox",
        storageClass="Box2I",
        dimensions=("instrument", "visit", "detector"),
        deprecated="Replaced by the `detector` connection. Will be removed after v31.",
    )
    detector = pipeBase.connectionTypes.Input(
        doc="Detector of the exposure that we will construct the template for."
        " Its bounding box sets the geometry of the output template.",
        name="{fakesType}calexp.detector",
        storageClass="Detector",
        dimensions=("instrument", "visit", "detector"),
    )
    obs_info = pipeBase.connectionTypes.Input(
        doc="Observation metadata of the exposure the template is built for."
        " Only read with output_image_type='future', which needs this to set"
        " the obs_info component of a lsst.images.VisitImage.",
        name="{fakesType}calexp.obs_info",
        storageClass="ObservationInfo",
        dimensions=("instrument", "visit", "detector"),
    )
    wcs = pipeBase.connectionTypes.Input(
        doc="WCS of the exposure that we will construct the template for.",
        name="{fakesType}calexp.wcs",
        storageClass="Wcs",
        dimensions=("instrument", "visit", "detector"),
    )
    skyMap = pipeBase.connectionTypes.Input(
        doc="Geometry of the tracts and patches that the coadds are defined on.",
        name=BaseSkyMap.SKYMAP_DATASET_TYPE_NAME,
        dimensions=("skymap",),
        storageClass="SkyMap",
    )
    coaddExposures = pipeBase.connectionTypes.Input(
        doc="Coadds that may overlap the desired region, as possible inputs to the template."
        " Will be restricted to those that directly overlap the projected bounding box.",
        dimensions=("tract", "patch", "skymap", "band"),
        storageClass="ExposureF",
        name="{fakesType}{coaddName}Coadd{warpTypeSuffix}",
        multiple=True,
        deferLoad=True,
        deferGraphConstraint=True,
    )
    visitInfo = pipeBase.connectionTypes.Input(
        doc="VisitInfo of the exposure that we will construct the template for."
        " Used to determine the observing conditions for DCR. With"
        " output_image_type='future', obs_info is used instead.",
        name="{fakesType}calexp.visitInfo",
        storageClass="VisitInfo",
        dimensions=("instrument", "visit", "detector"),
    )
    dcrCorrectionCatalogs = pipeBase.connectionTypes.Input(
        doc="Catalog of sub-band fluxes and footprints for moderately bright sources."
        " These have to be made from the same coadds as coaddExposures."
        " Patches that do not have one are used without a DCR correction.",
        storageClass="SourceCatalog",
        dimensions=("tract", "patch", "skymap", "band"),
        name="{fakesType}dcr_correction_catalog",
        multiple=True,
        deferLoad=True,
        deferGraphConstraint=True,
        minimum=0,
    )

    template = pipeBase.connectionTypes.Output(
        doc="Warped template, pixel matched to the bounding box and WCS.",
        dimensions=("instrument", "visit", "detector"),
        storageClass="ExposureF",
        name="{fakesType}{coaddName}Diff_templateExp{warpTypeSuffix}",
    )

    def __init__(self, *, config=None):
        super().__init__(config=config)
        # Kept only so that older config files still load.
        del self.bbox
        if config.requireCoaddAtGraphBuild:
            self.coaddExposures = dataclasses.replace(
                self.coaddExposures,
                deferGraphConstraint=False,
            )
        if config.output_image_type == "future":
            self.template = dataclasses.replace(self.template, storageClass="DifferenceImage")
        else:
            del self.obs_info

        if not config.useDcrCorrection:
            del self.dcrCorrectionCatalogs
        if not config.useDcrCorrection or config.output_image_type == "future":
            del self.visitInfo


class GetTemplateConfig(
    pipeBase.PipelineTaskConfig, pipelineConnections=GetTemplateConnections
):
    templateBorderSize = pexConfig.Field(
        dtype=int,
        default=20,
        doc="Number of pixels to grow the requested template image to account for warping",
    )
    warp = pexConfig.ConfigField(
        dtype=afwMath.Warper.ConfigClass,
        doc="warper configuration",
    )
    doCorrectVarianceWarpCorrelation = pexConfig.Field(
        dtype=bool,
        default=True,
        doc="Correct the template variance for the correlation that warping"
        " introduced between neighboring pixels? This covers both warps: the"
        " one that built the coadds, named by coaddWarpKernel, and the one"
        " this task performs, named by warp.warpingKernelName. It is a single"
        " scalar factor, fixed entirely by those two kernels and independent"
        " of the pixel scales involved.",
    )
    coaddWarpKernel = pexConfig.ChoiceField(
        dtype=str,
        default="lanczos3",
        allowed={
            "bilinear": "bilinear interpolation",
            "lanczos3": "Lanczos kernel of order 3",
            "lanczos4": "Lanczos kernel of order 4",
            "lanczos5": "Lanczos kernel of order 5",
        },
        doc="Warping kernel that was used to build the input coadds. This"
        " cannot be recovered from the coadds themselves. It is used to"
        " correct the variance if doCorrectVarianceWarpCorrelation is True,"
        " and to trim the coadd inputs bboxes to account for the size of the"
        " warping kernel.",
    )
    coaddPsf = pexConfig.ConfigField(
        doc="Configuration for CoaddPsf",
        dtype=CoaddPsfConfig,
    )
    fwhmExposureGrid = pexConfig.Field(
        doc="Grid size to compute the average PSF FWHM in an exposure (pixels)",
        dtype=int,
        default=10,
    )
    fwhmExposureBuffer = pexConfig.Field(
        doc="Fractional buffer margin to be left out of all sides of the image during construction"
            " of grid to compute average PSF FWHM in an exposure",
        dtype=float,
        default=0.05,
    )
    minTemplateFractionForExpectedSuccess = pexConfig.Field(
        doc="Raise NoWorkFound if the template PSF cannot be evaluated and less than this fraction"
            " of the template pixels have data. With more coverage, the PSF error is raised.",
        dtype=float,
        default=0.1,
    )
    varianceBackground = pexConfig.ConfigurableField(
        target=SubtractBackgroundTask,
        doc="Task to estimate the background variance.",
    )
    highVarianceThreshold = pexConfig.RangeField(
        dtype=float,
        default=4,
        min=1,
        doc="Set the HIGH_VARIANCE mask plane for regions with variance"
        " greater than the median by this factor.",
    )
    highVarianceMaskFraction = pexConfig.Field(
        dtype=float,
        default=0.1,
        doc="Minimum fraction of unmasked pixels needed to set the"
        " HIGH_VARIANCE mask plane.",
    )
    doScaleVariance = pexConfig.Field(
        dtype=bool,
        default=False,
        doc="Scale the variance of the template image to match its per-pixel"
        " scatter? Warping correlates the noise, so when combined with"
        " doCorrectVarianceWarpCorrelation this overcounts the correction.",
    )
    scaleVariance = pexConfig.ConfigurableField(
        target=ScaleVarianceTask,
        doc="Subtask to rescale the variance of the template to the statistically expected level."
    )
    requireCoaddAtGraphBuild = pexConfig.Field(
        dtype=bool,
        default=False,
        doc="If True, include the coadd dataset existence in the"
        " initial butler query during QuantumGraph generation.",
    )
    output_image_type = pexConfig.ChoiceField[str](
        "Which image type to use for the output template.",
        allowed={
            "legacy": "Write as a lsst.afw.image.ExposureF.",
            "future": "Write as a lsst.images.DifferenceImage.",
        },
        optional=False,
        default="legacy",
    )
    raiseOnUndefinedMaskMap = pexConfig.Field(
        dtype=bool,
        default=False,
        doc="Raise if the template has pixels set in a mask plane that"
        " `lsst.images` does not map? If False, log a warning and drop that"
        " plane from the output instead."
        " Only used with output_image_type='future'.",
    )
    doMaskPsfDiscontinuities = pexConfig.Field(
        dtype=bool,
        default=True,
        doc="Check the template PSF for discontinuities that the PSF-matching"
        " kernel can't fit, and mask DETECTED regions in those locations?"
        " These regions will have the mask REJECTED_TEMPLATE set, which will"
        " prevent sources landing in them from being used to compute the"
        " matching kernel and allows affected diaSources to be filtered."
        " A simplified form of source detection is run to set the mask plane.",
    )
    detection = pexConfig.ConfigurableField(
        target=SourceDetectionTask,
        doc="Detect sources on the template to set its DETECTED mask plane."
        " Only used if doMaskPsfDiscontinuities is set.",
    )
    psfDiscontinuityGridStep = pexConfig.RangeField(
        dtype=int,
        default=300,
        min=1,
        doc="Spacing in pixels to sample the template PSF, to build the"
        " spatial model.",
    )
    psfDiscontinuityPeakRadius = pexConfig.RangeField(
        dtype=float,
        default=2.0,
        min=0.0,
        inclusiveMin=False,
        doc="Radius around each detected peak of the template, in units of"
        " the template PSF FWHM, that has REJECTED_TEMPLATE set if the PSF at"
        " the peak can't be fit by the spatial model. Only the pixels of the"
        " peak's footprint are set.",
    )
    psfDiscontinuityPolyOrder = pexConfig.RangeField(
        dtype=int,
        default=1,
        min=0,
        doc="Total order of the 2D polynomial fit to each second moment of the"
        " template PSF across the template, excluding outliers. Should match"
        " the spatialKernelOrder of the downstream AL PSF matching task"
        " (1 by default), so that the fit follows the PSF variation that"
        " PSF matching can absorb.",
    )
    psfDiscontinuityMaxDeviation = pexConfig.RangeField(
        dtype=float,
        default=0.05,
        min=0.0,
        inclusiveMin=False,
        doc="Largest fractional difference in PSF width allowed between the"
        " template PSF at a detected peak and the spatial fit.",
    )
    useDcrCorrection = pexConfig.Field(
        dtype=bool,
        default=False,
        doc="Use the DCR catalog to correct the shape of included sources",
    )
    dcrModelScale = pexConfig.Field(
        dtype=float,
        default=1,
        doc="Fraction of the DCR correction to apply to each source. Zero leaves"
        " the coadd unchanged, and one applies the full correction.",
    )
    dcrScale = pexConfig.Field(
        dtype=float,
        default=1,
        doc="Fudge scaling factor of the shift",
    )
    dcrWavelengthShift = pexConfig.Field(
        dtype=float,
        default=0,
        doc="Fudge shift of the effective wavelength",
    )
    dcrWeightTolerance = pexConfig.Field(
        dtype=float,
        default=1e-3,
        doc="Maximum amount by which the sum of a source's subfilter weights may"
        " differ from one. The DCR correction conserves the flux of a source"
        " only if its weights sum to one, so sources that fail this check are"
        " left uncorrected.",
    )

    def setDefaults(self):
        # Use a smaller cache: per SeparableKernel.computeCache, this should
        # give a warping error of a fraction of a count (these must match).
        self.warp.cacheSize = 100000
        self.coaddPsf.cacheSize = self.warp.cacheSize
        # The WCS for LSST should be smoothly varying, so we can use a longer
        # interpolation length for WCS evaluations.
        self.warp.interpLength = 100
        self.warp.warpingKernelName = "lanczos3"
        self.coaddPsf.warpingKernelName = self.warp.warpingKernelName

        # Background subtraction of the variance plane
        self.varianceBackground.algorithm = "LINEAR"
        self.varianceBackground.binSize = 32
        self.varianceBackground.useApprox = False
        self.varianceBackground.statisticsProperty = "MEDIAN"
        self.varianceBackground.doFilterSuperPixels = True
        self.varianceBackground.ignoredPixelMask = ["BAD",
                                                    "EDGE",
                                                    "DETECTED",
                                                    "DETECTED_NEGATIVE",
                                                    "NO_DATA",
                                                    ]

        # Configure a simplified source detection task for the PSF
        # discontinuity check.
        self.detection.thresholdPolarity = "positive"
        self.detection.reEstimateBackground = False
        self.detection.doTempLocalBackground = False
        # Mask only a narrow region around significant sources.
        self.detection.thresholdValue = 10.0
        self.detection.nSigmaToGrow = 1.0


class GetTemplateTask(pipeBase.PipelineTask):
    ConfigClass = GetTemplateConfig
    _DefaultName = "getTemplate"

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        if self.config.doScaleVariance:
            self.makeSubtask("scaleVariance")
        self.warper = afwMath.Warper.fromConfig(self.config.warp)
        self.schema = afwTable.ExposureTable.makeMinimalSchema()
        self.schema.addField(
            "tract", type=np.int32, doc="Which tract this exposure came from."
        )
        self.schema.addField(
            "patch",
            type=np.int32,
            doc="Which patch in the tract this exposure came from.",
        )
        self.schema.addField(
            "weight",
            type=float,
            doc="Weight for each exposure, used to make the CoaddPsf; should always be 1.",
        )
        self.schema.addField(
            "instrument",
            type=str,
            size=64,
            doc="Instrument whose observations were coadded to make the template, or UNKNOWN.",
        )
        self.makeSubtask("varianceBackground")
        if self.config.doMaskPsfDiscontinuities:
            self.makeSubtask("detection")

    def runQuantum(self, butlerQC, inputRefs, outputRefs):
        inputs = butlerQC.get(inputRefs)
        detector = inputs.pop("detector")
        bbox = detector.getBBox()
        wcs = inputs.pop("wcs")
        obsInfo = inputs.pop("obs_info", None)
        coaddExposures = inputs.pop("coaddExposures")
        skymap = inputs.pop("skyMap")
        visitInfo = inputs.pop("visitInfo", None)
        dcrCorrectionCatalogs = inputs.pop("dcrCorrectionCatalogs", None)
        if self.config.useDcrCorrection and visitInfo is None:
            visitInfo = MakeRawVisitInfoViaObsInfo.observationInfo2visitInfo(obsInfo)

        # This should not happen with a properly configured execution context.
        assert not inputs, "runQuantum got more inputs than expected"

        results = self.getExposures(coaddExposures, bbox, skymap, wcs, dcrCorrectionCatalogs)
        physical_filter = butlerQC.quantum.dataId["physical_filter"]
        outputs = self.run(
            coaddExposureHandles=results.coaddExposures,
            bbox=bbox,
            wcs=wcs,
            dataIds=results.dataIds,
            physical_filter=physical_filter,
            visit=outputRefs.template.dataId["visit"],
            instrument=butlerQC.quantum.dataId["instrument"],
            visitInfo=visitInfo,
            dcrCorrectionHandles=results.dcrCorrectionCatalogs,
        )
        if self.config.output_image_type == "future":
            dataId = butlerQC.quantum.dataId
            exposureRecord = record_from_obs_info(obsInfo, dataId["instrument"], dataId["visit"],
                                                  dataId.universe)
            outputs.template = self.convert_outputs_to_future(outputs.template,
                                                              inputRefs.coaddExposures,
                                                              detector=detector,
                                                              exposureRecord=exposureRecord,
                                                              templateInputs=outputs.templateInputs)
        butlerQC.put(outputs, outputRefs)

    def convert_outputs_to_future(self, template, coadd_refs, detector, exposureRecord,
                                  templateInputs=None):
        """Convert a template image to DifferenceImage format.

        This replaces ``template`` with an `lsst.images.DifferenceImage`
        instance and records the coadds contributed to it, along with the
        instrument they were made from and their input image identifiers.
        The Gaussian PSF set by `run` is converted to an
        `lsst.images.psfs.GaussianPointSpreadFunction`.

        Parameters
        ----------
        template : `lsst.afw.image.Exposure`
            Template to convert. Its detector is replaced with ``detector``
            and its mask is modified in place.
        coadd_refs : `list` [`lsst.daf.butler.DatasetRef`]
            References to the coadds that may have gone into the template.
            May be a superset of the coadds that were used; supplies the
            dataset id and RUN collection recorded for each coadd that was.
        detector : `lsst.afw.cameraGeom.Detector`
            Detector of the science image that the template was built for.
        exposureRecord : `lsst.daf.butler.DimensionRecord`
            The ``exposure`` record of the observation the template was built
            for, which supplies the observation metadata recorded on the
            output.
        templateInputs : `dict` [`tuple` [`int`, `int`], \
                `list` [`lsst.images.DifferenceImageTemplateInput`]], optional
            Input image records of each coadd, keyed by tract and patch, as
            returned by `run`. Coadds not listed record no inputs.

        Returns
        -------
        convertedTemplate : `lsst.images.DifferenceImage`
            The converted image.

        Raises
        ------
        RuntimeError
            Raised if the template has pixels set in a mask plane that
            `lsst.images.get_legacy_template_mask_planes` does not map and
            ``config.raiseOnUndefinedMaskMap`` is True, or if ``coadd_refs``
            spans more than one skymap.
        """
        # The template PSF is a Gaussian, so rebuild the CoaddPsf from the
        # template inputs to record which coadds contributed.
        catalog = template.getInfo().getCoaddInputs().ccds
        coaddPsf = self._makePsf(template, catalog, template.getWcs())
        # `run` records the template's instrument on every input.
        instrument = catalog[0]["instrument"]
        template.setDetector(detector)
        skymaps = {ref.dataId["skymap"] for ref in coadd_refs}
        if len(skymaps) != 1:
            raise RuntimeError("Expected the template inputs to come from one skymap;"
                               f" got {sorted(skymaps)}.")
        butler_info = {(ref.dataId["tract"], ref.dataId["patch"]): (ref.id, ref.run)
                       for ref in coadd_refs}
        planeMap = get_legacy_template_mask_planes()
        if not self.config.raiseOnUndefinedMaskMap:
            self._clearUnmappedMaskPlanes(template.mask, planeMap)
        convertedTemplate = DifferenceImage.from_legacy(
            template,
            exposure_record=exposureRecord,
            unit=astropy.units.nJy,
            plane_map=planeMap,
        )
        del template
        convertedTemplate.templates = DifferenceImageTemplateInfo.from_legacy_psf(
            convertedTemplate.sky_projection.pixel_frame,
            coaddPsf,
            skymaps.pop(),
            butler_info,
            log=self.log,
            instrument=instrument,
        )
        if templateInputs:
            for info in convertedTemplate.templates:
                info.inputs = templateInputs.get((info.tract, info.patch), [])
        return convertedTemplate

    def _clearUnmappedMaskPlanes(self, mask, planeMap):
        """Clear the pixels of every mask plane that conversion would reject.

        Parameters
        ----------
        mask : `lsst.afw.image.Mask`
            Template mask to modify in place.
        planeMap : `dict` [`str`, `lsst.images.MaskPlane`]
            Plane map the template will be converted with. The optional
            planes of `lsst.images.get_legacy_optional_mask_planes` are kept
            as well, since conversion adds them when they have pixels set.
        """
        keep = planeMap.keys() | get_legacy_optional_mask_planes().keys()
        for name in mask.getMaskPlaneDict():
            if name in keep:
                continue
            bitmask = mask.getPlaneBitMask(name)
            nSet = np.count_nonzero(mask.array & bitmask)
            if nSet:
                self.log.warning("Dropping mask plane %s from the template: %d pixels are set, but"
                                 " the template plane map does not include it.", name, nSet)
                mask.array &= ~bitmask

    def getExposures(self, coaddExposureHandles, bbox, skymap, wcs, dcrCorrectionCatalogHandles=None):
        """Return a data structure containing the coadds that overlap the
        specified bbox projected onto the sky, and a corresponding data
        structure of their dataIds.
        These are the appropriate inputs to this task's `run` method.

        The spatial index in the butler registry has generous padding and often
        supplies patches near, but not directly overlapping the desired region.
        This method filters the inputs so that `run` does not have to read in
        all possibly-matching coadd exposures.

        Parameters
        ----------
        coaddExposureHandles : `iterable` \
                          [`lsst.daf.butler.DeferredDatasetHandle` of \
                           `lsst.afw.image.Exposure`]
            Dataset handles to exposures that might overlap the desired
            region.
        bbox : `lsst.geom.Box2I`
            Template bounding box of the pixel geometry onto which the
            coaddExposures will be resampled.
        skymap : `lsst.skymap.SkyMap`
            Geometry of the tracts and patches the coadds are defined on.
        wcs : `lsst.afw.geom.SkyWcs`
            Template WCS onto which the coadds will be resampled.
        dcrCorrectionCatalogHandles : `iterable` \
                [`lsst.daf.butler.DeferredDatasetHandle` of \
                 `lsst.afw.table.SourceCatalog`], optional
            Dataset handles to the DCR correction catalogs of any of the
            patches. Only used if ``config.useDcrCorrection`` is set.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
           A struct with attributes:

           ``coaddExposures``
               Dict of coadd exposures that overlap the projected bbox,
               indexed on tract id
               (`dict` [`int`, `list` [`lsst.daf.butler.DeferredDatasetHandle` of
                                       `lsst.afw.image.Exposure`] ]).
           ``dataIds``
               Dict of data IDs of the coadd exposures that overlap the
               projected bbox, indexed on tract id
               (`dict` [`int`, `list [`lsst.daf.butler.DataCoordinate`] ]).
           ``dcrCorrectionCatalogs``
               Dict of the DCR correction catalogs of the same coadds, in the
               same order, with `None` for each coadd that does not have one
               (`dict` [`int`, `list` [`lsst.daf.butler.DeferredDatasetHandle` of
                                       `lsst.afw.table.SourceCatalog`] ]).
               `None` if the DCR correction is turned off.

        Raises
        ------
        NoWorkFound
            Raised if no patches overlap the input detector bbox, or the input
            WCS is None.
        """
        if wcs is None:
            raise pipeBase.NoWorkFound(
                "WCS is None; cannot find overlapping exposures."
            )

        # Exposure's validPolygon would be more accurate
        detectorPolygon = geom.Box2D(bbox)
        detectorCorners = wcs.pixelToSky(detectorPolygon.getCorners())
        overlappingArea = 0
        coaddExposures = collections.defaultdict(list)
        dataIds = collections.defaultdict(list)
        if self.config.useDcrCorrection:
            # Create a temporary lookup table of the DCR catalogs, so that the list
            # per tract will have the same order as the coadds and dataIds
            dcrCorrectionCatalogs = collections.defaultdict(list)
            dcrCorrectionTempRefs = collections.defaultdict(dict)
            for dcrRef in dcrCorrectionCatalogHandles or ():
                dataId = dcrRef.dataId
                dcrCorrectionTempRefs[dataId["tract"]][dataId["patch"]] = dcrRef
        else:
            dcrCorrectionCatalogs = None
        for coaddRef in coaddExposureHandles:
            dataId = coaddRef.dataId
            patchWcs = skymap[dataId["tract"]].getWcs()
            patchBBox = skymap[dataId["tract"]][dataId["patch"]].getOuterBBox()
            patchPolygon = afwGeom.Polygon(geom.Box2D(patchBBox))
            # Calculate detector/patch overlap in patch coordinates rather than
            # detector coordinates because the skymap's inverse mapping
            # (patchWcs.skyToPixel()) is more stable than the detector's for
            # arbitrary sky coordinates.
            detectorInPatchCoordinates = afwGeom.Polygon(patchWcs.skyToPixel(detectorCorners))
            if patchPolygon.intersection(detectorInPatchCoordinates):
                overlappingArea += patchPolygon.intersectionSingle(
                    detectorInPatchCoordinates
                ).calculateArea()
                self.log.info(
                    "Using template input tract=%s, patch=%s",
                    dataId["tract"],
                    dataId["patch"],
                )
                coaddExposures[dataId["tract"]].append(coaddRef)
                dataIds[dataId["tract"]].append(dataId)

                if self.config.useDcrCorrection:
                    # A patch with no DCR catalog is still usable, it just
                    # cannot be corrected. Append `None` to keep the list
                    # aligned with the coadds and dataIds.
                    dcrRef = dcrCorrectionTempRefs[dataId["tract"]].get(dataId["patch"])
                    if dcrRef is None:
                        self.log.warning(
                            "No DCR correction catalog for tract=%s, patch=%s;"
                            " including this patch without a DCR correction.",
                            dataId["tract"],
                            dataId["patch"],
                        )
                    dcrCorrectionCatalogs[dataId["tract"]].append(dcrRef)

        if not overlappingArea:
            raise pipeBase.NoWorkFound("No patches overlap detector")

        return pipeBase.Struct(coaddExposures=coaddExposures, dataIds=dataIds,
                               dcrCorrectionCatalogs=dcrCorrectionCatalogs)

    @timeMethod
    def run(self, *, coaddExposureHandles, bbox, wcs, dataIds, physical_filter, visit=None, instrument=None,
            visitInfo=None, dcrCorrectionHandles=None):
        """Warp coadds from multiple tracts and patches to form a template to
        subtract from a science image.

        Tract and patch overlap regions are combined by a variance-weighted
        average, and the variance planes are combined with the same weights,
        not added in quadrature; the overlap regions are not statistically
        independent, because they're derived from the same original data.
        The PSF of the template is a Gaussian with the same width as the
        CoaddPsf evaluated at the center of the detector.

        The template is built from coadds of one instrument: the science
        image's ``instrument`` if any coadd was made from it, and otherwise the
        one that most of the coadds were made from. Coadds made from another
        instrument are dropped, and so are coadds that record no instrument
        unless none of the coadds records one.

        Parameters
        ----------
        coaddExposureHandles : `dict` [`int`,  `list` of \
                          [`lsst.daf.butler.DeferredDatasetHandle` of \
                           `lsst.afw.image.Exposure`]]
            Coadds to be mosaicked, indexed on tract id.
        bbox : `lsst.geom.Box2I`
            Input Bounding box of the detector geometry onto which to
            resample the ``coaddExposureHandles``. The output template bbox
            will be grown by ``templateBorderSize``.
        wcs : `lsst.afw.geom.SkyWcs`
            Template WCS onto which to resample the ``coaddExposureHandles``.
        dataIds : `dict` [`int`, `list` [`lsst.daf.butler.DataCoordinate`]]
            Record of the tract and patch of each coaddExposure, indexed on
            tract id.
        physical_filter : `str`
            Physical filter of the science image.
        visit : `int`, optional
            If supplied, over-write the visit ID in the template's visitInfo
            so that downstream source injection tasks can link the template and
            science image for the visit.
        instrument : `str`, optional
            Instrument of the science image. Coadds made from it are used in
            preference to coadds from any other instrument.
        visitInfo : `lsst.afw.image.VisitInfo`, optional
            VisitInfo of the science exposure, used to calculate the DCR of each
            subfilter. Required if ``dcrCorrectionHandles`` is supplied.
        dcrCorrectionHandles : `dict` [`int`, `list` \
                [`lsst.daf.butler.DeferredDatasetHandle`]], optional
            DCR correction catalogs of each patch, indexed on tract id and in the
            same order as ``coaddExposureHandles``.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
           A struct with attributes:

           ``template``
               A template coadd exposure assembled out of patches, with
               pixels in nJy. Its PSF is a Gaussian approximation to the
               CoaddPsf of its inputs (`lsst.afw.image.ExposureF`).
           ``templateInputs``
               Input image records of each coadd that cover part of the
               science image, keyed by tract and patch (`dict`
               [`tuple` [`int`, `int`],
               `list` [`lsst.images.DifferenceImageTemplateInput`]]). Empty
               unless ``config.output_image_type`` is ``"future"``.

        Raises
        ------
        NoWorkFound
            If no coadds are found with sufficient un-masked pixels, or if the
            template PSF cannot be evaluated and too few of the template pixels
            have data.
        lsst.afw.detection.InvalidPsfError
            If the template PSF cannot be evaluated and the template has
            enough coverage that it was expected to succeed.
        RuntimeError
            If the template is not known to be from the science image's
            instrument and no coadd records the plate scale of its input
            images, so the template variance cannot be corrected.
        ValueError
            If ``dcrCorrectionHandles`` is supplied without ``visitInfo``.
        """
        if dcrCorrectionHandles is not None and visitInfo is None:
            raise ValueError("`visitInfo` must be supplied in order to apply a DCR correction.")
        band, photoCalib, templateInstrument = self._checkInputs(dataIds, coaddExposureHandles, instrument)

        scienceBBox = bbox
        bbox = geom.Box2I(bbox)
        bbox.grow(self.config.templateBorderSize)

        warped = {}
        catalogs = []
        inputs = []
        plateScaleFactor = 1.0 if instrument == templateInstrument else None
        self.metadata["mixedInstruments"] = instrument != templateInstrument

        for tract in coaddExposureHandles:
            dcrCorrectionHandlesTract = (dcrCorrectionHandles[tract]
                                         if dcrCorrectionHandles is not None else None)
            maskedImages, catalog, totalBox, coaddInputs = self._makeExposureCatalog(
                coaddExposureHandles[tract], dataIds[tract], templateInstrument, visitInfo,
                dcrCorrectionHandlesTract, bbox, wcs,
            )
            if len(catalog) == 0:
                # Every coadd in this tract was dropped for its instrument.
                continue
            # Determine the ratio of the original pixel area to the pixel area
            # of the science image. This will only be different from 1 if the
            # coadd was from a different instrument. A single correction factor
            # is calculated from the first usable coadd and applied to all.
            if plateScaleFactor is None:
                plateScaleFactor = self._plateScaleFactor(coaddInputs[0], wcs, bbox)
            warpedBox = computeWarpedBBox(catalog[0].wcs, bbox, wcs)
            warpedBox.grow(5)  # to ensure we catch all relevant input pixels
            # Combine images from individual patches together.
            unwarped, count, included = self._merge(
                maskedImages, warpedBox, catalog[0].wcs
            )
            # Delete `maskedImages` after combining into one large image to reduce peak memory use
            del maskedImages
            if count == 0:
                self.log.info(
                    "No valid pixels from coadd patches in tract %s; not including in output.",
                    tract,
                )
                continue
            warpedBox.clip(totalBox)
            potentialInput = self.warper.warpExposure(
                wcs, unwarped.subset(warpedBox), destBBox=bbox
            )
            # Delete the single large `unwarped` image after warping to reduce peak memory use
            del unwarped
            if np.all(
                potentialInput.mask.array
                & potentialInput.mask.getPlaneBitMask("NO_DATA")
            ):
                self.log.info(
                    "No overlap from coadd patches in tract %s; not including in output.",
                    tract,
                )
                continue

            # Trim the exposure catalog to just the patches that were used.
            tempCatalog = afwTable.ExposureCatalog(self.schema)
            tempCatalog.reserve(len(included))
            for i in included:
                tempCatalog.append(catalog[i])
                inputs.append(coaddInputs[i])
            catalogs.append(tempCatalog)
            warped[tract] = potentialInput.maskedImage

        if len(warped) == 0:
            raise pipeBase.NoWorkFound("No patches found to overlap science exposure.")

        # At this point, all entries will be valid, so we can ignore included.
        template, count, _ = self._merge(warped, bbox, wcs)
        if count == 0:
            raise pipeBase.NoWorkFound("No valid pixels in warped template.")

        if self.config.doScaleVariance:
            # Scale the variance of the template image before subtraction, if
            # needed. Note that the science variance is scaled
            # independently in ``AlardLuptonSubtractTask``.
            varianceFactor = self.scaleVariance.run(template.maskedImage)
            self.log.info("Template variance scaling factor: %.2f", varianceFactor)
            self.metadata["scaleTemplateVarianceFactor"] = varianceFactor

        self._correctVariance(template, plateScaleFactor)

        # Make a single catalog containing all the inputs that were accepted.
        catalog = afwTable.ExposureCatalog(self.schema)
        catalog.reserve(sum([len(c) for c in catalogs]))
        for c in catalogs:
            catalog.extend(c)
        # Only the future output type records the inputs.
        if self.config.output_image_type == "future":
            templateInputs = self._collectTemplateInputs(catalog, inputs, wcs, scienceBBox)
        else:
            templateInputs = {}

        # Set a mask plane for any regions with exceptionally high variance.
        self.checkHighVariance(template)
        if visit is not None:
            template.getInfo().setVisitInfo(VisitInfo(id=visit))
        template.setFilter(afwImage.FilterLabel(band, physical_filter))
        identity = afwImage.PhotoCalib(1.0)
        if photoCalib is not None and photoCalib != identity:
            template.maskedImage = photoCalib.calibrateImage(template.maskedImage)
            photoCalib = identity
        template.setPhotoCalib(photoCalib)
        coaddPsf = self._makePsf(template, catalog, wcs)
        template.setPsf(coaddPsf)
        try:
            template.setPsf(self._makeGaussianPsf(template))
        except afwDetection.InvalidPsfError as e:
            # Raise NoWorkFound if the template coverage is insufficient.
            checkTemplateIsSufficient(
                template, self.log,
                requiredTemplateFraction=self.config.minTemplateFractionForExpectedSuccess,
                exceptionMessage="Template coverage lower than expected to succeed."
                f" Failure is tolerable: {e}"
            )
            # checkTemplateIsSufficient did not raise NoWorkFound, so raise
            # the original exception.
            raise

        # Check the template for regions likely to generate false diaSource
        # detections, based on the PSF.
        if self.config.doMaskPsfDiscontinuities:
            footprints = self.detectSources(template)
            self.maskPsfDiscontinuities(template, coaddPsf, footprints)

        # Record the input coadd patches as the template's coadd inputs.
        coaddInputs = afwImage.CoaddInputs(afwTable.ExposureTable.makeMinimalSchema(), self.schema)
        coaddInputs.ccds.extend(catalog, deep=True)
        template.getInfo().setCoaddInputs(coaddInputs)
        return pipeBase.Struct(template=template, templateInputs=templateInputs)

    def _correctVariance(self, template, plateScaleFactor):
        """Correct the template variance plane for the effects of warping.

        Warping introduces a covariance between neighboring pixels, while the
        input variance plane captures only the diagonal term. Compute a
        multiplicative correction factor to apply to the final variance so that
        the detection significance on the convolved difference image is correct
        on average.

        Separately, also apply a scalar multiplicative correction factor to the
        template variance if the plate scale of the coadd's constituent images
        is different than the science image the template is being constructed
        for. This should only be necessary if the coadd images were from a
        different instrument than the science image, since the scale change
        otherwise cancels between the two warps. If the plate scale of the
        science instrument is smaller than the plate scale of the coadd
        instrument, then the template pixels will be correlated and the true
        variance will be higher than the image pixel noise level would suggest.

        Parameters
        ----------
        template : `lsst.afw.image.Exposure`
            Assembled template; its variance plane is modified in place.
        plateScaleFactor : `float` or `None`
            Correction for the change in pixel area, from `_plateScaleFactor`.

        Raises
        ------
        RuntimeError
            Raised if ``plateScaleFactor`` is `None`.
        """
        if plateScaleFactor is None:
            raise RuntimeError(
                "Could not determine the plate scale of the images the template coadds were made from,"
                " so the template variance cannot be corrected for the change in pixel area."
            )
        self.metadata["variancePlateScaleFactor"] = plateScaleFactor
        correlationFactor = 1.0
        if self.config.doCorrectVarianceWarpCorrelation:
            # Both warps correlate the noise: the one that built the coadds,
            # and the one this task just performed.
            correlationFactor = 1/(_warpKernelSumSq(self.config.coaddWarpKernel)
                                   * _warpKernelSumSq(self.config.warp.warpingKernelName))
            self.metadata["varianceWarpCorrelationFactor"] = correlationFactor
        scale = correlationFactor*plateScaleFactor
        if scale == 1.0:
            return
        template.variance.array *= scale
        self.metadata["templateVarianceCorrectionFactor"] = scale
        self.log.info(
            "Variance correction factor due to plate scale changes: %.4f",
            plateScaleFactor,
        )
        self.log.info(
            "Variance correction factor due to warping correlations: %.4f",
            correlationFactor,
        )
        self.log.info(
            "Overall template variance correction factor: %.4f",
            scale,
        )

    def _plateScaleFactor(self, coaddInputs, wcs, bbox):
        """Compute the variance correction for the total change in pixel area
        between the coadd's constituent images and the science image.

        Parameters
        ----------
        coaddInputs : `lsst.afw.image.CoaddInputs` or `None`
            Input records of one of the coadd patches.
        wcs : `lsst.afw.geom.SkyWcs`
            WCS of the science image the template is being built for.
        bbox : `lsst.geom.Box2I`
            Bounding box of the template, used only to choose where to
            evaluate the science image pixel scale.

        Returns
        -------
        factor : `float` or `None`
            The correction factor equivalent to the ratio of the area of a pixel
            from the coadd's instrument to the science instrument, or `None` if
            this patch carries no input record from which it could be computed.
        """
        if coaddInputs is None:
            return None
        scienceScale = wcs.getPixelScale(geom.Box2D(bbox).getCenter()).asArcseconds()

        for record in coaddInputs.ccds:
            # Iterate through the records, and use the first one with a WCS
            # that gives a usable pixel area.
            originalWcs = record.getWcs()
            if originalWcs is None:
                continue
            center = geom.Box2D(record.getBBox()).getCenter()
            pviScale = originalWcs.getPixelScale(center).asArcseconds()
            # The area of one original pixel, expressed in science pixels.
            factor = (pviScale/scienceScale)**2
            if np.isfinite(factor) and factor > 0:
                return factor
        return None

    def _collectTemplateInputs(self, catalog, coaddInputs, wcs, bbox):
        """Find the input images and epochs of each coadd in the template.

        Parameters
        ----------
        catalog : `lsst.afw.table.ExposureCatalog`
            Coadds the template was built from, with their tract, patch and
            WCS.
        coaddInputs : `list` [`lsst.afw.image.CoaddInputs` or `None`]
            Input records of each coadd in ``catalog``, in the same order.
        wcs : `lsst.afw.geom.SkyWcs`
            WCS of the science image.
        bbox : `lsst.geom.Box2I`
            Bounding box of the science image.

        Returns
        -------
        templateInputs : `dict` [`tuple` [`int`, `int`], \
                `list` [`lsst.images.DifferenceImageTemplateInput`]]
            Inputs of each coadd that cover part of the science image, keyed
            by tract and patch, with the part their warps cover in science
            image pixels.
        """
        scienceBox = Box.from_legacy(bbox)
        border = _warpBorder(self.config.coaddWarpKernel)
        regions = {}
        templateInputs = {}
        for coadd, coaddInput in zip(catalog, coaddInputs, strict=True):
            coaddList = templateInputs.setdefault((coadd["tract"], coadd["patch"]), [])
            if coaddInput is None:
                continue
            scienceToCoadd = _pixelTransform(wcs, coadd.getWcs())
            scienceFootprint = scienceBox.transform(scienceToCoadd).dilated_by(_FOOTPRINT_MARGIN)
            coaddToScience = scienceToCoadd.inverted()
            for record in coaddInput.ccds:
                visitInfo = record.getVisitInfo()
                weight = record["weight"]
                if visitInfo is None or not visitInfo.getDate().isValid() or not weight > 0:
                    continue
                key = (record["visit"], record["ccd"])
                # Record a single region for a ccd in overlapping patches.
                if key not in regions:
                    regions[key] = _getImageOverlap(record, coadd.getWcs(), scienceFootprint, coaddToScience,
                                                    scienceBox, border)
                region = regions[key]
                if region is None:
                    continue
                mjd = visitInfo.getDate().get(DateTime.MJD, DateTime.TAI)
                coaddList.append(DifferenceImageTemplateInput(visit=key[0], detector=key[1],
                                                              mid_mjd_tai=mjd, weight=weight,
                                                              bounds=region))
        return templateInputs

    def checkHighVariance(self, template):
        """Set a mask plane for regions with unusually high variance.

        Parameters
        ----------
        template : `lsst.afw.image.Exposure`
            The warped template exposure, which will be modified in place.
        """
        highVarianceMaskPlaneBit = template.mask.addMaskPlane("HIGH_VARIANCE")
        ignoredPixelBits = template.mask.getPlaneBitMask(self.varianceBackground.config.ignoredPixelMask)
        goodMask = (template.mask.array & ignoredPixelBits) == 0
        goodFraction = np.count_nonzero(goodMask)/template.mask.array.size
        if goodFraction < self.config.highVarianceMaskFraction:
            self.log.info("Not setting HIGH_VARIANCE mask plane, only %2.1f%% of"
                          " pixels were unmasked for background estimation, but"
                          " %2.1f%% are required", 100*goodFraction, 100*self.config.highVarianceMaskFraction)
        else:
            varianceExposure = template.clone()
            varianceExposure.image.array = varianceExposure.variance.array
            varianceBackground = self.varianceBackground.run(varianceExposure).background.getImage().array
            threshold = self.config.highVarianceThreshold*np.nanmedian(varianceBackground)
            highVariancePix = varianceBackground > threshold
            template.mask.array[highVariancePix] |= 2**highVarianceMaskPlaneBit

    def detectSources(self, template):
        """Clear any existing detection mask planes and re-run source
        detection.

        Note that only footprints are detected and masked here; sources are not
        measured.

        Parameters
        ----------
        template : `lsst.afw.image.Exposure`
            Template whose mask is modified in place. Its PSF sets the
            detection smoothing.

        Returns
        -------
        footprints : `list` [`lsst.afw.detection.Footprint`]
            Footprints of the detected sources, with their peaks. Together
            they cover the DETECTED pixels of the template.
        """
        mask = template.mask
        # Pixels that no input covers have zero image and variance. Detection
        # would find every one of them significant and a peak, so give them a
        # typical variance while detecting.
        variance = template.variance.array
        noData = ~(variance > 0)
        if noData.all():
            mask.array &= ~mask.getPlaneBitMask(["DETECTED", "DETECTED_NEGATIVE"])
            self.metadata["nTemplateDetections"] = 0
            return []
        saved = variance[noData]
        if noData.any():
            variance[noData] = np.median(variance[~noData])
        try:
            result = self.detection.detectFootprints(template, clearMask=True)
        finally:
            variance[noData] = saved
        # Clear the EDGE mask plane that was set by detection.
        mask.array &= ~mask.getPlaneBitMask("EDGE")
        self.metadata["nTemplateDetections"] = result.numPos
        return list(result.positive.getFootprints())

    def maskPsfDiscontinuities(self, template, psf, footprints):
        """Mask the sources where the template PSF differs from a smooth model
        of the PSF.

        PSF matching fits a matching kernel that varies across the image as a
        polynomial of order ``config.psfDiscontinuityPolyOrder``. In regions
        where the template PSF changes discontinuously the PSF matching
        kernel may not be able to fit the change and the image subtraction
        quality may be poor. Check the PSF at each detected peak of the
        template to see whether it is well fit by the overall spatial model,
        and mask the pixels around any peak that fails as REJECTED_TEMPLATE.
        Only check sources, since empty regions of the template will not cause
        subtraction artifacts and a transient can still be safely detected.

        Parameters
        ----------
        template : `lsst.afw.image.Exposure`
            Template whose mask is modified in place. Its PSF FWHM sets the
            radius masked around each peak.
        psf : `lsst.meas.algorithms.CoaddPsf`
            PSF of the template, built from its inputs. Its coadd WCS is the
            template WCS.
        footprints : `list` [`lsst.afw.detection.Footprint`]
            Footprints of the sources detected on the template, with their
            peaks.
        """
        bbox = template.getBBox()
        coaddWcs = psf.getCoaddWcs()
        order = self.config.psfDiscontinuityPolyOrder
        maxDeviation = self.config.psfDiscontinuityMaxDeviation

        def measureLocalPsfMoments(x, y):
            """Return the (N, 3) PSF moments ixx, iyy, ixy at the given
            positions.
            """
            ra, dec = coaddWcs.pixelToSkyArray(x, y)
            return np.stack(sampleCoaddPsfMoments(psf, ra, dec, coaddWcs), axis=-1)

        def extractPolynomialTermsFromModel(x, y):
            """Return the (N, nCoeffs) polynomial terms of the spatial model
            at the given positions.
            """
            # Coordinates scaled to [-1, 1] for a well-conditioned fit.
            xn = 2*(x - bbox.minX)/bbox.width - 1
            yn = 2*(y - bbox.minY)/bbox.height - 1
            return np.stack([xn**p*yn**q for p in range(order + 1) for q in range(order + 1 - p)], axis=-1)

        def deviationFromFit(x, y, moments, coeffs):
            """Return the fractional shape deviation of the PSF moments from the
            spatial model at the given positions.
            """
            fit = extractPolynomialTermsFromModel(x, y) @ coeffs
            # A fit that is not a valid PSF shape cannot match the PSF there.
            deviation = np.full(len(x), np.inf)
            valid = (fit[:, 0] > 0) & (fit[:, 0]*fit[:, 1] > fit[:, 2]**2)
            deviation[valid] = psfShapeDeviation(moments[valid], fit[valid])
            return deviation

        # Fit the smooth model to the PSF at the center of each block.
        step = self.config.psfDiscontinuityGridStep
        xc = np.minimum(bbox.minX + step*(np.arange(-(-bbox.width//step)) + 0.5), bbox.maxX)
        yc = np.minimum(bbox.minY + step*(np.arange(-(-bbox.height//step)) + 0.5), bbox.maxY)
        xb, yb = (grid.ravel() for grid in np.meshgrid(xc, yc))
        blockMoments = measureLocalPsfMoments(xb, yb)
        good = np.isfinite(blockMoments[:, 0])
        nCoeffs = (order + 1)*(order + 2)//2
        # Blocks that no input covers have no PSF, so only the covered blocks
        # count toward the minimums.
        minBlocks = 3*nCoeffs
        self.metadata["psfDiscontinuityCheckSkipped"] = bool(good.sum() < minBlocks)
        if good.sum() < minBlocks:
            self.log.info("Not masking template PSF discontinuities: only %d of %d blocks have a PSF"
                          " (need at least %d).", good.sum(), good.size, minBlocks)
            return
        xb = xb[good]
        yb = yb[good]
        blockMoments = blockMoments[good]
        terms = extractPolynomialTermsFromModel(xb, yb)
        minGood = max(2*nCoeffs, len(blockMoments)//2)

        def refit(inliers):
            """Iteratively refit the spatial model, dropping outliers until the
            model stops changing, from a starting set of blocks.
            """
            # This is fast, but cap at a reasonable number of iterations.
            for _ in range(10):
                coeffs, *_ = np.linalg.lstsq(terms[inliers], blockMoments[inliers], rcond=None)
                modelDeviation = deviationFromFit(xb, yb, blockMoments, coeffs)
                newInliers = modelDeviation <= maxDeviation
                if np.array_equal(newInliers, inliers) or newInliers.sum() < minGood:
                    break
                inliers = newInliers
            return coeffs, modelDeviation, inliers

        # First fit starting from all the usable blocks.
        coeffs, modelDeviation, inliers = refit(np.ones(len(blockMoments), dtype=bool))

        # If the PSF has significant discontinuities, a large region with an
        # outlier PSF shape may pull the fit towards it. Refit using the median
        # PSF shape as the starting point, but only use it if it results in
        # more of the image being usable.
        median = np.median(blockMoments, axis=0)
        medianIxx, medianIyy, medianIxy = median
        # First check that the PSF second moments are positve definite,
        # otherwise the fit will fail.
        if medianIxx > 0 and medianIxx*medianIyy > medianIxy**2:
            medianMoments = np.tile(median, (len(blockMoments), 1))
            nearMedian = psfShapeDeviation(blockMoments, medianMoments) <= maxDeviation
            if nearMedian.sum() >= minGood:
                medianCoeffs, medianDeviation, medianInliers = refit(nearMedian)
                # Keep the median fit only if more blocks agree with it.
                if (np.count_nonzero(medianDeviation <= maxDeviation)
                        > np.count_nonzero(modelDeviation <= maxDeviation)):
                    coeffs, modelDeviation, inliers = medianCoeffs, medianDeviation, medianInliers

        # Compare the PSF at each detected peak to the model.
        peaks = [(peak.getFx(), peak.getFy(), i) for i, footprint in enumerate(footprints)
                 for peak in footprint.getPeaks()]
        peakX, peakY, owner = (np.array(column) for column in zip(*peaks)) if peaks else (np.zeros(0),)*3
        rejected = np.zeros(len(peakX), dtype=bool)
        deviation = np.zeros(0)
        if len(peakX) > 0:
            moments = measureLocalPsfMoments(peakX, peakY)
            # Peaks that no input covers have no PSF to compare.
            covered = np.isfinite(moments[:, 0])
            deviation = deviationFromFit(peakX[covered], peakY[covered], moments[covered], coeffs)
            rejected[covered] = deviation > maxDeviation

        # Mask the pixels of each footprint that are within the radius of any
        # of its rejected peaks. Only the part of the footprint in a box
        # around each peak is read, so that memory does not grow with the
        # size of the footprint.
        mask = template.mask
        mask.addMaskPlane("REJECTED_TEMPLATE")
        rejectedBit = mask.getPlaneBitMask("REJECTED_TEMPLATE")
        fwhm = template.psf.computeShape(bbox.getCenter()).getDeterminantRadius()*gaussian_sigma_to_fwhm
        radius = self.config.psfDiscontinuityPeakRadius*fwhm
        nMasked = 0
        for k in np.flatnonzero(rejected):
            box = geom.Box2I(geom.Point2I(int(np.floor(peakX[k] - radius)), int(np.floor(peakY[k] - radius))),
                             geom.Point2I(int(np.ceil(peakX[k] + radius)), int(np.ceil(peakY[k] + radius))))
            ys, xs = footprints[owner[k]].spans.clippedTo(box).indices()
            hit = np.hypot(xs - peakX[k], ys - peakY[k]) <= radius
            ys, xs = ys[hit] - bbox.minY, xs[hit] - bbox.minX
            # Count each pixel once where the disks of two peaks overlap.
            nMasked += int(np.count_nonzero((mask.array[ys, xs] & rejectedBit) == 0))
            mask.array[ys, xs] |= rejectedBit

        maxFound = float(deviation.max()) if deviation.size > 0 else 0.0
        self.metadata["WorstSurvivingSpatialModelFit"] = float(modelDeviation[inliers].max())
        self.metadata["WorstPeakSpatialModelFit"] = maxFound
        self.metadata["nCheckedPeaks"] = len(peakX)
        self.metadata["nRejectedPeaks"] = int(rejected.sum())
        self.metadata["nRejectedMaskedPixels"] = nMasked
        self.log.info("The PSF at %d detected peaks of the template differs from its polynomial fit by up"
                      " to %.1f%% in width; %d pixels around the %d that differ by more than %.1f%% were"
                      " set REJECTED_TEMPLATE.", len(peakX), 100*maxFound, nMasked, rejected.sum(),
                      100*maxDeviation)

    @staticmethod
    def _checkInputs(dataIds, coaddExposures, scienceInstrument=None):
        """Check that the all the dataIds are from the same band and that
        the exposures all have the same photometric calibration, and choose
        the instrument of the template.

        Parameters
        ----------
        dataIds : `dict` [`int`, `list` [`lsst.daf.butler.DataCoordinate`]]
            Record of the tract and patch of each coaddExposure.
        coaddExposures : `dict` [`int`,  `list` of \
                          [`lsst.daf.butler.DeferredDatasetHandle` of \
                           `lsst.afw.image.Exposure` or
                           `lsst.afw.image.Exposure`]]
            Coadds to be mosaicked.
        scienceInstrument : `str`, optional
            Instrument of the science image.

        Returns
        -------
        band : `str`
            Filter band of all the input exposures.
        photoCalib : `lsst.afw.image.PhotoCalib`
            Photometric calibration of all of the input exposures.
        instrument : `str`
            ``scienceInstrument`` if any coadd was made from it, otherwise the
            instrument that the most coadds were made from, or ``"UNKNOWN"`` if
            no coadd records one. A tie goes to the instrument whose name sorts
            first.

        Raises
        ------
        RuntimeError
            Raised if the bands or calibrations of the input exposures are not
            all the same.
        """
        bands = set(dataId["band"] for tract in dataIds for dataId in dataIds[tract])
        if len(bands) > 1:
            raise RuntimeError(f"GetTemplateTask called with multiple bands: {bands}")
        band = bands.pop()
        photoCalibs = []
        instrumentCounts = collections.Counter()
        for exposures in coaddExposures.values():
            for exposure in exposures:
                # Read both components of a coadd in turn, so a butler cache
                # can serve the second read from the first download.
                photoCalibs.append(exposure.get(component="photoCalib"))
                instrumentCounts[GetTemplateTask._getInstrument(exposure.get(component="coaddInputs"))] += 1
        if not all([photoCalibs[0] == x for x in photoCalibs]):
            msg = f"GetTemplateTask called with exposures with different photoCalibs: {photoCalibs}"
            raise RuntimeError(msg)
        photoCalib = photoCalibs[0]
        # Coadds that record no instrument do not count toward the choice.
        del instrumentCounts[_UNKNOWN_INSTRUMENT]
        if scienceInstrument in instrumentCounts:
            return band, photoCalib, scienceInstrument
        if not instrumentCounts:
            return band, photoCalib, _UNKNOWN_INSTRUMENT
        instrument = max(sorted(instrumentCounts), key=instrumentCounts.get)
        return band, photoCalib, instrument

    @staticmethod
    def _getInstrument(coaddInputs):
        """Return the instrument whose observations were coadded to make a
        coadd.

        Parameters
        ----------
        coaddInputs : `lsst.afw.image.CoaddInputs` or `None`
            Input records of the coadd.

        Returns
        -------
        instrument : `str`
            Instrument label of the coadd, or ``"UNKNOWN"`` if it records none.

        Notes
        -----
        Every input of a coadd comes from the same instrument, so the first
        input record stands for all of them.
        """
        if coaddInputs is None or len(coaddInputs.ccds) == 0:
            return _UNKNOWN_INSTRUMENT
        visitInfo = coaddInputs.ccds[0].getVisitInfo()
        label = visitInfo.getInstrumentLabel() if visitInfo is not None else ""
        return label or _UNKNOWN_INSTRUMENT

    def _makeExposureCatalog(self, exposureRefs, dataIds, instrument=_UNKNOWN_INSTRUMENT,
                             visitInfo=None, dcrCorrectionRefs=None, templateBBox=None, templateWcs=None):
        """Make an exposure catalog for one tract.

        Parameters
        ----------
        exposureRefs : `list` of [`lsst.daf.butler.DeferredDatasetHandle` of \
                        `lsst.afw.image.Exposure`]
            Exposures to include in the catalog.
        dataIds : `list` [`lsst.daf.butler.DataCoordinate`]
            Data ids of each of the included exposures; must have "tract" and
            "patch" entries.
        instrument : `str`, optional
            Instrument of the template, recorded in the catalog. Exposures
            made from another instrument are dropped, as are exposures that
            record no instrument unless ``instrument`` is ``"UNKNOWN"``.
        visitInfo : `lsst.afw.image.VisitInfo`, optional
            VisitInfo of the science exposure, used to calculate the DCR of each
            subfilter.
        dcrCorrectionRefs : `list` of [`lsst.daf.butler.DeferredDatasetHandle` of \
                        `lsst.afw.table.SourceCatalog`], optional
            Catalogs with heavy footprints of DCR models for sources in each
            patch, in the same order as ``exposureRefs``. Entries may be `None`
            for patches that have no DCR correction catalog, which are then
            used without a DCR correction.
        templateBBox : `lsst.geom.Box2I`, optional
            Bounding box of the template. If supplied, the DCR of sources that
            do not reach it is left uncorrected.
        templateWcs : `lsst.afw.geom.SkyWcs`, optional
            WCS of the template. Required if ``templateBBox`` is supplied.

        Returns
        -------
        images : `dict` [`lsst.afw.image.MaskedImage`]
            MaskedImages of each of the input exposures, for warping.
        catalog : `lsst.afw.table.ExposureCatalog`
            Catalog of metadata for each exposure
        totalBox : `lsst.geom.Box2I`
            The union of the bounding boxes of all the input exposures.
        coaddInputs : `list` [`lsst.afw.image.CoaddInputs` or `None`]
            Input records of each exposure in ``catalog``, in the same order.
        """
        catalog = afwTable.ExposureCatalog(self.schema)
        catalog.reserve(len(exposureRefs))
        exposures = (exposureRef.get() for exposureRef in exposureRefs)
        if dcrCorrectionRefs is None:
            dcrCatalogs = [None, ]*len(exposureRefs)
        else:
            # `getExposures` builds this list alongside the coadds, so a length
            # mismatch means they are no longer aligned and the corrections
            # would be applied to the wrong patches.
            if len(dcrCorrectionRefs) != len(exposureRefs):
                raise RuntimeError(f"Got {len(dcrCorrectionRefs)} DCR correction catalogs for "
                                   f"{len(exposureRefs)} coadds; these must correspond one to one.")
            dcrCatalogs = (None if ref is None else ref.get() for ref in dcrCorrectionRefs)
        images = {}
        totalBox = geom.Box2I()
        keptCoaddInputs = []

        for coadd, dataId, dcrCatalog in zip(exposures, dataIds, dcrCatalogs):
            coaddInputs = coadd.getInfo().getCoaddInputs()
            coaddInstrument = self._getInstrument(coaddInputs)
            if coaddInstrument != instrument:
                self.log.info(
                    "Dropping template coadd %s: it was made from %s, but the template is made from %s.",
                    dataId,
                    coaddInstrument,
                    instrument,
                )
                continue
            keptCoaddInputs.append(coaddInputs)
            if dcrCatalog is None:
                images[dataId] = coadd.maskedImage
            else:
                images[dataId] = self.applyDcr(coadd, visitInfo, dcrCatalog,
                                               templateBBox, templateWcs).maskedImage
            bbox = coadd.getBBox()
            totalBox = totalBox.expandedTo(bbox)
            record = catalog.addNew()
            record.setPsf(coadd.psf)
            record.setWcs(coadd.wcs)
            record.setPhotoCalib(coadd.photoCalib)
            record.setBBox(bbox)
            record.setValidPolygon(afwGeom.Polygon(geom.Box2D(bbox).getCorners()))
            record.set("tract", dataId["tract"])
            record.set("patch", dataId["patch"])
            record.set("instrument", instrument)
            # Weight is used by CoaddPsf, but the PSFs from overlapping patches
            # should be very similar, so this value mostly shouldn't matter.
            record.set("weight", 1)

        return images, catalog, totalBox, keptCoaddInputs

    def _merge(self, maskedImages, bbox, wcs):
        """Merge the images that came from one tract into one larger image,
        ignoring NaN pixels and non-finite variance pixels from individual
        exposures.

        Parameters
        ----------
        maskedImages : `dict` [`lsst.afw.image.MaskedImage` or
                               `lsst.afw.image.Exposure`]
            Images to be merged into one larger bounding box.
        bbox : `lsst.geom.Box2I`
            Bounding box defining the image to merge into.
        wcs : `lsst.afw.geom.SkyWcs`
            WCS of all of the input images to set on the output image.

        Returns
        -------
        merged : `lsst.afw.image.MaskedImage`
            Merged image with all of the inputs at their respective bbox
            positions.
        count : `int`
            Count of the number of good pixels (those with positive weights)
            in the merged image.
        included : `list` [`int`]
            List of indexes of patches that were included in the merged
            result, to be used to trim the exposure catalog.
        """
        merged = afwImage.ExposureF(bbox, wcs)
        weights = afwImage.ImageF(bbox)
        included = []  # which patches were included in the result
        for i, (dataId, maskedImage) in enumerate(maskedImages.items()):
            # Only merge into the trimmed box, to save memory
            clippedBox = geom.Box2I(maskedImage.getBBox())
            clippedBox.clip(bbox)
            if clippedBox.area == 0:
                self.log.debug("%s does not overlap template region.", dataId)
                continue  # nothing in this image overlaps the output
            maskedImage = maskedImage.subset(clippedBox)
            # Catch both zero-value and NaN variance plane pixels
            good = (maskedImage.variance.array > 0) & (
                np.isfinite(maskedImage.variance.array)
            )
            weight = maskedImage.variance.array[good] ** (-0.5)
            bad = np.isnan(maskedImage.image.array) | ~good
            # Note that modifying the patch MaskedImage in place is fine;
            # we're throwing it away at the end anyway.
            maskedImage.image.array[bad] = 0.0
            maskedImage.variance.array[bad] = 0.0
            # Reset mask, too, since these pixels don't contribute to sum.
            maskedImage.mask.array[bad] = 0
            # Cannot use `merged.maskedImage *= weight` because that operator
            # multiplies the variance by the weight twice; in this case
            # `weight` are the exact values we want to scale by.
            maskedImage.image.array[good] *= weight
            maskedImage.variance.array[good] *= weight
            weights[clippedBox].array[good] += weight
            # Free memory before creating new large arrays
            del weight
            merged.maskedImage[clippedBox] += maskedImage
            included.append(i)

        good = weights.array > 0

        # Cannot use `merged.maskedImage /= weights` because that
        # operator divides the variance by the weight twice; in this case
        # `weights` are the exact values we want to scale by.
        weights = weights.array[good]
        merged.image.array[good] /= weights
        merged.variance.array[good] /= weights

        merged.mask.array[~good] |= merged.mask.getPlaneBitMask("NO_DATA")

        return merged, good.sum(), included

    def _makePsf(self, template, catalog, wcs):
        """Return a PSF containing the PSF at each of the input regions.

        Note that although this includes all the exposures from the catalog,
        the PSF knows which part of the template the inputs came from, so when
        evaluated at a given position it will not include inputs that never
        went in to those pixels.

        Parameters
        ----------
        template : `lsst.afw.image.Exposure`
            Generated template the PSF is for.
        catalog : `lsst.afw.table.ExposureCatalog`
            Catalog of exposures that went into the template that contains all
            of the input PSFs.
        wcs : `lsst.afw.geom.SkyWcs`
            WCS of the template, to warp the PSFs to.

        Returns
        -------
        coaddPsf : `lsst.meas.algorithms.CoaddPsf`
            The meta-psf constructed from all of the input catalogs.
        """
        # CoaddPsf centroid not only must overlap image, but must overlap the
        # part of image with data. Use centroid of region with data.
        boolmask = template.mask.array & template.mask.getPlaneBitMask("NO_DATA") == 0
        maskx = afwImage.makeMaskFromArray(boolmask.astype(afwImage.MaskPixel))
        centerCoord = afwGeom.SpanSet.fromMask(maskx, 1).computeCentroid()

        ctrl = self.config.coaddPsf.makeControl()
        coaddPsf = CoaddPsf(
            catalog, wcs, centerCoord, ctrl.warpingKernelName, ctrl.cacheSize
        )
        return coaddPsf

    def _makeGaussianPsf(self, template):
        """Return a Gaussian PSF with the width of the template CoaddPsf.

        Parameters
        ----------
        template : `lsst.afw.image.Exposure`
            Template with the CoaddPsf to approximate. The width is measured
            at the average position of the PSF, or averaged over a grid of
            positions if the PSF cannot be evaluated there.

        Returns
        -------
        psf : `lsst.afw.detection.GaussianPsf`
            Gaussian with the width of the template PSF.

        Raises
        ------
        lsst.afw.detection.InvalidPsfError
            Raised if the PSF cannot be evaluated at any grid position.
        """
        # The CoaddPsf is not defined where the template has no inputs, which
        # can include its average position.
        try:
            fwhm = getPsfFwhm(template.psf)
        except lsst.pex.exceptions.Exception:
            # Catch a broad range of exceptions, since some are C++ only
            # Catching:
            #  - lsst::geom::SingularTransformException
            #  - lsst.pex.exceptions.InvalidParameterError
            #  - lsst.pex.exceptions.RangeError
            self.log.info("Unable to evaluate PSF at the average position. "
                          "Evaluating PSF on a grid of points.")
            fwhm = evaluateMeanPsfFwhm(template,
                                       fwhmExposureBuffer=self.config.fwhmExposureBuffer,
                                       fwhmExposureGrid=self.config.fwhmExposureGrid)
        sigma = fwhm/gaussian_sigma_to_fwhm
        size = 2*int(np.ceil(_PSF_STAMP_SIGMAS*sigma)) + 1
        self.metadata["templatePsfSigma"] = float(sigma)
        self.log.info("Approximated the template PSF with a Gaussian of sigma %.3f pixels.", sigma)
        return afwDetection.GaussianPsf(size, size, sigma)

    def applyDcr(self, coadd, visitInfo, dcrCatalog, templateBBox=None, templateWcs=None):
        """Replace the DCR of the coadd with the DCR of the science visit, for
        each source in a DCR correction catalog.

        The sources in a coadd are smeared along the parallactic direction by
        the average DCR of all of the visits that went into it, while in the
        science image they are shifted by the DCR of that observation alone. For
        each modeled source this subtracts the model of the source as it appears
        in the coadd, and adds the model of the source as it would appear in
        this observation.

        Both models are the difference between the source and a source with the
        average spectrum, so a source with that spectrum is unchanged. The DCR
        that all sources have in common is left for the PSF-matching kernel,
        which has to correct it for the sources that are not in the catalog as
        well.

        Parameters
        ----------
        coadd : `lsst.afw.image.Exposure`
            One patch of the coadd, modified in place. Only the image plane is
            changed; the mask and variance planes are left alone.
        visitInfo : `lsst.afw.image.VisitInfo`
            Metadata of the science exposure the template is being built for,
            used to calculate the DCR of each subfilter.
        dcrCatalog : `lsst.afw.table.SourceCatalog`
            Catalog of sub-band fluxes and model footprints for this patch. Each
            source is represented by a pair of records sharing the same id: one
            with ``isCoaddModel`` set, whose footprint is the DCR-smeared model
            of the source in the coadd minus that of the average source, and one
            without, whose footprint is the model of the average source.
        templateBBox : `lsst.geom.Box2I`, optional
            Bounding box of the template that the coadd will be warped to. If
            supplied, sources that do not reach it are skipped.
        templateWcs : `lsst.afw.geom.SkyWcs`, optional
            WCS of the template. Required if ``templateBBox`` is supplied.

        Returns
        -------
        coadd : `lsst.afw.image.Exposure`
            The same coadd that was supplied, with the corrections applied.
        """
        if len(dcrCatalog) == 0:
            return coadd
        coaddBBox = coadd.getBBox()
        nSubfilters = self._getNumSubfilters(dcrCatalog)
        # The shift depends only on the observation and the coadd, so calculate
        # it once for the whole catalog. Use the subfilters that the catalog was
        # made with, which are evenly spaced and cover the whole band.
        wavelengths = [dcrCatalog[0][f"subfilterWavelength_{subfilter}"] for subfilter in range(nSubfilters)]
        bandwidth = nSubfilters*(wavelengths[1] - wavelengths[0])
        shiftedWavelength = np.mean(wavelengths) - self.config.dcrWavelengthShift
        dcrShift = self.config.dcrScale*np.array(calculateDcr(visitInfo, coadd.wcs, shiftedWavelength,
                                                              bandwidth, nSubfilters, bbox=coaddBBox))
        if not np.all(np.isfinite(dcrShift)):
            self.log.warning("DCR shifts are not all finite (%s); no DCR correction can be applied to"
                             " this patch. Check the wavelengths in the DCR correction catalog and the"
                             " exposure metadata.",
                             dcrShift)
            return coadd

        # The average source is the same for the whole catalog.
        averageWeights = np.array([dcrCatalog[0][f"averageWeight_{subfilter}"]
                                   for subfilter in range(nSubfilters)])

        if templateBBox is None:
            distances = np.zeros(len(dcrCatalog))
        else:
            distances = self._calculateDistances(dcrCatalog, templateBBox, templateWcs)

        # Each source has a second record holding the model of the source as it
        # appears in the coadd, which is what has to be subtracted.
        coaddModels = {record.getId(): record.getFootprint()
                       for record in dcrCatalog if record['isCoaddModel']}

        nBadWeights = 0
        worstWeightSum = 1.
        worstDeviation = 0.
        nUnpaired = 0
        nNotFinite = 0
        # Weights and models of the sources to correct, indexed on the shape of
        # their models so that those with the same shape are shifted together.
        sources = collections.defaultdict(list)
        for dcrRecord, distance in zip(dcrCatalog, distances):
            if dcrRecord['isCoaddModel']:
                continue
            footprint = dcrRecord.getFootprint()
            fpBBox = footprint.getBBox()
            # Allow for the footprint being rotated in the template.
            if distance > max(fpBBox.getDimensions()):
                continue
            subfilterWeights = np.array([dcrRecord[f'subfilterWeight_{subfilter}']
                                         for subfilter in range(nSubfilters)])
            # The correction only redistributes a source's flux between the
            # subfilters if both sets of weights sum to one. If they do not,
            # applying it would change the flux of the source in the template,
            # so leave the source uncorrected instead.
            # Note the inverted comparison: a NaN weight must fail this check,
            # and every direct comparison with NaN is False.
            weightSums = np.array([np.sum(subfilterWeights), np.sum(averageWeights)])
            deviation = np.max(np.abs(weightSums - 1))
            if not (deviation <= self.config.dcrWeightTolerance):
                nBadWeights += 1
                # Rank NaN weights above any finite deviation, so that they are
                # the ones reported as the worst offender.
                rank = np.inf if np.isnan(deviation) else deviation
                if rank > worstDeviation:
                    worstDeviation = rank
                    worstWeightSum = weightSums[np.argmax(np.abs(weightSums - 1))]
                continue
            coaddFootprint = coaddModels.get(dcrRecord.getId())
            if coaddFootprint is None or coaddFootprint.getBBox() != fpBBox:
                nUnpaired += 1
                continue
            if not fpBBox.overlaps(coaddBBox):
                self.log.debug("DCR correction footprint %s does not overlap the coadd; skipping.",
                               dcrRecord.getId())
                continue
            # ``fill`` must be set: it defaults to NaN, which would poison
            # every pixel of the bbox that is outside the footprint.
            averageModel = footprint.extractImage(fill=0.).array
            smearedModel = coaddFootprint.extractImage(fill=0.).array
            sources[averageModel.shape].append((subfilterWeights, fpBBox, averageModel, smearedModel))

        for shape, group in sources.items():
            weights, bboxes, averageModels, smearedModels = zip(*group)
            transfer = calculateDcrTransfer(dcrShift, averageWeights, shape)
            transforms = np.fft.rfft2(averageModels)*np.tensordot(weights, transfer, axes=1)
            corrections = np.fft.irfft2(transforms, s=shape) - smearedModels
            for fpBBox, correction in zip(bboxes, corrections):
                # Last check before the correction reaches the template: a
                # single non-finite pixel in either stored model would spread
                # over the whole footprint when it is shifted, and would then
                # be averaged into the template with full weight by `_merge`.
                if not np.all(np.isfinite(correction)):
                    nNotFinite += 1
                    continue
                image = afwImage.ImageF(fpBBox)
                image.array[:] = self.config.dcrModelScale*correction
                # The footprints were not necessarily measured on this coadd,
                # so they may extend past its edge. Only correct the pixels we
                # have; the rest of the source is handled by the neighboring
                # patch.
                bbox = fpBBox.clippedTo(coaddBBox)
                coadd.image[bbox] += image[bbox]

        if nNotFinite:
            self.log.warning(
                "Left %d sources uncorrected because their DCR correction was not finite; the model"
                " footprints in the DCR correction catalog contain NaN or infinite pixels.",
                nNotFinite,
            )
        if nUnpaired:
            self.log.warning(
                "Left %d sources uncorrected because they have no matching coadd model record;"
                " the DCR correction catalog should contain one record with `isCoaddModel` set"
                " and one without, on the same bbox, for every source.",
                nUnpaired,
            )
        if nBadWeights:
            self.log.warning(
                "Left %d of %d sources uncorrected because their subfilter weights do not sum to"
                " one (worst sum %g); the DCR correction would have changed their flux.",
                nBadWeights,
                len(dcrCatalog) - len(coaddModels),
                worstWeightSum,
            )
        return coadd

    @staticmethod
    def _calculateDistances(catalog, bbox, wcs):
        """Calculate how far outside of an image each source is.

        Parameters
        ----------
        catalog : `lsst.afw.table.SourceCatalog`
            Catalog of sources, with sky coordinates.
        bbox : `lsst.geom.Box2I`
            Bounding box of the image.
        wcs : `lsst.afw.geom.SkyWcs`
            WCS of the image.

        Returns
        -------
        distances : `numpy.ndarray`
            Distance of each source from the bounding box along the axis it is
            furthest outside on, in pixels. This is zero for sources inside,
            and for sources whose position is not known.
        """
        x, y = wcs.skyToPixelArray(np.array([record.getRa().asRadians() for record in catalog]),
                                   np.array([record.getDec().asRadians() for record in catalog]))
        return np.nanmax([np.zeros(len(catalog)), bbox.getMinX() - x, x - bbox.getMaxX(),
                          bbox.getMinY() - y, y - bbox.getMaxY()], axis=0)

    @staticmethod
    def _getNumSubfilters(dcrCatalog):
        """Return the number of subfilters that a DCR correction catalog was
        modeled with.

        Parameters
        ----------
        dcrCatalog : `lsst.afw.table.SourceCatalog`
            Catalog of sub-band fluxes and footprints for one patch.

        Returns
        -------
        nSubfilters : `int`
            Number of subfilters used to model the sources in the catalog.

        Raises
        ------
        RuntimeError
            If the records do not all use the same number of subfilters, or if
            the catalog is missing any of the corresponding fields.
        """
        nSubfilters = {int(record['numSubfilters']) for record in dcrCatalog}
        if len(nSubfilters) > 1:
            raise RuntimeError("DCR correction catalog mixes records with different numbers of "
                               f"subfilters: {sorted(nSubfilters)}.")
        nSubfilters = nSubfilters.pop()

        names = dcrCatalog.schema.getNames()
        missing = [f"{name}_{subfilter}" for subfilter in range(nSubfilters)
                   for name in ("subfilterWeight", "averageWeight", "subfilterWavelength")
                   if f"{name}_{subfilter}" not in names]
        if missing:
            raise RuntimeError(f"DCR correction catalog has numSubfilters={nSubfilters}, but is "
                               f"missing the fields {missing}.")
        return nSubfilters
