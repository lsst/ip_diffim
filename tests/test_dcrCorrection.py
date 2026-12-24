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
"""Tests of applying a DCR correction catalog when building a template.

The catalogs used here are built by hand rather than by running
``CalculateDcrCorrectionTask``, so that the expected result of the correction is
known analytically. The round trip from that task into this one is tested in
drp_tasks.
"""
import unittest
import unittest.mock

from astro_metadata_translator import makeObservationInfo
import astropy.units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord
from astropy.time import Time
import numpy as np
from scipy import ndimage, signal

import lsst.afw.coord as afwCoord
import lsst.afw.detection as afwDet
import lsst.afw.image as afwImage
import lsst.afw.table as afwTable
from lsst.afw.geom import SpanSet, Stencil, makeSkyWcs
from lsst.daf.base import DateTime
import lsst.geom as geom
from lsst.geom import degrees
from lsst.ip.diffim.dcrModel import calculateDcr
from lsst.ip.diffim.getTemplate import GetTemplateConfig, GetTemplateTask
import lsst.utils.tests


# LSST g band, using the same values as test_dcrModel.
EFFECTIVE_WAVELENGTH = 476.31
BANDWIDTH = 552. - 405.
N_SUBFILTERS = 3
# The sub-band flux fractions of the simulated source. These must sum to one,
# or `applyDcr` will refuse to correct the source.
SUBFILTER_WEIGHTS = np.array([0.45, 0.33, 0.22])
# The weights of the source whose DCR is left for the PSF-matching kernel.
AVERAGE_WEIGHTS = np.array([0.30, 0.34, 0.36])
SOURCE_FLUX = 1000.
PIXEL_SCALE = 0.2  # arcseconds/pixel
PSF_SIGMA = 2.  # pixels
BACKGROUND = 10.


def makeVisitInfo(elevation, hourAngle):
    """Make a visitInfo for an observation at a given elevation.

    Parameters
    ----------
    elevation : `float`
        Elevation of the observation, in degrees.
    hourAngle : `float`
        Earth rotation angle of the observation, in degrees. Varying this
        varies the parallactic angle, and so the direction of the DCR.

    Returns
    -------
    visitInfo : `lsst.afw.image.VisitInfo`
    """
    return afwImage.VisitInfo(
        boresightAzAlt=geom.SpherePoint(120*degrees, elevation*degrees),
        boresightRaDec=geom.SpherePoint(0*degrees, 0*degrees),
        era=hourAngle*degrees,
        boresightRotAngle=0*degrees,
        observatory=afwCoord.Observatory(-70.749417*degrees, -30.244633*degrees, 2663.),
        # Note that the pressure is in pascals, not millibars.
        weather=afwCoord.Weather(11.5, 73892., 20.),
        date=DateTime(60000., DateTime.MJD, DateTime.TAI),
    )


class DcrCorrectionTestCase(lsst.utils.tests.TestCase):
    """Tests of `GetTemplateTask.applyDcr`.

    A single point source is simulated as it would appear in each of a set of
    template visits and in one science visit. The coadd is the weighted mean of
    the template visits, so the correction has a known target: the appearance of
    the source in the science visit, except for the change that a source with the
    average weights would also need.
    """
    def setUp(self):
        self.size = 80
        self.bbox = geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(self.size, self.size))
        self.center = geom.Point2D(self.size//2, self.size//2)
        # The model footprints of the DCR correction catalog are square boxes
        # centered on the source, as produced by `CalculateDcrCorrectionTask`.
        self.footprintBox = geom.Box2I.makeCenteredBox(center=self.center,
                                                       size=geom.Extent2I(35, 35))
        self.wcs = makeSkyWcs(self.center, geom.SpherePoint(0*degrees, 0*degrees),
                              np.array([[-PIXEL_SCALE/3600, 0], [0, PIXEL_SCALE/3600]]))

        yy, xx = np.mgrid[0:self.size, 0:self.size]
        psf = np.exp(-((xx - self.center.getX())**2 + (yy - self.center.getY())**2)/(2*PSF_SIGMA**2))
        self.psf = psf/psf.sum()

        # A spread of airmass and parallactic angle, as a real coadd would have.
        self.templateVisitInfos = [makeVisitInfo(elevation, hourAngle)
                                   for elevation in (60., 45., 35.)
                                   for hourAngle in (20., 90., 150.)]
        self.scienceVisitInfo = makeVisitInfo(40., 100.)

        # The models the correction relates: the source and the average source
        # as they appear in the coadd.
        self.smearedModel = SOURCE_FLUX*np.mean([self._smear(visitInfo)
                                                 for visitInfo in self.templateVisitInfos], axis=0)
        self.averageModel = SOURCE_FLUX*np.mean([self._smear(visitInfo, AVERAGE_WEIGHTS)
                                                 for visitInfo in self.templateVisitInfos], axis=0)
        self.relativeModel = self.smearedModel - self.averageModel

    def _dcrShift(self, visitInfo):
        """The shift of each subfilter, relative to the average source."""
        shifts = np.array(calculateDcr(visitInfo, self.wcs, EFFECTIVE_WAVELENGTH, BANDWIDTH, N_SUBFILTERS))
        return shifts - AVERAGE_WEIGHTS @ shifts

    def _smear(self, visitInfo, weights=SUBFILTER_WEIGHTS):
        """The unit-flux appearance of the source in one visit."""
        return sum(weight*ndimage.shift(self.psf, shift)
                   for weight, shift in zip(weights, self._dcrShift(visitInfo)))

    def makeCoadd(self, bbox=None):
        """A coadd containing the DCR-smeared source on a flat background."""
        bbox = self.bbox if bbox is None else bbox
        coadd = afwImage.ExposureF(bbox)
        coadd.image.array[:] = BACKGROUND
        coadd.image.array += self.smearedModel[bbox.getBeginY():bbox.getEndY(),
                                               bbox.getBeginX():bbox.getEndX()]
        coadd.variance.array[:] = 1.
        coadd.setWcs(self.wcs)
        return coadd

    def makeSchema(self, nSubfilters=N_SUBFILTERS):
        schema = afwTable.SourceTable.makeMinimalSchema()
        schema.addField("numSubfilters", "F", doc="Number of DCR subfilters.")
        schema.addField("isCoaddModel", "Flag", doc="Is this the model of the source in the coadd?")
        for subfilter in range(nSubfilters):
            schema.addField(f"subfilterWeight_{subfilter}", "F", doc="Sub-band flux fraction.")
            schema.addField(f"averageWeight_{subfilter}", "F", doc="Average sub-band flux fraction.")
            schema.addField(f"subfilterWavelength_{subfilter}", "F", doc="Central wavelength (nm).")
        return schema

    def makeFootprint(self, array, spans=None, bbox=None):
        """A heavy footprint holding ``array`` over the model bounding box."""
        bbox = self.footprintBox if bbox is None else bbox
        maskedImage = afwImage.MaskedImageF(self.bbox)
        maskedImage.image.array[:] = array
        spans = SpanSet(bbox) if spans is None else spans
        return afwDet.HeavyFootprintF(afwDet.Footprint(spans), maskedImage)

    def makeCatalog(self, weights=SUBFILTER_WEIGHTS, unshifted=None, smeared=None,
                    paired=True, spans=None, coaddSpans=None, nSubfilters=N_SUBFILTERS,
                    sourceId=7, averageWeights=AVERAGE_WEIGHTS,
                    effectiveWavelength=EFFECTIVE_WAVELENGTH, bandwidth=BANDWIDTH):
        """A DCR correction catalog holding one source.

        Each source is a pair of records sharing an id: one holding the model
        of the average source and one, flagged ``isCoaddModel``, holding the
        model of the source as it appears in the coadd, relative to the average
        source.
        """
        unshifted = self.averageModel if unshifted is None else unshifted
        smeared = self.relativeModel if smeared is None else smeared
        catalog = afwTable.SourceCatalog(self.makeSchema(nSubfilters))
        wavelengths = effectiveWavelength + bandwidth*((np.arange(nSubfilters) + 0.5)/nSubfilters - 0.5)
        kinds = [(False, unshifted, spans)]
        if paired:
            kinds.append((True, smeared, coaddSpans if coaddSpans is not None else spans))
        for isCoaddModel, array, recordSpans in kinds:
            record = catalog.addNew()
            record.setId(sourceId)
            record["isCoaddModel"] = isCoaddModel
            record["numSubfilters"] = nSubfilters
            for subfilter, (weight, average) in enumerate(zip(weights, averageWeights)):
                record[f"subfilterWeight_{subfilter}"] = weight
                record[f"averageWeight_{subfilter}"] = average
                record[f"subfilterWavelength_{subfilter}"] = wavelengths[subfilter]
            record.setFootprint(self.makeFootprint(array, spans=recordSpans))
            record.setCoord(self.wcs.pixelToSky(self.center))
        return catalog

    def makeTask(self, **configOverrides):
        config = GetTemplateConfig()
        config.useDcrCorrection = True
        for name, value in configOverrides.items():
            setattr(config, name, value)
        return GetTemplateTask(config=config)

    def applyDcr(self, catalog, coadd=None, task=None, visitInfo=None):
        """Apply a correction and return the coadd image before and after."""
        coadd = self.makeCoadd() if coadd is None else coadd
        task = self.makeTask() if task is None else task
        visitInfo = self.scienceVisitInfo if visitInfo is None else visitInfo
        before = coadd.image.array.copy()
        task.applyDcr(coadd, visitInfo, catalog)
        return before, coadd.image.array

    def subtractionResidual(self, image):
        """Significance of the source in the difference between a template and
        the science image, as a fraction of its flux.

        The matching kernel is the one that turns the average source in the
        template into the average source in the science image. Rather than solve
        for it, convolve each image with the average source of the other. The
        PSF is about as wide as that convolution, so this is the scale on which
        a residual would be detected as a spurious source.
        """
        scienceAverage = self._smear(self.scienceVisitInfo, AVERAGE_WEIGHTS)
        residual = (signal.fftconvolve(image - BACKGROUND, scienceAverage, mode="same")
                    - signal.fftconvolve(self._smear(self.scienceVisitInfo), self.averageModel, mode="same"))
        box = self.footprintBox
        region = (slice(box.getBeginY(), box.getEndY()), slice(box.getBeginX(), box.getEndX()))
        return np.abs(residual[region]).max()/np.sqrt((scienceAverage**2).sum())/SOURCE_FLUX

    def assertUncorrected(self, before, after):
        self.assertImagesEqual(afwImage.ImageF(before), afwImage.ImageF(after))

    def assertSkipped(self, catalog, reason, **kwargs):
        """Apply a correction that should be skipped, and check why.

        Several different guards can leave a source uncorrected, so asserting
        that the coadd is unchanged is not enough on its own to show that the
        intended one rejected it.
        """
        with self.assertLogs("lsst.getTemplate", level="WARNING") as logs:
            before, after = self.applyDcr(catalog, **kwargs)
        self.assertUncorrected(before, after)
        self.assertTrue(np.all(np.isfinite(after)))
        self.assertTrue(any(reason in message for message in logs.output),
                        msg=f"{reason!r} not found in {logs.output}")

    # -----------------------------------------------------------------
    # Correctness
    # -----------------------------------------------------------------
    def testCorrectsToScienceVisit(self):
        """The corrected coadd matches the appearance of the source in the
        science visit, after the change that the average source needs.

        This is what distinguishes correcting with the model of the average
        source from re-shifting the model of the source in the coadd, which
        would apply the DCR of the template visits and of the science visit on
        top of each other.
        """
        before, after = self.applyDcr(self.makeCatalog())
        self.assertGreater(self.subtractionResidual(before), 5e-3)
        self.assertLess(self.subtractionResidual(after), 3e-4)

    def testAverageSourceUnchanged(self):
        """A source with the average weights is left for the matching kernel."""
        before, after = self.applyDcr(self.makeCatalog(weights=AVERAGE_WEIGHTS,
                                                       smeared=np.zeros_like(self.smearedModel)))
        self.assertFloatsAlmostEqual(after, before, atol=1e-4)

    def testFluxConserved(self):
        """Redistributing a source between subfilters does not change its flux.

        The model is not perfectly contained in its bounding box, so a small
        amount of flux is lost when it is shifted.
        """
        before, after = self.applyDcr(self.makeCatalog())
        self.assertFloatsAlmostEqual(after.sum(), before.sum(), rtol=1e-4)

    def testModelScaleInterpolates(self):
        """``dcrModelScale`` scales the correction from none to all of it."""
        _, full = self.applyDcr(self.makeCatalog())
        before, none = self.applyDcr(self.makeCatalog(), task=self.makeTask(dcrModelScale=0.))
        self.assertUncorrected(before, none)
        _, half = self.applyDcr(self.makeCatalog(), task=self.makeTask(dcrModelScale=0.5))
        self.assertFloatsAlmostEqual(half, before + 0.5*(full - before), atol=1e-5)

    def testCatalogWavelengths(self):
        """The shifts are calculated for the subfilters of the catalog."""
        before, narrow = self.applyDcr(self.makeCatalog(bandwidth=BANDWIDTH/2))
        _, scaled = self.applyDcr(self.makeCatalog(), task=self.makeTask(dcrScale=0.5))
        self.assertGreater(np.abs(narrow - before).max(), 1.)
        self.assertFloatsAlmostEqual(narrow, scaled, atol=0.1*np.abs(narrow - before).max())

    def testDcrScaleZero(self):
        """With no shift, the source looks the same as the average source."""
        before, after = self.applyDcr(self.makeCatalog(), task=self.makeTask(dcrScale=0.))
        box = self.footprintBox
        region = (slice(box.getBeginY(), box.getEndY()), slice(box.getBeginX(), box.getEndX()))
        expected = (BACKGROUND + self.averageModel)[region]
        self.assertFloatsAlmostEqual(after[region], expected, atol=1e-4)
        self.assertGreater(np.abs(before[region] - expected).max(), 1.)

    def testEmptyCatalog(self):
        """A catalog with no sources leaves the coadd untouched."""
        empty = afwTable.SourceCatalog(self.makeSchema())
        before, after = self.applyDcr(empty)
        self.assertUncorrected(before, after)

    # -----------------------------------------------------------------
    # Footprint bookkeeping
    # -----------------------------------------------------------------
    def testNonRectangularFootprint(self):
        """A footprint that does not fill its bounding box introduces no NaNs.

        The pixels of the bounding box that are outside the footprint must be
        filled with zeros; the default fill value is NaN, which would spread
        over the whole footprint when the model is shifted.
        """
        circle = SpanSet.fromShape(8, Stencil.CIRCLE,
                                   offset=(int(self.center.getX()), int(self.center.getY())))
        before, after = self.applyDcr(self.makeCatalog(spans=circle))
        self.assertTrue(np.all(np.isfinite(after)))
        self.assertFalse(np.array_equal(before, after))

    def testFootprintStraddlingEdge(self):
        """A model that extends past the edge of the coadd is clipped."""
        narrow = geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(self.size//2 + 4, self.size))
        before, after = self.applyDcr(self.makeCatalog(), coadd=self.makeCoadd(bbox=narrow))
        self.assertTrue(np.all(np.isfinite(after)))
        self.assertFalse(np.array_equal(before, after))

    def testFootprintOffCoadd(self):
        """A model that does not overlap the coadd at all is skipped."""
        corner = geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(10, 10))
        before, after = self.applyDcr(self.makeCatalog(), coadd=self.makeCoadd(bbox=corner))
        self.assertUncorrected(before, after)

    def testDifferentSizes(self):
        """Models of different sizes can be mixed in one catalog."""
        catalog = self.makeCatalog(sourceId=1)
        small = SpanSet(geom.Box2I.makeCenteredBox(self.center, geom.Extent2I(25, 31)))
        catalog.extend(self.makeCatalog(sourceId=2, spans=small), deep=True)
        before, both = self.applyDcr(catalog)
        _, first = self.applyDcr(self.makeCatalog())
        _, second = self.applyDcr(self.makeCatalog(spans=small))
        self.assertFloatsAlmostEqual(both - before, first + second - 2*before, atol=1e-3)

    def testSourceOffTemplate(self):
        """Only the sources that reach the template are corrected."""
        catalog = self.makeCatalog()
        # A template that is rotated from the coadd, to check that positions
        # are compared in the pixels of the template.
        angle = np.deg2rad(30.)
        rotation = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
        wcs = makeSkyWcs(geom.Point2D(500, 700), geom.SpherePoint(0*degrees, 0*degrees),
                         PIXEL_SCALE/3600*rotation)
        for offset, corrected in ((0, True), (60, True), (100, False), (1000, False)):
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                with self.subTest(offset=offset, direction=(dx, dy)):
                    box = geom.Box2I.makeCenteredBox(geom.Point2D(500 + offset*dx, 700 + offset*dy),
                                                     geom.Extent2I(101, 101))
                    coadd = self.makeCoadd()
                    before = coadd.image.array.copy()
                    self.makeTask().applyDcr(coadd, self.scienceVisitInfo, catalog, box, wcs)
                    self.assertEqual(np.array_equal(before, coadd.image.array), not corrected)
        # A source with no coordinates might be on the template.
        for record in catalog:
            record.setCoord(geom.SpherePoint(np.nan, np.nan, degrees))
        before = coadd.image.array.copy()
        self.makeTask().applyDcr(coadd, self.scienceVisitInfo, catalog, box, wcs)
        self.assertFalse(np.array_equal(before, coadd.image.array))

    # -----------------------------------------------------------------
    # Malformed input
    # -----------------------------------------------------------------
    def testUnpairedRecord(self):
        """A source with no coadd model record is left uncorrected."""
        self.assertSkipped(self.makeCatalog(paired=False), "no matching coadd model record")

    def testMismatchedPairBBox(self):
        """A pair whose two models cover different regions is left alone."""
        shifted = geom.Box2I.makeCenteredBox(center=geom.Point2D(self.center.getX() + 3,
                                                                 self.center.getY()),
                                             size=geom.Extent2I(35, 35))
        self.assertSkipped(self.makeCatalog(coaddSpans=SpanSet(shifted)),
                           "no matching coadd model record")

    def testBadWeightSum(self):
        """Weights that do not sum to one would change the flux of the source,
        so the source is left uncorrected.
        """
        for weights in ([0.3, 0.3, 0.2], [0.5, 0.4, 0.35]):
            with self.subTest(weights=weights):
                self.assertSkipped(self.makeCatalog(weights=weights),
                                   "weights do not sum to one")
                self.assertSkipped(self.makeCatalog(averageWeights=weights),
                                   "weights do not sum to one")

    def testWeightSumTolerance(self):
        """Weights are accepted or rejected either side of the tolerance."""
        task = self.makeTask(dcrWeightTolerance=1e-3)
        for offset, corrected in ((9e-4, True), (1.1e-3, False)):
            with self.subTest(offset=offset):
                weights = SUBFILTER_WEIGHTS.copy()
                weights[0] += offset
                before, after = self.applyDcr(self.makeCatalog(weights=weights), task=task)
                self.assertEqual(not np.array_equal(before, after), corrected)

    def testNonFiniteWeights(self):
        """A NaN or infinite weight must fail the check on the weight sum."""
        for badValue in (np.nan, np.inf):
            with self.subTest(value=badValue):
                weights = SUBFILTER_WEIGHTS.copy()
                weights[1] = badValue
                self.assertSkipped(self.makeCatalog(weights=weights),
                                   "weights do not sum to one")
                self.assertSkipped(self.makeCatalog(averageWeights=weights),
                                   "weights do not sum to one")

    def testNonFiniteModel(self):
        """A single bad pixel in a model does not reach the coadd."""
        for isCoaddModel in (False, True):
            with self.subTest(isCoaddModel=isCoaddModel):
                bad = (self.relativeModel if isCoaddModel else self.averageModel).copy()
                bad[int(self.center.getY()), int(self.center.getX())] = np.nan
                kwargs = {"smeared": bad} if isCoaddModel else {"unshifted": bad}
                self.assertSkipped(self.makeCatalog(**kwargs), "was not finite")

    def testNonFiniteWavelength(self):
        """Wavelengths that give non-finite shifts stop the correction."""
        coadd = self.makeCoadd()
        before = coadd.image.array.copy()
        with self.assertLogs("lsst.getTemplate", level="WARNING") as logs:
            self.makeTask().applyDcr(coadd, self.scienceVisitInfo,
                                     self.makeCatalog(effectiveWavelength=np.nan))
        self.assertUncorrected(before, coadd.image.array)
        self.assertTrue(any("DCR shifts are not all finite" in message for message in logs.output))

    def testMixedGoodAndBad(self):
        """A malformed source does not stop the others being corrected."""
        good = self.makeCatalog(sourceId=1)
        bad = self.makeCatalog(weights=[0.3, 0.3, 0.2], sourceId=2)
        combined = afwTable.SourceCatalog(self.makeSchema())
        combined.extend(good)
        combined.extend(bad)
        before, after = self.applyDcr(combined)
        _, onlyGood = self.applyDcr(good)
        self.assertFloatsAlmostEqual(after, onlyGood, atol=1e-6)

    # -----------------------------------------------------------------
    # Reading the number of subfilters
    # -----------------------------------------------------------------
    def testGetNumSubfilters(self):
        """The number of subfilters is read from the catalog."""
        task = self.makeTask()
        self.assertEqual(task._getNumSubfilters(self.makeCatalog()), N_SUBFILTERS)

    def testMixedNumSubfilters(self):
        """Records that disagree about the number of subfilters are an error."""
        catalog = self.makeCatalog()
        catalog[1]["numSubfilters"] = N_SUBFILTERS - 1
        with self.assertRaises(RuntimeError):
            self.makeTask()._getNumSubfilters(catalog)

    def testMissingWeightField(self):
        """A catalog missing any of the columns of a subfilter is an error."""
        catalog = self.makeCatalog(weights=SUBFILTER_WEIGHTS[:2], nSubfilters=2)
        for record in catalog:
            record["numSubfilters"] = N_SUBFILTERS
        with self.assertRaises(RuntimeError):
            self.makeTask()._getNumSubfilters(catalog)


class DcrCorrectionInterfaceTestCase(lsst.utils.tests.TestCase):
    """Tests of the task interface around the DCR correction."""

    def testConnectionsDcrOff(self):
        """With the correction disabled, the DCR inputs are not requested."""
        config = GetTemplateConfig()
        connections = config.connections.ConnectionsClass(config=config)
        self.assertEqual(set(connections.inputs), {"detector", "wcs", "skyMap", "coaddExposures"})

    def testConnectionsDcrOn(self):
        """With the correction enabled, the DCR inputs are added."""
        config = GetTemplateConfig()
        config.useDcrCorrection = True
        connections = config.connections.ConnectionsClass(config=config)
        self.assertEqual(set(connections.inputs),
                         {"detector", "wcs", "skyMap", "coaddExposures",
                          "visitInfo", "dcrCorrectionCatalogs"})
        # A template can still be made if no patch has a catalog.
        self.assertEqual(connections.dcrCorrectionCatalogs.minimum, 0)

    def testConnectionsDcrFuture(self):
        """The future image format supplies the metadata in another form."""
        config = GetTemplateConfig()
        config.useDcrCorrection = True
        config.output_image_type = "future"
        connections = config.connections.ConnectionsClass(config=config)
        self.assertEqual(set(connections.inputs),
                         {"detector", "wcs", "skyMap", "coaddExposures",
                          "obs_info", "dcrCorrectionCatalogs"})

    def testRunQuantumFuture(self):
        """The VisitInfo is made from the metadata of the future format."""
        location = EarthLocation(lat=-30.244633*u.degree, lon=-70.749417*u.degree, height=2663.*u.m)
        time = Time(60000., format="mjd", scale="tai")
        altaz = SkyCoord(alt=50.*u.degree, az=120.*u.degree, frame=AltAz(obstime=time, location=location))
        obsInfo = makeObservationInfo(location=location, datetime_begin=time, datetime_end=time,
                                      altaz_begin=altaz, tracking_radec=altaz.icrs,
                                      temperature=11.5*u.deg_C, pressure=73892.*u.pascal,
                                      relative_humidity=20.)
        config = GetTemplateConfig()
        config.useDcrCorrection = True
        config.output_image_type = "future"
        task = GetTemplateTask(config=config)
        butlerQC = unittest.mock.MagicMock()
        butlerQC.get.return_value = {"detector": unittest.mock.MagicMock(), "wcs": None, "skyMap": None,
                                     "coaddExposures": [], "obs_info": obsInfo,
                                     "dcrCorrectionCatalogs": []}
        # Only the inputs that are passed to `run` are of interest.
        with unittest.mock.patch.object(task, "getExposures"), \
                unittest.mock.patch.object(task, "run", side_effect=StopIteration) as run:
            with self.assertRaises(StopIteration):
                task.runQuantum(butlerQC, None, unittest.mock.MagicMock())
        visitInfo = run.call_args.kwargs["visitInfo"]
        self.assertFloatsAlmostEqual(visitInfo.boresightAzAlt.getLatitude().asDegrees(), 50., rtol=1e-6)
        self.assertFloatsAlmostEqual(visitInfo.weather.getAirPressure(), 73892., rtol=1e-6)

    def testCatalogNameWithFakes(self):
        """The catalog has the name that CalculateDcrCorrectionTask writes."""
        config = GetTemplateConfig()
        config.useDcrCorrection = True
        config.connections.fakesType = "fakes_"
        connections = config.connections.ConnectionsClass(config=config)
        self.assertEqual(connections.dcrCorrectionCatalogs.name, "fakes_dcr_correction_catalog")

    def testRunRequiresVisitInfo(self):
        """Asking for a correction without the metadata needed to calculate the
        DCR is an error, rather than a correction quietly not applied.
        """
        config = GetTemplateConfig()
        config.useDcrCorrection = True
        task = GetTemplateTask(config=config)
        with self.assertRaises(ValueError):
            task.run(coaddExposureHandles={}, bbox=geom.Box2I(), wcs=None, dataIds={},
                     physical_filter="g", dcrCorrectionHandles={0: []})


def setup_module(module):
    lsst.utils.tests.init()


class MemoryTestCase(lsst.utils.tests.MemoryTestCase):
    pass


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
