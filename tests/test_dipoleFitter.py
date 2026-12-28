#
# LSST Data Management System
# Copyright 2008-2017 AURA/LSST.
#
# This product includes software developed by the
# LSST Project (http://www.lsst.org/).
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
# You should have received a copy of the LSST License Statement and
# the GNU General Public License along with this program.  If not,
# see <https://www.lsstcorp.org/LegalNotices/>.

"""Tests of the DipoleFitAlgorithm and its related tasks and plugins.

Each test generates a fake image with two synthetic dipoles as input data.
"""
import unittest

import numpy as np

import lsst.geom
import lsst.utils.tests
import lsst.afw.detection as afwDetection
import lsst.afw.geom as afwGeom
import lsst.afw.image as afwImage
import lsst.afw.table as afwTable
from lsst.ip.diffim.dipoleFitTask import (DipoleFitAlgorithm, DipoleFitTask, DipoleModel)
import utils


def reversePeaks(footprint):
    """Reverse the order of the peaks of a footprint.

    Parameters
    ----------
    footprint : `lsst.afw.detection.Footprint`
        Footprint to modify in place.
    """
    peaks = footprint.getPeaks()
    reordered = afwDetection.PeakCatalog(peaks.table)
    reordered.extend(list(peaks)[::-1])
    peaks.clear()
    footprint.setPeakCatalog(reordered)


class DipoleTestImage:
    """Create a test dipole image and store the parameters used to make it,
    for comparison with the fitted results.

    Parameters
    ----------
    xc, yc : `list` [`float`]
        x, y coordinate (pixels) of center(s) of input dipole(s).
    flux: `list` [`float`]
        Flux(es) of input dipole(s).
    gradientParams : `tuple`
        Tuple with three parameters for linear background gradient.
    offsets : `list` [`float`]
        Pixel coordinates between lobes of dipoles.
    """

    def __init__(self, xc=None, yc=None, flux=None, offsets=None, gradientParams=None, edgeWidth=None):
        self.xc = xc if xc is not None else [65.3, 24.2]
        self.yc = yc if yc is not None else [38.6, 78.5]
        self.offsets = offsets if offsets is not None else np.array([-2., 2.])
        self.flux = flux if flux is not None else [2500., 2345.]
        self.gradientParams = gradientParams if gradientParams is not None else [10., 3., 5.]
        self.edgeWidth = edgeWidth if edgeWidth is not None else 8

        # The default tolerance for comparisons of fitted parameters with input values.
        # Given the noise in the input images (default noise value of 2.), this is a
        # useful test of algorithm robustness, and will guard against future regressions.
        self.rtol = 0.01

        self.generateTestImage()

    def generateTestImage(self):
        self.testImage = utils.DipoleTestImage(
            w=100, h=100,
            xcenPos=self.xc + self.offsets,
            ycenPos=self.yc + self.offsets,
            xcenNeg=self.xc - self.offsets,
            ycenNeg=self.yc - self.offsets,
            flux=self.flux, fluxNeg=self.flux,
            noise=2.,  # Note the input noise - this affects the relative tolerances used.
            gradientParams=self.gradientParams,
            edgeWidth=self.edgeWidth)


class DipoleFitTest(lsst.utils.tests.TestCase):
    """A test case for separately testing the dipole fit algorithm
    directly, and the single frame measurement.

    In each test, create a simulated diffim with two dipoles, noise,
    and a linear background gradient in the pre-sub images then
    compare the input fluxes/centroids with the fitted results.
    """

    def testDipoleAlgorithm(self):
        """Test the dipole fitting algorithm directly (fitDipole()).

        Test that the resulting fluxes/centroids are very close to the
        input values for both dipoles in the image.
        """
        dipoleTestImage = DipoleTestImage()
        catalog = dipoleTestImage.testImage.detectDipoleSources(minBinSize=32)

        for s in catalog:
            fp = s.getFootprint()
            self.assertTrue(len(fp.getPeaks()) == 2)

        self._checkAlgorithmOutput(dipoleTestImage, catalog)

    def testDipoleAlgorithmNegativePeakFirst(self):
        """Test that the fit is the same when the negative peak of each dipole
        comes before the positive peak.
        """
        dipoleTestImage = DipoleTestImage()
        catalog = dipoleTestImage.testImage.detectDipoleSources(minBinSize=32)

        for s in catalog:
            reversePeaks(s.getFootprint())
            self.assertLess(s.getFootprint().getPeaks()[0].getPeakValue(), 0)

        self._checkAlgorithmOutput(dipoleTestImage, catalog)

    def testDipoleAlgorithmPixelBoundary(self):
        """Test that the centroid errors do not depend on where the lobes are
        relative to the boundary between two pixels.

        The PSF image moves by a whole pixel at the boundary, so derivatives
        of the model must not be calculated from positions on both sides.
        """
        rng = np.random.default_rng(5)
        flux = 2500.
        bbox = lsst.geom.Box2I(lsst.geom.Point2I(10, 20), lsst.geom.Extent2I(40, 36))
        psf = afwDetection.GaussianPsf(17, 17, 2.0)
        # The noise must be low enough for the fitted positions to follow the
        # shifts.
        noise = rng.normal(0, 1e-3, (2, bbox.height, bbox.width))

        schema = afwTable.SourceTable.makeMinimalSchema()
        source = afwTable.SourceCatalog(schema).addNew()
        footprint = afwDetection.Footprint(afwGeom.SpanSet(bbox))
        footprint.addPeak(32, 40, 100.)
        footprint.addPeak(28, 36, -100.)
        source.setFootprint(footprint)

        errors = []
        for shift in np.linspace(-1e-4, 1e-4, 21):
            # All coordinates of both lobes are half-integers without a shift.
            posCentroid = lsst.geom.Point2D(32.5 + shift, 40.5 + shift)
            negCentroid = lsst.geom.Point2D(28.5 + shift, 36.5 + shift)
            images = []
            for centroid, lobeNoise in zip((posCentroid, negCentroid), noise):
                exposure = afwImage.ExposureF(bbox)
                exposure.setPsf(psf)
                exposure.image = DipoleModel().makeStarModel(bbox, psf, centroid.x, centroid.y, flux)
                exposure.image.array += lobeNoise
                exposure.variance.array[:] = 1e-6
                images.append(exposure)
            diffim = images[0].clone()
            diffim.image -= images[1].image

            result, _ = DipoleFitAlgorithm(diffim, *images).fitDipole(
                source, rel_weight=0.5, fitBackground=0, separateNegParams=False)
            self.assertPairsAlmostEqual(result.posCentroid.getCentroid(), posCentroid, maxDiff=5e-5)
            self.assertPairsAlmostEqual(result.negCentroid.getCentroid(), negCentroid, maxDiff=5e-5)
            # The errors are scaled by the scatter of the residuals, which is
            # larger if the fitted and true positions are on different sides
            # of the boundary because the noise is so low.
            errors.append(np.array([result.posCentroid.xErr, result.posCentroid.yErr,
                                    result.negCentroid.xErr, result.negCentroid.yErr,
                                    result.centroid.xErr, result.centroid.yErr])/np.sqrt(result.redChi2))
        errors = np.array(errors)
        self.assertFloatsAlmostEqual(errors, np.broadcast_to(np.median(errors, axis=0), errors.shape),
                                     rtol=0.05)

    def _checkAlgorithmOutput(self, dipoleTestImage, catalog):
        """Fit each dipole in ``catalog`` and compare the resulting
        fluxes/centroids with the input values.

        Parameters
        ----------
        dipoleTestImage : `DipoleTestImage`
            Image that was generated for the test.
        catalog : `lsst.afw.table.SourceCatalog`
            Sources detected on the test image.
        """
        # Display (plot) the output dipole thumbnails with matplotlib.
        display = False
        # Be verbose during fitting, including the lmfit internal details.
        verbose = False

        rtol = dipoleTestImage.rtol
        offsets = dipoleTestImage.offsets
        testImage = dipoleTestImage.testImage
        for i, s in enumerate(catalog):
            alg = DipoleFitAlgorithm(testImage.diffim, testImage.posImage, testImage.negImage)
            result, _ = alg.fitDipole(
                s, rel_weight=0.5, separateNegParams=False,
                verbose=verbose, display=display)

            self.assertFloatsAlmostEqual((result.posFlux.instFlux + abs(result.negFlux.instFlux))/2.,
                                         dipoleTestImage.flux[i], rtol=rtol)
            self.assertFloatsAlmostEqual(result.posCentroid.x, dipoleTestImage.xc[i] + offsets[i], rtol=rtol)
            self.assertFloatsAlmostEqual(result.posCentroid.y, dipoleTestImage.yc[i] + offsets[i], rtol=rtol)
            self.assertFloatsAlmostEqual(result.negCentroid.x, dipoleTestImage.xc[i] - offsets[i], rtol=rtol)
            self.assertFloatsAlmostEqual(result.negCentroid.y, dipoleTestImage.yc[i] - offsets[i], rtol=rtol)

    def _runDetection(self, dipoleTestImage, maxFootprintArea=None, editFootprint=None):
        """Run 'diaSource' detection on the diffim, including merging of
        positive and negative sources.

        Then run DipoleFitTask on the image and return the resulting catalog.
        If ``editFootprint`` is given, it is called with the footprint of
        each source before the sources are measured.
        """
        # Create the various tasks and schema -- avoid code reuse.
        testImage = dipoleTestImage.testImage
        detectTask, schema = testImage.detectDipoleSources(doMerge=False, minBinSize=32)

        config = DipoleFitTask.ConfigClass()
        # Also run the older C++ DipoleFlux algorithm for comparison purposes.
        config.plugins.names |= ["ip_diffim_PsfDipoleFlux"]
        if maxFootprintArea:
            config.plugins["ip_diffim_DipoleFit"].maxFootprintArea = maxFootprintArea
        measureTask = DipoleFitTask(schema=schema, config=config)

        table = afwTable.SourceTable.make(schema)
        detectResult = detectTask.run(table, testImage.diffim)
        fpSet = detectResult.positive
        fpSet.merge(detectResult.negative, 2, 2, False)
        sources = afwTable.SourceCatalog(table)
        fpSet.makeSources(sources)
        if editFootprint is not None:
            for source in sources:
                editFootprint(source.getFootprint())

        measureTask.run(sources, testImage.diffim, testImage.posImage, testImage.negImage)
        return sources

    def _checkTaskOutput(self, dipoleTestImage, sources, noPreImages=False):
        """Compare the fluxes/centroids in `sources` are entered
        into the correct slots of the catalog, and have values that
        are very close to the input values for both dipoles in the
        image.

        Also test that the resulting fluxes are close to those
        generated by the existing ip_diffim_DipoleMeasurement task
        (PsfDipoleFit).

        Parameters
        ----------
        dipoleTestImage : `DipoleTestImage`
            Image that was generated for the test.
        sources : `lsst.afw.table.SourceCatalog`
            Source catalog measured on the test image.
        noPreImages : bool, optional
            Set to True if there were no positive/negative images generated
            for the test, to use much looser uncertainty tolerances.
        """
        rtol = dipoleTestImage.rtol
        offsets = dipoleTestImage.offsets
        for i, record in enumerate(sources):
            self.assertFloatsAlmostEqual((record['ip_diffim_DipoleFit_pos_instFlux']
                                          + abs(record['ip_diffim_DipoleFit_neg_instFlux']))/2.,
                                         dipoleTestImage.flux[i], rtol=rtol)
            self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_pos_x'],
                                         dipoleTestImage.xc[i] + offsets[i], rtol=rtol)
            self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_pos_y'],
                                         dipoleTestImage.yc[i] + offsets[i], rtol=rtol)
            self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_neg_x'],
                                         dipoleTestImage.xc[i] - offsets[i], rtol=rtol)
            self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_neg_y'],
                                         dipoleTestImage.yc[i] - offsets[i], rtol=rtol)

            # check uncertainties
            # TODO: how to compute the correct uncertainty to test here?
            # self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_instFluxErr'],
            #                              ???, rtol=rtol)
            # emperical uncertainty values: not clear how to compute proper expected values.
            with self.subTest(i=repr(i), type="pos_xErr"):
                self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_pos_xErr'],
                                             .53*record["base_SdssCentroid_xErr"],
                                             rtol=0.1 if not noPreImages else 0.5)
            with self.subTest(i=repr(i), type="pos_yErr"):
                self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_pos_yErr'],
                                             .53*record["base_SdssCentroid_yErr"],
                                             rtol=0.1 if not noPreImages else 0.5)
            with self.subTest(i=repr(i), type="neg_xErr"):
                self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_neg_xErr'],
                                             .53*record["base_SdssCentroid_xErr"],
                                             rtol=0.1 if not noPreImages else 0.5)
            with self.subTest(i=repr(i), type="neg_yErr"):
                self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_neg_yErr'],
                                             .53*record["base_SdssCentroid_yErr"],
                                             rtol=0.1 if not noPreImages else 0.5)
            # NOTE: these are smaller than the positive/negative uncertainties,
            # because the of those covariance is negative!
            with self.subTest(i=repr(i), type="xErr"):
                self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_xErr'],
                                             .34*record["base_SdssCentroid_xErr"],
                                             rtol=0.06 if not noPreImages else 0.5)
            with self.subTest(i=repr(i), type="yErr"):
                self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_yErr'],
                                             .35*record["base_SdssCentroid_yErr"],
                                             rtol=0.06 if not noPreImages else 0.5)

            # Note this is dependent on the noise (variance) being realistic in the image.
            # otherwise it throws off the chi2 estimate, which is used for classification:
            self.assertTrue(record['ip_diffim_DipoleFit_classification'])

            # compare to the original ip_diffim_PsfDipoleFlux measurements
            # result2 = record.extract("ip_diffim_PsfDipoleFlux*")
            self.assertFloatsAlmostEqual((record['ip_diffim_DipoleFit_pos_instFlux']
                                          + abs(record['ip_diffim_DipoleFit_neg_instFlux']))/2.,
                                         (record['ip_diffim_PsfDipoleFlux_pos_instFlux']
                                          + abs(record['ip_diffim_PsfDipoleFlux_neg_instFlux']))/2.,
                                         rtol=rtol)
            self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_pos_x'],
                                         record['ip_diffim_PsfDipoleFlux_pos_centroid_x'],
                                         rtol=rtol)
            self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_pos_y'],
                                         record['ip_diffim_PsfDipoleFlux_pos_centroid_y'],
                                         rtol=rtol)
            self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_neg_x'],
                                         record['ip_diffim_PsfDipoleFlux_neg_centroid_x'],
                                         rtol=rtol)
            self.assertFloatsAlmostEqual(record['ip_diffim_DipoleFit_neg_y'],
                                         record['ip_diffim_PsfDipoleFlux_neg_centroid_y'],
                                         rtol=rtol)

    def testDipoleTask(self):
        """Test the dipole fitting singleFramePlugin.

        Test that the resulting fluxes/centroids are entered into the
        correct slots of the catalog, and have values that are very
        close to the input values for both dipoles in the image.

        Also test that the resulting fluxes are close to those
        generated by the existing ip_diffim_DipoleMeasurement task
        (PsfDipoleFit).
        """
        dipoleTestImage = DipoleTestImage()
        sources = self._runDetection(dipoleTestImage)
        self._checkTaskOutput(dipoleTestImage, sources)

    def testDipoleTaskExtraPeak(self):
        """Test that a dipole is fit when a faint positive peak comes after
        the peaks of its two lobes.
        """
        def addFaintPeak(footprint):
            peak = footprint.getPeaks()[0]
            footprint.addPeak(peak.getFx() + 1, peak.getFy(), 0.01*peak.getPeakValue())

        dipoleTestImage = DipoleTestImage()
        sources = self._runDetection(dipoleTestImage, editFootprint=addFaintPeak)

        for i, record in enumerate(sources):
            peakValues = [peak.getPeakValue() for peak in record.getFootprint().getPeaks()]
            self.assertEqual(list(np.sign(peakValues)), [1, -1, 1])
            self.assertFloatsAlmostEqual((record['ip_diffim_DipoleFit_pos_instFlux']
                                          + abs(record['ip_diffim_DipoleFit_neg_instFlux']))/2.,
                                         dipoleTestImage.flux[i], rtol=dipoleTestImage.rtol)
            self.assertTrue(record['ip_diffim_DipoleFit_classification'])

    def testDipoleTaskNoPosImage(self):
        """Test the dipole fitting singleFramePlugin in the case where no
        `posImage` is provided. It should be the same as above because
        `posImage` can be constructed from `diffim+negImage`.

        Test that the resulting fluxes/centroids are entered into the
        correct slots of the catalog, and have values that are very
        close to the input values for both dipoles in the image.

        Also test that the resulting fluxes are close to those
        generated by the existing ip_diffim_DipoleMeasurement task
        (PsfDipoleFit).
        """
        dipoleTestImage = DipoleTestImage()
        dipoleTestImage.testImage.posImage = None
        sources = self._runDetection(dipoleTestImage)
        self._checkTaskOutput(dipoleTestImage, sources)

    def testDipoleTaskNoNegImage(self):
        """Test the dipole fitting singleFramePlugin in the case where no
        `negImage` is provided. It should be the same as above because
        `negImage` can be constructed from `posImage-diffim`.

        Test that the resulting fluxes/centroids are entered into the
        correct slots of the catalog, and have values that are very
        close to the input values for both dipoles in the image.

        Also test that the resulting fluxes are close to those
        generated by the existing ip_diffim_DipoleMeasurement task
        (PsfDipoleFit).
        """
        dipoleTestImage = DipoleTestImage()
        dipoleTestImage.testImage.negImage = None
        sources = self._runDetection(dipoleTestImage)
        self._checkTaskOutput(dipoleTestImage, sources)

    def testDipoleTaskNoPreSubImages(self):
        """Test the dipole fitting singleFramePlugin in the case where no
        pre-subtraction data (`posImage` or `negImage`) are provided.
        In this case it just fits a dipole model to the diffim
        (dipole) image alone. Note that this test will only pass for
        widely-separated dipoles.

        Test that the resulting fluxes/centroids are entered into the
        correct slots of the catalog, and have values that are very
        close to the input values for both dipoles in the image.

        Also test that the resulting fluxes are close to those
        generated by the existing ip_diffim_DipoleMeasurement task
        (PsfDipoleFit).
        """
        dipoleTestImage = DipoleTestImage()
        dipoleTestImage.testImage.posImage = dipoleTestImage.testImage.negImage = None
        sources = self._runDetection(dipoleTestImage)
        self._checkTaskOutput(dipoleTestImage, sources, noPreImages=True)

    def testDipoleEdge(self):
        """Test the too-close-to-image-edge scenario for dipole fitting
        singleFramePlugin.

        Test that the dipoles which are too close to the edge are
        not detected.
        """

        # with no edge, and masks growing due to convolution,
        # we should not detect any dipole sources
        # (If we were to keep the original mask instead, as in DM-45318 that
        # was subsequently canceled in DM-47385, we will detect 2 sources)
        dipoleTestImage = DipoleTestImage(xc=[5.3, 4.8], yc=[4.6, 86.5], flux=[200, 210], edgeWidth=0)
        sources = self._runDetection(dipoleTestImage)
        self.assertEqual(len(sources), 0)

        # with a wide edge we should not detect any sources
        dipoleTestImage = DipoleTestImage(xc=[5.3, 4.8], yc=[4.6, 86.5], flux=[200, 210], edgeWidth=20)
        sources = self._runDetection(dipoleTestImage)
        self.assertEqual(len(sources), 0)

    def testDipoleFootprintTooLarge(self):
        """Test that the footprint area cut flags sources."""

        dipoleTestImage = DipoleTestImage()
        # This area is smaller than the area of the test sources (~750).
        sources = self._runDetection(dipoleTestImage, maxFootprintArea=500)

        self.assertTrue(np.all(sources["ip_diffim_DipoleFit_flag"]))


class DipoleModelTest(lsst.utils.tests.TestCase):
    """Test the model that is fit to dipoles.
    """

    def setUp(self):
        self.sigma = 2.0
        self.bbox = lsst.geom.Box2I(lsst.geom.Point2I(10, 20), lsst.geom.Extent2I(40, 36))
        self.footprint = afwDetection.Footprint(afwGeom.SpanSet(self.bbox))
        self.model = DipoleModel()
        self.grid = self.model._generateXYGrid(self.bbox)

    def makeLobe(self, xcen, ycen):
        """Calculate a lobe with unit flux and its derivatives analytically.

        Parameters
        ----------
        xcen, ycen : `float`
            Centroid of the lobe.

        Returns
        -------
        lobe, dx, dy : `numpy.ndarray`
            Image of the lobe and its derivatives with respect to ``xcen`` and
            ``ycen``.
        """
        y, x = np.mgrid[self.bbox.beginY:self.bbox.endY, self.bbox.beginX:self.bbox.endX]
        lobe = np.exp(-0.5*((x - xcen)**2 + (y - ycen)**2)/self.sigma**2)/(2*np.pi*self.sigma**2)
        return lobe, lobe*(x - xcen)/self.sigma**2, lobe*(y - ycen)/self.sigma**2

    def checkJacobian(self, xcenPos, ycenPos, xcenNeg, ycenNeg, size, rtol):
        """Compare the derivatives of the model with analytic ones.

        Parameters
        ----------
        xcenPos, ycenPos, xcenNeg, ycenNeg : `float`
            Centroids of the lobes.
        size : `int`
            Width and height of the PSF image.
        rtol : `float`
            Tolerance relative to the maximum of each derivative.
        """
        psf = afwDetection.GaussianPsf(size, size, self.sigma)
        centroids = dict(xcenPos=xcenPos, ycenPos=ycenPos, xcenNeg=xcenNeg, ycenNeg=ycenNeg)
        pos, posDx, posDy = self.makeLobe(xcenPos, ycenPos)
        neg, negDx, negDy = self.makeLobe(xcenNeg, ycenNeg)
        zero = np.zeros_like(pos)
        one = np.ones_like(pos)
        # The gradients of the background are the coordinates that multiply
        # each of its parameters.
        gradX = self.model.makeBackgroundModel(self.grid, (0., 1., 0.))
        gradY = self.model.makeBackgroundModel(self.grid, (0., 0., 1.))

        # Derivatives of the positive and negative lobes; the first plane of
        # the model is the difference between them.
        shared = dict(flux=(pos, neg),
                      xcenPos=(2500*posDx, zero), ycenPos=(2500*posDy, zero),
                      xcenNeg=(zero, 2500*negDx), ycenNeg=(zero, 2500*negDy))
        separate = shared | dict(flux=(pos, zero), fluxNeg=(zero, neg),
                                 xcenNeg=(zero, 2000*negDx), ycenNeg=(zero, 2000*negDy))
        background = dict(b=(one, one), x1=(gradX, gradX), y1=(gradY, gradY))
        separateBackground = dict(b=(one, zero), x1=(gradX, zero), y1=(gradY, zero),
                                  bNeg=(zero, one), x1Neg=(zero, gradX), y1Neg=(zero, gradY))
        values = dict(flux=2500., fluxNeg=2000., b=100., x1=3., y1=5., bNeg=90., x1Neg=2., y1Neg=4.)

        for expected in (shared, separate, shared | background, separate | separateBackground):
            params = {name: centroids[name] if name in centroids else values[name] for name in expected}
            for rel_weight in (0., 0.5):
                jacobian = self.model.makeJacobian(self.grid, params, psf=psf, rel_weight=rel_weight,
                                                   footprint=self.footprint)
                self.assertEqual(list(jacobian), list(params))
                for name, (dPos, dNeg) in expected.items():
                    planes = np.array([dPos - dNeg, dPos, dNeg]) if rel_weight > 0 else dPos - dNeg
                    with self.subTest(centroids=centroids, params=list(params), name=name,
                                      rel_weight=rel_weight, size=size):
                        self.assertFloatsAlmostEqual(jacobian[name], planes,
                                                     atol=rtol*np.abs(planes).max(), rtol=None)

    def testJacobian(self):
        """Test the derivatives for lobes inside a pixel, at the boundary
        between pixels, and just below and above it.
        """
        # The interpolation used to shift the PSF image limits the agreement
        # with analytic derivatives. The lobes are negligible at the edge of
        # the larger PSF image. They are not at the edge of the smaller one,
        # which adds a jump to the model at the boundary, and differences from
        # the lobes used for comparison because those are not truncated.
        for size, rtol in ((35, 0.03), (13, 0.1)):
            self.checkJacobian(32.3, 40.1, 28.2, 36.7, size, rtol)
            for shift in (0., -1e-6, 1e-6):
                self.checkJacobian(32.5 + shift, 40.5 + shift, 28.5 + shift, 36.5 + shift, size, rtol)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
