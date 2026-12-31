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

import numpy as np
import os
from scipy.special import erf
import unittest
import uuid
from unittest import mock
import requests

import astropy.units

import lsst.afw.detection as afwDetection
import lsst.afw.geom as afwGeom
import lsst.afw.image as afwImage
import lsst.afw.table as afwTable
import lsst.afw.math as afwMath
import lsst.geom
from lsst.images import (Box, DifferenceImage, DifferenceImageTemplateInfo, DifferenceImageTemplateInput,
                         Polygon, get_legacy_difference_image_mask_planes, get_legacy_optional_mask_planes)
from lsst.images.convolution_kernels import ImageBasisConvolutionKernel
from lsst.images.fields import ChebyshevField
import lsst.images.psfs
import lsst.images.serialization
from lsst.images.tests import compare_masked_image_to_legacy
from lsst.ip.diffim import detectAndMeasure, subtractImages
from lsst.afw.table import IdFactory
from lsst.afw.cameraGeom.testUtils import CameraWrapper, DetectorWrapper
import lsst.meas.algorithms as measAlg
import lsst.pipe.base
import lsst.pipe.base.testUtils
from lsst.pipe.base import InvalidQuantumError, UpstreamFailureNoWorkFound, AlgorithmError
import lsst.utils.tests
import lsst.meas.base.tests
import lsst.daf.base as dafBase
from lsst.afw.coord import Observatory, Weather
import lsst.geom as geom
import lsst.pex.config as pexConfig

from utils import makeTestExposureRecord, makeTestImage, makeTestVisitInfo, checkMask


class DetectAndMeasureTestBase:

    def _check_diaSource(self, refSources, diaSource, refIds=None,
                         matchDistance=1., scale=1., usePsfFlux=True,
                         rtol=0.025, atol=None):
        """Match a diaSource with a source in a reference catalog
        and compare properties.

        Parameters
        ----------
        refSources : `lsst.afw.table.SourceCatalog`
            The reference catalog.
        diaSource : `lsst.afw.table.SourceRecord`
            The new diaSource to match to the reference catalog.
        refIds : `list` of `int`, optional
            Source IDs of previously associated diaSources.
        matchDistance : `float`, optional
            Maximum distance allowed between the detected and reference source
            locations, in pixels.
        scale : `float`, optional
            Optional factor to scale the flux by before performing the test.
        usePsfFlux : `bool`, optional
            If set, test the PsfInstFlux field, otherwise use ApInstFlux.
        rtol : `float`, optional
            Relative tolerance of the flux value test.
        atol : `float`, optional
            Absolute tolerance of the flux value test.
        """
        if diaSource["sky_source"]:
            return
        distance = np.sqrt((diaSource.getX() - refSources.getX())**2
                           + (diaSource.getY() - refSources.getY())**2)
        self.assertLess(min(distance), matchDistance)
        src = refSources[np.argmin(distance)]
        if refIds is not None:
            # Check that the same source was not previously associated
            self.assertNotIn(src.getId(), refIds)
            refIds.append(src.getId())
        if atol is None:
            atol = rtol*src.getPsfInstFlux() if usePsfFlux else rtol*src.getApInstFlux()
        if usePsfFlux:
            self.assertFloatsAlmostEqual(src.getPsfInstFlux()*scale, diaSource.getPsfInstFlux(),
                                         rtol=rtol, atol=atol)
        else:
            self.assertFloatsAlmostEqual(src.getApInstFlux()*scale, diaSource.getApInstFlux(),
                                         rtol=rtol, atol=atol)

    def _check_values(self, values, minValue=None, maxValue=None):
        """Verify that an array has finite values, and optionally that they are
        within specified minimum and maximum bounds.

        Parameters
        ----------
        values : `numpy.ndarray`
            Array of values to check.
        minValue : `float`, optional
            Minimum allowable value.
        maxValue : `float`, optional
            Maximum allowable value.
        """
        self.assertTrue(np.all(np.isfinite(values)))
        if minValue is not None:
            self.assertTrue(np.all(values >= minValue))
        if maxValue is not None:
            self.assertTrue(np.all(values <= maxValue))

    def _setup_detection(self, doSkySources=True, nSkySources=5,
                         doSubtractBackground=False, run_sattle=False,
                         badSourceFlags=None, clusterRadius=None,
                         doReplaceWithNoise=None, **kwargs):
        """Setup and configure the detection and measurement PipelineTask.

        Parameters
        ----------
        doSkySources : `bool`, optional
            Generate sky sources.
        nSkySources : `int`, optional
            The number of sky sources to add in isolated background regions.
        **kwargs
            Any additional config parameters to set.

        Returns
        -------
        `lsst.pipe.base.PipelineTask`
            The configured Task to use for detection and measurement.
        """
        config = self.detectionTask.ConfigClass()
        config.doSkySources = doSkySources
        if doSkySources:
            config.skySources.nSources = nSkySources
        config.update(**kwargs)
        if clusterRadius is not None:
            config.deblend.clusterRadius = clusterRadius
        if doReplaceWithNoise is not None:
            config.measurement.doReplaceWithNoise = doReplaceWithNoise

        config.run_sattle = run_sattle

        # Make a realistic id generator so that output catalog ids are useful.
        dataId = lsst.daf.butler.DataCoordinate.standardize(
            instrument="I",
            visit=42,
            detector=12,
            universe=lsst.daf.butler.DimensionUniverse(),
        )
        if badSourceFlags is None:
            badSourceFlags = ["base_PixelFlags_flag_offimage", ]
        config.idGenerator.packer.name = "observation"
        config.idGenerator.packer["observation"].n_observations = 10000
        config.idGenerator.packer["observation"].n_detectors = 99
        config.idGenerator.n_releases = 8
        config.idGenerator.release_id = 2
        config.doSubtractBackground = doSubtractBackground
        config.badSourceFlags = badSourceFlags
        self.idGenerator = config.idGenerator.apply(dataId)

        return self.detectionTask(config=config)

    def _make_no_data_images(self):
        """Make images with a crowded region that has no template coverage.

        Returns
        -------
        science, matchedTemplate, difference : `lsst.afw.image.ExposureF`
            Simulated images. The template is zero and masked ``NO_DATA`` on
            the left side, so the stars there are not subtracted.
        sources, transients : `lsst.afw.table.SourceCatalog`
            Truth catalogs of the stars, and of the transients in the region
            with template coverage.
        noDataWidth : `int`
            Number of columns masked ``NO_DATA``.
        """
        x0, y0 = 123, 456
        size = 400
        noDataWidth = 200
        nCrowded = 150
        kwargs = {"psfSize": 2.4, "xSize": size, "ySize": size, "x0": x0, "y0": y0}
        rng = np.random.RandomState(3)
        # A column of stars that straddle the edges of both the NO_DATA region
        # and the cleared area inside it, for a range of offsets.
        yEdge = np.arange(20, size - 20, 12)
        xEdge = noDataWidth - np.linspace(-5, 45, len(yEdge))
        xLoc = x0 + np.concatenate([xEdge, rng.uniform(20, noDataWidth, nCrowded)])
        yLoc = y0 + np.concatenate([yEdge, rng.uniform(20, size - 20, nCrowded)])
        stars = {"nSrc": len(xLoc), "xLoc": xLoc, "yLoc": yLoc, "fluxLevel": 2000, "seed": 1}
        science, sources = makeTestImage(noiseLevel=1., noiseSeed=6, **stars, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=0.25, noiseSeed=7, **stars, **kwargs)
        transientImage, transients = makeTestImage(
            noiseLevel=0.1, noiseSeed=8, nSrc=4, fluxLevel=1000, seed=6,
            xLoc=x0 + noDataWidth + np.array([40, 80, 120, 160]),
            yLoc=y0 + np.array([60, 300, 120, 220]), **kwargs)
        science.image += transientImage.image
        matchedTemplate.image.array[:, :noDataWidth] = 0
        difference = science.clone()
        difference.maskedImage -= matchedTemplate.maskedImage
        for exposure in (matchedTemplate, difference):
            exposure.mask.array[:, :noDataWidth] |= exposure.mask.getPlaneBitMask("NO_DATA")
        return science, matchedTemplate, difference, sources, transients, noDataWidth

    def _check_no_data_interior(self, run):
        """Check that clearing the ``NO_DATA`` interior before detection leaves
        the diaSources unchanged.

        Parameters
        ----------
        run : `~collections.abc.Callable`
            Function that runs the detection task on the images; it is called
            with the task, science, matched template, difference, and truth
            catalog.
        """
        outputs = {}
        for doClear in (False, True):
            science, matchedTemplate, difference, sources, transients, noDataWidth = \
                self._make_no_data_images()
            task = self._setup_detection(doSkySources=False, doSubtractBackground=True,
                                         raiseOnBadSubtractionRatio=False)
            if not doClear:
                task._clearNoDataInterior = mock.Mock(return_value=0)
            detect = task.detection.run
            with mock.patch.object(task.detection, "run", side_effect=detect) as mockDetect:
                outputs[doClear] = run(task, science, matchedTemplate, difference, sources)
            nCleared = task.metadata["nClearedNoDataPixels"]
            if doClear:
                self.assertGreater(nCleared, 0)
            else:
                self.assertEqual(nCleared, 0)
            # Allow for the footprints growing into the cleared area.
            interior = np.s_[:, :noDataWidth - 30]
            self.assertEqual(mockDetect.call_count, 2)
            for call in mockDetect.call_args_list:
                mask = call.kwargs["exposure"].mask
                detected = mask.array[interior] & mask.getPlaneBitMask(["DETECTED", "DETECTED_NEGATIVE"])
                self.assertEqual(np.any(detected), not doClear)

        cleared, reference = outputs[True].diaSources, outputs[False].diaSources
        self.assertEqual(len(cleared), len(transients))
        for transient in transients:
            self._check_diaSource(cleared, transient, rtol=0.05)
        self.assertFloatsAlmostEqual(cleared.getX(), reference.getX(), atol=1e-3)
        self.assertFloatsAlmostEqual(cleared.getY(), reference.getY(), atol=1e-3)
        # The detection mask must be unchanged where there is a template.
        covered = np.s_[:, noDataWidth:]
        masks = [outputs[key].subtractedMeasuredExposure.mask for key in (True, False)]
        detected = [mask.array[covered] & mask.getPlaneBitMask(["DETECTED", "DETECTED_NEGATIVE"])
                    for mask in masks]
        np.testing.assert_array_equal(*detected)


class DetectAndMeasureTest(DetectAndMeasureTestBase, lsst.utils.tests.TestCase):
    detectionTask = detectAndMeasure.DetectAndMeasureTask

    def test_detection_xy0(self):
        """Basic functionality test with non-zero x0 and y0.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        fluxLevel = 500
        psfSize = 2.4
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel, "x0": 12345, "y0": 67890}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        science.getInfo().setVisitInfo(makeVisitInfo())
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        difference = science.clone()

        # Configure the detection Task
        # Set the subtraction residual metric threshold high, since the template
        # is not actually subtracted from the science image.
        detectionTask = self._setup_detection(doDeblend=True, badSubtractionRatioThreshold=1.,
                                              doSkySources=False, clusterRadius=1.5)

        # Run detection and check the results
        output = detectionTask.run(science, matchedTemplate, difference, sources,
                                   idFactory=self.idGenerator.make_table_id_factory())
        subtractedMeasuredExposure = output.subtractedMeasuredExposure

        # Catalog ids should be very large from this id generator.
        self.assertTrue(all(output.diaSources['id'] > 1000000000))
        self.assertImagesEqual(subtractedMeasuredExposure.image, difference.image)

        # all of the sources should have been detected
        self.assertEqual(len(output.diaSources), len(sources))
        # no sources should be flagged as negative
        self.assertEqual(len(~output.diaSources["is_negative"]), len(output.diaSources))
        refIds = []
        for source in sources:
            self._check_diaSource(output.diaSources, source, refIds=refIds)

    def test_trailed_source_kept_whole(self):
        """A trailed source should come out as one diaSource, though its peaks
        fall into two clusters.
        """
        noiseLevel = 1.
        psfSize = 2.4
        length = 70.
        kwargs = {"seed": 1, "psfSize": psfSize, "x0": 0, "y0": 0, "xSize": 256, "ySize": 256, "nSrc": 1}
        science, _ = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        science.getInfo().setVisitInfo(makeVisitInfo())
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        difference = science.clone()
        difference.maskedImage -= matchedTemplate.maskedImage
        # A vertical line of uniform brightness, convolved with the PSF.
        y, x = np.mgrid[0:256, 0:256] - 128.
        root = np.sqrt(2)*psfSize
        ends = (erf((y + length/2)/root) - erf((y - length/2)/root))/2
        trail = (10*noiseLevel*np.exp(-x**2/(2*psfSize**2))*ends).astype(np.float32)
        science.image.array += trail
        difference.image.array += trail

        detectionTask = self._setup_detection(doSkySources=False, badSubtractionRatioThreshold=1.)
        output = detectionTask.run(science, matchedTemplate, difference,
                                   idFactory=self.idGenerator.make_table_id_factory())

        self.assertEqual(len(output.diaSources), 1)
        self.assertEqual(detectionTask.deblend.metadata["nTrailedDiaSources"], 1)
        self.assertFalse(output.diaSources[0]["ext_trailedSources_Veres_flag"])
        self.assertFloatsAlmostEqual(output.diaSources[0]["ext_trailedSources_Veres_length"], length,
                                     atol=2, rtol=None)

    def test_measurement_noise_seed(self):
        """The noise that replaces neighboring sources during measurement
        should be seeded with the ID of the image being measured.
        """
        noiseLevel = 1.
        staticSeed = 1
        kwargs = {"seed": staticSeed, "psfSize": 2.4, "fluxLevel": 500}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        science.getInfo().setVisitInfo(makeVisitInfo())
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        difference = science.clone()
        science.info.id = 101
        matchedTemplate.info.id = 102
        difference.info.id = 103
        detectionTask = self._setup_detection(badSubtractionRatioThreshold=1., doSkySources=False)

        measurement = detectionTask.measurement
        forcedMeasurement = detectionTask.forcedMeasurement
        with mock.patch.object(measurement, "run", wraps=measurement.run) as run, \
                mock.patch.object(forcedMeasurement, "run", wraps=forcedMeasurement.run) as forcedRun:
            detectionTask.run(science, matchedTemplate, difference, sources,
                              idFactory=self.idGenerator.make_table_id_factory())

        self.assertEqual([call.kwargs["exposureId"] for call in run.call_args_list], [103])
        self.assertEqual([call.kwargs["exposureId"] for call in forcedRun.call_args_list], [101, 102])

    def test_rejected_detection_replaced_with_noise(self):
        """A detection rejected for a peak on a bad pixel should still be
        replaced with noise while the diaSources are measured.
        """
        noiseLevel = 1.
        kwargs = {"seed": 1, "psfSize": 2.4, "fluxLevel": 500}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        science.getInfo().setVisitInfo(makeVisitInfo())
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        difference = science.clone()
        x0, y0 = difference.getXY0()
        x = int(sources[0].getX()) - x0
        y = int(sources[0].getY()) - y0
        difference.mask.array[y - 2:y + 3, x - 2:x + 3] |= difference.mask.getPlaneBitMask("BAD")
        detectionTask = self._setup_detection(badSubtractionRatioThreshold=1., doSkySources=False)

        measurement = detectionTask.measurement
        with mock.patch.object(measurement, "run", wraps=measurement.run) as run:
            detectionTask.run(science, matchedTemplate, difference, sources,
                              idFactory=self.idGenerator.make_table_id_factory())

        self.assertEqual(detectionTask.metadata["nRejectedBadMaskPlanes"], 1)
        measured = {source.getId() for source in run.call_args_list[0].args[0]}
        replaced = set(run.call_args_list[0].kwargs["footprints"])
        self.assertLess(measured, replaced)
        self.assertEqual(len(replaced - measured), 1)

    def test_deblended_measurement_limited_to_footprint(self):
        """Deblended sources should be measured from only their own footprint
        pixels: with neighbor pixels replaced by noise, a source's aperture
        flux recovers its injected value, but should be biased without
        replacement.
        """
        # Set up the simulated images.
        noiseLevel = 1.
        staticSeed = 1
        transientSeed = 6
        psfSize = 2.4
        apColumn = "base_CircularApertureFlux_12_0_instFlux"
        kwargs = {"psfSize": psfSize, "x0": 0, "y0": 0, "xSize": 256, "ySize": 256}
        science, _ = makeTestImage(seed=staticSeed, noiseLevel=noiseLevel, noiseSeed=6, nSrc=1, **kwargs)
        science.getInfo().setVisitInfo(makeVisitInfo())
        matchedTemplate, _ = makeTestImage(seed=staticSeed, noiseLevel=noiseLevel/4, noiseSeed=7,
                                           nSrc=1, **kwargs)

        # Two equal-flux transients, close enough to share a footprint (so they
        # are deblended) but far enough apart to be detected as separate peaks
        # and split into two clusters. Their separation is well within the 12
        # pixel aperture, so each source's aperture overlaps the other.
        fluxLevel = 3000.
        separation = 10.
        center = 128.
        xLoc = [center - separation/2, center + separation/2]
        yLoc = [center, center]
        transients, _ = makeTestImage(seed=transientSeed, nSrc=2, xLoc=xLoc, yLoc=yLoc,
                                      flux=[fluxLevel, fluxLevel],
                                      noiseLevel=noiseLevel, noiseSeed=8, **kwargs)
        difference = science.clone()
        difference.maskedImage -= matchedTemplate.maskedImage
        difference.maskedImage += transients.maskedImage

        def _run(doReplaceWithNoise):
            detectionTask = self._setup_detection(doDeblend=True, doSkySources=False,
                                                  clusterRadius=1.0, badSubtractionRatioThreshold=1.,
                                                  doReplaceWithNoise=doReplaceWithNoise)
            diaSources = detectionTask.run(
                science, matchedTemplate, difference.clone(),
                idFactory=self.idGenerator.make_table_id_factory()).diaSources
            # The blend should split into two separate deblended diaSources.
            self.assertEqual(len(diaSources), 2)
            self.assertTrue(all(diaSources["is_deblended"]))
            return np.array(diaSources[apColumn])

        apFluxReplaced = _run(doReplaceWithNoise=True)
        apFluxContaminated = _run(doReplaceWithNoise=False)

        # Every source's aperture flux is inflated by its neighbor when the
        # neighbor pixels are left in place.
        self.assertTrue(np.all(apFluxContaminated > apFluxReplaced))
        # With the neighbor replaced by noise, aperture flux recovers the
        # injected flux; without it, the aperture flux is inflated well beyond
        # tolerance.
        self.assertFloatsAlmostEqual(np.mean(apFluxReplaced), fluxLevel, rtol=0.1)
        self.assertGreater(np.mean(apFluxContaminated), fluxLevel*1.3)

    def test_raise_bad_psf(self):
        """Detection should raise if the PSF width is NaN
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        fluxLevel = 500
        psfSize = 2.4
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel, "x0": 12345, "y0": 67890}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        difference = science.clone()

        psfShape = difference.getPsf().computeBBox(lsst.geom.Point2D(0, 0)).getDimensions()
        psfcI = afwImage.ImageD(lsst.geom.Extent2I(psfShape[1], psfShape[0]))
        psfNew = np.zeros(psfShape)
        psfNew[0, :] = 1
        psfcI.array = psfNew
        psfcK = afwMath.FixedKernel(psfcI)
        psf = measAlg.KernelPsf(psfcK)
        difference.setPsf(psf)

        # Configure the detection Task
        detectionTask = self._setup_detection()

        # Run detection and check the results
        with self.assertRaises(UpstreamFailureNoWorkFound):
            detectionTask.run(science, matchedTemplate, difference, sources)

    def test_measurements_finite(self):
        """Measured fluxes and centroids should always be finite.
        """
        columnNames = ["coord_ra", "coord_dec", "ip_diffim_forced_PsfFlux_instFlux",
                       "ip_diffim_forced_template_PsfFlux_instFlux"]

        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        transientSeed = 6
        xSize = 256
        ySize = 256
        psfSize = 2.4
        kwargs = {"psfSize": psfSize, "x0": 0, "y0": 0,
                  "xSize": xSize, "ySize": ySize}
        science, sources = makeTestImage(seed=staticSeed, noiseLevel=noiseLevel, noiseSeed=6,
                                         nSrc=1, **kwargs)
        science.getInfo().setVisitInfo(makeVisitInfo())
        matchedTemplate, _ = makeTestImage(seed=staticSeed, noiseLevel=noiseLevel/4, noiseSeed=7,
                                           nSrc=1, **kwargs)
        rng = np.random.RandomState(3)
        xLoc = np.arange(-5, xSize+5, 10)
        rng.shuffle(xLoc)
        yLoc = np.arange(-5, ySize+5, 10)
        rng.shuffle(yLoc)
        transients, transientSources = makeTestImage(seed=transientSeed,
                                                     nSrc=len(xLoc), fluxLevel=1000.,
                                                     noiseLevel=noiseLevel, noiseSeed=8,
                                                     xLoc=xLoc, yLoc=yLoc,
                                                     **kwargs)
        difference = science.clone()
        difference.maskedImage -= matchedTemplate.maskedImage
        difference.maskedImage += transients.maskedImage

        # Configure the detection Task
        detectionTask = self._setup_detection(doForcedMeasurement=True)

        # Run detection and check the results
        output = detectionTask.run(science, matchedTemplate, difference, sources)

        for column in columnNames:
            self._check_values(output.diaSources[column])
        self._check_values(output.diaSources.getX(), minValue=0, maxValue=xSize)
        self._check_values(output.diaSources.getY(), minValue=0, maxValue=ySize)
        self._check_values(output.diaSources.getPsfInstFlux())

    def test_raise_config_schema_mismatch(self):
        """Check that sources with specified flags are removed from the catalog.
        """
        # Configure the detection Task, and and set a config that is not in the schema
        with self.assertRaises(InvalidQuantumError):
            self._setup_detection(badSourceFlags=["Bogus_flag_42"])

    def test_remove_unphysical(self):
        """Check that sources with specified flags are removed from the catalog.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        xSize = 256
        ySize = 256
        psfSize = 2.4
        kwargs = {"psfSize": psfSize, "xSize": xSize, "ySize": ySize}
        science, sources = makeTestImage(seed=staticSeed, noiseLevel=noiseLevel, noiseSeed=6,
                                         nSrc=1, **kwargs)
        science.getInfo().setVisitInfo(makeVisitInfo())
        matchedTemplate, _ = makeTestImage(seed=staticSeed, noiseLevel=noiseLevel/4, noiseSeed=7,
                                           nSrc=1, **kwargs)
        transients, transientSources = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=8, nSrc=1, **kwargs)
        science.maskedImage += transients.maskedImage
        difference = science.clone()
        bbox = difference.getBBox()
        difference.maskedImage -= matchedTemplate.maskedImage

        # Configure the detection Task, and remove unphysical sources
        detectionTask = self._setup_detection(doForcedMeasurement=False, doSkySources=True, nSkySources=20,
                                              badSourceFlags=["base_PixelFlags_flag_offimage", ])

        # Run detection and check the results
        diaSources = detectionTask.run(science, matchedTemplate, difference, sources).diaSources
        badDiaSrcDoRemove = ~bbox.contains(diaSources.getX(), diaSources.getY())
        nBadDoRemove = np.count_nonzero(badDiaSrcDoRemove)
        # Verify that all sources are physical
        self.assertEqual(nBadDoRemove, 0)
        # Set a few centroids outside the image bounding box
        nSetBad = 5
        for src in diaSources[0: nSetBad]:
            src["slot_Centroid_x"] += xSize
            src["slot_Centroid_y"] += ySize
            src["base_PixelFlags_flag_offimage"] = True
        # Verify that these sources are outside the image
        badDiaSrc = ~bbox.contains(diaSources.getX(), diaSources.getY())
        nBad = np.count_nonzero(badDiaSrc)
        self.assertEqual(nBad, nSetBad)
        diaSourcesNoBad = detectionTask._removeBadSources(diaSources)
        badDiaSrcNoBad = ~bbox.contains(diaSourcesNoBad.getX(), diaSourcesNoBad.getY())

        # Verify that no sources outside the image bounding box remain
        self.assertEqual(np.count_nonzero(badDiaSrcNoBad), 0)
        self.assertEqual(len(diaSourcesNoBad), len(diaSources) - nSetBad)

    def test_detect_transients(self):
        """Run detection on a difference image containing transients.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        transientSeed = 6
        nTransients = 10
        transientFlux = 1000
        fluxLevel = 500
        psfSize = 2.4
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel}
        scienceBase, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)

        # Configure the detection Task
        detectionTask = self._setup_detection(doMerge=False, doSkySources=True)
        kwargs["seed"] = transientSeed
        kwargs["nSrc"] = nTransients
        kwargs["fluxLevel"] = transientFlux

        # Run detection and check the results
        def _run_and_check_detections(positive=True):
            transients, transientSources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=8, **kwargs)
            science = scienceBase.clone()
            if positive:
                science.maskedImage += transients.maskedImage
            else:
                science.maskedImage -= transients.maskedImage
            difference = science.clone()
            difference.maskedImage -= matchedTemplate.maskedImage
            # NOTE: NoiseReplacer (run by forcedMeasurement) can modify the
            # science image if we've e.g. removed parents post-deblending.
            # Pass a clone of the science image, so that it doesn't disrupt
            # later tests.
            output = detectionTask.run(science, matchedTemplate, difference, sources)
            refIds = []
            scale = 1. if positive else -1.
            for diaSource in output.diaSources:
                self._check_diaSource(transientSources, diaSource, refIds=refIds, scale=scale)
        _run_and_check_detections(positive=True)
        _run_and_check_detections(positive=False)

    def test_forced_ap_corr(self):
        """The difference image aperture correction should be applied to the
        forced science and template fluxes, so that the PSF flux on the
        difference image stays equal to the science minus template flux.
        """
        noiseLevel = 1.
        psfSize = 2.4
        kwargs = {"seed": 1, "psfSize": psfSize, "fluxLevel": 500}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        transients, _ = makeTestImage(noiseLevel=noiseLevel, noiseSeed=8, seed=6, nSrc=10,
                                      fluxLevel=1000, psfSize=psfSize)
        science.maskedImage += transients.maskedImage
        difference = science.clone()
        difference.maskedImage -= matchedTemplate.maskedImage

        correction = 0.9
        apCorrMap = afwImage.ApCorrMap()
        apCorrMap["base_PsfFlux_instFlux"] = afwMath.ChebyshevBoundedField(difference.getBBox(),
                                                                           np.array([[correction]]))
        apCorrMap["base_PsfFlux_instFluxErr"] = afwMath.ChebyshevBoundedField(difference.getBBox(),
                                                                              np.zeros((1, 1)))
        difference.info.setApCorrMap(apCorrMap)

        results = {}
        for doApCorr in (False, True):
            detectionTask = self._setup_detection(doMerge=False, doSkySources=False, doApCorr=doApCorr)
            results[doApCorr] = detectionTask.run(science.clone(), matchedTemplate.clone(),
                                                  difference.clone(), sources).diaSources
        uncorrected, corrected = results[False], results[True]
        self.assertGreater(len(corrected), 0)
        np.testing.assert_array_equal(corrected["id"], uncorrected["id"])
        for column in ["base_PsfFlux", "ip_diffim_forced_PsfFlux", "ip_diffim_forced_template_PsfFlux"]:
            for suffix in ["_instFlux", "_instFluxErr"]:
                np.testing.assert_allclose(corrected[column + suffix],
                                           correction*uncorrected[column + suffix],
                                           rtol=1e-7, err_msg=column + suffix)
        np.testing.assert_allclose(corrected["base_PsfFlux_instFlux"],
                                   corrected["ip_diffim_forced_PsfFlux_instFlux"]
                                   - corrected["ip_diffim_forced_template_PsfFlux_instFlux"],
                                   rtol=1e-6)

    def test_detect_transients_with_background(self):
        """Run detection on a difference image containing transients and a background.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        transientSeed = 6
        nTransients = 10
        transientFlux = 1000
        fluxLevel = 500
        xSize = 512
        ySize = 512
        x0 = 123
        y0 = 456
        psfSize = 2.4
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel,
                  "xSize": xSize, "ySize": ySize, "x0": x0, "y0": y0}
        params = [2.2, 2.1, 2.0, 1.2, 1.1, 1.0]

        bbox2D = lsst.geom.Box2D(lsst.geom.Point2D(x0, y0), lsst.geom.Extent2D(xSize, ySize))
        background_model = afwMath.Chebyshev1Function2D(params, bbox2D)
        scienceBase, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6,
                                             background=background_model, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)

        # Configure the detection Task
        detectionTask = self._setup_detection(doMerge=False, doSubtractBackground=True)
        kwargs["seed"] = transientSeed
        kwargs["nSrc"] = nTransients
        kwargs["fluxLevel"] = transientFlux

        # Run detection and check the results
        def _run_and_check_detections(positive=True):
            transients, transientSources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=8, **kwargs)
            science = scienceBase.clone()
            if positive:
                science.maskedImage += transients.maskedImage
            else:
                science.maskedImage -= transients.maskedImage
            difference = science.clone()
            difference.maskedImage -= matchedTemplate.maskedImage
            # NOTE: NoiseReplacer (run by forcedMeasurement) can modify the
            # science image if we've e.g. removed parents post-deblending.
            # Pass a clone of the science image, so that it doesn't disrupt
            # later tests.
            output = detectionTask.run(science, matchedTemplate, difference, sources)
            refIds = []
            scale = 1. if positive else -1.
            for transient in transientSources:
                self._check_diaSource(output.diaSources, transient, refIds=refIds, scale=scale)
        _run_and_check_detections(positive=True)
        _run_and_check_detections(positive=False)

    def test_mask_cosmic_rays(self):
        """Run detection on a difference image containing a cosmic ray.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        fluxLevel = 500
        xSize = 400
        ySize = 400
        psfSize = 2.4
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel,
                  "xSize": xSize, "ySize": ySize}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        crMask = science.mask.getPlaneBitMask("CR")

        # Configure the detection Task
        detectionTask = self._setup_detection(doMerge=False, doSkySources=True)

        # Test that no CRs are detected
        transients, transientSources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=8, nSrc=10, **kwargs)
        science.maskedImage += transients.maskedImage
        difference = science.clone()
        difference.maskedImage -= matchedTemplate.maskedImage
        output = detectionTask.run(science, matchedTemplate, difference, sources)
        crMaskSet = (output.subtractedMeasuredExposure.mask.array & crMask) > 0
        self.assertTrue(np.all(crMaskSet == 0))

        crX0 = round(sources.getX()[0] - science.getX0())
        crY0 = round(sources.getY()[0] - science.getY0())
        crX1 = round(sources.getX()[1] - science.getX0())
        crY1 = round(sources.getY()[1] - science.getY0())
        # Add CR-like shape and check that CR is detected
        # Pick two locations on top of sources, since that is what is likely to
        # be missed in the first stage of CR rejection.
        crMaskSetInput = np.zeros(difference.image.array.shape, bool)
        crMaskSetInput[crX0:crX0+1, crY0:crY0+5] = True
        crMaskSetInput[crX1:crX1+5, crY1:crY1+1] = True
        difference.image.array[crMaskSetInput] += 1234
        output = detectionTask.run(science, matchedTemplate, difference)
        crMaskSet = (output.subtractedMeasuredExposure.mask.array & crMask) > 0
        self.assertFalse(np.any(crMaskSet[~crMaskSetInput]))
        self.assertTrue(np.all(crMaskSet[crMaskSetInput]))

    def test_missing_mask_planes(self):
        """Check that detection runs with missing mask planes.
        """
        # Set up the simulated images
        noiseLevel = 1.
        fluxLevel = 500
        psfSize = 2.4
        kwargs = {"psfSize": psfSize, "fluxLevel": fluxLevel, "addMaskPlanes": []}
        # Use different seeds for the science and template so every source is a diaSource
        science, sources = makeTestImage(seed=5, noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        science.getInfo().setVisitInfo(makeVisitInfo())
        matchedTemplate, _ = makeTestImage(seed=6, noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)

        difference = science.clone()
        difference.maskedImage -= matchedTemplate.maskedImage
        detectionTask = self._setup_detection(raiseOnBadSubtractionRatio=False, raiseOnNoDiaSources=False)

        # Verify that detection runs without errors
        detectionTask.run(science, matchedTemplate, difference, sources)

    def test_detect_dipoles(self):
        """Run detection on a difference image containing dipoles.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        fluxLevel = 1000
        fluxRange = 1.5
        nSources = 10
        offset = 1
        xSize = 300
        ySize = 300
        kernelSize = 31
        psfSize = 2.4
        # Avoid placing sources near the edge for this test, so that we can
        # easily check that the correct number of sources are detected.
        templateBorderSize = kernelSize//2
        dipoleFlag = "ip_diffim_DipoleFit_classification"
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel, "fluxRange": fluxRange,
                  "nSrc": nSources, "templateBorderSize": templateBorderSize, "kernelSize": kernelSize,
                  "xSize": xSize, "ySize": ySize}
        dipoleFlag = "ip_diffim_DipoleFit_classification"
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        science.getInfo().setVisitInfo(makeVisitInfo())
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        difference = science.clone()
        matchedTemplate.image.array[...] = np.roll(matchedTemplate.image.array[...], offset, axis=0)
        matchedTemplate.variance.array[...] = np.roll(matchedTemplate.variance.array[...], offset, axis=0)
        matchedTemplate.mask.array[...] = np.roll(matchedTemplate.mask.array[...], offset, axis=0)
        difference.maskedImage -= matchedTemplate.maskedImage[science.getBBox()]

        # Need a higher residual metric threshold, since we are purposely
        # creating poor subtractions.
        detectionTask = self._setup_detection(doMerge=True, badSubtractionRatioThreshold=0.3)
        output = detectionTask.run(science, matchedTemplate, difference, sources)
        diaSources = output.diaSources[~output.diaSources["sky_source"]].copy(deep=True)
        self.assertEqual(len(diaSources), len(sources))
        # no sources should be flagged as negative
        self.assertEqual(len(~diaSources["is_negative"]), len(diaSources))
        refIds = []
        for diaSource in diaSources:
            if diaSource[dipoleFlag]:
                self._check_diaSource(sources, diaSource, refIds=refIds, scale=0,
                                      rtol=0.05, atol=None, usePsfFlux=False)
                self.assertFloatsAlmostEqual(diaSource["ip_diffim_DipoleFit_orientation"],
                                             -np.pi / 2, atol=2.)
                self.assertFloatsAlmostEqual(diaSource["ip_diffim_DipoleFit_separation"], offset, rtol=0.1)
            else:
                raise ValueError("DiaSource with ID %s is not a dipole!", diaSource.getId())

    def test_sky_sources(self):
        """Add sky sources and check that they are sufficiently far from other
        sources and have negligible flux.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        transientSeed = 6
        transientFluxLevel = 1000.
        transientFluxRange = 1.5
        fluxLevel = 500
        psfSize = 2.4
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        science.getInfo().setVisitInfo(makeVisitInfo())
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        transients, transientSources = makeTestImage(seed=transientSeed, psfSize=2.4,
                                                     nSrc=10, fluxLevel=transientFluxLevel,
                                                     fluxRange=transientFluxRange,
                                                     noiseLevel=noiseLevel, noiseSeed=8)
        difference = science.clone()
        difference.maskedImage -= matchedTemplate.maskedImage
        difference.maskedImage += transients.maskedImage
        kernelWidth = np.max(science.psf.getKernel().getDimensions())//2

        # Configure the detection Task
        detectionTask = self._setup_detection(doSkySources=True)

        # Run detection and check the results
        output = detectionTask.run(science, matchedTemplate, difference, sources,
                                   idFactory=self.idGenerator.make_table_id_factory())
        skySources = output.diaSources[output.diaSources["sky_source"]]
        self.assertEqual(len(skySources), detectionTask.config.skySources.nSources)
        for skySource in skySources:
            # Disable the sky_source flag to enable checks.
            skySource["sky_source"] = False
            # The sky sources should not be close to any other source
            with self.assertRaises(AssertionError):
                self._check_diaSource(transientSources, skySource, matchDistance=kernelWidth)
            with self.assertRaises(AssertionError):
                self._check_diaSource(sources, skySource, matchDistance=kernelWidth)
            # The sky sources should have low flux levels.
            self._check_diaSource(transientSources, skySource, matchDistance=1000, scale=0.,
                                  atol=np.sqrt(transientFluxRange*transientFluxLevel))

        # Catalog ids should be very large from this id generator.
        self.assertTrue(all(output.diaSources['id'] > 1000000000))

    def test_exclude_mask_detections(self):
        """Sources with certain bad mask planes set should not be detected.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        transientSeed = 6
        fluxLevel = 500
        radius = 2
        psfSize = 2.4
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        science.getInfo().setVisitInfo(makeVisitInfo())
        detector = DetectorWrapper(numAmps=1).detector
        science.setDetector(detector)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)

        # Configure the detection Task
        badSourceFlags = ["base_PixelFlags_flag_offimage",
                          "base_PixelFlags_flag_edgeCenterAll",
                          "base_PixelFlags_flag_badCenterAll",
                          "base_PixelFlags_flag_saturatedCenterAll", ]
        detectionTask = self._setup_detection(nSkySources=0, badSourceFlags=badSourceFlags)
        excludeMaskPlanes = ["EDGE", "BAD", "SAT"]
        nBad = len(excludeMaskPlanes)
        self.assertGreater(nBad, 0)
        kwargs["seed"] = transientSeed
        kwargs["nSrc"] = nBad
        kwargs["fluxLevel"] = 1000

        # Run detection and check the results
        def _run_and_check_detections(setFlags=True):
            transients, transientSources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=8, **kwargs)
            difference = science.clone()
            difference.maskedImage -= matchedTemplate.maskedImage
            difference.maskedImage += transients.maskedImage
            if setFlags:
                for src, badMask in zip(transientSources, excludeMaskPlanes):
                    srcX = int(src.getX())
                    srcY = int(src.getY())
                    srcBbox = lsst.geom.Box2I(lsst.geom.Point2I(srcX - radius, srcY - radius),
                                              lsst.geom.Extent2I(2*radius + 1, 2*radius + 1))
                    difference[srcBbox].mask.array |= lsst.afw.image.Mask.getPlaneBitMask(badMask)
                with self.assertRaises(AlgorithmError):
                    output = detectionTask.run(science, matchedTemplate, difference, sources)
            else:
                output = detectionTask.run(science, matchedTemplate, difference, sources)
                refIds = []
                goodSrcFlags = checkMask(difference.mask, transientSources, excludeMaskPlanes)
                self.assertEqual(np.sum(~goodSrcFlags), 0)
                for diaSource, goodSrcFlag in zip(output.diaSources, goodSrcFlags):
                    if ~goodSrcFlag:
                        with self.assertRaises(AssertionError):
                            self._check_diaSource(transientSources, diaSource, refIds=refIds)
                    else:
                        self._check_diaSource(transientSources, diaSource, refIds=refIds)
        _run_and_check_detections(setFlags=False)
        _run_and_check_detections(setFlags=True)

    def test_clear_no_data_interior(self):
        """Clearing the interior of ``NO_DATA`` regions should not change the
        diaSources.
        """
        def run(task, science, matchedTemplate, difference, sources):
            return task.run(science, matchedTemplate, difference, sources)
        self._check_no_data_interior(run)

    def test_clear_no_data_interior_pixels(self):
        """Only pixels that can't affect detection outside of the ``NO_DATA``
        regions should be cleared, including those next to the image edge.
        """
        psfSize = 2.
        exposure, _ = makeTestImage(psfSize=psfSize, xSize=200, ySize=200)
        noData = np.zeros(exposure.image.array.shape, dtype=bool)
        noData[:, :100] = True
        # Too narrow to have an interior.
        noData[50:70, 100:] = True
        exposure.mask.array[noData] |= exposure.mask.getPlaneBitMask("NO_DATA")
        # The half width of the smoothing kernel, 3.5 sigma, plus the growth.
        for nSigmaToGrow, margin in ((2.4, 7 + 5), (5, 7 + 10)):
            with self.subTest(nSigmaToGrow=nSigmaToGrow):
                config = self.detectionTask.ConfigClass()
                config.detection.nSigmaToGrow = nSigmaToGrow
                task = self.detectionTask(config=config)
                expected = np.ones_like(exposure.image.array)
                expected[:, :100 - margin] = 0
                exposure.image.array[:] = 1
                nCleared = task._clearNoDataInterior(exposure)
                np.testing.assert_array_equal(exposure.image.array, expected)
                self.assertEqual(nCleared, np.count_nonzero(expected == 0))

        # The supplied mask should be used in place of that of the exposure.
        exposure.image.array[:] = 1
        mask = exposure.mask.clone()
        exposure.mask.array[:] |= exposure.mask.getPlaneBitMask("NO_DATA")
        task._clearNoDataInterior(exposure, mask=mask)
        np.testing.assert_array_equal(exposure.image.array, expected)

    def test_fake_mask_plane_propagation(self):
        """Test that we have the mask planes related to fakes in diffim images.
        This is testing method called updateMasks
        """
        xSize = 256
        ySize = 256
        science, sources = makeTestImage(psfSize=2.4, xSize=xSize, ySize=ySize, doApplyCalibration=True)
        science_fake_img, science_fake_sources = makeTestImage(
            psfSize=2.4, xSize=xSize, ySize=ySize, seed=5, nSrc=3, noiseLevel=0.25, fluxRange=1
        )
        template, _ = makeTestImage(psfSize=2.4, xSize=xSize, ySize=ySize, doApplyCalibration=True)
        tmplt_fake_img, tmplt_fake_sources = makeTestImage(
            psfSize=2.4, xSize=xSize, ySize=ySize, seed=9, nSrc=3, noiseLevel=0.25, fluxRange=1
        )
        # created fakes and added them to the images
        science.image += science_fake_img.image
        template.image += tmplt_fake_img.image

        # TODO: DM-40796 update to INJECTED names when source injection gets refactored
        # adding mask planes to both science and template images
        science.mask.addMaskPlane("FAKE")
        science_fake_bitmask = science.mask.getPlaneBitMask("FAKE")
        template.mask.addMaskPlane("FAKE")
        template_fake_bitmask = template.mask.getPlaneBitMask("FAKE")

        # makeTestImage sets the DETECTED plane on the sources; we can use
        # that to set the FAKE plane on the science and template images.
        detected = science_fake_img.mask.getPlaneBitMask("DETECTED")
        fake_pixels = (science_fake_img.mask.array & detected).nonzero()
        science.mask.array[fake_pixels] |= science_fake_bitmask
        detected = tmplt_fake_img.mask.getPlaneBitMask("DETECTED")
        fake_pixels = (tmplt_fake_img.mask.array & detected).nonzero()
        template.mask.array[fake_pixels] |= science_fake_bitmask

        science_fake_masked = (science.mask.array & science_fake_bitmask) > 0
        template_fake_masked = (template.mask.array & template_fake_bitmask) > 0

        subtractConfig = subtractImages.AlardLuptonSubtractTask.ConfigClass()
        subtractConfig.sourceSelector.signalToNoise.fluxField = "truth_instFlux"
        subtractConfig.sourceSelector.signalToNoise.errField = "truth_instFluxErr"
        subtractTask = subtractImages.AlardLuptonSubtractTask(config=subtractConfig)
        subtraction = subtractTask.run(template, science, sources)

        # check subtraction mask plane is set where we set the previous masks
        diff_mask = subtraction.difference.mask

        # science mask should be now in INJECTED
        inj_masked = (diff_mask.array & diff_mask.getPlaneBitMask("INJECTED")) > 0

        # template mask should be now in INJECTED_TEMPLATE
        injTmplt_masked = (diff_mask.array & diff_mask.getPlaneBitMask("INJECTED_TEMPLATE")) > 0

        self.assertFloatsEqual(inj_masked.astype(int), science_fake_masked.astype(int))
        # The template is convolved, so the INJECTED_TEMPLATE mask plane may
        # include more pixels than the FAKE mask plane
        injTmplt_masked &= template_fake_masked
        self.assertFloatsEqual(injTmplt_masked.astype(int), template_fake_masked.astype(int))

        # Now check that detection of fakes have the correct flag for injections
        detectionTask = self._setup_detection()

        output = detectionTask.run(subtraction.matchedScience,
                                   subtraction.matchedTemplate,
                                   subtraction.difference,
                                   subtraction.kernelSources)
        diaSources = output.diaSources[~output.diaSources["sky_source"]].copy(deep=True)

        sci_refIds = []
        tmpl_refIds = []
        for diaSrc in diaSources:
            if diaSrc['base_PsfFlux_instFlux'] > 0:
                self._check_diaSource(science_fake_sources, diaSrc, scale=1, refIds=sci_refIds)
                self.assertTrue(diaSrc['base_PixelFlags_flag_injected'])
                self.assertTrue(diaSrc['base_PixelFlags_flag_injectedCenter'])
                self.assertFalse(diaSrc['base_PixelFlags_flag_injected_template'])
                self.assertFalse(diaSrc['base_PixelFlags_flag_injected_templateCenter'])
            else:
                self._check_diaSource(tmplt_fake_sources, diaSrc, scale=-1, refIds=tmpl_refIds)
                self.assertTrue(diaSrc['base_PixelFlags_flag_injected_template'])
                self.assertTrue(diaSrc['base_PixelFlags_flag_injected_templateCenter'])
                self.assertFalse(diaSrc['base_PixelFlags_flag_injected'])
                self.assertFalse(diaSrc['base_PixelFlags_flag_injectedCenter'])

    def test_mask_streaks(self):
        """Run detection on a difference image containing a streak.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        fluxLevel = 500
        xSize = 400
        ySize = 400
        psfSize = 2.4
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel,
                  "xSize": xSize, "ySize": ySize}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)

        # Configure the detection Task
        detectionTask = self._setup_detection(doMerge=False, doMaskStreaks=True,
                                              raiseOnNoDiaSources=False, raiseOnBadSubtractionRatio=False)

        # Test that no streaks are detected
        difference = science.clone()
        difference.maskedImage -= matchedTemplate.maskedImage
        output = detectionTask.run(science, matchedTemplate, difference, sources)
        outMask = output.subtractedMeasuredExposure.mask.array
        streakMask = output.subtractedMeasuredExposure.mask.getPlaneBitMask("STREAK")
        streakMaskSet = (outMask & streakMask) > 0
        self.assertTrue(np.all(streakMaskSet == 0))

        # Add streak-like shape and check that streak is detected
        difference.image.array[20:23, 40:200] += 50
        output = detectionTask.run(science, matchedTemplate, difference, sources)
        outMask = output.subtractedMeasuredExposure.mask.array
        streakMask = output.subtractedMeasuredExposure.mask.getPlaneBitMask("STREAK")
        streakMaskSet = (outMask & streakMask) > 0
        self.assertTrue(np.all(streakMaskSet[20:23, 40:200]))

        # Add a more trapezoid shaped streak across an image that is
        # fainter and check that it is also detected
        bbox = science.getBBox()
        difference = science.clone()
        difference.maskedImage -= matchedTemplate.maskedImage
        width = 100
        amplitude = 5
        x0 = -100 + bbox.getBeginX()
        y0 = -100 + bbox.getBeginY()
        x1 = xSize + x0 + 100
        y1 = ySize/2
        corner_coords = [lsst.geom.Point2D(x0, y0),
                         lsst.geom.Point2D(x0, y0 + width),
                         lsst.geom.Point2D(x1, y1),
                         lsst.geom.Point2D(x1 + width, y1)]
        streak_trapezoid = afwGeom.Polygon(corner_coords)
        streak_image = streak_trapezoid.createImage(bbox)
        streak_image *= amplitude
        difference.image.array += streak_image.array
        output = detectionTask.run(science, matchedTemplate, difference, sources)
        outMask = output.subtractedMeasuredExposure.mask.array
        streakMask = output.subtractedMeasuredExposure.mask.getPlaneBitMask("STREAK")
        streakMaskSet = (outMask & streakMask) > 0
        # Check that pixel values in streak_image equal the streak amplitude
        streak_check = np.where(streak_image.array == amplitude)
        self.assertTrue(np.all(streakMaskSet[streak_check]))
        # Check that the entire image was not masked STREAK
        self.assertFalse(np.all(streakMaskSet))

    def _setup_sattle_tests(self):
        noiseLevel = 1.
        staticSeed = 1
        fluxLevel = 500
        psfSize = 2.4
        shared_kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel,
                         "x0": 12345, "y0": 67890}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6,
                                         **shared_kwargs)
        science.getInfo().setVisitInfo(makeVisitInfo(id=2))
        detector = DetectorWrapper(numAmps=1).detector
        science.setDetector(detector)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel / 4,
                                           noiseSeed=7, **shared_kwargs)
        difference = science.clone()

        detectionTask = self._setup_detection(doDeblend=True,
                                              badSubtractionRatioThreshold=1.,
                                              doSkySources=False, run_sattle=True,
                                              clusterRadius=1.5)

        return science, matchedTemplate, difference, sources, detectionTask

    @mock.patch.dict(os.environ, {"SATTLE_URI_BASE": "fake_host:1234"})
    def test_sattle_not_available(self):
        science, matchedTemplate, difference, sources, detectionTask = self._setup_sattle_tests()

        response = MockResponse({"allow_list": []}, 500, "sattle internal error")
        with mock.patch('requests.put', return_value=response):
            with self.assertRaises(requests.exceptions.HTTPError):
                detectionTask.run(science, matchedTemplate, difference, sources,
                                  idFactory=IdFactory.makeSimple())

    @mock.patch.dict(os.environ, {"SATTLE_URI_BASE": "fake_host:1234"})
    def test_visit_id_not_in_sattle(self):
        science, matchedTemplate, difference, sources, detectionTask = self._setup_sattle_tests()

        response = MockResponse({"allow_list": []}, 404, "missing visit cache")
        # visit id not in sattle raises
        with self.assertRaises(requests.exceptions.HTTPError):
            with mock.patch('lsst.ip.diffim.detectAndMeasure.requests.put',
                            return_value=response):
                with mock.patch('lsst.ip.diffim.utils.populate_sattle_visit_cache'):
                    detectionTask.run(science, matchedTemplate, difference, sources,
                                      idFactory=IdFactory.makeSimple())

    @mock.patch.dict(os.environ, {"SATTLE_URI_BASE": "fake_host:1234"})
    def test_filter_satellites_some_allowed(self):
        science, matchedTemplate, difference, sources, detectionTask = self._setup_sattle_tests()

        allowed_ids = [1, 5]
        response = MockResponse({"allow_list": allowed_ids}, 200, "some allowed")
        with mock.patch('requests.put', return_value=response):
            output = detectionTask.run(science, matchedTemplate, difference, sources,
                                       idFactory=IdFactory.makeSimple())

        self.assertEqual(len(output.diaSources), 2)

        # Output should be sources 1 and 5 allowed out of 20
        self.assertEqual(set(output.diaSources['id']), set(allowed_ids))

    @mock.patch.dict(os.environ, {"SATTLE_URI_BASE": "fake_host:1234"})
    def test_filter_satellites_all_allowed(self):
        science, matchedTemplate, difference, sources, detectionTask = self._setup_sattle_tests()

        allowed_ids = list(range(1, 21))
        response = MockResponse({"allow_list": allowed_ids}, 200, "all allowed")
        # Run detection and check the results
        with mock.patch('requests.put', return_value=response):
            output = detectionTask.run(science, matchedTemplate, difference, sources,
                                       idFactory=IdFactory.makeSimple())

        # Output should be all sources that went in. 20 go in, 20 should come out
        self.assertEqual(len(output.diaSources), 20)

        self.assertEqual(set(output.diaSources['id']), set(allowed_ids))

    @mock.patch.dict(os.environ, {"SATTLE_URI_BASE": "fake_host:1234"})
    def test_filter_satellites_none_allowed(self):
        science, matchedTemplate, difference, sources, detectionTask = self._setup_sattle_tests()

        response = MockResponse({"allow_list": []}, 200, "none allowed")
        # Run detection and confirm it raises for no diasources
        with self.assertRaises(detectAndMeasure.NoDiaSourcesError):
            with mock.patch('requests.put', return_value=response):
                detectionTask.run(science, matchedTemplate, difference, sources,
                                  idFactory=IdFactory.makeSimple())

    @mock.patch.dict(os.environ, {"SATTLE_URI_BASE": ""})
    def test_fail_on_sattle_misconfiguration(self):
        with self.assertRaises(pexConfig.FieldValidationError):
            self._setup_detection(run_sattle=True)

    def test_trailed_glints(self):
        """Test that the glint_trail column works, and that
        the trailed_glints output contains the expected information.
        """
        noiseLevel = 1.
        staticSeed = 1
        diffim, diaSources = makeTestImage(seed=staticSeed, noiseLevel=noiseLevel, noiseSeed=6)
        self._check_values(diaSources['glint_trail'])

        # Run detection and return the output Struct so we can check it
        def _detection_wrapper(diffim, diaSources):
            detectionTask = self._setup_detection()
            scienceBase, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6)
            matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7)
            science = scienceBase.clone()
            science.maskedImage -= diffim.maskedImage
            difference = science.clone()
            difference.maskedImage -= matchedTemplate.maskedImage
            output = detectionTask.run(science, matchedTemplate, difference, sources)
            return output

        output = _detection_wrapper(diffim, diaSources)
        self.assertTrue('slopes' in output.glintTrailInfo)
        self.assertTrue('intercepts' in output.glintTrailInfo)
        self.assertTrue('stderrs' in output.glintTrailInfo)
        self.assertTrue('lengths' in output.glintTrailInfo)
        self.assertTrue('angles' in output.glintTrailInfo)
        self.assertTrue('center_xs' in output.glintTrailInfo)
        self.assertTrue('center_ys' in output.glintTrailInfo)


class DetectAndMeasureScoreTest(DetectAndMeasureTestBase, lsst.utils.tests.TestCase):
    detectionTask = detectAndMeasure.DetectAndMeasureScoreTask

    def test_detection_xy0(self):
        """Basic functionality test with non-zero x0 and y0.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        fluxLevel = 500
        kernelSize = 31
        psfSize = 2.4
        # Buffer source positions away from the score image's EDGE strip.
        # Preconvolution adds ~kernelSize//2 pixels of EDGE on top of the
        # EDGE already set by detection smoothing on the science image.
        templateBorderSize = kernelSize//2
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel, "x0": 12345, "y0": 67890,
                  "kernelSize": kernelSize, "templateBorderSize": templateBorderSize}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        difference = science.clone()
        subtractTask = subtractImages.AlardLuptonPreconvolveSubtractTask()
        scienceKernel = science.psf.getKernel()
        score = subtractTask._convolveExposure(difference, scienceKernel, subtractTask.convolutionControl)

        # Configure the detection Task
        # Set the subtraction residual metric threshold high, since the template
        # is not actually subtracted from the science image.
        detectionTask = self._setup_detection(doDeblend=True, badSubtractionRatioThreshold=1.,
                                              doSkySources=False, clusterRadius=1.5)

        # Run detection and check the results
        output = detectionTask.run(science, matchedTemplate, difference, score, sources,
                                   idFactory=self.idGenerator.make_table_id_factory())

        # Catalog ids should be very large from this id generator.
        self.assertTrue(all(output.diaSources['id'] > 1000000000))
        subtractedMeasuredExposure = output.subtractedMeasuredExposure

        self.assertImagesEqual(subtractedMeasuredExposure.image, difference.image)

        self.assertEqual(len(output.diaSources), len(sources))
        # no sources should be flagged as negative
        self.assertEqual(len(~output.diaSources["is_negative"]), len(output.diaSources))
        refIds = []
        for source in sources:
            self._check_diaSource(output.diaSources, source, refIds=refIds)

    def test_deblended_measurement_limited_to_footprint(self):
        """Deblended sources should be measured from only their own footprint
        pixels: with neighbor pixels replaced by noise, a source's aperture
        flux recovers its injected value, but should be biased without
        replacement.
        """
        # Set up the simulated images.
        noiseLevel = 1.
        staticSeed = 1
        transientSeed = 6
        psfSize = 2.4
        apColumn = "base_CircularApertureFlux_12_0_instFlux"
        kwargs = {"psfSize": psfSize, "x0": 0, "y0": 0, "xSize": 256, "ySize": 256}
        science, sources = makeTestImage(seed=staticSeed, noiseLevel=noiseLevel, noiseSeed=6,
                                         nSrc=1, **kwargs)
        science.getInfo().setVisitInfo(makeVisitInfo())
        matchedTemplate, _ = makeTestImage(seed=staticSeed, noiseLevel=noiseLevel/4, noiseSeed=7,
                                           nSrc=1, **kwargs)

        # Two equal-flux transients, close enough to share a footprint (so they
        # are deblended) but far enough apart to be detected as separate peaks
        # and split into two clusters. Their separation is well within the 12
        # pixel aperture, so each source's aperture overlaps the other.
        fluxLevel = 3000.
        separation = 10.
        center = 128.
        xLoc = [center - separation/2, center + separation/2]
        yLoc = [center, center]
        transients, _ = makeTestImage(seed=transientSeed, nSrc=2, xLoc=xLoc, yLoc=yLoc,
                                      flux=[fluxLevel, fluxLevel],
                                      noiseLevel=noiseLevel, noiseSeed=8, **kwargs)
        difference = science.clone()
        difference.maskedImage -= matchedTemplate.maskedImage
        difference.maskedImage += transients.maskedImage
        subtractTask = subtractImages.AlardLuptonPreconvolveSubtractTask()
        scienceKernel = science.psf.getKernel()
        score = subtractTask._convolveExposure(difference, scienceKernel, subtractTask.convolutionControl)

        def _run(doReplaceWithNoise):
            detectionTask = self._setup_detection(doDeblend=True, doSkySources=False,
                                                  clusterRadius=1.0, badSubtractionRatioThreshold=1.,
                                                  doReplaceWithNoise=doReplaceWithNoise)
            diaSources = detectionTask.run(
                science, matchedTemplate, difference.clone(), score.clone(), sources,
                idFactory=self.idGenerator.make_table_id_factory()).diaSources
            # The blend should split into two separate deblended diaSources.
            self.assertEqual(len(diaSources), 2)
            self.assertTrue(all(diaSources["is_deblended"]))
            return np.array(diaSources[apColumn])

        apFluxReplaced = _run(doReplaceWithNoise=True)
        apFluxContaminated = _run(doReplaceWithNoise=False)

        # Every source's aperture flux is inflated by its neighbor when the
        # neighbor pixels are left in place.
        self.assertTrue(np.all(apFluxContaminated > apFluxReplaced))
        # With the neighbor replaced by noise, aperture flux recovers the
        # injected flux; without it, the aperture flux is inflated well beyond
        # tolerance.
        self.assertFloatsAlmostEqual(np.mean(apFluxReplaced), fluxLevel, rtol=0.1)
        self.assertGreater(np.mean(apFluxContaminated), fluxLevel*1.3)

    def test_measurements_finite(self):
        """Measured fluxes and centroids should always be finite.
        """
        columnNames = ["coord_ra", "coord_dec", "ip_diffim_forced_PsfFlux_instFlux",
                       "ip_diffim_forced_template_PsfFlux_instFlux"]

        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        transientSeed = 6
        xSize = 256
        ySize = 256
        psfSize = 2.4
        kwargs = {"psfSize": psfSize, "x0": 0, "y0": 0,
                  "xSize": xSize, "ySize": ySize}
        science, sources = makeTestImage(seed=staticSeed, noiseLevel=noiseLevel, noiseSeed=6,
                                         nSrc=1, **kwargs)
        matchedTemplate, _ = makeTestImage(seed=staticSeed, noiseLevel=noiseLevel/4, noiseSeed=7,
                                           nSrc=1, **kwargs)
        rng = np.random.RandomState(3)
        xLoc = np.arange(-5, xSize+5, 10)
        rng.shuffle(xLoc)
        yLoc = np.arange(-5, ySize+5, 10)
        rng.shuffle(yLoc)
        transients, transientSources = makeTestImage(seed=transientSeed,
                                                     nSrc=len(xLoc), fluxLevel=1000.,
                                                     noiseLevel=noiseLevel, noiseSeed=8,
                                                     xLoc=xLoc, yLoc=yLoc,
                                                     **kwargs)
        difference = science.clone()
        difference.maskedImage -= matchedTemplate.maskedImage
        difference.maskedImage += transients.maskedImage
        subtractTask = subtractImages.AlardLuptonPreconvolveSubtractTask()
        scienceKernel = science.psf.getKernel()
        score = subtractTask._convolveExposure(difference, scienceKernel, subtractTask.convolutionControl)

        # Configure the detection Task
        detectionTask = self._setup_detection(doForcedMeasurement=True)

        # Run detection and check the results
        output = detectionTask.run(science, matchedTemplate, difference, score, sources)

        for column in columnNames:
            self._check_values(output.diaSources[column])
        self._check_values(output.diaSources.getX(), minValue=0, maxValue=xSize)
        self._check_values(output.diaSources.getY(), minValue=0, maxValue=ySize)
        self._check_values(output.diaSources.getPsfInstFlux())

    def test_detect_transients(self):
        """Run detection on a difference image containing transients.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        transientSeed = 6
        nTransients = 10
        transientFlux = 1000
        fluxLevel = 500
        psfSize = 2.4
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel}
        scienceBase, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        scienceKernel = scienceBase.psf.getKernel()
        subtractTask = subtractImages.AlardLuptonPreconvolveSubtractTask()

        # Configure the detection Task
        detectionTask = self._setup_detection(doMerge=False)
        kwargs["seed"] = transientSeed
        kwargs["nSrc"] = nTransients
        kwargs["fluxLevel"] = transientFlux

        # Run detection and check the results
        def _run_and_check_detections(positive=True):
            """Simulate positive or negative transients and run detection.

            Parameters
            ----------
            positive : `bool`, optional
                If set, use positive transient sources.
            """

            transients, transientSources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=8, **kwargs)
            science = scienceBase.clone()
            if positive:
                science.maskedImage += transients.maskedImage
            else:
                science.maskedImage -= transients.maskedImage
            difference = science.clone()
            difference.maskedImage -= matchedTemplate.maskedImage
            score = subtractTask._convolveExposure(difference, scienceKernel, subtractTask.convolutionControl)
            # NOTE: NoiseReplacer (run by forcedMeasurement) can modify the
            # science image if we've e.g. removed parents post-deblending.
            # Pass a clone of the science image, so that it doesn't disrupt
            # later tests.
            output = detectionTask.run(science, matchedTemplate, difference, score, sources)
            refIds = []
            scale = 1. if positive else -1.
            # sources near the edge may have untrustworthy centroids
            goodSrcFlags = ~output.diaSources['base_PixelFlags_flag_edge']
            for diaSource, goodSrcFlag in zip(output.diaSources, goodSrcFlags):
                if goodSrcFlag:
                    self._check_diaSource(transientSources, diaSource, refIds=refIds, scale=scale)
        _run_and_check_detections(positive=True)
        _run_and_check_detections(positive=False)

    def test_detect_dipoles(self):
        """Run detection on a difference image containing dipoles.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        fluxLevel = 1000
        fluxRange = 1.5
        nSources = 10
        offset = 1
        xSize = 300
        ySize = 300
        kernelSize = 31
        psfSize = 2.4
        # Avoid placing sources near the edge for this test, so that we can
        # easily check that the correct number of sources are detected.
        templateBorderSize = kernelSize//2
        dipoleFlag = "ip_diffim_DipoleFit_classification"
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel, "fluxRange": fluxRange,
                  "nSrc": nSources, "templateBorderSize": templateBorderSize, "kernelSize": kernelSize,
                  "xSize": xSize, "ySize": ySize}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        difference = science.clone()
        # Shift the template by a pixel in order to make dipoles in the difference image.
        matchedTemplate.image.array[...] = np.roll(matchedTemplate.image.array[...], offset, axis=0)
        matchedTemplate.variance.array[...] = np.roll(matchedTemplate.variance.array[...], offset, axis=0)
        matchedTemplate.mask.array[...] = np.roll(matchedTemplate.mask.array[...], offset, axis=0)
        difference.maskedImage -= matchedTemplate.maskedImage[science.getBBox()]
        subtractTask = subtractImages.AlardLuptonPreconvolveSubtractTask()
        scienceKernel = science.psf.getKernel()
        score = subtractTask._convolveExposure(difference, scienceKernel, subtractTask.convolutionControl)

        detectionTask = self._setup_detection(badSubtractionRatioThreshold=0.3)
        output = detectionTask.run(science, matchedTemplate, difference, score, sources)
        diaSources = output.diaSources[~output.diaSources["sky_source"]].copy(deep=True)
        self.assertEqual(len(diaSources), len(sources))
        refIds = []
        for diaSource in diaSources:
            if diaSource[dipoleFlag]:
                self._check_diaSource(sources, diaSource, refIds=refIds, scale=0,
                                      rtol=0.05, atol=None, usePsfFlux=False)
                self.assertFloatsAlmostEqual(diaSource["ip_diffim_DipoleFit_orientation"],
                                             -np.pi / 2, atol=2.)
                self.assertFloatsAlmostEqual(diaSource["ip_diffim_DipoleFit_separation"], offset, rtol=0.1)
            else:
                raise ValueError("DiaSource with ID %s is not a dipole!", diaSource.getId())

    def test_sky_sources(self):
        """Add sky sources and check that they are sufficiently far from other
        sources and have negligible flux.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        transientSeed = 6
        transientFluxLevel = 1000.
        transientFluxRange = 1.5
        fluxLevel = 500
        psfSize = 2.4
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        transients, transientSources = makeTestImage(seed=transientSeed, psfSize=2.4,
                                                     nSrc=10, fluxLevel=transientFluxLevel,
                                                     fluxRange=transientFluxRange,
                                                     noiseLevel=noiseLevel, noiseSeed=8)
        difference = science.clone()
        difference.maskedImage -= matchedTemplate.maskedImage
        difference.maskedImage += transients.maskedImage
        subtractTask = subtractImages.AlardLuptonPreconvolveSubtractTask()
        scienceKernel = science.psf.getKernel()
        kernelWidth = np.max(scienceKernel.getDimensions())//2
        score = subtractTask._convolveExposure(difference, scienceKernel, subtractTask.convolutionControl)

        # Configure the detection Task
        detectionTask = self._setup_detection(doSkySources=True)

        # Run detection and check the results
        output = detectionTask.run(science, matchedTemplate, difference, score, sources,
                                   idFactory=self.idGenerator.make_table_id_factory())
        nSkySourcesGenerated = detectionTask.metadata["n_skySources"]
        skySources = output.diaSources[output.diaSources["sky_source"]]
        self.assertEqual(len(skySources), nSkySourcesGenerated)
        for skySource in skySources:
            # Disable the sky_source flag to enable checks.
            skySource["sky_source"] = False
            # The sky sources should not be close to any other source
            with self.assertRaises(AssertionError):
                self._check_diaSource(transientSources, skySource, matchDistance=kernelWidth)
            with self.assertRaises(AssertionError):
                self._check_diaSource(sources, skySource, matchDistance=kernelWidth)
            # The sky sources should have low flux levels.
            self._check_diaSource(transientSources, skySource, matchDistance=1000, scale=0.,
                                  atol=np.sqrt(transientFluxRange*transientFluxLevel))

        # Catalog ids should be very large from this id generator.
        self.assertTrue(all(output.diaSources['id'] > 1000000000))

    def test_exclude_mask_detections(self):
        """Sources with certain bad mask planes set should not be detected.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        transientSeed = 6
        fluxLevel = 500
        radius = 2
        psfSize = 2.4
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        science.getInfo().setVisitInfo(makeVisitInfo())
        detector = DetectorWrapper(numAmps=1).detector
        science.setDetector(detector)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)

        subtractTask = subtractImages.AlardLuptonPreconvolveSubtractTask()
        scienceKernel = science.psf.getKernel()
        # Configure the detection Task
        badSourceFlags = ["base_PixelFlags_flag_offimage",
                          "base_PixelFlags_flag_edgeCenterAll",
                          "base_PixelFlags_flag_badCenterAll",
                          "base_PixelFlags_flag_saturatedCenterAll", ]
        detectionTask = self._setup_detection(nSkySources=0, badSourceFlags=badSourceFlags)
        excludeMaskPlanes = ["EDGE", "BAD", "SAT"]
        nBad = len(excludeMaskPlanes)
        self.assertGreater(nBad, 0)
        kwargs["seed"] = transientSeed
        kwargs["nSrc"] = nBad
        kwargs["fluxLevel"] = 1000

        # Run detection and check the results
        def _run_and_check_detections(setFlags=True):
            transients, transientSources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=8, **kwargs)
            difference = science.clone()
            difference.maskedImage -= matchedTemplate.maskedImage
            difference.maskedImage += transients.maskedImage
            if setFlags:
                for src, badMask in zip(transientSources, excludeMaskPlanes):
                    srcX = int(src.getX())
                    srcY = int(src.getY())
                    srcBbox = lsst.geom.Box2I(lsst.geom.Point2I(srcX - radius, srcY - radius),
                                              lsst.geom.Extent2I(2*radius + 1, 2*radius + 1))
                    difference[srcBbox].mask.array |= lsst.afw.image.Mask.getPlaneBitMask(badMask)
            score = subtractTask._convolveExposure(difference, scienceKernel, subtractTask.convolutionControl)
            if setFlags:
                with self.assertRaises(AlgorithmError):
                    output = detectionTask.run(science, matchedTemplate, difference, score, sources)
            else:
                output = detectionTask.run(science, matchedTemplate, difference, score, sources)
                refIds = []
                goodSrcFlags = checkMask(difference.mask, transientSources, excludeMaskPlanes)
                self.assertEqual(np.sum(~goodSrcFlags), 0)
                for diaSource, goodSrcFlag in zip(output.diaSources, goodSrcFlags):
                    if ~goodSrcFlag:
                        with self.assertRaises(AssertionError):
                            self._check_diaSource(transientSources, diaSource, refIds=refIds)
                    else:
                        self._check_diaSource(transientSources, diaSource, refIds=refIds)
        _run_and_check_detections(setFlags=False)
        _run_and_check_detections(setFlags=True)

    def test_detect_transients_with_background(self):
        """Background measured on the difference image should be subtracted
        from the score image so that transients are still detected cleanly.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        transientSeed = 6
        nTransients = 10
        transientFlux = 1000
        fluxLevel = 500
        xSize = 512
        ySize = 512
        x0 = 123
        y0 = 456
        kernelSize = 31
        psfSize = 2.4
        # Avoid placing sources near the edge for this test, so that we can
        # easily check that the correct number of sources are detected.
        templateBorderSize = kernelSize//2
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel,
                  "xSize": xSize, "ySize": ySize, "x0": x0, "y0": y0,
                  "kernelSize": kernelSize, "templateBorderSize": templateBorderSize}
        chebyshev_params = [2.2, 2.1, 2.0, 1.2, 1.1, 1.0]

        # The background model must cover the grown image bbox, otherwise it
        # would be extrapolated outside its declared domain.
        bbox2D = lsst.geom.Box2D(
            lsst.geom.Point2D(x0 - templateBorderSize, y0 - templateBorderSize),
            lsst.geom.Extent2D(xSize + 2*templateBorderSize, ySize + 2*templateBorderSize))
        background_model = afwMath.Chebyshev1Function2D(chebyshev_params, bbox2D)
        scienceBase, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6,
                                             background=background_model, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        subtractTask = subtractImages.AlardLuptonPreconvolveSubtractTask()
        scienceKernel = scienceBase.psf.getKernel()

        # Configure the detection Task
        detectionTask = self._setup_detection(doMerge=False, doSubtractBackground=True)
        kwargs["seed"] = transientSeed
        kwargs["nSrc"] = nTransients
        kwargs["fluxLevel"] = transientFlux

        def _run_and_check_detections(positive=True):
            transients, transientSources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=8, **kwargs)
            science = scienceBase.clone()
            if positive:
                science.maskedImage += transients.maskedImage
            else:
                science.maskedImage -= transients.maskedImage
            difference = science.clone()
            difference.maskedImage -= matchedTemplate.maskedImage
            score = subtractTask._convolveExposure(difference, scienceKernel,
                                                   subtractTask.convolutionControl)
            # Record the score image metric before detection so we can verify
            # that the background was actually subtracted from it.
            originalScoreMedian = np.median(score.image.array[np.isfinite(score.image.array)])
            originalDiffimMedian = np.median(difference.image.array[np.isfinite(difference.image.array)])
            output = detectionTask.run(science, matchedTemplate, difference, score, sources)

            # The background subtraction should leave a non-empty BackgroundList.
            self.assertGreater(len(output.differenceBackground), 0)
            # The difference image should have been modified in place by the
            # background subtraction, so its median should shift noticeably.
            subtractedScoreMedian = np.median(score.image.array[np.isfinite(score.image.array)])
            self.assertLess(np.abs(subtractedScoreMedian), np.abs(originalScoreMedian))
            subtractedDiffimMedian = np.median(difference.image.array[np.isfinite(difference.image.array)])
            self.assertLess(np.abs(subtractedDiffimMedian), np.abs(originalDiffimMedian))

            refIds = []
            scale = 1. if positive else -1.
            for transient in transientSources:
                self._check_diaSource(output.diaSources, transient, refIds=refIds, scale=scale)
        _run_and_check_detections(positive=True)
        _run_and_check_detections(positive=False)

    def test_clear_no_data_interior(self):
        """Clearing the interior of ``NO_DATA`` regions should not change the
        diaSources.
        """
        subtractTask = subtractImages.AlardLuptonPreconvolveSubtractTask()

        def run(task, science, matchedTemplate, difference, sources):
            score = subtractTask._convolveExposure(difference, science.psf.getKernel(),
                                                   subtractTask.convolutionControl)
            return task.run(science, matchedTemplate, difference, score, sources)
        self._check_no_data_interior(run)

    def test_background_detection_mask_not_kept(self):
        """The detection masks of the difference image should match those of
        the score image, without the detections used to fit the background.
        """
        kwargs = {"seed": 1, "psfSize": 2.4, "fluxLevel": 500, "kernelSize": 31,
                  "templateBorderSize": 15}
        science, sources = makeTestImage(noiseLevel=1., noiseSeed=6, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=0.25, noiseSeed=7, **kwargs)
        difference = science.clone()
        # Small-scale structure that the first-pass background fit removes
        # but the final fit does not, so the two passes detect different
        # pixels.
        difference.image.array += 0.3*np.sin(np.arange(difference.getWidth())/20.)
        subtractTask = subtractImages.AlardLuptonPreconvolveSubtractTask()
        score = subtractTask._convolveExposure(difference, science.psf.getKernel(),
                                               subtractTask.convolutionControl)
        detectionTask = self._setup_detection(doSubtractBackground=True, doSkySources=False,
                                              badSubtractionRatioThreshold=1.)

        output = detectionTask.run(science, matchedTemplate, difference, score, sources)

        differenceMask = output.subtractedMeasuredExposure.mask
        scoreMask = output.scoreMeasuredExposure.mask
        for plane in ("DETECTED", "DETECTED_NEGATIVE"):
            with self.subTest(plane=plane):
                differencePix = differenceMask.array & differenceMask.getPlaneBitMask(plane) > 0
                scorePix = scoreMask.array & scoreMask.getPlaneBitMask(plane) > 0
                self.assertGreater(scorePix.sum(), 0)
                np.testing.assert_array_equal(differencePix, scorePix)

    def test_mask_cosmic_rays(self):
        """Cosmic rays detected on the difference image should propagate
        to the mask of the returned (measured) exposure. This version creates
        and uses a Score image for detection.
        """
        # Set up the simulated images
        noiseLevel = 1.
        staticSeed = 1
        fluxLevel = 500
        xSize = 400
        ySize = 400
        psfSize = 2.4
        kwargs = {"seed": staticSeed, "psfSize": psfSize, "fluxLevel": fluxLevel,
                  "xSize": xSize, "ySize": ySize}
        science, sources = makeTestImage(noiseLevel=noiseLevel, noiseSeed=6, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=noiseLevel/4, noiseSeed=7, **kwargs)
        subtractTask = subtractImages.AlardLuptonPreconvolveSubtractTask()
        scienceKernel = science.psf.getKernel()
        crMask = science.mask.getPlaneBitMask("CR")

        # Configure the detection Task
        detectionTask = self._setup_detection(doMerge=False, doSkySources=True)

        # Test that no CRs are detected when none are present.
        transients, _ = makeTestImage(noiseLevel=noiseLevel, noiseSeed=8, nSrc=10, **kwargs)
        science.maskedImage += transients.maskedImage
        difference = science.clone()
        difference.maskedImage -= matchedTemplate.maskedImage
        score = subtractTask._convolveExposure(difference, scienceKernel, subtractTask.convolutionControl)
        output = detectionTask.run(science, matchedTemplate, difference, score, sources)
        self.assertFalse(np.any((output.subtractedMeasuredExposure.mask.array & crMask) > 0))

        crX0 = round(sources.getX()[0] - science.getX0())
        crY0 = round(sources.getY()[0] - science.getY0())
        crX1 = round(sources.getX()[1] - science.getX0())
        crY1 = round(sources.getY()[1] - science.getY0())
        # Inject CR-like shapes into the difference image. CR detection runs
        # on the difference, and the mask should propagate to the measured
        # exposure returned by the task.
        crMaskSetInput = np.zeros(difference.image.array.shape, bool)
        crMaskSetInput[crX0:crX0+1, crY0:crY0+5] = True
        crMaskSetInput[crX1:crX1+5, crY1:crY1+1] = True
        difference.image.array[crMaskSetInput] += 1234
        score = subtractTask._convolveExposure(difference, scienceKernel, subtractTask.convolutionControl)
        output = detectionTask.run(science, matchedTemplate, difference, score, sources)
        crMaskSet = (output.subtractedMeasuredExposure.mask.array & crMask) > 0
        self.assertFalse(np.any(crMaskSet[~crMaskSetInput]))
        self.assertTrue(np.all(crMaskSet[crMaskSetInput]))


class TestNegativePeaks(lsst.utils.tests.TestCase):
    """Tests of deblending and merging negative peaks, to test fixes for the
    various problems found on DM-48596.
    """

    def testMergeFootprints(self):
        """Test that merging footprints does not cause negative ones to
        disappear (e.g. get merged into non-connected footprints).

        As implemented, the diffim will have three positive sources (one a
        blended pair), and 7 negative sources (two a blended pair).
        """
        # Make a template image with multiple blends, designed to trigger the
        # negative-footprint-related bug in `FootprintSet.merge`.
        bbox = lsst.geom.Box2I(lsst.geom.Point2I(0, 0), lsst.geom.Point2I(400, 200))
        dataset = lsst.meas.base.tests.TestDataset(bbox)
        # Because these sources are on the template, they will be negative on
        # the diffim, unless the pixels are explicitly made negative via
        # `template.image.subset` below.
        # positive isolated source on diffim
        dataset.addSource(instFlux=.5E5, centroid=lsst.geom.Point2D(25, 26))
        # negative isolated source on diffim
        dataset.addSource(instFlux=.7E5, centroid=lsst.geom.Point2D(75, 24),
                          shape=lsst.afw.geom.Quadrupole(12, 7, 2))
        delta = 10
        # negative blended pair on diffim
        with dataset.addBlend() as family:
            family.addChild(instFlux=1E5, centroid=lsst.geom.Point2D(150, 72))
            family.addChild(instFlux=1.5E5, centroid=lsst.geom.Point2D(150+delta, 74))
        # positive blended pair on diffim
        with dataset.addBlend() as family:
            family.addChild(instFlux=2E5, centroid=lsst.geom.Point2D(250, 72))
            family.addChild(instFlux=2.5E5, centroid=lsst.geom.Point2D(250+delta, 74))
        # negative blended pair on diffim
        with dataset.addBlend() as family:
            family.addChild(instFlux=3E5, centroid=lsst.geom.Point2D(350, 72))
            family.addChild(instFlux=3.5E5, centroid=lsst.geom.Point2D(350+delta, 74))
        # negative isolated source on diffim
        dataset.addSource(instFlux=4E5, centroid=lsst.geom.Point2D(75, 124))
        # negative isolated source on diffim
        dataset.addSource(instFlux=5E5, centroid=lsst.geom.Point2D(175, 124))
        schema = lsst.meas.base.tests.TestDataset.makeMinimalSchema()
        schema.addField("sky_source", "Flag", "Sky source.")
        template, catalog = dataset.realize(noise=100.0, schema=schema)
        # These will be positive sources on the diffim (as noted above).
        template.image.subset(lsst.geom.Box2I(lsst.geom.Point2I(15, 15),
                                              lsst.geom.Point2I(35, 35))).array *= -1
        template.image.subset(lsst.geom.Box2I(lsst.geom.Point2I(230, 60),
                                              lsst.geom.Point2I(270, 85))).array *= -1
        dataset = lsst.meas.base.tests.TestDataset(bbox)
        science, _ = dataset.realize(noise=100.0, schema=schema)
        difference = science.clone()
        difference.image -= template.image

        config = detectAndMeasure.DetectAndMeasureTask.ConfigClass()
        config.doDeblend = True
        # Keep the positive blended pair (~10 px apart) in a single cluster, so
        # this test exercises footprint merging rather than deblend splitting.
        config.deblend.clusterRadius = 3.0
        config.raiseOnBadSubtractionRatio = False
        config.raiseOnNoDiaSources = False
        task = detectAndMeasure.DetectAndMeasureTask(config=config)
        result = task.run(science, template, difference, catalog)

        # The original bug manifested as the (175,124) source disappaering in
        # the merge step, and being included in the peaks of a duplicated
        # (75,124) source, even though their footprints are not connected.
        mask = np.isclose(result.diaSources["slot_Centroid_x"], 75) & \
            np.isclose(result.diaSources["slot_Centroid_y"], 124)
        self.assertEqual(mask.sum(), 1)
        peaks = result.diaSources[mask][0].getFootprint().peaks
        self.assertEqual(len(peaks), 1)
        self.assertEqual(peaks[0].getIx(), 75)
        self.assertEqual(peaks[0].getIy(), 124)

        mask = np.isclose(result.diaSources["slot_Centroid_x"], 175) & \
            np.isclose(result.diaSources["slot_Centroid_y"], 124)
        self.assertEqual(mask.sum(), 1)
        peaks = result.diaSources[mask][0].getFootprint().peaks
        self.assertEqual(len(peaks), 1)
        self.assertEqual(peaks[0].getIx(), 175)
        self.assertEqual(peaks[0].getIy(), 124)

        # This checks that all the returned footprints have exactly one peak;
        # it's a more general test than the above, but I'm keeping that for
        # the more explicit test of the original bugged sources.
        peak_x = np.array([peak['f_x'] for src in result.diaSources for peak in src.getFootprint().peaks])
        peak_y = np.array([peak['f_y'] for src in result.diaSources for peak in src.getFootprint().peaks])
        peaks = np.column_stack((peak_x, peak_y))
        unique_peaks, counts = np.unique(peaks, axis=0, return_counts=True)
        self.assertEqual(np.sum(counts > 1), 0)

        # Two positive sources should not have `is_negative` set: the isolated
        # source at (25, 26) and the positive blended pair, which stays merged
        # as a single source because its peaks are within ``clusterRadius``.
        self.assertEqual((~result.diaSources["is_negative"]).sum(), 2)

    def testReorderPeaksBySignificance(self):
        """A merged footprint whose most significant peak is negative should
        have that peak first after re-ordering, even though the merge lists
        positive peaks before negative ones.
        """
        config = detectAndMeasure.DetectAndMeasureTask.ConfigClass()
        task = detectAndMeasure.DetectAndMeasureTask(config=config)

        # Peak schema with a significance field, as SourceDetectionTask
        # produces for pixel_stdev thresholds.
        mapper = afwTable.SchemaMapper(afwDetection.PeakTable.makeMinimalSchema())
        mapper.addMinimalSchema(afwDetection.PeakTable.makeMinimalSchema())
        mapper.addOutputField("significance", type=float, doc="")
        peakSchema = mapper.getOutputSchema()

        diaSources = afwTable.SourceCatalog(task.schema)
        source = diaSources.addNew()
        spans = afwGeom.SpanSet(geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(10, 10)))
        footprint = afwDetection.Footprint(spans, peakSchema)
        # Merge order is [positive, negative]: a weak positive peak first,
        # then a more significant negative peak.
        footprint.addPeak(1, 1, 30.0)
        footprint.peaks[-1]["significance"] = 5.0
        footprint.addPeak(2, 2, -500.0)
        footprint.peaks[-1]["significance"] = 40.0
        source.setFootprint(footprint)

        task._reorderPeaksBySignificance(diaSources)

        peaks = source.getFootprint().peaks
        self.assertEqual(peaks[0].getPeakValue(), -500.0)
        self.assertEqual(peaks[0]["significance"], 40.0)
        self.assertEqual(peaks[1].getPeakValue(), 30.0)
        self.assertEqual(peaks[1]["significance"], 5.0)

    def testMergedPeakSignificance(self):
        """Merged diaSource peaks carry the signal-to-noise of the smoothed
        difference image at the peak, positive for negative peaks too.
        """
        bbox = lsst.geom.Box2I(lsst.geom.Point2I(0, 0), lsst.geom.Extent2I(200, 100))
        schema = lsst.meas.base.tests.TestDataset.makeMinimalSchema()
        schema.addField("sky_source", "Flag", "Sky source.")
        science, catalog = lsst.meas.base.tests.TestDataset(bbox).realize(noise=10.0, schema=schema)
        template, _ = lsst.meas.base.tests.TestDataset(bbox).realize(noise=10.0, schema=schema)
        # A noise-free difference image with a uniform variance plane, so the
        # expected significance follows from the source fluxes alone.
        difference = science.clone()
        psf = difference.psf
        sigma = psf.computeShape(psf.getAveragePosition()).getDeterminantRadius()
        variance = 25.0
        difference.image.array[:] = 0.0
        difference.variance.array[:] = variance
        # (x, y, flux) of an isolated positive source, an isolated negative
        # source, and a dipole whose lobes merge into one footprint.
        sources = [(40, 30, 4000.0), (100, 30, -6000.0), (150, 60, 5000.0), (158, 60, -3000.0)]
        for x, y, flux in sources:
            stamp = psf.computeImage(lsst.geom.Point2D(x, y))
            difference.image[stamp.getBBox()].array[:] += flux*stamp.array

        config = detectAndMeasure.DetectAndMeasureTask.ConfigClass()
        config.doSkySources = False
        config.raiseOnBadSubtractionRatio = False
        config.raiseOnNoDiaSources = False
        task = detectAndMeasure.DetectAndMeasureTask(config=config)
        diaSources = task.run(science, template, difference, catalog).diaSources

        def expected(ix, iy):
            # Detection smooths with a Gaussian of the PSF width, which turns
            # each source into a Gaussian of variance 2 sigma^2 and divides the
            # white noise by 2 sqrt(pi) sigma.
            value = sum(flux/(4*np.pi*sigma**2)*np.exp(-((ix - x)**2 + (iy - y)**2)/(4*sigma**2))
                        for x, y, flux in sources)
            return abs(value)*2*np.sqrt(np.pi)*sigma/np.sqrt(variance)

        self.assertIn("significance", diaSources[0].getFootprint().peaks.schema)
        # The dipole's lobes share one merged footprint.
        self.assertEqual(sorted(len(source.getFootprint().peaks) for source in diaSources), [1, 1, 2])
        peaks = [peak for source in diaSources for peak in source.getFootprint().peaks]
        self.assertEqual(sum(peak["merge_peak_negative"] for peak in peaks), 2)
        for peak in peaks:
            with self.subTest(x=peak.getIx(), y=peak.getIy()):
                self.assertGreater(peak["significance"], 0)
                self.assertFloatsAlmostEqual(peak["significance"], expected(peak.getIx(), peak.getIy()),
                                             rtol=1e-3)

    def _makeDeblendableCatalog(self, schema, bbox, peakXY):
        """A single-source catalog whose footprint has well-separated peaks."""
        peakSchema = afwDetection.FootprintMergeList(
            afwTable.SourceTable.makeMinimalSchema(), ["positive", "negative"]).getPeakSchema()
        negativeKey = peakSchema.find("merge_peak_negative").key
        positiveKey = peakSchema.find("merge_peak_positive").key
        catalog = afwTable.SourceCatalog(schema)
        source = catalog.addNew()
        footprint = afwDetection.Footprint(afwGeom.SpanSet(bbox), peakSchema)
        for ix, iy in peakXY:
            peak = footprint.addPeak(ix, iy, 100.0)
            peak.set(negativeKey, False)
            peak.set(positiveKey, True)
        source.setFootprint(footprint)
        return catalog

    def testDeblendGuardrailSkipsManyPeaks(self):
        """A deblendable footprint with more peaks than the cap is left whole."""
        config = detectAndMeasure.DetectAndMeasureTask.ConfigClass()
        config.doDeblend = True
        config.deblend.maxPeaks = 2
        task = detectAndMeasure.DetectAndMeasureTask(config=config)
        # psfSize=1 keeps the linking radius small enough that the peaks below
        # split into separate clusters, so the footprint is deblendable.
        difference, _ = makeTestImage(psfSize=1., x0=0, y0=0)
        bbox = geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(40, 40))
        # Three peaks, spaced beyond the linking radius, so the footprint is
        # deblendable but exceeds maxPeaks.
        diaSources = self._makeDeblendableCatalog(task.schema, bbox, [(8, 20), (20, 20), (32, 20)])
        result = task.deblend.run(diaSources, difference, difference).diaSources
        self.assertEqual(len(result), 1)
        self.assertFalse(result[0]["is_deblended"])
        self.assertEqual(task.deblend.metadata["nSkipped"], 1)

    def testDeblendGuardrailSkipsLargeArea(self):
        """A deblendable footprint bigger than the area cap is left whole."""
        config = detectAndMeasure.DetectAndMeasureTask.ConfigClass()
        config.doDeblend = True
        config.deblend.maxFootprintArea = 100
        task = detectAndMeasure.DetectAndMeasureTask(config=config)
        difference, _ = makeTestImage(psfSize=1., x0=0, y0=0)
        bbox = geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(40, 40))  # area 1600 > 100
        diaSources = self._makeDeblendableCatalog(task.schema, bbox, [(8, 20), (20, 20), (32, 20)])
        result = task.deblend.run(diaSources, difference, difference).diaSources
        self.assertEqual(len(result), 1)
        self.assertFalse(result[0]["is_deblended"])
        self.assertEqual(task.deblend.metadata["nSkipped"], 1)


def makeVisitInfo(id=1):
    """Return a non-NaN visitInfo."""
    return afwImage.VisitInfo(id=id,
                              exposureTime=10.01,
                              darkTime=11.02,
                              date=dafBase.DateTime(65321.1, dafBase.DateTime.MJD, dafBase.DateTime.TAI),
                              ut1=12345.1,
                              era=45.1*geom.degrees,
                              boresightRaDec=geom.SpherePoint(23.1, 73.2, geom.degrees),
                              boresightAzAlt=geom.SpherePoint(134.5, 33.3, geom.degrees),
                              boresightAirmass=1.73,
                              boresightRotAngle=73.2*geom.degrees,
                              rotType=afwImage.RotType.SKY,
                              observatory=Observatory(
                                  11.1*geom.degrees, 22.2*geom.degrees, 0.333),
                              weather=Weather(1.1, 2.2, 34.5),
                              )


class DetectAndMeasureOutputFormatTest(DetectAndMeasureTestBase, lsst.utils.tests.TestCase):
    """Tests of the conversion of the output images to `lsst.images` types.
    """
    detectionTask = detectAndMeasure.DetectAndMeasureTask

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        # `DifferenceImage.from_legacy` needs a detector with per-amplifier
        # raw geometry and a FIELD_ANGLE transform; the simpler
        # `DetectorWrapper` detector used elsewhere in this file does not
        # have either, and fails to convert.
        cls.detector = list(CameraWrapper().camera)[0]

    def setUp(self):
        self.dataId = lsst.daf.butler.DataCoordinate.standardize(
            instrument="I",
            visit=42,
            detector=12,
            universe=lsst.daf.butler.DimensionUniverse(),
        )
        # The exposure record that `runQuantum` rebuilds from the
        # observation metadata of the input difference image.
        self.exposureRecord = makeTestExposureRecord(self.dataId.universe,
                                                     instrument=self.dataId["instrument"],
                                                     visit=self.dataId["visit"])

    @staticmethod
    def _makeTemplateInfo(patch=42):
        """Return one record of a coadd that went into a template.

        Parameters
        ----------
        patch : `int`, optional
            Identifier of the patch the record describes.

        Returns
        -------
        info : `lsst.images.DifferenceImageTemplateInfo`
            The record.
        """
        return DifferenceImageTemplateInfo(
            skymap="skymap", tract=9813, patch=patch, dataset_id=uuid.uuid4(),
            dataset_run="a/template/run", bounds=Polygon.from_box(Box.factory[0:50, 0:50]),
            psf_shape_xx=4.0, psf_shape_yy=4.0, psf_shape_xy=0.0, psf_shape_flag=False)

    @staticmethod
    def _makeKernel(scale=1.0):
        """Return a PSF matching kernel of the one form that can be attached
        to a difference image.

        Parameters
        ----------
        scale : `float`, optional
            Coefficient of the first basis kernel, to tell two kernels apart.

        Returns
        -------
        kernel : `lsst.images.convolution_kernels.ImageBasisConvolutionKernel`
            The kernel.
        """
        basis = []
        for sigma in (1.0, 2.0):
            image = afwImage.ImageD(5, 5)
            y, x = np.mgrid[-2:3, -2:3]
            image.array[:] = np.exp(-(x**2 + y**2)/(2*sigma**2))
            basis.append(afwMath.FixedKernel(image))
        bbox = lsst.geom.Box2D(lsst.geom.Box2I(lsst.geom.Point2I(0, 0), lsst.geom.Extent2I(100, 100)))
        legacy = afwMath.LinearCombinationKernel(basis, afwMath.Chebyshev1Function2D(1, bbox))
        legacy.setSpatialParameters([[scale, 0.0, 0.0], [0.5, 0.0, 0.0]])
        return ImageBasisConvolutionKernel.from_legacy(legacy)

    @staticmethod
    def _makePhotometricScaling(exposure):
        """Return a constant photometric scaling for an input image.

        Parameters
        ----------
        exposure : `lsst.afw.image.ExposureF`
            Image from `_make_images`.

        Returns
        -------
        photometricScaling : `lsst.images.fields.ChebyshevField`
            The scaling.
        """
        return ChebyshevField(Box.from_legacy(exposure.getBBox()), np.array([[0.25]]),
                              unit=astropy.units.nJy/astropy.units.electron)

    def _makeFutureInput(self, exposure, templateInfo=None, kernel=None, photometricScaling=None):
        """Convert a legacy image to a `lsst.images.DifferenceImage`.

        Parameters
        ----------
        exposure : `lsst.afw.image.ExposureF`
            Image from `_make_images`.
        templateInfo : `list` [`lsst.images.DifferenceImageTemplateInfo`],
            optional
            Record of the coadds that went into the template.
        kernel : `lsst.images.convolution_kernels.ImageBasisConvolutionKernel`,
            optional
            PSF matching kernel.
        photometricScaling : `lsst.images.fields.BaseField`, optional
            Photometric scaling of the science image.

        Returns
        -------
        image : `lsst.images.DifferenceImage`
            The converted image.
        """
        image = DifferenceImage.from_legacy(
            exposure, unit=astropy.units.nJy, exposure_record=self.exposureRecord)
        if templateInfo is not None:
            image.templates = templateInfo
        if kernel is not None:
            image.kernel = kernel
        if photometricScaling is not None:
            image.photometric_scaling = photometricScaling
        return image

    def _make_images(self, withScore=False):
        """Make a science/template/difference image set for detection.

        The template is not actually subtracted from the science image, so
        that there are plenty of detections; configure the detection task
        with ``badSubtractionRatioThreshold=1.`` to match.

        Parameters
        ----------
        withScore : `bool`, optional
            Also make and return a score (maximum likelihood) image?

        Returns
        -------
        images : `tuple`
            The science exposure, the source catalog, the matched template,
            the difference image, and (if ``withScore``) the score image.
        """
        kernelSize = 31
        kwargs = {"seed": 1, "psfSize": 2.4, "fluxLevel": 500, "x0": 12345, "y0": 67890,
                  "kernelSize": kernelSize, "templateBorderSize": kernelSize//2}
        science, sources = makeTestImage(noiseLevel=1., noiseSeed=6, **kwargs)
        matchedTemplate, _ = makeTestImage(noiseLevel=0.25, noiseSeed=7, **kwargs)
        # Add components to the basic test image
        science.setDetector(self.detector)
        matchedTemplate.setDetector(self.detector)
        for exposure in (science, matchedTemplate):
            exposure.info.setVisitInfo(makeTestVisitInfo(self.dataId["visit"]))
        difference = science.clone()
        if not withScore:
            return science, sources, matchedTemplate, difference
        subtractTask = subtractImages.AlardLuptonPreconvolveSubtractTask()
        score = subtractTask._convolveExposure(difference, science.psf.getKernel(),
                                               subtractTask.convolutionControl)
        score.setDetector(self.detector)
        return science, sources, matchedTemplate, difference, score

    def _setup_task(self, **kwargs):
        """Configure a detection task to go with `_make_images`.

        Parameters
        ----------
        **kwargs
            Any additional config parameters to set.

        Returns
        -------
        task : `lsst.pipe.base.PipelineTask`
            The configured task to use for detection and measurement.
        """
        # The template is not actually subtracted from the science image in
        # `_make_images`, so the subtraction residual metric threshold has to
        # be set high.
        kwargs.setdefault("badSubtractionRatioThreshold", 1.)
        return self._setup_detection(doSkySources=False, **kwargs)

    def _check_converted(self, image, legacy):
        """Check the properties common to every converted output image.

        Parameters
        ----------
        image : `lsst.images.DifferenceImage`
            The converted image.
        legacy : `lsst.afw.image.ExposureF`
            The legacy output exposure it was converted from.
        """
        self.assertIsInstance(image, DifferenceImage)
        self.assertEqual(image.unit, astropy.units.nJy)
        self.assertIsNotNone(image.detector)
        # `_makeFutureInput` was not given a photometric scaling.
        self.assertIsNone(image.photometric_scaling)
        compare_masked_image_to_legacy(image, legacy.maskedImage,
                                       plane_map=get_legacy_difference_image_mask_planes())
        self.assertTrue(np.any(image.mask.get("DETECTED")))

    def test_connections(self):
        """Check that the output storage classes follow ``image_type``,
        and that the background is a separate output only in legacy mode.
        """
        for configClass, connectionsClass in (
            (detectAndMeasure.DetectAndMeasureConfig, detectAndMeasure.DetectAndMeasureConnections),
            (detectAndMeasure.DetectAndMeasureScoreConfig,
             detectAndMeasure.DetectAndMeasureScoreConnections),
        ):
            for imageType, storageClass in (("legacy", "ExposureF"), ("future", "DifferenceImage")):
                with self.subTest(configClass=configClass.__name__, imageType=imageType):
                    config = configClass()
                    config.image_type = imageType
                    config.doSubtractBackground = True
                    with self.assertWarns(FutureWarning):
                        config.doWriteBackground = True
                    connections = connectionsClass(config=config)
                    self.assertEqual(connections.subtractedMeasuredExposure.storageClass, storageClass)
                    if connectionsClass is detectAndMeasure.DetectAndMeasureScoreConnections:
                        self.assertEqual(connections.scoreMeasuredExposure.storageClass, storageClass)
                    if imageType == "legacy":
                        self.assertIn("differenceBackground", connections.outputs)
                        self.assertEqual(connections.differenceBackground.storageClass, "Background")
                    else:
                        # The background is recorded on the output images.
                        self.assertNotIn("differenceBackground", connections.outputs)

    def test_run_returns_legacy_types(self):
        """``run`` always returns legacy types, even in future mode."""
        science, sources, matchedTemplate, difference = self._make_images()
        task = self._setup_task(image_type="future")
        output = task.run(science, matchedTemplate, difference, sources)
        self.assertIsInstance(output.subtractedMeasuredExposure, afwImage.ExposureF)

    def test_legacy_mode_does_not_convert(self):
        """Legacy mode leaves the outputs unconverted."""
        science, sources, matchedTemplate, difference = self._make_images()
        task = self._setup_task(doSubtractBackground=True, image_type="legacy")
        output = task.run(science, matchedTemplate, difference, sources)
        self.assertIsInstance(output.subtractedMeasuredExposure, afwImage.ExposureF)
        self.assertIsInstance(output.differenceBackground, afwMath.BackgroundList)
        lsst.pipe.base.testUtils.assertValidOutput(task, output)

    def test_convert_outputs_to_future(self):
        """Convert the outputs of ``DetectAndMeasureTask``."""
        science, sources, matchedTemplate, difference = self._make_images()
        task = self._setup_task(doSubtractBackground=True, image_type="future")
        inputImage = self._makeFutureInput(difference)
        output = task.run(science, matchedTemplate, inputImage.to_legacy(), sources)
        legacy = output.subtractedMeasuredExposure
        background = output.differenceBackground
        task.convert_outputs_to_future(output, {"subtractedMeasuredExposure": inputImage})

        self.assertIs(output.subtractedMeasuredExposure, inputImage)
        self._check_converted(inputImage, legacy)
        self.assertEqual(list(inputImage.backgrounds), ["subtracted"])
        # The separate background dataset is still written in future mode.
        self.assertIs(output.differenceBackground, background)
        self.assertIsInstance(output.differenceBackground, afwMath.BackgroundList)

    def test_convert_outputs_to_future_copied_pixels(self):
        """The output pixels are copied into the input image when the legacy
        image that was measured does not share them.
        """
        science, sources, matchedTemplate, difference = self._make_images()
        task = self._setup_task(doSubtractBackground=True, image_type="future")
        inputImage = self._makeFutureInput(difference)
        original = inputImage.image.array.copy()
        output = task.run(science, matchedTemplate, inputImage.to_legacy(copy=True), sources)
        legacy = output.subtractedMeasuredExposure
        # Background subtraction changed the pixels of the copy only.
        self.assertFalse(np.array_equal(legacy.image.array, original))
        np.testing.assert_array_equal(inputImage.image.array, original)

        task.convert_outputs_to_future(output, {"subtractedMeasuredExposure": inputImage})

        self._check_converted(inputImage, legacy)

    def test_convert_outputs_to_future_source_injection(self):
        """Convert a difference image from a pipeline that injects sources.

        The injection planes are optional, so the conversion adds them for
        an image that has pixels set in them instead of raising.
        """
        planes = ("INJECTED", "INJECTED_CORE", "INJECTED_TEMPLATE", "INJECTED_CORE_TEMPLATE")
        science, sources, matchedTemplate, difference = self._make_images()
        task = self._setup_task(image_type="future")
        inputImage = self._makeFutureInput(difference)
        output = task.run(science, matchedTemplate, inputImage.to_legacy(), sources)
        legacy = output.subtractedMeasuredExposure
        for n, plane in enumerate(planes):
            legacy.mask.addMaskPlane(plane)
            legacy.mask.array[0, n] |= legacy.mask.getPlaneBitMask(plane)

        task.convert_outputs_to_future(output, {"subtractedMeasuredExposure": inputImage})

        image = output.subtractedMeasuredExposure
        self.assertIsInstance(image, DifferenceImage)
        # Name the optional planes in the map, so that dropping one fails
        # the comparison instead of skipping it.
        planeMap = get_legacy_difference_image_mask_planes() | get_legacy_optional_mask_planes()
        compare_masked_image_to_legacy(image, legacy.maskedImage, plane_map=planeMap)

    def test_convert_outputs_to_future_score(self):
        """Convert the outputs of ``DetectAndMeasureScoreTask``."""
        self.detectionTask = detectAndMeasure.DetectAndMeasureScoreTask
        science, sources, matchedTemplate, difference, score = self._make_images(withScore=True)
        task = self._setup_task(doSubtractBackground=True, image_type="future")
        inputImages = {"subtractedMeasuredExposure": self._makeFutureInput(difference),
                       "scoreMeasuredExposure": self._makeFutureInput(score)}
        output = task.run(science, matchedTemplate,
                          inputImages["subtractedMeasuredExposure"].to_legacy(),
                          inputImages["scoreMeasuredExposure"].to_legacy(), sources)
        legacyOutputs = {name: getattr(output, name) for name in inputImages}
        task.convert_outputs_to_future(output, inputImages)

        for name, legacy in legacyOutputs.items():
            with self.subTest(name=name):
                self.assertIs(getattr(output, name), inputImages[name])
                self._check_converted(getattr(output, name), legacy)
                # The same background is subtracted from both images.
                self.assertIn("subtracted", getattr(output, name).backgrounds)

    def test_convert_outputs_to_future_empty_background(self):
        """An empty background list cannot be converted to a field, and must
        not break the conversion of the images.
        """
        science, sources, matchedTemplate, difference = self._make_images()
        task = self._setup_task(doSubtractBackground=False, image_type="future")
        inputImage = self._makeFutureInput(difference)
        output = task.run(science, matchedTemplate, inputImage.to_legacy(), sources)
        self.assertEqual(len(output.differenceBackground), 0)
        legacy = output.subtractedMeasuredExposure
        task.convert_outputs_to_future(output, {"subtractedMeasuredExposure": inputImage})
        self._check_converted(output.subtractedMeasuredExposure, legacy)
        self.assertEqual(len(output.subtractedMeasuredExposure.backgrounds), 0)

    def test_stray_struct_field_is_ignored(self):
        """``DetectAndMeasureTask`` seeds ``scoreMeasuredExposure`` in its
        result struct even though it has no such output connection; check
        that such a stray field is ignored.
        """
        science, sources, matchedTemplate, difference = self._make_images()
        task = self._setup_task(image_type="legacy")
        output = task.run(science, matchedTemplate, difference, sources)
        output.scoreMeasuredExposure = difference
        connections = task.config.ConnectionsClass(config=task.config)
        self.assertNotIn("scoreMeasuredExposure", connections.outputs)
        lsst.pipe.base.testUtils.assertValidOutput(task, output)

    def test_run_quantum(self):
        """``runQuantum`` converts before putting in future mode, and leaves
        the legacy types alone otherwise.
        """
        templateInfo = [self._makeTemplateInfo()]
        kernel = self._makeKernel()
        for imageType, expectedType in (("legacy", afwImage.ExposureF),
                                        ("future", DifferenceImage)):
            with self.subTest(imageType=imageType):
                science, sources, matchedTemplate, difference = self._make_images()
                photometricScaling = self._makePhotometricScaling(difference)
                if imageType == "future":
                    difference = self._makeFutureInput(difference, templateInfo, kernel,
                                                       photometricScaling)
                task = self._setup_task(doSubtractBackground=True, image_type=imageType)
                butlerQC = _RecordingQuantumContext(self.dataId)
                task.runQuantum(butlerQC,
                                _FakeRefs(science=science, matchedTemplate=matchedTemplate,
                                          difference=difference, kernelSources=sources),
                                _FakeRefs())
                out = butlerQC.put_values.subtractedMeasuredExposure
                self.assertIsInstance(out, expectedType)
                if imageType == "legacy":
                    self.assertIsInstance(butlerQC.put_values.differenceBackground,
                                          afwMath.BackgroundList)
                else:
                    self.assertIsNotNone(out.backgrounds.subtracted)
                if imageType == "future":
                    # The provenance of the image this was measured from
                    # survives, rather than being worked out again.
                    self.assertEqual(out.templates, templateInfo)
                    self.assertEqual(out.kernel, kernel)
                    self.assertIs(out.photometric_scaling, photometricScaling)

    def test_run_quantum_without_provenance(self):
        """An input difference image with no kernel or template records
        raises an error that names what is missing, and writes nothing.
        """
        templateInfo = [self._makeTemplateInfo()]
        kernel = self._makeKernel()
        for missing, templates, inputKernel in (("PSF matching kernel", templateInfo, None),
                                                ("template coadd records", None, kernel)):
            with self.subTest(missing=missing):
                science, sources, matchedTemplate, difference = self._make_images()
                task = self._setup_task(image_type="future")
                butlerQC = _RecordingQuantumContext(self.dataId)
                refs = _FakeRefs(science=science, matchedTemplate=matchedTemplate,
                                 difference=self._makeFutureInput(difference, templates, inputKernel),
                                 kernelSources=sources)

                with self.assertRaisesRegex(lsst.pipe.base.InvalidQuantumError, f"'difference'.*{missing}"):
                    task.runQuantum(butlerQC, refs, _FakeRefs())
                self.assertIsNone(butlerQC.put_values)

    def test_run_quantum_score_task_provenance(self):
        """Each output takes the kernel of the image it is measured from,
        which for the score task are two different kernels.
        """
        self.detectionTask = detectAndMeasure.DetectAndMeasureScoreTask
        science, sources, matchedTemplate, difference, score = self._make_images(withScore=True)
        templateInfo = [self._makeTemplateInfo()]
        differenceKernel = self._makeKernel(scale=1.0)
        scoreKernel = self._makeKernel(scale=3.0)
        self.assertNotEqual(differenceKernel, scoreKernel)
        photometricScaling = self._makePhotometricScaling(difference)
        task = self._setup_task(image_type="future")
        butlerQC = _RecordingQuantumContext(self.dataId)

        task.runQuantum(butlerQC,
                        _FakeRefs(science=science, matchedTemplate=matchedTemplate,
                                  difference=self._makeFutureInput(difference, templateInfo,
                                                                   differenceKernel, photometricScaling),
                                  scoreExposure=self._makeFutureInput(score, templateInfo, scoreKernel,
                                                                      photometricScaling),
                                  kernelSources=sources),
                        _FakeRefs())

        out = butlerQC.put_values.subtractedMeasuredExposure
        scoreOut = butlerQC.put_values.scoreMeasuredExposure
        self.assertEqual(out.templates, templateInfo)
        self.assertEqual(scoreOut.templates, templateInfo)
        self.assertEqual(out.kernel, differenceKernel)
        self.assertEqual(scoreOut.kernel, scoreKernel)
        self.assertIs(out.photometric_scaling, photometricScaling)
        self.assertIs(scoreOut.photometric_scaling, photometricScaling)

    @staticmethod
    def _makeEpochTemplates(bbox):
        """Return two coadd records covering the left and right parts of an
        image, overlapping in a strip down the middle, with three inputs
        between them.

        Neither coadd covers the lowest quarter of the image. Input 1 is
        listed by both coadds, and input 2 only by the left one; both cover
        the whole image. Input 3 is listed only by the right coadd and covers
        the upper half.

        Parameters
        ----------
        bbox : `lsst.geom.Box2I`
            Bounding box of the image.

        Returns
        -------
        templates : `list` [`lsst.images.DifferenceImageTemplateInfo`]
            The left and right coadd records.
        xLeft, xRight : `float`
            Right edge of the left coadd and left edge of the right one.
        yMid : `float`
            Lower edge of input 3.
        yLow : `float`
            Lower edge of both coadds.
        """
        x0, x1 = bbox.getMinX() - 0.5, bbox.getMaxX() + 0.5
        y0, y1 = bbox.getMinY() - 0.5, bbox.getMaxY() + 0.5
        xLeft = x0 + 0.6*(x1 - x0)
        xRight = x0 + 0.4*(x1 - x0)
        yMid = 0.5*(y0 + y1)
        yLow = y0 + 0.25*(y1 - y0)

        def box(xa, xb, ya, yb):
            return Polygon(x_vertices=[xa, xb, xb, xa], y_vertices=[ya, ya, yb, yb])

        def makeInput(visit, mjd, weight, bounds):
            return DifferenceImageTemplateInput(visit=visit, detector=5, mid_mjd_tai=mjd, weight=weight,
                                                bounds=bounds)

        whole = box(x0, x1, y0, y1)
        templates = []
        for patch, coaddBounds, inputs in (
            (1, box(x0, xLeft, yLow, y1), [makeInput(1, 60000.0, 1.0, whole),
                                           makeInput(2, 60010.0, 3.0, whole)]),
            (2, box(xRight, x1, yLow, y1), [makeInput(1, 60000.0, 1.0, whole),
                                            makeInput(3, 60020.0, 1.0, box(x0, x1, yMid, y1))]),
        ):
            info = DetectAndMeasureOutputFormatTest._makeTemplateInfo(patch=patch)
            info.bounds = coaddBounds
            info.inputs = inputs
            templates.append(info)
        return templates, xLeft, xRight, yMid, yLow

    def _checkTemplateEpochs(self, diaSources, xLeft, xRight, yMid, yLow):
        """Check the template epochs of diaSources measured with the records
        of `_makeEpochTemplates`.
        """
        x = diaSources.getX()
        y = diaSources.getY()
        covered = y >= yLow
        left = covered & (x < xLeft)
        right = covered & (x >= xRight)
        upper = y >= yMid
        for region in (left & ~right, right & ~left & upper, right & ~left & ~upper, left & right & upper,
                       ~covered):
            self.assertTrue(region.any(), msg="The test image needs a diaSource in every region.")
        # The left coadd has total weight 4 everywhere, the right one 2 where
        # input 3 covers it and 1 elsewhere; overlapping coadds are averaged
        # with weights sqrt(total weight).
        leftMean = (60000.0 + 3.0*60010.0)/4.0
        rightWeight = np.where(upper, 2.0, 1.0)
        rightMean = np.where(upper, (60000.0 + 60020.0)/2.0, 60000.0)
        expected = ((left*2.0*leftMean + right*np.sqrt(rightWeight)*rightMean)
                    / np.where(covered, left*2.0 + right*np.sqrt(rightWeight), 1.0))
        expectedMax = np.where(right & upper, 60020.0, np.where(left, 60010.0, 60000.0))
        self.assertFloatsAlmostEqual(diaSources["templateMjdMean"][covered], expected[covered], rtol=1e-12)
        self.assertTrue(np.all(diaSources["templateMjdMin"][covered] == 60000.0))
        self.assertFloatsEqual(diaSources["templateMjdMax"][covered], expectedMax[covered])
        for name in ("templateMjdMean", "templateMjdMin", "templateMjdMax"):
            self.assertTrue(np.all(np.isnan(diaSources[name][~covered])), msg=name)

    _EPOCH_NAMES = {"TEMPLATE MJD MIN": "templateMjdMin",
                    "TEMPLATE MJD MAX": "templateMjdMax",
                    "TEMPLATE MJD MEAN": "templateMjdMean"}
    """Image metadata key of each summary of the diaSource template epochs,
    mapped to the field and task metadata name it summarizes.
    """

    def _checkTemplateEpochSummary(self, task, templateEpochs, diaSources):
        """Check the summary of the template epochs of a catalog in the task
        metadata and in the result struct.
        """
        known = np.isfinite(diaSources["templateMjdMean"])
        self.assertTrue(known.any())
        expected = {"templateMjdMin": np.min(diaSources["templateMjdMin"][known]),
                    "templateMjdMax": np.max(diaSources["templateMjdMax"][known]),
                    "templateMjdMean": np.mean(diaSources["templateMjdMean"][known])}
        self.assertEqual(set(templateEpochs), set(self._EPOCH_NAMES))
        for key, name in self._EPOCH_NAMES.items():
            with self.subTest(name=name):
                self.assertFloatsAlmostEqual(task.metadata[name], expected[name], rtol=1e-12)
                self.assertEqual(templateEpochs[key], task.metadata[name])

    def _checkNoTemplateEpochSummary(self, task, templateEpochs):
        """Check that no template epoch summary is recorded beyond NaN task
        metadata.
        """
        self.assertEqual(templateEpochs, {})
        for name in self._EPOCH_NAMES.values():
            self.assertTrue(np.isnan(task.metadata[name]), msg=name)

    def test_template_epochs(self):
        """Each diaSource records the observation times of the template
        inputs that cover its centroid, counting an input only inside the
        bounds of a coadd that lists it, and the task records their summary.
        """
        science, sources, matchedTemplate, difference = self._make_images()
        templates, *geometry = self._makeEpochTemplates(difference.getBBox())
        task = self._setup_task()
        output = task.run(science, matchedTemplate, difference, sources, templateInfo=templates)
        self._checkTemplateEpochs(output.diaSources, *geometry)
        self._checkTemplateEpochSummary(task, output.templateEpochs, output.diaSources)

        # Without template records the epochs are not known.
        science, sources, matchedTemplate, difference = self._make_images()
        task = self._setup_task()
        output = task.run(science, matchedTemplate, difference, sources)
        for name in ("templateMjdMean", "templateMjdMin", "templateMjdMax"):
            self.assertTrue(np.all(np.isnan(output.diaSources[name])), msg=name)
        self._checkNoTemplateEpochSummary(task, output.templateEpochs)

    def test_template_epoch_summary_includes_sky_sources(self):
        """Sky sources are measured and summarized like diaSources.
        """
        science, sources, matchedTemplate, difference = self._make_images()
        templates, *_ = self._makeEpochTemplates(difference.getBBox())
        task = self._setup_detection(doSkySources=True, nSkySources=20, badSubtractionRatioThreshold=1.)
        output = task.run(science, matchedTemplate, difference, sources, templateInfo=templates)
        diaSources = output.diaSources
        sky = diaSources["sky_source"]
        self.assertTrue(np.isfinite(diaSources["templateMjdMean"][sky]).any())
        self._checkTemplateEpochSummary(task, output.templateEpochs, diaSources)

    def test_template_epochs_score(self):
        """``DetectAndMeasureScoreTask`` measures the template epochs too, and
        both converted images record their summary.
        """
        self.detectionTask = detectAndMeasure.DetectAndMeasureScoreTask
        science, sources, matchedTemplate, difference, score = self._make_images(withScore=True)
        templates, *geometry = self._makeEpochTemplates(difference.getBBox())
        task = self._setup_task(image_type="future")
        inputImages = {"subtractedMeasuredExposure": self._makeFutureInput(difference),
                       "scoreMeasuredExposure": self._makeFutureInput(score)}
        output = task.run(science, matchedTemplate,
                          inputImages["subtractedMeasuredExposure"].to_legacy(),
                          inputImages["scoreMeasuredExposure"].to_legacy(), sources, templateInfo=templates)
        self._checkTemplateEpochs(output.diaSources, *geometry)
        task.convert_outputs_to_future(output, inputImages)
        for name in inputImages:
            for key, value in output.templateEpochs.items():
                with self.subTest(image=name, key=key):
                    self.assertEqual(getattr(output, name).metadata.native[key], value)

    def test_run_quantum_template_epochs(self):
        """In future mode ``runQuantum`` measures the template epochs from the
        template records of the difference image and records their summary
        on the output image; in legacy mode they are NaN.
        """
        for imageType, withInputs in (("legacy", True), ("future", True), ("future", False)):
            with self.subTest(imageType=imageType, withInputs=withInputs):
                science, sources, matchedTemplate, difference = self._make_images()
                templates, *geometry = self._makeEpochTemplates(difference.getBBox())
                if not withInputs:
                    for info in templates:
                        info.inputs = []
                if imageType == "future":
                    difference = self._makeFutureInput(difference, templates, self._makeKernel(),
                                                       self._makePhotometricScaling(difference))
                task = self._setup_task(image_type=imageType)
                butlerQC = _RecordingQuantumContext(self.dataId)
                task.runQuantum(butlerQC,
                                _FakeRefs(science=science, matchedTemplate=matchedTemplate,
                                          difference=difference, kernelSources=sources),
                                _FakeRefs())
                diaSources = butlerQC.put_values.diaSources
                out = butlerQC.put_values.subtractedMeasuredExposure
                if imageType == "future" and withInputs:
                    self._checkTemplateEpochs(diaSources, *geometry)
                    self._checkTemplateEpochSummary(task, butlerQC.put_values.templateEpochs, diaSources)
                    for key, name in self._EPOCH_NAMES.items():
                        self.assertEqual(out.metadata.native[key], task.metadata[name])
                else:
                    self.assertTrue(np.all(np.isnan(diaSources["templateMjdMean"])))
                    self._checkNoTemplateEpochSummary(task, butlerQC.put_values.templateEpochs)
                    for key in self._EPOCH_NAMES:
                        self.assertNotIn(key, out.metadata)

    def test_connections_future_reads_difference_image(self):
        """The inputs whose provenance is copied ask for the type that
        carries it, and only in future mode.
        """
        for imageType, expected in (("legacy", "ExposureF"), ("future", "DifferenceImage")):
            with self.subTest(imageType=imageType):
                config = detectAndMeasure.DetectAndMeasureScoreTask.ConfigClass()
                config.image_type = imageType
                connections = config.connections.ConnectionsClass(config=config)
                self.assertEqual(connections.difference.storageClass, expected)
                self.assertEqual(connections.scoreExposure.storageClass, expected)
                # Nothing is copied off these, so the butler converts them.
                self.assertEqual(connections.science.storageClass, "ExposureF")
                self.assertEqual(connections.matchedTemplate.storageClass, "ExposureF")


class _FakeRefs:
    """Stand-in for an input or output ``QuantizedConnection``."""
    def __init__(self, **kwargs):
        self.__dict__.update(kwargs)


class _RecordingQuantumContext:
    """Minimal `~lsst.pipe.base.QuantumContext` that records what was put.

    Parameters
    ----------
    dataId : `lsst.daf.butler.DataCoordinate`
        Data ID to report as the quantum data ID.
    """
    def __init__(self, dataId):
        self.quantum = _FakeRefs(dataId=dataId)
        self.put_values = None

    def get(self, refs):
        return dict(refs.__dict__)

    def put(self, values, refs):
        self.put_values = values


class MockResponse:
    """Provide a mock for requests.put calls"""
    def __init__(self, json_data, status_code, text):
        self.json_data = json_data
        self.status_code = status_code
        self.text = text

    def json(self):
        return self.json_data

    def raise_for_status(self):
        if self.status_code != 200:
            raise requests.exceptions.HTTPError


def setup_module(module):
    lsst.utils.tests.init()


class MemoryTestCase(lsst.utils.tests.MemoryTestCase):
    pass


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
