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

import unittest

import numpy as np

import lsst.afw.detection as afwDetection
import lsst.afw.geom as afwGeom
import lsst.afw.image as afwImage
import lsst.afw.table as afwTable
import lsst.geom as geom
import lsst.utils.tests
from lsst.afw.math import FixedKernel
from lsst.meas.algorithms import KernelPsf
from lsst.ip.diffim.deblendDifferenceFootprints import (
    DeblendDifferenceFootprintsTask,
    _cluster_peak_indices,
    _deblend_footprint,
    _find_lines,
    _fit_trail,
    _is_trail,
    _measure_alignments,
    _Trail,
)


def makeSchemas():
    """Build a source schema with the deblending flags and the matching merged
    peak schema.
    """
    schema = afwTable.SourceTable.makeMinimalSchema()
    schema.addField("is_negative", type="Flag", doc="Source is negative.")
    schema.addField("is_deblended", type="Flag", doc="Source was deblended.")
    mergeList = afwDetection.FootprintMergeList(schema, ["positive", "negative"])
    peakSchema = mergeList.getPeakSchema()
    peakSchema.addField("significance", type=np.float64,
                        doc="Ratio of peak value to the standard deviation.")
    return schema, peakSchema


def makeFootprint(peakSchema, peaks):
    """Build a full-frame footprint carrying the given peaks.

    Parameters
    ----------
    peaks : `list` of `tuple`
        Each ``(ix, iy, isNegative, significance)``.
    """
    box = geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(64, 64))
    footprint = afwDetection.Footprint(afwGeom.SpanSet(box), peakSchema)
    negativeKey = peakSchema.find("merge_peak_negative").key
    positiveKey = peakSchema.find("merge_peak_positive").key
    significanceKey = peakSchema.find("significance").key
    for ix, iy, isNegative, significance in peaks:
        peak = footprint.addPeak(ix, iy, -significance if isNegative else significance)
        peak.set(negativeKey, isNegative)
        peak.set(positiveKey, not isNegative)
        peak.set(significanceKey, significance)
    return footprint


def drawPoint(image, x, y, peak, sigma=2.0):
    """Add a point source to an image."""
    columns, rows = image.getBBox().getX().arange(), image.getBBox().getY().arange()[:, np.newaxis]
    image.array += peak*np.exp(-((columns - x)**2 + (rows - y)**2)/(2*sigma**2))


def drawTrail(image, start, end, peak, sigma=2.0):
    """Add a uniform trail between two ``(x, y)`` positions to an image."""
    length = np.hypot(end[0] - start[0], end[1] - start[1])
    # Points this close together add up to a smooth trail.
    step = 0.25
    n = int(np.ceil(length/step))
    pointPeak = peak*(length/n)/(np.sqrt(2*np.pi)*sigma)
    for fraction in (np.arange(n) + 0.5)/n:
        drawPoint(image, start[0] + fraction*(end[0] - start[0]), start[1] + fraction*(end[1] - start[1]),
                  pointPeak, sigma=sigma)


def makeDiagonalFootprint(peakSchema, peaks, width=3):
    """Build a thin diagonal footprint carrying the given peaks.
    """
    mask = afwImage.Mask(geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(64, 64)))
    bit = mask.getPlaneBitMask("DETECTED")
    rows, columns = np.mgrid[0:64, 0:64]
    mask.array[np.abs(rows - columns) <= width] = bit
    footprint = afwDetection.Footprint(afwGeom.SpanSet.fromMask(mask, bit), peakSchema)
    negativeKey = peakSchema.find("merge_peak_negative").key
    positiveKey = peakSchema.find("merge_peak_positive").key
    significanceKey = peakSchema.find("significance").key
    for ix, iy, isNegative, significance in peaks:
        peak = footprint.addPeak(ix, iy, -significance if isNegative else significance)
        peak.set(negativeKey, isNegative)
        peak.set(positiveKey, not isNegative)
        peak.set(significanceKey, significance)
    return footprint


class ClusterPeaksTestCase(lsst.utils.tests.TestCase):
    """Tests of the initial single-linkage peak clustering."""

    def setUp(self):
        self.schema, self.peakSchema = makeSchemas()
        self.radius = 5.0

    def _cluster(self, peaks):
        # peaks: (ix, iy, isNegative); the sign is irrelevant to clustering.
        positions = np.array([(ix, iy) for ix, iy, _ in peaks], dtype=float)
        return _cluster_peak_indices(positions, np.arange(len(peaks)), self.radius)

    def test_two_peaks_far_apart(self):
        """Peaks beyond the linking radius form separate singleton clusters."""
        clusters = self._cluster([(10, 10, False), (30, 30, False)])
        self.assertEqual(sorted(clusters), [[0], [1]])

    def test_two_peaks_close(self):
        """Peaks within the linking radius merge into one cluster."""
        clusters = self._cluster([(10, 10, False), (12, 10, False)])
        self.assertEqual(len(clusters), 1)
        self.assertEqual(sorted(clusters[0]), [0, 1])

    def test_transitive_chain(self):
        """Single-linkage chains A-B-C even when A and C exceed the radius."""
        # 10->14->18: adjacent gaps are 4 (< 5), but 10->18 is 8 (> 5).
        A = (10, 10, False)
        B = (14, 10, False)
        C = (18, 10, False)

        # A and C alone should not merge
        clustersAC = self._cluster([A, C])
        self.assertEqual(len(clustersAC), 2)
        clustersABC = self._cluster([A, B, C])
        self.assertEqual(len(clustersABC), 1)
        self.assertEqual(sorted(clustersABC[0]), [0, 1, 2])

    def test_dipole_single_cluster(self):
        """A close positive/negative pair clusters together."""
        clusters = self._cluster([(10, 10, False), (12, 10, True)])
        self.assertEqual(len(clusters), 1)
        self.assertEqual(sorted(clusters[0]), [0, 1])

    def test_some_peaks(self):
        """Only the requested peaks are clustered, and none give no clusters.
        """
        # The peak in the middle would link the other two.
        positions = np.array([(10.0, 10.0), (14.0, 10.0), (18.0, 10.0)])
        self.assertEqual(sorted(_cluster_peak_indices(positions, np.array([0, 2]), self.radius)), [[0], [2]])
        self.assertEqual(_cluster_peak_indices(positions, np.array([], dtype=int), self.radius), [])

    def test_lone_peak_beside_dipole(self):
        """A lone peak is separated from a nearby dipole into two clusters."""
        clusters = self._cluster([(50, 50, False),           # lone peak
                                  (10, 10, False), (15, 10, True)])  # dipole
        lone = [c for c in clusters if 0 in c]
        dipole = [c for c in clusters if 1 in c]
        self.assertEqual(len(clusters), 2)
        self.assertEqual(lone[0], [0])
        self.assertEqual(sorted(dipole[0]), [1, 2])


class DeblendFootprintTestCase(lsst.utils.tests.TestCase):
    """Tests of the per-footprint deblending routine."""

    def setUp(self):
        self.schema, self.peakSchema = makeSchemas()

    def _deblend(self, peaks, linkingRadius=5.0, sigma=4.0, max_contamination=0.05):
        footprint = makeFootprint(self.peakSchema, peaks)
        return footprint, _deblend_footprint(footprint, [], sigma, linkingRadius, max_contamination)

    def test_extract_clusters_from_footprint(self):
        """A footprint that splits into two clusters yields two footprints."""
        # Lone peak at (8, 20); dipole at (30, 20)/(35, 20).
        footprint, result = self._deblend(
            [(8, 20, False, 100.0), (30, 20, False, 100.0), (35, 20, True, 100.0)])
        self.assertEqual(len(result), 2)

        lone, dipole = result
        self.assertEqual([(peak.getIx(), peak.getIy()) for peak in lone.getPeaks()], [(8, 20)])
        self.assertEqual(len(dipole.getPeaks()), 2)
        self.assertTrue(dipole.getSpans().contains(geom.Point2I(30, 20)))
        self.assertTrue(dipole.getSpans().contains(geom.Point2I(32, 20)))

        # The extracted pixels exactly tile the original footprint.
        self.assertEqual(lone.getArea() + dipole.getArea(), footprint.getArea())
        # Peak schema (with merge flags) is preserved on the outputs.
        self.assertIn("merge_peak_negative", dipole.getPeaks().schema.getNames())

    def test_splits_beyond_radius(self):
        """Two peaks beyond the linking radius split into two footprints."""
        _, result = self._deblend([(8, 20, False, 100.0), (32, 20, False, 100.0)])
        self.assertEqual([len(footprint.getPeaks()) for footprint in result], [1, 1])

    def test_pixels_far_from_every_peak(self):
        """Pixels far from every peak go to the nearest of two equal peaks."""
        # With a 0.5 pixel sigma the Gaussian influence of a peak is too small
        # to represent beyond about 19 pixels, which is most of the footprint.
        footprint, (left, right) = self._deblend([(5, 32, False, 100.0), (58, 32, False, 100.0)], sigma=0.5)
        self.assertEqual(left.getBBox().getMaxX(), 31)
        self.assertEqual(right.getBBox().getMinX(), 32)
        self.assertEqual(left.getArea() + right.getArea(), footprint.getArea())

    def test_no_significance(self):
        """Peaks that all have zero significance divide the footprint as
        equal peaks.
        """
        footprint, (left, right) = self._deblend([(5, 32, False, 0.0), (58, 32, False, 0.0)])
        self.assertEqual(left.getBBox().getMaxX(), 31)
        self.assertEqual(right.getBBox().getMinX(), 32)
        self.assertEqual(left.getArea() + right.getArea(), footprint.getArea())

    def test_peak_without_significance(self):
        """A peak with no usable significance is deblended as the faintest
        peak of the footprint.
        """
        def areas(significance):
            _, result = self._deblend([(5, 32, False, 100.0), (32, 32, False, significance),
                                       (58, 32, False, 50.0)])
            return [footprint.getArea() for footprint in result]

        expected = areas(50.0)
        self.assertEqual(len(expected), 3)
        for significance in (0.0, -3.0, np.nan, np.inf):
            with self.subTest(significance=significance):
                self.assertEqual(areas(significance), expected)

    def test_within_radius_blend_stays(self):
        """Two peaks within the linking radius are one cluster: no split."""
        footprint, result = self._deblend([(20, 20, False, 100.0), (22, 20, False, 100.0)])
        self.assertEqual(result, [footprint])

    def test_single_cluster_dipole_is_unchanged(self):
        """A footprint that is a single cluster (a dipole) is untouched."""
        footprint, result = self._deblend([(20, 20, False, 100.0), (22, 20, True, 100.0)])
        self.assertEqual(result, [footprint])

    def test_extract_negative_cluster(self):
        """Negative and positive clusters are both extracted."""
        _, result = self._deblend([(8, 20, True, 100.0), (32, 20, False, 100.0)])
        self.assertEqual(len(result), 2)
        extracted = {(fp.getPeaks()[0].getIx(), fp.getPeaks()[0].getIy()) for fp in result}
        self.assertEqual(extracted, {(8, 20), (32, 20)})

    def test_low_significance_peak_is_merged(self):
        """A faint (low-significance) peak heavily contaminated by a bright
        neighbour is merged back in, leaving nothing to extract.
        """
        # Faint positive at (12, 20); bright dipole at (16, 20)/(18, 20).
        footprint, result = self._deblend(
            [(12, 20, False, 5.0), (16, 20, False, 100.0), (18, 20, True, 100.0)],
            linkingRadius=3.0, sigma=2.0)
        self.assertEqual(result, [footprint])

    def test_contamination_merges_beyond_cluster_radius(self):
        """Peaks the KD step leaves separate are still merged when their PSF
        flux contamination exceeds ``max_contamination``.
        """
        # d=5 px, sigma=2 -> overlap exp(-25/16)=0.21 > 0.05, but the peaks are
        # beyond linkingRadius=3 px, so the contamination test drives the merge.
        footprint, result = self._deblend(
            [(20, 20, False, 100.0), (25, 20, False, 100.0)],
            linkingRadius=3.0, sigma=2.0, max_contamination=0.05)
        self.assertEqual(result, [footprint])

    def test_no_merge_when_contamination_below_limit(self):
        """Peaks whose mutual contamination is below the limit stay separate."""
        # d=10 px, sigma=2 -> overlap exp(-100/16)=0.0019 < 0.05.
        _, result = self._deblend(
            [(20, 20, False, 100.0), (30, 20, False, 100.0)],
            linkingRadius=3.0, sigma=2.0, max_contamination=0.05)
        self.assertEqual(len(result), 2)

    def test_trail_keeps_its_pixels(self):
        """A trail has all the pixels along its line, though none of its peaks
        are close to some of them, and never merges with a cluster.
        """
        footprint = makeFootprint(self.peakSchema, [(6, 32, False, 20.0), (32, 38, False, 20.0),
                                                    (58, 32, False, 20.0)])
        trail = _Trail(np.array([32.0, 32.0]), 0.0, 60.0, 20.0, peaks=np.array([0, 2]))
        # The peak beside the trail would merge with one of the same
        # brightness at this distance.
        result = _deblend_footprint(footprint, [trail], sigma=4.0, linking_radius=7.0)

        self.assertEqual([len(new.getPeaks()) for new in result], [2, 1])
        for x in range(2, 63):
            self.assertTrue(result[0].contains(geom.Point2I(x, 32)))
        self.assertEqual(sum(new.getArea() for new in result), footprint.getArea())


class RunTestCase(lsst.utils.tests.TestCase):
    """Tests of the task-level ``run`` over a diaSource catalog."""

    def setUp(self):
        self.schema, self.peakSchema = makeSchemas()

    def makeExposure(self, psfSigma=2.0):
        # The PSF sets the clustering scale; the mask is updated in place with
        # the NOT_DEBLENDED plane for any guardrail-skipped footprints.
        bbox = geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(64, 64))
        exposure = afwImage.ExposureF(bbox)
        exposure.setPsf(afwDetection.GaussianPsf(21, 21, psfSigma))
        exposure.variance.array[:] = 1.0
        return exposure

    def makeCatalog(self, footprints):
        catalog = afwTable.SourceCatalog(self.schema)
        for footprint in footprints:
            catalog.addNew().setFootprint(footprint)
        return catalog

    def makeTask(self, **configKwargs):
        config = DeblendDifferenceFootprintsTask.ConfigClass()
        # sigma ~= 2 px, FWHM ~= 4.7 px, so clusterRadius=2 links within ~9 px.
        config.clusterRadius = 2.0
        for key, value in configKwargs.items():
            setattr(config, key, value)
        return DeblendDifferenceFootprintsTask(config=config)

    def test_run_splits_multicluster_footprint(self):
        """A footprint with two well-separated peaks becomes two diaSources."""
        footprint = makeFootprint(self.peakSchema, [(10, 20, False, 100.0), (50, 20, False, 100.0)])
        catalog = self.makeCatalog([footprint])
        task = self.makeTask()
        difference = self.makeExposure()

        result = task.run(catalog, difference, self.makeExposure())

        self.assertEqual(len(result.diaSources), 2)
        self.assertTrue(all(record["is_deblended"] for record in result.diaSources))
        self.assertEqual(task.metadata["nDeblendedFootprints"], 1)
        self.assertEqual(task.metadata["nDeblendedDiaSources"], 1)
        self.assertEqual(task.metadata["nSkipped"], 0)
        # Nothing was skipped, so no pixels are flagged NOT_DEBLENDED.
        notDeblended = difference.mask.getPlaneBitMask("NOT_DEBLENDED")
        self.assertTrue(np.all((difference.mask.array & notDeblended) == 0))

    def test_run_leaves_single_cluster_untouched(self):
        """A footprint that is one cluster is not modified or flagged."""
        footprint = makeFootprint(self.peakSchema, [(20, 20, False, 100.0), (22, 20, False, 100.0)])
        catalog = self.makeCatalog([footprint])
        task = self.makeTask()

        result = task.run(catalog, self.makeExposure(), self.makeExposure())

        self.assertEqual(len(result.diaSources), 1)
        self.assertFalse(result.diaSources[0]["is_deblended"])
        self.assertEqual(task.metadata["nDeblendedFootprints"], 0)

    def test_run_sets_is_negative(self):
        """An extracted purely-negative cluster is flagged is_negative."""
        footprint = makeFootprint(self.peakSchema, [(10, 20, False, 100.0), (50, 20, True, 100.0)])
        catalog = self.makeCatalog([footprint])
        task = self.makeTask()

        result = task.run(catalog, self.makeExposure(), self.makeExposure())

        self.assertEqual(len(result.diaSources), 2)
        byNegative = sorted(record["is_negative"] for record in result.diaSources)
        self.assertEqual(byNegative, [False, True])

    def test_run_sets_merge_footprint_flags(self):
        """Each deblended diaSource is flagged with the polarities of its own
        peaks, not those of the original footprint.
        """
        footprint = makeFootprint(self.peakSchema, [(10, 20, False, 100.0), (50, 20, True, 100.0)])
        catalog = self.makeCatalog([footprint])
        catalog[0]["merge_footprint_positive"] = True
        catalog[0]["merge_footprint_negative"] = True

        result = self.makeTask().run(catalog, self.makeExposure(), self.makeExposure())

        self.assertEqual(len(result.diaSources), 2)
        for record in result.diaSources:
            self.assertEqual(record["merge_footprint_negative"], record["is_negative"])
            self.assertEqual(record["merge_footprint_positive"], not record["is_negative"])

    def test_run_skips_too_many_peaks(self):
        """A deblendable footprint with more peaks than maxPeaks is skipped and
        its pixels are flagged NOT_DEBLENDED.
        """
        footprint = makeFootprint(
            self.peakSchema, [(10, 20, False, 100.0), (30, 20, False, 100.0), (50, 20, False, 100.0)])
        catalog = self.makeCatalog([footprint])
        task = self.makeTask(maxPeaks=2)
        difference = self.makeExposure()

        result = task.run(catalog, difference, self.makeExposure())

        self.assertEqual(len(result.diaSources), 1)
        self.assertFalse(result.diaSources[0]["is_deblended"])
        self.assertEqual(task.metadata["nSkipped"], 1)
        # The size limits apply before the collinear peaks could form a trail.
        self.assertEqual(task.metadata["nTrailedDiaSources"], 0)
        # The whole (full-frame) footprint is flagged NOT_DEBLENDED.
        notDeblended = difference.mask.getPlaneBitMask("NOT_DEBLENDED")
        self.assertTrue(np.all((difference.mask.array & notDeblended) != 0))

    def test_run_skips_too_large_area(self):
        """A deblendable footprint bigger than maxFootprintArea is skipped and
        its pixels are flagged NOT_DEBLENDED.
        """
        footprint = makeFootprint(self.peakSchema, [(10, 20, False, 100.0), (50, 20, False, 100.0)])
        catalog = self.makeCatalog([footprint])
        task = self.makeTask(maxFootprintArea=100)  # footprint area is 64**2
        difference = self.makeExposure()

        result = task.run(catalog, difference, self.makeExposure())

        self.assertEqual(len(result.diaSources), 1)
        self.assertFalse(result.diaSources[0]["is_deblended"])
        self.assertEqual(task.metadata["nSkipped"], 1)
        notDeblended = difference.mask.getPlaneBitMask("NOT_DEBLENDED")
        self.assertTrue(np.all((difference.mask.array & notDeblended) != 0))


class FootprintAreaTestCase(lsst.utils.tests.TestCase):
    """Tests for the limits on footprint size."""

    def setUp(self):
        self.schema, self.peakSchema = makeSchemas()
        # Well beyond the KD tree linking radius, and both on the diagonal.
        self.peaks = [(10, 10, False, 100.0), (50, 50, False, 100.0)]

    def makeExposure(self):
        bbox = geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(64, 64))
        exposure = afwImage.ExposureF(bbox)
        exposure.setPsf(afwDetection.GaussianPsf(21, 21, 2.0))
        exposure.variance.array[:] = 1.0
        return exposure

    def runTask(self, footprint, **configKwargs):
        catalog = afwTable.SourceCatalog(self.schema)
        catalog.addNew().setFootprint(footprint)
        config = DeblendDifferenceFootprintsTask.ConfigClass()
        config.clusterRadius = 2.0
        for key, value in configKwargs.items():
            setattr(config, key, value)
        task = DeblendDifferenceFootprintsTask(config=config)
        return task, task.run(catalog, self.makeExposure(), self.makeExposure()).diaSources

    def test_diagonal_footprint_is_deblended(self):
        """A narrow but long diagonal footprint should be deblended."""
        # The footprint should have ~400 pixels
        footprint = makeDiagonalFootprint(self.peakSchema, self.peaks)
        self.assertLess(footprint.getArea(), 1000)
        self.assertGreater(footprint.getBBox().getArea(), 1000)

        task, diaSources = self.runTask(footprint, maxFootprintArea=1000)

        self.assertEqual(len(diaSources), 2)
        self.assertEqual(task.metadata["nSkipped"], 0)

    def test_compact_footprint_of_same_bbox_is_skipped(self):
        """An equivalent filled footprint will be skipped."""
        footprint = makeFootprint(self.peakSchema, self.peaks)
        self.assertGreater(footprint.getArea(), 1000)
        self.assertGreater(footprint.getBBox().getArea(), 1000)

        task, diaSources = self.runTask(footprint, maxFootprintArea=1000)

        self.assertEqual(len(diaSources), 1)
        self.assertEqual(task.metadata["nSkipped"], 1)

    def test_bbox_backstop_skips_widely_spread_footprint(self):
        """A narrow diagonal footprint will be skipped if the bbox is large
        enough.
        """
        footprint = makeDiagonalFootprint(self.peakSchema, self.peaks)
        self.assertLess(footprint.getArea(), 1000)
        self.assertGreater(footprint.getBBox().getArea(), 1000)

        task, diaSources = self.runTask(footprint, maxFootprintArea=1000,
                                        maxFootprintBBoxArea=1000)

        self.assertEqual(len(diaSources), 1)
        self.assertEqual(task.metadata["nSkipped"], 1)


class TrailTestCase(lsst.utils.tests.TestCase):
    """Tests that the positive peaks of a trail are kept together, and apart
    from other sources.

    With a 2 pixel Gaussian PSF the FWHM is ~4.7 pixels, so peaks 12 pixels
    apart are beyond the ~9.4 pixel linking radius: each forms its own cluster,
    and only the trail stage can keep them together.
    """

    def setUp(self):
        self.schema, self.peakSchema = makeSchemas()

    def runTask(self, peaks, footprint=None, trails=(((-10, 32), (74, 32)),), static=(), **configKwargs):
        """Deblend one 64x64 pixel footprint carrying the given peaks.

        Parameters
        ----------
        peaks : `list` of `tuple`
            Each ``(ix, iy)`` for a positive peak of significance 20, or
            ``(ix, iy, isNegative[, significance])``.
        footprint : `lsst.afw.detection.Footprint`, optional
            Footprint to deblend instead, carrying its own peaks.
        trails : `list` of `tuple`, optional
            The ``(x, y)`` positions of the two ends of each trail to draw on
            the difference image. A point source is drawn at every other peak,
            and at the positive peaks more than 2.5 pixels from all trails.
        static : `list` of `tuple`, optional
            The ``(x, y)`` positions of the two ends, and the brightness, of
            each line of flux to draw on the template.
        """
        self.bbox = geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(64, 64))
        # The image extends past the footprint, so that the peaks near the edge
        # of the footprint are not near the edge of the image.
        self.difference = afwImage.ExposureF(self.bbox.dilatedBy(20))
        self.difference.setPsf(afwDetection.GaussianPsf(21, 21, 2.0))
        self.difference.variance.array[:] = 1.0
        config = DeblendDifferenceFootprintsTask.ConfigClass()
        config.clusterRadius = 2.0
        for key, value in configKwargs.items():
            setattr(config, key, value)
        catalog = afwTable.SourceCatalog(self.schema)
        if footprint is None:
            footprintPeaks = [(peak[0], peak[1], len(peak) > 2 and peak[2],
                               peak[3] if len(peak) > 3 else 20.0) for peak in peaks]
            footprint = makeFootprint(self.peakSchema, footprintPeaks)
        for start, end in trails:
            drawTrail(self.difference.image, start, end, 20.0)
        for peak in footprint.getPeaks():
            position = np.array([peak.getIx(), peak.getIy()])
            if peak["merge_peak_negative"] or all(self.distance(position, *trail) > 2.5 for trail in trails):
                sign = -1 if peak["merge_peak_negative"] else 1
                drawPoint(self.difference.image, *position, sign*peak["significance"])
        catalog.addNew().setFootprint(footprint)
        self.task = DeblendDifferenceFootprintsTask(config=config)
        template = afwImage.ExposureF(self.difference.getBBox())
        for start, end, brightness in static:
            drawTrail(template.image, start, end, brightness)
        return self.task.run(catalog, self.difference, template).diaSources

    @staticmethod
    def distance(position, start, end):
        """Distance of a position from the segment between two others."""
        start, end = np.array(start, dtype=float), np.array(end, dtype=float)
        fraction = np.clip((position - start) @ (end - start)/np.sum((end - start)**2), 0, 1)
        return np.hypot(*(position - start - fraction*(end - start)))

    def assertPeakCounts(self, diaSources, counts):
        self.assertEqual(sorted(len(record.getFootprint().getPeaks()) for record in diaSources), counts)

    def notDeblendedPixels(self):
        bit = self.difference.mask.getPlaneBitMask("NOT_DEBLENDED")
        return (self.difference.mask[self.bbox].array & bit) != 0

    def test_isolated_peaks_on_a_line(self):
        """A line of isolated peaks stays one diaSource, left as detected."""
        diaSources = self.runTask([(14, 32), (26, 32), (38, 32), (50, 32)])

        self.assertPeakCounts(diaSources, [4])
        self.assertFalse(diaSources[0]["is_deblended"])
        self.assertTrue(np.all(self.notDeblendedPixels()))
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 1)

    def test_three_isolated_peaks_on_a_line(self):
        """A line of exactly the minimum number of isolated peaks is found."""
        diaSources = self.runTask([(20, 32), (32, 32), (44, 32)])

        self.assertPeakCounts(diaSources, [3])

    def test_vertical_line(self):
        """A vertical line of isolated peaks stays one diaSource."""
        diaSources = self.runTask([(32, 14), (32, 26), (32, 38), (32, 50)], trails=[((32, 5), (32, 60))])

        self.assertPeakCounts(diaSources, [4])

    def test_two_isolated_peaks_split(self):
        """Two point sources are deblended, though any two peaks are on a line.
        """
        diaSources = self.runTask([(20, 32), (32, 32)], trails=[])

        self.assertPeakCounts(diaSources, [1, 1])
        self.assertTrue(all(record["is_deblended"] for record in diaSources))
        self.assertFalse(np.any(self.notDeblendedPixels()))
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 0)

    def test_two_peaks_on_a_trail(self):
        """Two isolated peaks stay one diaSource if the image between and
        around them is a trail.
        """
        diaSources = self.runTask([(26, 32), (38, 32)], trails=[((20, 32), (44, 32))])

        self.assertPeakCounts(diaSources, [2])
        self.assertFalse(diaSources[0]["is_deblended"])
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 1)

    def test_point_sources_on_a_line_split(self):
        """Unrelated point sources that are all on one line are deblended."""
        peaks = [(8, 32), (20, 32, False, 40.0), (32, 32, False, 10.0), (44, 32), (56, 32)]
        diaSources = self.runTask(peaks, trails=[])

        self.assertPeakCounts(diaSources, [1, 1, 1, 1, 1])
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 0)

    def test_point_source_past_the_end_of_a_trail(self):
        """A point source on the line of a trail, but past its end, is
        deblended from it.
        """
        diaSources = self.runTask([(8, 32), (20, 32), (32, 32), (52, 32)], trails=[((2, 32), (36, 32))])

        self.assertPeakCounts(diaSources, [1, 3])
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 1)

    def test_parallel_trails_split(self):
        """Peaks in a row, each on its own trail across that row, are
        deblended.
        """
        trails = [((x, 18), (x, 46)) for x in (14, 32, 50)]
        diaSources = self.runTask([(14, 32), (32, 32), (50, 32)], trails=trails)

        self.assertPeakCounts(diaSources, [1, 1, 1])
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 0)

    def test_cluster_extends_along_its_line(self):
        """A cluster of collinear positive peaks picks up isolated peaks on its
        line beyond the linking radius.
        """
        # The cluster's peaks are 8 pixels (1.7 FWHM) apart, enough to fix a
        # direction.
        diaSources = self.runTask([(10, 32), (18, 32), (30, 32), (42, 32)])

        self.assertPeakCounts(diaSources, [4])

    def test_cluster_and_one_peak_on_its_line(self):
        """A cluster of two peaks and one isolated peak on its line are three
        points on a line, so they stay one diaSource.
        """
        diaSources = self.runTask([(10, 32), (18, 32), (30, 32)])

        self.assertPeakCounts(diaSources, [3])
        self.assertFalse(diaSources[0]["is_deblended"])
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 1)

    def test_two_clusters_on_a_line(self):
        """Two clusters of two peaks each on one line stay one diaSource."""
        diaSources = self.runTask([(8, 32), (16, 32), (32, 32), (40, 32)])

        self.assertPeakCounts(diaSources, [4])
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 1)

    def test_compact_cluster_and_one_peak_split(self):
        """A pair of point sources less than 1.5 FWHM apart and a third on
        their line are deblended.
        """
        diaSources = self.runTask([(10, 32), (16, 32), (30, 32)], trails=[])

        self.assertPeakCounts(diaSources, [1, 2])
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 0)

    def test_cluster_absorbs_collinear_clusters(self):
        """A cluster absorbs whole clusters of positive peaks on its line."""
        diaSources = self.runTask([(4, 32), (12, 32), (24, 32), (32, 32), (44, 32), (52, 32)])

        self.assertPeakCounts(diaSources, [6])

    def test_negative_peak_beside_the_end_of_a_trail(self):
        """A negative peak close to the last peak of a trail stays separate,
        and the trail deblended from it is not flagged NOT_DEBLENDED.
        """
        # Within the linking radius of the last peak of the trail.
        diaSources = self.runTask([(8, 32), (20, 32), (32, 32), (44, 32), (56, 32), (59, 32, True)])

        self.assertPeakCounts(diaSources, [1, 5])
        self.assertTrue(all(record["is_deblended"] for record in diaSources))
        self.assertFalse(np.any(self.notDeblendedPixels()))

    def test_isolated_negative_peak_not_in_line(self):
        """An isolated negative peak on the line is not part of the trail."""
        diaSources = self.runTask([(8, 32), (20, 32), (32, 32), (44, 32), (56, 32, True)])

        self.assertPeakCounts(diaSources, [1, 4])

    def test_two_peak_cluster_refit(self):
        """A two-peak cluster picks up peaks that lie within tolerance of the
        line refit to the trail, though not of the pair's own axis.
        """
        # (40, 34) is 0.42 FWHM off the pair's axis, and fits best of the two.
        diaSources = self.runTask([(16, 32), (24, 32), (40, 34), (56, 36)], trails=[((6, 30.5), (66, 37))])

        self.assertPeakCounts(diaSources, [4])

    def test_two_peak_cluster_off_axis(self):
        """A two-peak cluster does not pick up a peak far off its axis."""
        diaSources = self.runTask([(16, 32), (24, 32), (28, 46)])

        self.assertPeakCounts(diaSources, [1, 2])

    def test_tolerance_in_fwhm(self):
        """A peak 1 pixel (0.21 FWHM) off the line joins the trail, and one 3
        pixels (0.64 FWHM) off does not.
        """
        line = [(12, 32), (32, 32), (42, 32), (52, 32)]
        self.assertPeakCounts(self.runTask(line + [(22, 33)]), [5])
        self.assertPeakCounts(self.runTask(line + [(22, 35)]), [1, 4])

    def test_point_source_beside_a_trail(self):
        """A point source linked to a peak of a trail is deblended from it."""
        # 8 pixels from the line, within the linking radius of the last peak.
        diaSources = self.runTask([(8, 32), (20, 32), (32, 32), (44, 32), (56, 32), (56, 40)])

        self.assertPeakCounts(diaSources, [1, 5])

    def test_point_source_on_a_trail(self):
        """A point source much brighter than the trail it is on is deblended
        from it.
        """
        # Off the line by just enough that it is drawn as a point source.
        diaSources = self.runTask([(8, 32), (20, 32), (44, 32), (56, 32), (32, 35, False, 200.0)])

        self.assertPeakCounts(diaSources, [1, 4])

    def test_flashing_trail(self):
        """A short part of a trail that is much brighter than the rest is not a
        separate source.
        """
        trail, flash = ((-10, 32), (74, 32)), ((28, 32), (36, 32))
        peaks = [(8, 32), (20, 32), (32, 32, False, 60.0), (44, 32), (56, 32)]
        # Each copy of the flash adds the brightness of the trail once more.
        diaSources = self.runTask(peaks, trails=[trail, flash, flash])

        self.assertPeakCounts(diaSources, [5])
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 1)

    def test_fading_trail(self):
        """The faint end of a trail stays with the bright part, and keeps its
        pixels where there is a point source beside it.
        """
        bright, faint = ((-10, 32), (24, 32)), ((24, 32), (60, 32))
        peaks = [(8, 32, False, 200.0), (18, 32, False, 200.0), (40, 32), (52, 32)]
        trails = 10*[bright] + [faint]
        diaSources = self.runTask(peaks, trails=trails)
        self.assertPeakCounts(diaSources, [4])
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 1)

        diaSources = self.runTask(peaks + [(46, 44)], trails=trails)
        self.assertPeakCounts(diaSources, [1, 4])
        footprint = max((record.getFootprint() for record in diaSources), key=lambda fp: len(fp.getPeaks()))
        for x in range(24, 56):
            self.assertTrue(footprint.contains(geom.Point2I(x, 32)), msg=f"{x=}")

    def test_point_source_past_the_end_of_a_fading_trail(self):
        """A point source on the line of a trail stays separate, though the
        faint end of the trail does not.
        """
        trails = 10*[((-10, 32), (14, 32))] + [((14, 32), (40, 32))]
        diaSources = self.runTask([(2, 32, False, 200.0), (10, 32, False, 200.0), (30, 32), (56, 32)],
                                  trails=trails)

        self.assertPeakCounts(diaSources, [1, 3])

    def test_point_source_centered_on_a_trail(self):
        """A bright point source is deblended from a trail that runs through
        its center.
        """
        # A segment of no length is not drawn, so draw a very short one.
        point = ((31.5, 32), (32.5, 32))
        peaks = [(8, 32), (20, 32), (32, 32, False, 200.0), (44, 32), (56, 32)]
        diaSources = self.runTask(peaks, trails=[((-10, 32), (74, 32))] + 45*[point])

        self.assertPeakCounts(diaSources, [1, 4])

    def test_wide_gap_joins_line(self):
        """A collinear peak far along the line still joins the trail when the
        footprint covers the space between them.
        """
        # 32 pixels, ~6.8 FWHM, from the nearest other peak.
        diaSources = self.runTask([(4, 32), (16, 32), (28, 32), (60, 32)])

        self.assertPeakCounts(diaSources, [4])

    def test_trail_footprint_is_contiguous(self):
        """A neighbor beside a gap between a trail's crests does not cut the
        trail's footprint in two.
        """
        # A narrow band holding the trail, with a bulge for the neighbor.
        mask = afwImage.Mask(geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(64, 64)))
        bit = mask.getPlaneBitMask("DETECTED")
        rows, columns = np.mgrid[0:64, 0:64]
        mask.array[(np.abs(rows - 32) <= 2) & (columns >= 2) & (columns <= 61)] = bit
        mask.array[(rows - 37)**2 + (columns - 32)**2 <= 9] = bit
        footprint = afwDetection.Footprint(afwGeom.SpanSet.fromMask(mask, bit), self.peakSchema)
        for ix, iy in [(8, 32), (20, 32), (44, 32), (56, 32), (32, 37)]:
            footprint.addPeak(ix, iy, 20.0)["significance"] = 20.0

        diaSources = self.runTask([], footprint=footprint)

        self.assertPeakCounts(diaSources, [1, 4])
        trail = [record for record in diaSources if len(record.getFootprint().getPeaks()) == 4][0]
        self.assertEqual(len(trail.getFootprint().getSpans().split()), 1)

    def test_two_trails_in_one_footprint(self):
        """Two separate lines of peaks become two trailed sources."""
        diaSources = self.runTask([(8, 12), (20, 12), (32, 12), (44, 12),
                                   (8, 52), (20, 52), (32, 52), (44, 52)],
                                  trails=[((0, y), (52, y)) for y in (12, 52)])

        self.assertPeakCounts(diaSources, [4, 4])
        self.assertFalse(np.any(self.notDeblendedPixels()))
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 2)
        self.assertEqual(self.task.metadata["nDeblendedFootprints"], 1)
        self.assertEqual(self.task.metadata["nDeblendedDiaSources"], 1)

    def test_trail_and_separate_transient(self):
        """A trail is kept together while an unrelated transient is deblended
        from it, and neither is flagged NOT_DEBLENDED.
        """
        diaSources = self.runTask([(14, 32), (26, 32), (38, 32), (50, 32), (32, 50)])

        self.assertPeakCounts(diaSources, [1, 4])
        self.assertTrue(all(record["is_deblended"] for record in diaSources))
        self.assertFalse(np.any(self.notDeblendedPixels()))

    def test_trail_crossing_a_dipole(self):
        """A trail that crosses a dipole stays one diaSource, and the dipole
        is deblended from it with only its own two peaks.
        """
        # Trail peaks 10 pixels apart along y=32. The dipole's lobes are 6
        # pixels (1.3 FWHM) apart across the trail, at the peak at x=32.
        trail = [(x, 32) for x in range(2, 63, 10)]
        dipole = [(32, 29, False, 50.0), (32, 35, True, 50.0)]
        diaSources = self.runTask(trail + dipole)

        self.assertPeakCounts(diaSources, [2, 7])
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 1)
        trailSource = max(diaSources, key=lambda record: len(record.getFootprint().getPeaks()))
        self.assertFalse(trailSource["merge_footprint_negative"])
        # The dipole cuts through the footprint of the trail.
        for x, y, expected in ((4, 32, True), (60, 32, True), (32, 29, False), (32, 35, False)):
            self.assertEqual(trailSource.getFootprint().contains(geom.Point2I(x, y)), expected)

    def test_trail_linked_to_a_dipole(self):
        """A trail whose peaks are all linked to a dipole's cluster is still
        found, and deblended from the dipole.
        """
        # Trail peaks 7 pixels apart are within the linking radius of each
        # other and of the dipole.
        trail = [(x, 32) for x in range(2, 63, 7)]
        dipole = [(34, 29, False, 50.0), (34, 35, True, 50.0)]
        diaSources = self.runTask(trail + dipole)

        self.assertPeakCounts(diaSources, [2, 9])
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 1)
        self.assertTrue(all(record["is_deblended"] for record in diaSources))

    def test_bright_dipole_does_not_absorb_a_trail(self):
        """A trail is not merged into a much brighter dipole that it crosses.
        """
        trail = [(x, 32) for x in range(2, 63, 10)]
        dipole = [(32, 29, False, 6000.0), (32, 35, True, 6000.0)]
        diaSources = self.runTask(trail + dipole)

        self.assertPeakCounts(diaSources, [2, 7])
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 1)

    def test_positive_peaks_off_a_line_stay_with_dipole(self):
        """Positive peaks linked to a dipole that are not on a line stay in
        its cluster.
        """
        peaks = [(30, 29, False, 50.0), (30, 35, True, 50.0), (23, 39), (37, 39), (30, 43)]
        diaSources = self.runTask(peaks, trails=[])

        self.assertPeakCounts(diaSources, [5])
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 0)

    def test_dipole_lobe_on_a_trail_stays_with_dipole(self):
        """A dipole whose positive lobe lies on the line of a trail keeps
        that lobe.
        """
        # The dipole's lobes are 6 pixels (1.3 FWHM) apart along the trail.
        peaks = [(2, 32), (12, 32), (22, 32), (32, 32, False, 50.0), (38, 32, True, 50.0), (52, 32), (62, 32)]
        diaSources = self.runTask(peaks)

        dipole = [record for record in diaSources if record["merge_footprint_negative"]]
        self.assertEqual(len(dipole), 1)
        self.assertTrue(dipole[0]["merge_footprint_positive"])

    def test_residual_of_a_galaxy(self):
        """A line of peaks on bright template flux is one source with the
        negative peaks beside it.
        """
        peaks = [(20, 32), (32, 32), (44, 32), (26, 22, True), (38, 22, True)]
        galaxy = ((15, 27), (49, 27))
        for brightness, counts, nTrails in ((200.0, [5], 0), (0.0, [1, 1, 3], 1)):
            with self.subTest(brightness=brightness):
                diaSources = self.runTask(peaks, trails=[((15, 32), (49, 32))],
                                          static=[(*galaxy, brightness)])

                self.assertPeakCounts(diaSources, counts)
                self.assertEqual(self.task.metadata["nTrailedDiaSources"], nTrails)
                self.assertEqual(self.task.metadata["nResidualDiaSources"], 1 - nTrails)

    def test_dipole_with_two_positive_peaks(self):
        """A dipole stays one source when its positive lobe is long enough to
        have two peaks.
        """
        diaSources = self.runTask([(29, 32), (35, 32), (32, 25, True)], trails=[((26, 32), (38, 32))],
                                  static=[((32, 29), (32, 30), 1000.0)])

        self.assertPeakCounts(diaSources, [3])
        self.assertEqual(self.task.metadata["nResidualDiaSources"], 1)

    def test_transient_away_from_a_residual(self):
        """A source past the end of a residual is deblended from it."""
        diaSources = self.runTask([(14, 32), (26, 32), (50, 32)], trails=[((9, 32), (31, 32))],
                                  static=[((9, 32), (31, 32), 200.0)])

        self.assertPeakCounts(diaSources, [1, 2])
        self.assertEqual(self.task.metadata["nResidualDiaSources"], 1)

    def test_trail_crossing_a_galaxy(self):
        """A trail stays a trail where it crosses a much brighter galaxy."""
        diaSources = self.runTask([(14, 32), (26, 32), (38, 32), (50, 32), (38, 45, True)],
                                  static=[((38, 28), (38, 36), 2000.0)])

        self.assertPeakCounts(diaSources, [1, 4])
        self.assertEqual(self.task.metadata["nTrailedDiaSources"], 1)
        self.assertEqual(self.task.metadata["nResidualDiaSources"], 0)

    def test_trail_peaks_keep_their_order(self):
        """The peaks of a trail deblended from a neighbor stay in the order of
        the original footprint, most significant first.
        """
        diaSources = self.runTask([(22, 20, False, 26.0), (40, 50, False, 24.0), (34, 20, False, 22.0),
                                   (10, 20, False, 20.0)], trails=[((0, 20), (44, 20))])

        self.assertPeakCounts(diaSources, [1, 3])
        trail = max(diaSources, key=lambda record: len(record.getFootprint().getPeaks()))
        self.assertEqual([peak["significance"] for peak in trail.getFootprint().getPeaks()],
                         [26.0, 22.0, 20.0])


class MeasureAlignmentsTestCase(lsst.utils.tests.TestCase):
    """Tests of measuring how elongated the image is around a peak."""

    def setUp(self):
        _, self.peakSchema = makeSchemas()
        self.sigma = 2.0
        # An origin that is not zero, to check that positions account for it.
        self.x, self.y = 132, 232
        self.exposure = afwImage.ExposureF(geom.Box2I(geom.Point2I(100, 200), geom.Extent2I(64, 64)))
        self.exposure.setPsf(afwDetection.GaussianPsf(21, 21, self.sigma))
        self.exposure.variance.array[:] = 1.0

    def measure(self, angle=0.0, exposure=None, minCoverage=0.6):
        """Alignment of the peak at the center of the image with a line at an
        angle from the x axis, and the uncertainty of the alignment.
        """
        exposure = self.exposure if exposure is None else exposure
        footprint = afwDetection.Footprint(afwGeom.SpanSet(exposure.getBBox()), self.peakSchema)
        footprint.addPeak(self.x, self.y, 1.0)
        plus, cross, error = _measure_alignments(exposure, footprint.getPeaks(), self.sigma, 1.5*self.sigma,
                                                 minCoverage)[0]
        return plus*np.cos(2*angle) + cross*np.sin(2*angle), error

    def test_trail(self):
        """A long trail has an alignment of 1 along it, and -1 across it."""
        for angle in np.radians([0, 30, 90, 135]):
            with self.subTest(angle=angle):
                self.exposure.image.array[:] = 0
                dx, dy = 28*np.cos(angle), 28*np.sin(angle)
                drawTrail(self.exposure.image, (self.x - dx, self.y - dy), (self.x + dx, self.y + dy), 20.0)

                self.assertFloatsAlmostEqual(self.measure(angle)[0], 1.0, atol=0.03)
                self.assertFloatsAlmostEqual(self.measure(angle + np.pi/2)[0], -1.0, atol=0.03)
                self.assertFloatsAlmostEqual(self.measure(angle + np.pi/4)[0], 0.0, atol=0.03)

    def test_point_source(self):
        """A point source is not aligned with anything, even with an elongated
        PSF or a masked region beside it.
        """
        def check(message):
            with self.subTest(message):
                self.assertFloatsAlmostEqual(self.measure(0.0)[0], 0.0, atol=0.03)
                self.assertFloatsAlmostEqual(self.measure(np.pi/4)[0], 0.0, atol=0.03)

        drawPoint(self.exposure.image, self.x, self.y, 20.0)
        check("round PSF")

        # The masked pixels hold values that must not be used.
        masked = self.exposure.clone()
        region = geom.Box2I(geom.Point2I(self.x + 3, 200), masked.getBBox().getMax())
        masked.mask[region] |= masked.mask.getPlaneBitMask("NO_DATA")
        masked.image[region] = 1e4
        self.exposure = masked
        check("masked")

        kernel = afwImage.ImageD(geom.Box2I(geom.Point2I(-15, -15), geom.Point2I(15, 15)))
        columns, rows = np.meshgrid(np.arange(-15, 16), np.arange(-15, 16))
        inverse = np.linalg.inv([[5.0, 0.5], [0.5, 3.5]])
        kernel.array[:] = np.exp(-0.5*(inverse[0, 0]*columns**2 + 2*inverse[0, 1]*columns*rows
                                       + inverse[1, 1]*rows**2))
        self.exposure = afwImage.ExposureF(self.exposure.getBBox())
        self.exposure.variance.array[:] = 1.0
        self.exposure.setPsf(KernelPsf(FixedKernel(kernel)))
        center = geom.Box2I(geom.Point2I(self.x - 15, self.y - 15), kernel.getDimensions())
        self.exposure.image[center].array[:] = 20*kernel.array
        check("elongated PSF")

    def test_dipole(self):
        """The positive lobe of a dipole is anti-aligned with the other."""
        drawPoint(self.exposure.image, self.x, self.y, 20.0)
        drawPoint(self.exposure.image, self.x + 6, self.y, -20.0)

        self.assertLess(self.measure(0.0)[0], -0.2)

    def test_uncertainty(self):
        """The uncertainty is the scatter of the alignment with noise."""
        rng = np.random.default_rng(5)
        drawTrail(self.exposure.image, (self.x - 28, self.y), (self.x + 28, self.y), 5.0)
        model = self.exposure.image.array.copy()
        measured = []
        for _ in range(300):
            self.exposure.image.array[:] = model + rng.normal(size=model.shape)
            measured.append(self.measure(0.0))
        alignments, errors = np.array(measured).T

        self.assertFloatsAlmostEqual(np.mean(errors), np.std(alignments), rtol=0.2)

    def test_not_measured(self):
        """A peak with no positive flux, or with too much of its window masked
        or off the image, has no alignment.
        """
        self.assertTrue(np.isnan(self.measure()[0]))

        drawPoint(self.exposure.image, self.x, self.y, 20.0)
        self.assertTrue(np.isfinite(self.measure()[0]))
        corner = self.exposure[geom.Box2I(geom.Point2I(self.x, self.y), self.exposure.getBBox().getMax())]
        self.assertTrue(np.isnan(self.measure(exposure=corner)[0]))

        region = geom.Box2I(geom.Point2I(self.x, 200), self.exposure.getBBox().getMax())
        self.exposure.mask[region] |= self.exposure.mask.getPlaneBitMask("NO_DATA")
        self.assertTrue(np.isnan(self.measure()[0]))
        # Just under half of the window is left.
        self.assertTrue(np.isfinite(self.measure(minCoverage=0.4)[0]))


class FitTrailTestCase(lsst.utils.tests.TestCase):
    """Tests of finding lines of peaks and fitting trails to the image."""

    def setUp(self):
        self.sigma = 2.0
        self.image = afwImage.ImageF(geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(100, 100)))
        self.rng = np.random.default_rng(7)

    def pixels(self):
        """Positions, values and variances of the pixels, with noise."""
        y, x = np.mgrid[0:100, 0:100]
        image = self.image.array + self.rng.normal(size=self.image.array.shape)
        return x.ravel(), y.ravel(), image.ravel(), np.ones(image.size)

    def test_find_lines(self):
        """A line has the peaks that are close to it and elongated along it,
        within the uncertainty.
        """
        positions = np.array([(0, 0), (10, 0), (20, 1), (30, 0), (40, 0), (50, 0), (20, 9)], dtype=float)
        along, across, unknown = (1.0, 0.0, 0.1), (-1.0, 0.0, 0.1), (np.nan, np.nan, np.nan)
        for alignment, expected in ((along, True), (across, False), (unknown, False),
                                    ((0.3, 0.0, 0.1), True), ((0.3, 0.0, 0.01), False)):
            with self.subTest(alignment=alignment):
                alignments = np.array([along, along, along, alignment, across, along, along])
                pairs, angles, onLine = _find_lines(positions, alignments, 1.5, 0.35)
                row = pairs.tolist().index([0, 5])
                self.assertFloatsAlmostEqual(angles[row], 0.0, atol=1e-10)
                self.assertEqual(onLine[row].tolist(), [True, True, True, expected, False, True, False])
                # No line is defined by a peak that is elongated across it.
                self.assertNotIn([0, 4], pairs.tolist())

    def test_find_lines_angles(self):
        """Lines at any angle are found from the elongation along them."""
        for angle in np.radians([-80, -30, 0, 45, 90, 120]):
            with self.subTest(angle=angle):
                positions = np.outer([0, 10, 25], [np.cos(angle), np.sin(angle)])
                for offset, expected in ((0, 3), (np.pi/2, 0)):
                    alignment = [np.cos(2*(angle + offset)), np.sin(2*(angle + offset)), 0.1]
                    pairs, _, onLine = _find_lines(positions, np.tile(alignment, (3, 1)), 1.0, 0.35)
                    self.assertEqual(len(pairs), expected)
                    self.assertTrue(np.all(onLine))

    def test_model(self):
        """The model of a trail is its image, and the derivatives are those of
        the model.
        """
        start, end = np.array([30.0, 40.0]), np.array([62.0, 58.0])
        drawTrail(self.image, start, end, 20.0)
        x, y, *_ = self.pixels()
        parameters = np.array([46.0, 49.0, np.arctan2(18, 32), np.hypot(18, 32), 20.0])

        def model(parameters):
            return _Trail(parameters[:2], *parameters[2:]).model(x, y, self.sigma)

        image, derivatives = model(parameters)
        self.assertFloatsAlmostEqual(image, self.image.array.ravel().astype(float), atol=0.02, rtol=None)
        for column in range(5):
            with self.subTest(column=column):
                step = np.zeros(5)
                step[column] = 1e-5
                expected = (model(parameters + step)[0] - model(parameters - step)[0])/2e-5
                self.assertFloatsAlmostEqual(derivatives[:, column], expected, atol=1e-5, rtol=None)

    def test_fit_trail(self):
        """The fit recovers a trail from a rough guess, beside a much brighter
        point source.
        """
        drawTrail(self.image, (30, 40), (62, 58), 10.0)
        drawPoint(self.image, 36, 56, 100.0)
        guess = _Trail(np.array([45.0, 50.0]), 0.4, 26.0, 7.0)

        trail = _fit_trail(*self.pixels(), guess, self.sigma)

        self.assertFloatsAlmostEqual(trail.center, np.array([46.0, 49.0]), atol=0.5, rtol=None)
        self.assertFloatsAlmostEqual(trail.angle, np.arctan2(18, 32), atol=0.03, rtol=None)
        self.assertFloatsAlmostEqual(trail.length, np.hypot(18, 32), atol=2, rtol=None)
        self.assertFloatsAlmostEqual(trail.brightness, 10.0, rtol=0.1)

    def test_is_trail(self):
        """A trail is a better model of a trail than point sources are, and a
        worse model of a row of point sources.
        """
        positions = np.array([(30, 50), (39, 50), (48, 50), (57, 50)])
        for isTrail in (True, False):
            for brightness in (5.0, 50.0, 5000.0):
                with self.subTest(isTrail=isTrail, brightness=brightness):
                    self.image.array[:] = 0
                    if isTrail:
                        drawTrail(self.image, (26, 50), (61, 50), brightness)
                    else:
                        for position in positions:
                            drawPoint(self.image, *position, brightness)
                    pixels = self.pixels()
                    guess = _Trail(np.array([43.5, 50.0]), 0.0, 27.0, brightness)
                    trail = _fit_trail(*pixels, guess, self.sigma)
                    self.assertEqual(_is_trail(*pixels, trail, positions, self.sigma, 0.1), isTrail)


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
