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

"""Deblend merged difference-image footprints by clustering their peaks.
"""

__all__ = ["DeblendDifferenceFootprintsConfig", "DeblendDifferenceFootprintsTask"]

from astropy.stats import gaussian_sigma_to_fwhm
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

import lsst.afw.detection
import lsst.afw.geom
import lsst.afw.image
import lsst.geom
import lsst.pex.config as pexConfig
import lsst.pipe.base as pipeBase

# Per-peak flag set by `FootprintMergeList` marking an individual peak as
# originating from the negative-polarity detection footprint set.
_NEGATIVE_PEAK_FLAG = "merge_peak_negative"


def _cluster_peak_indices(positions, rows, linking_radius):
    """Group peaks into spatial clusters.

    Peaks are clustered with a KD tree with spacing equal to the linking radius.

    Parameters
    ----------
    positions : `numpy.ndarray`
        ``(n, 2)`` array of the ``(x, y)`` positions of the peaks of a
        footprint.
    rows : `numpy.ndarray`
        Rows of ``positions`` to group.
    linking_radius : `float`
        Maximum distance, in pixels, between two peaks for them to be
        clustered together.

    Returns
    -------
    clusters : `list` [`list` [`int`]]
        One entry per cluster, each a list of rows into ``positions``.
    """
    n = len(rows)
    if n == 0:
        return []
    pairs = cKDTree(positions[rows]).query_pairs(r=linking_radius, output_type="ndarray")
    graph = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    _, labels = connected_components(graph, directed=False)
    return [rows[labels == label].tolist() for label in np.unique(labels)]


def _merge_clusters(clusters, contamination, max_contamination):
    """Merge clusters whose mutual PSF-flux contamination exceeds the limit.

    Two clusters are merged when, at one cluster's peak, the summed
    contamination from the other cluster exceeds a ``max_contamination``
    fraction of that peak's own PSF flux.  Merging repeats until every
    surviving cluster's peaks are contaminated by less than the limit.

    Parameters
    ----------
    clusters : `list` [`list` [`int`]]
        Initial clusters, each a list of peak indices.
    contamination : `numpy.ndarray`
        ``(n_peaks, n_peaks)`` array where ``contamination[p, j]`` is the
        fractional PSF-flux contamination peak ``p`` imposes on peak ``j``.
    max_contamination : `float`
        Maximum fractional contamination a peak may receive from another
        cluster before the two clusters are merged.

    Returns
    -------
    clusters : `list` [`list` [`int`]]
        The merged clusters.
    """
    clusters = [list(cluster) for cluster in clusters]
    merged = True
    while merged:
        merged = False
        for owner, peak in [(index, peak) for index, cluster in enumerate(clusters) for peak in cluster]:
            # Total contamination of the peak from each cluster; a peak is not
            # contaminated by its own cluster.
            received = np.array([contamination[cluster, peak].sum() for cluster in clusters])
            received[owner] = 0.0
            worst = int(np.argmax(received))
            if received[worst] > max_contamination:
                low, high = sorted((owner, worst))
                clusters[low] = clusters[low] + clusters[high]
                del clusters[high]
                merged = True
                break
    return clusters


def _spans_to_bool(span_set, bbox):
    """Rasterize a SpanSet to a boolean array over ``bbox``."""
    array = np.zeros((bbox.getHeight(), bbox.getWidth()), dtype=bool)
    min_x, min_y = bbox.getMinX(), bbox.getMinY()
    for span in span_set:
        array[span.getY() - min_y, span.getX0() - min_x:span.getX1() - min_x + 1] = True
    return array


def _footprint_from_bool(pixels, bbox, peak_schema, region):
    """Build a peak-schema-preserving footprint from a boolean pixel array."""
    mask = lsst.afw.image.Mask(bbox)
    bit = mask.getPlaneBitMask("DETECTED")
    mask.array[:] = 0
    mask.array[pixels] = bit
    footprint = lsst.afw.detection.Footprint(lsst.afw.geom.SpanSet.fromMask(mask, bit), peak_schema)
    footprint.setRegion(region)
    return footprint


def _deblend_footprint(footprint, sigma, linking_radius, max_contamination=0.05):
    """Extract clusters of peaks into new footprints.

    Nearby clusters are merged when the PSF-flux contamination one would
    impose on the other exceeds ``max_contamination``.  Each cluster is then
    extracted into its own footprint.  Peak amplitudes are the detection
    significance (``peak['significance']``), used as a proxy for relative
    flux.  A peak whose significance is not positive and finite is given the
    smallest usable significance in the footprint.

    Parameters
    ----------
    footprint : `lsst.afw.detection.Footprint`
        The multi-peak footprint to deblend.
    sigma : `float`
        Width (in pixels) of the 2D Gaussian used to weight each peak's
        influence on the footprint pixels.
    linking_radius : `float`
        Maximum distance, in pixels, between two peaks for them to be
        clustered together.
    max_contamination : `float`, optional
        Maximum fractional PSF-flux contamination a source may receive from a
        neighboring cluster before the two are merged.

    Returns
    -------
    footprints : `list` [`lsst.afw.detection.Footprint`]
        The footprints of the clusters.  This is only the original footprint
        if it holds a single cluster.
    """
    peaks = footprint.getPeaks()
    positions = np.array([(peak.getIx(), peak.getIy()) for peak in peaks], dtype=int)
    amplitudes = np.array([peak["significance"] for peak in peaks], dtype=float)
    # Detection sets every significance to zero for the "value" and
    # "variance" threshold types, and a peak on a pixel of bad variance has
    # none either.
    usable = np.isfinite(amplitudes) & (amplitudes > 0)
    amplitudes[~usable] = amplitudes[usable].min() if np.any(usable) else 1.0

    # inv_two_sigma_sq weights the PSF *value* at a pixel (for pixel
    # assignment); inv_four_sigma_sq is the PSF-flux *overlap* of two peaks
    # (for the contamination merge).
    inv_two_sigma_sq = 1.0/(2.0*sigma*sigma)
    inv_four_sigma_sq = 1.0/(4.0*sigma*sigma)
    delta = positions[:, np.newaxis, :] - positions[np.newaxis, :, :]
    dist_sq = np.sum(delta*delta, axis=2)
    # contamination[p, j]: fractional PSF-flux bias peak p imposes on peak j --
    # the Gaussian-PSF flux overlap scaled by the significance (flux) ratio.
    contamination = (amplitudes[:, np.newaxis]/amplitudes[np.newaxis, :])*np.exp(-dist_sq*inv_four_sigma_sq)

    members = _merge_clusters(_cluster_peak_indices(positions, np.arange(len(peaks)), linking_radius),
                              contamination, max_contamination)
    if len(members) < 2:
        return [footprint]

    # Assign every footprint pixel to the source of highest influence.
    # Influences are compared as logarithms, which stay finite at any
    # distance from the peaks, and only at the pixels of the footprint.
    bbox = footprint.getBBox()
    footprint_mask = _spans_to_bool(footprint.getSpans(), bbox)
    pixels_y, pixels_x = np.nonzero(footprint_mask)
    x, y = pixels_x + bbox.getMinX(), pixels_y + bbox.getMinY()

    def log_influence(index):
        """Logarithm of a source's influence at each pixel."""
        rows = members[index]
        value = np.full(len(x), -np.inf)
        for peak in rows:
            r_sq = (x - positions[peak, 0])**2 + (y - positions[peak, 1])**2
            np.logaddexp(value, np.log(amplitudes[peak]) - r_sq*inv_two_sigma_sq, out=value)
        return value

    best = np.full(len(x), -np.inf)
    owner = np.zeros(len(x), dtype=int)
    for index in range(len(members)):
        value = log_influence(index)
        better = value > best
        owner[better] = index
        best[better] = value[better]
    labels = np.full(footprint_mask.shape, -1)
    labels[pixels_y, pixels_x] = owner
    # Guarantee each source owns its own peaks.
    for index, rows in enumerate(members):
        labels[positions[rows, 1] - bbox.getMinY(), positions[rows, 0] - bbox.getMinX()] = index

    # One footprint per source, carrying that source's peaks.
    footprints = []
    for index, rows in enumerate(members):
        new_footprint = _footprint_from_bool(footprint_mask & (labels == index), bbox, peaks.getSchema(),
                                             footprint.getRegion())
        # Keep the peaks in the order they have in the original footprint.
        for row in sorted(rows):
            new_footprint.getPeaks().append(peaks[int(row)])
        footprints.append(new_footprint)
    return footprints


class DeblendDifferenceFootprintsConfig(pexConfig.Config):
    """Configuration for `DeblendDifferenceFootprintsTask`."""

    clusterRadius = pexConfig.Field(
        dtype=float,
        default=2.,
        doc="Initial clustering radius (in PSF FWHM) to group tightly-packed "
            "peaks. Clusters may ultimately merge with significantly "
            "contaminating neighbors. Each final cluster is extracted into its "
            "own diaSource."
    )
    maxFootprintArea = pexConfig.Field(
        dtype=int,
        default=100000,
        doc="Skip deblending footprints larger than this, in pixels."
    )
    maxFootprintBBoxArea = pexConfig.Field(
        dtype=int,
        default=600000,
        doc="Additional check to skip deblending footprints with an enclosing "
            "bounding box larger than this, in pixels."
    )
    maxPeaks = pexConfig.Field(
        dtype=int,
        default=200,
        doc="Footprints with more than this many peaks are left un-deblended."
    )
    maxContamination = pexConfig.Field(
        dtype=float,
        default=0.05,
        doc="Maximum fractional PSF-flux contamination a diaSource may receive "
            "from a neighboring cluster before the two are merged into one "
            "(un-deblended) source. For example, 0.05 keeps each deblended "
            "source's PSF flux biased by less than 5% by its neighbors. "
            "Contamination is the Gaussian-PSF flux overlap scaled by the "
            "neighbor-to-source significance ratio."
    )


class DeblendDifferenceFootprintsTask(pipeBase.Task):
    """Deblend merged difference-image footprints by clustering their peaks.

    A footprint with more than one cluster is replaced by one footprint for
    each: the first stays on the original record and the rest become new
    diaSources.  Footprint pixels are assigned to the cluster of highest
    Gaussian-weighted influence.
    Footprints that are too large or have too many peaks are left un-deblended.
    """

    ConfigClass = DeblendDifferenceFootprintsConfig
    _DefaultName = "deblendDifferenceFootprints"

    def run(self, diaSources, difference):
        """Deblend the footprints of a diaSource catalog.

        Parameters
        ----------
        diaSources : `lsst.afw.table.SourceCatalog`
            The merged diaSources; modified in place and possibly extended.
            The schema must carry the ``is_deblended``, ``is_negative``,
            ``merge_footprint_positive`` and ``merge_footprint_negative``
            flags, and footprint peak catalogs the ``merge_peak_positive``,
            ``merge_peak_negative`` and ``significance`` fields.
        difference : `lsst.afw.image.ExposureF`
            Difference image the footprints were detected on.  Its PSF sets the
            clustering and influence scale, and its mask is updated in place:
            the ``NOT_DEBLENDED`` plane is set for footprints that can't be
            deblended.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            Results as a struct with attributes:

            ``diaSources``
                The updated catalog (`lsst.afw.table.SourceCatalog`).
        """
        sigma = difference.psf.computeShape(difference.psf.getAveragePosition()).getDeterminantRadius()
        linkingRadius = self.config.clusterRadius*sigma*gaussian_sigma_to_fwhm
        isDeblendedKey = diaSources.schema.find("is_deblended").key
        isNegativeKey = diaSources.schema.find("is_negative").key
        difference.mask.addMaskPlane("NOT_DEBLENDED")
        notDeblendedBitmask = difference.mask.getPlaneBitMask("NOT_DEBLENDED")

        nFootprints = 0
        nChildren = 0
        nSkipped = 0
        # Snapshot the records up front so appending children below does not
        # disturb this iteration.
        for source in list(diaSources):
            footprint = source.getFootprint()
            if footprint is None or len(footprint.getPeaks()) < 2:
                continue
            # Leave very large footprints un-deblended
            if (footprint.getArea() > self.config.maxFootprintArea
                    or footprint.getBBox().getArea() > self.config.maxFootprintBBoxArea
                    or len(footprint.getPeaks()) > self.config.maxPeaks):
                nSkipped += 1
                self.log.debug("Skipped footprint with area %d, bounding box area %d, and %d peaks.",
                               footprint.getArea(), footprint.getBBox().getArea(),
                               len(footprint.getPeaks()))
                footprint.getSpans().setMask(difference.mask, notDeblendedBitmask)
                continue
            footprints = _deblend_footprint(footprint, sigma, linkingRadius,
                                            self.config.maxContamination)
            if len(footprints) > 1:
                self._extractRecords(diaSources, source, footprints, isDeblendedKey, isNegativeKey)
                nFootprints += 1
                nChildren += len(footprints) - 1

        self.metadata["nDeblendedFootprints"] = nFootprints
        self.metadata["nDeblendedDiaSources"] = nChildren
        self.metadata["nSkipped"] = nSkipped
        self.log.info("Deblended %d footprints into %d additional diaSources "
                      "(%d skipped)", nFootprints, nChildren, nSkipped)
        return pipeBase.Struct(diaSources=diaSources)

    def _extractRecords(self, diaSources, source, footprints, isDeblendedKey, isNegativeKey):
        """Write deblended footprints back to the catalog.

        The first footprint stays on ``source``; the rest become new records
        appended to ``diaSources``.  Every resulting record is flagged
        ``is_deblended``, and ``is_negative`` is set when all of that
        footprint's peaks are negative.  The ``merge_footprint_positive`` and
        ``merge_footprint_negative`` flags are set from the polarities of the
        peaks in each footprint.
        """
        records = [source] + [diaSources.addNew() for _ in footprints[1:]]
        for record, footprint in zip(records, footprints):
            record.setFootprint(footprint)
            record.set(isDeblendedKey, True)
            peaks = footprint.getPeaks()
            record.set(isNegativeKey, all(peak[_NEGATIVE_PEAK_FLAG] for peak in peaks))
            for polarity in ("positive", "negative"):
                record[f"merge_footprint_{polarity}"] = any(peak[f"merge_peak_{polarity}"] for peak in peaks)
