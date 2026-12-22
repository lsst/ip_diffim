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

import dataclasses
import functools
import itertools

from astropy.stats import gaussian_sigma_to_fwhm
import numpy as np
from scipy import ndimage
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

import lsst.afw.detection
import lsst.afw.geom
import lsst.afw.image
import lsst.afw.table
import lsst.geom
from lsst.meas.algorithms import FindGlintTrailsTask, fit_line
import lsst.pex.config as pexConfig
import lsst.pipe.base as pipeBase

# Per-peak flag set by `FootprintMergeList` marking an individual peak as
# originating from the negative-polarity detection footprint set.
_NEGATIVE_PEAK_FLAG = "merge_peak_negative"


@dataclasses.dataclass
class _DeblendedFootprint:
    """The footprints resulting from deblending one multi-peak footprint.

    Parameters
    ----------
    parent : `lsst.afw.detection.Footprint`
        Footprint of the first cluster, set back on the original source record.
    children : `list` [`lsst.afw.detection.Footprint`]
        One new footprint per remaining cluster, each carrying that cluster's
        peaks.
    trails : `list` [`bool`]
        Whether each footprint of ``[parent] + children`` holds clusters that
        were merged as one trailed source.
    """

    parent: lsst.afw.detection.Footprint
    children: list
    trails: list


def _cluster_peak_indices(peaks, linking_radius):
    """Group a footprint's peaks into spatial clusters.

    Peaks are clustered with a KD tree with spacing equal to the linking radius.

    Parameters
    ----------
    peaks : `lsst.afw.detection.PeakCatalog`
        Peaks of a single (merged) footprint.
    linking_radius : `float`
        Maximum distance, in pixels, between two peaks for them to be
        clustered together.

    Returns
    -------
    clusters : `list` [`list` [`int`]]
        One entry per cluster, each a list of rows into ``peaks``.
    """
    positions = np.array([(peak.getIx(), peak.getIy()) for peak in peaks], dtype=float)
    n = len(positions)
    if n <= 1:
        return [list(range(n))]
    pairs = cKDTree(positions).query_pairs(r=linking_radius, output_type="ndarray")
    # Fill the sparse matrix in "coordinate" (COO) format
    if len(pairs) == 0:
        graph = coo_matrix((n, n))
    else:
        graph = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    _, labels = connected_components(graph, directed=False)
    return [np.nonzero(labels == label)[0].tolist() for label in np.unique(labels)]


def _segment_on_mask(mask, origin, scale, start, end):
    """Test whether the straight segment between two points lies entirely on
    set pixels of a mask.

    Parameters
    ----------
    mask : `numpy.ndarray` [`bool`]
        Pixels to test against.
    origin : `numpy.ndarray`
        ``(x, y)`` pixel position of ``mask[0, 0]``.
    scale : `float`
        Pixels per unit of ``start`` and ``end``.
    start, end : `numpy.ndarray`
        ``(x, y)`` positions of the ends of the segment, as pixel coordinates
        divided by ``scale``.

    Returns
    -------
    on_mask : `bool`
        Whether every pixel on an unbroken path of pixels along the segment
        is set in ``mask``.
    """
    start = start*scale - origin
    end = end*scale - origin
    # Samples at most half a pixel apart round to the same or adjacent
    # (possibly diagonal) pixels, so the pixels tested form an unbroken path.
    # A pixel whose corner the segment barely clips may not be tested.
    n_samples = int(np.ceil(2.0*np.hypot(*(end - start)))) + 1
    x, y = np.linspace(start, end, n_samples).T
    return bool(np.all(mask[np.rint(y).astype(int), np.rint(x).astype(int)]))


def _measure_alignments(difference, peaks, sigma, window, min_coverage):
    """Measure how elongated the difference image is around each peak, and in
    which direction.

    The second moments of the image are measured in a Gaussian window on each
    peak, and those of a point source in the same window are subtracted, so
    that masked pixels and the shape of the PSF do not look like a trail. The
    alignment of a peak with a line at angle ``phi`` from the x axis is
    ``plus*cos(2*phi) + cross*sin(2*phi)``. It is 1 for a peak on a long
    trail along the line, 0 for a point source, and negative for the lobe of a
    dipole whose other lobe is on the line.

    Parameters
    ----------
    difference : `lsst.afw.image.ExposureF`
        Difference image the peaks were detected on.
    peaks : `lsst.afw.detection.PeakCatalog`
        Peaks to measure.
    sigma : `float`
        Width of the PSF, in pixels.
    window : `float`
        Width (sigma) of the Gaussian window, in pixels.
    min_coverage : `float`
        Smallest fraction of the window that must be on the image and not
        masked.

    Returns
    -------
    alignments : `numpy.ndarray`
        ``(n, 3)`` array of ``plus``, ``cross``, and their uncertainty for
        each peak; `nan` if too much of the window is masked, or if there is
        no positive flux in it.
    """
    radius = int(np.ceil(3*window))
    # Difference between the second moments along and across a long trail.
    scale = window**2 - (window*sigma)**2/(window**2 + sigma**2)
    psf_shape = difference.psf.computeShape(difference.psf.getAveragePosition())
    inverse = np.linalg.inv([[psf_shape.getIxx(), psf_shape.getIxy()],
                             [psf_shape.getIxy(), psf_shape.getIyy()]])
    bad = difference.mask.getPlaneBitMask("NO_DATA")
    alignments = np.full((len(peaks), 3), np.nan)
    for row, peak in enumerate(peaks):
        center = lsst.geom.Point2I(peak.getIx(), peak.getIy())
        bbox = lsst.geom.Box2I(center, center).dilatedBy(radius).clippedTo(difference.getBBox())
        cutout = difference.maskedImage[bbox]
        dy, dx = np.mgrid[bbox.getMinY() - center.y:bbox.getMaxY() - center.y + 1,
                          bbox.getMinX() - center.x:bbox.getMaxX() - center.x + 1].astype(float)
        good = (np.isfinite(cutout.image.array) & np.isfinite(cutout.variance.array)
                & ((cutout.mask.array & bad) == 0))
        image = np.where(good, cutout.image.array, 0.0)
        variance = np.where(good, cutout.variance.array, 0.0)
        r_sq = dx**2 + dy**2
        weight = good*np.exp(-r_sq/(2*window**2))
        if weight.sum() < min_coverage*2*np.pi*window**2:
            continue
        point = np.exp(-0.5*(inverse[0, 0]*dx**2 + 2*inverse[0, 1]*dx*dy + inverse[1, 1]*dy**2))
        # Negative neighbors can cancel the flux in the window, so use at least
        # the flux of a point source as bright as the core of the peak.
        core = weight*(r_sq <= sigma**2)
        if not np.any(core):
            continue
        core_flux = np.sum(core*image)/np.sum(core*point)*np.sum(weight*point)
        flux = max(np.sum(weight*image), core_flux)
        if flux <= 0:
            continue
        residual = image - point*flux/np.sum(weight*point)
        plus = weight*(dx**2 - dy**2)
        cross = weight*2*dx*dy
        alignments[row] = np.array([np.sum(plus*residual), np.sum(cross*residual),
                                    np.sqrt(np.sum(plus**2*variance))])/(flux*scale)
    return alignments


def _is_continuous(line, trail, candidate, connected):
    """Test whether a candidate cluster joins a trail without crossing a gap
    in its footprint.

    Parameters
    ----------
    line : `lsst.meas.algorithms.FittedLine`
        Line fit to the points of ``trail`` and ``candidate`` together.
    trail : `numpy.ndarray`
        ``(n, 2)`` array of the trail's points, as pixel coordinates divided
        by the PSF FWHM.
    candidate : `numpy.ndarray`
        ``(m, 2)`` array of the candidate cluster's points, in the same units
        as ``trail``.
    connected : callable
        Takes two positions and returns whether the segment between them lies
        on the footprint.

    Returns
    -------
    continuous : `bool`
        Whether each candidate point is joined to its neighbors along the line.
    """
    points = np.concatenate((trail, candidate))
    n_old = len(trail)
    # Sort the points along the line. Each point is projected onto the line's
    # direction, giving its distance along the trail from the line's center.
    order = np.argsort((points - line.center) @ line.direction)
    return all(connected(points[a], points[b]) for a, b in zip(order[:-1], order[1:])
               if a >= n_old or b >= n_old)


def _split_at_gaps(rows, points, connected):
    """Split a line of points wherever the footprint has a gap between
    neighbors along the line.

    Parameters
    ----------
    rows : `list` [`int`]
        Rows of ``points`` that are on the line.
    points : `numpy.ndarray`
        ``(n, 2)`` array of positions, as pixel coordinates divided by the PSF
        FWHM.
    connected : callable
        Takes two positions and returns whether the segment between them lies
        on the footprint.

    Returns
    -------
    runs : `list` [`list` [`int`]]
        The rows of each continuous piece of the line, in order along it.
    """
    xy = points[rows]
    line = fit_line(*xy.T)
    order = np.argsort((xy - line.center) @ line.direction)
    runs = [[rows[order[0]]]]
    for a, b in zip(order[:-1], order[1:]):
        if not connected(xy[a], xy[b]):
            runs.append([])
        runs[-1].append(rows[b])
    return runs


def _grow_trail(members, points, absorbed, positive, tolerance, connected, aligned):
    """Find the positive clusters that extend a trail while all its points
    stay collinear and joined by the footprint.

    A cluster is added when every point of the trail and the cluster lies
    within ``tolerance`` of the line fit to them all, the cluster is elongated
    along that line, and the footprint has no gaps between the cluster's
    points and its neighbors. Clusters are added one at a time, best fit first,
    so that clusters on the line fix its direction before a nearby peak off the
    line is tested; such a peak then no longer fits and is left out of the
    trail.

    Parameters
    ----------
    members : `list` [`int`]
        Clusters already in the trail.
    points : `list` [`numpy.ndarray`]
        ``(n, 2)`` array of the points that stand for each cluster on a line,
        as pixel coordinates divided by the PSF FWHM.
    absorbed : `list` [`bool`]
        Whether each cluster already belongs to another.
    positive : `list` [`bool`]
        Whether all of each cluster's peaks are positive.
    tolerance : `float`
        Maximum distance, in PSF FWHM, of any point from the trail's line.
    connected : callable
        Takes two positions and returns whether the segment between them lies
        on the footprint.
    aligned : callable
        Takes the index of a cluster and the direction of a line, and returns
        whether the cluster is elongated along the line.

    Returns
    -------
    members : `list` [`int`]
        Clusters of the grown trail, starting with the original ``members``.
    """
    members = list(members)
    trail = np.concatenate([points[index] for index in members])
    while True:
        best = None
        best_residual = tolerance
        for index in range(len(points)):
            if index in members or absorbed[index] or not positive[index]:
                continue
            # Fit a new line to the trail and this cluster. A line fit to only
            # a few closely spaced points on a trail can miss a distant cluster
            # on the same trail, even if they have a good simultaneous fit.
            xy = np.concatenate((trail, points[index]))
            line = fit_line(*xy.T)
            residual = np.max(line.distance(*xy.T))
            if (residual <= best_residual and aligned(index, line.direction)
                    and _is_continuous(line, trail, points[index], connected)):
                best = index
                best_residual = residual
        if best is None:
            return members
        members.append(best)
        trail = np.concatenate((trail, points[best]))


def _merge_trail_clusters(clusters, positions, negative, find_lines, connected, min_points, tolerance,
                          compact_span, linking_radius, alignments, min_alignment):
    """Merge clusters of positive peaks that lie along one line.

    Find lines among all the peaks of the positive clusters in the footprint,
    and merge the clusters on each line into a trail that also absorbs the
    other positive clusters on that line (see `_grow_trail`). A cluster whose
    peaks span less than ``compact_span`` counts as a single point at its mean
    position, while every peak of a wider cluster is a point. Only clusters
    that are elongated along the line are merged, so that unrelated peaks that
    happen to lie on one line stay separate. A trail starts from at least
    ``min_points`` points on one line, or else from two clusters, and is kept
    if it holds more than one cluster. A trail never spans a gap in the
    footprint, but it may cross other clusters in the same footprint.

    Parameters
    ----------
    clusters : `list` [`list` [`int`]]
        Clusters of peaks within one footprint, as rows into its peaks.
    positions : `numpy.ndarray`
        ``(n_peaks, 2)`` array of the peaks' positions, as pixel coordinates
        divided by the PSF FWHM.
    negative : `numpy.ndarray` [`bool`]
        Whether each peak is negative.
    find_lines : callable
        Takes an ``(n, 2)`` array of positions and returns a list of lines,
        each a list of rows into that array.
    connected : callable
        Takes two ``(x, y)`` positions, in the same units as ``positions``,
        and returns whether the straight segment between them lies on the
        footprint.
    min_points : `int`
        Minimum number of points on a line found by ``find_lines`` to start a
        trail.
    tolerance : `float`
        Maximum distance, in PSF FWHM, of any point from a trail's line.
    compact_span : `float`
        Clusters whose peaks span less than this distance (in PSF FWHM) will
        be considered as a single point for line fitting.
    linking_radius : `float`
        Maximum distance, in PSF FWHM, between two peaks for them to be
        clustered together.
    alignments : `numpy.ndarray`
        ``(n_peaks, 3)`` array of the elongation of the image around each peak
        and its uncertainty; see `_measure_alignments`.
    min_alignment : `float`
        Smallest alignment with a line that a cluster may have, within its
        uncertainty, to be part of a trail.

    Returns
    -------
    clusters : `list` [`list` [`int`]]
        The merged clusters.
    trails : `list` [`bool`]
        Whether each returned cluster was merged as a trailed source.
    """
    clusters = [list(cluster) for cluster in clusters]
    # Make a cluster of each positive peak that may be removed from a cluster
    # with negative peaks to join a trail. Record the cluster it came from.
    origins = {}
    for index, cluster in enumerate(list(clusters)):
        lobes = positions[[peak for peak in cluster if negative[peak]]]
        if len(lobes) == 0:
            continue
        free = [peak for peak in cluster
                if not negative[peak] and np.min(np.hypot(*(lobes - positions[peak]).T)) > linking_radius]
        clusters[index] = [peak for peak in cluster if peak not in free]
        for peak in free:
            origins[len(clusters)] = index
            clusters.append([peak])
    positive = [not np.any(negative[cluster]) for cluster in clusters]
    absorbed = [False]*len(clusters)
    trails = [False]*len(clusters)
    compact = [np.max(np.hypot(*(positions[cluster][:, np.newaxis] - positions[cluster]).T)) < compact_span
               for cluster in clusters]
    points = [positions[cluster].mean(axis=0, keepdims=True) if small else positions[cluster]
              for cluster, small in zip(clusters, compact)]

    def aligned(index, direction):
        """Whether a cluster is elongated along a line, within the uncertainty
        of its measured peaks; never true if none were measured.
        """
        measured = alignments[clusters[index]]
        measured = measured[np.isfinite(measured[:, 0])]
        if len(measured) == 0:
            return False
        plus, cross = measured[:, :2].mean(axis=0)
        error = np.sqrt(np.sum(measured[:, 2]**2))/len(measured)
        alignment = plus*(direction[0]**2 - direction[1]**2) + cross*2*direction[0]*direction[1]
        return alignment + error >= min_alignment

    def join(members):
        """Merge the clusters of a trail into its first."""
        seed = members[0]
        for index in members[1:]:
            clusters[seed] = clusters[seed] + clusters[index]
            points[seed] = np.concatenate((points[seed], points[index]))
            absorbed[index] = True
        trails[seed] = True

    candidates = [index for index in range(len(clusters)) if positive[index]]
    # The cluster that each of the points searched for lines belongs to.
    owners = np.repeat(candidates, [len(points[index]) for index in candidates])
    if len(owners) >= min_points:
        xy = np.concatenate([points[index] for index in candidates])
        for line in find_lines(xy):
            for run in _split_at_gaps(line, xy, connected):
                if len(run) < min_points:
                    continue
                direction = fit_line(*xy[run].T).direction
                # Aligned clusters with all of their points on this piece of
                # the line. Lines may share points, and a trail grown from an
                # earlier line may already hold some of this one.
                members = [index for index in np.unique(owners[run])
                           if np.sum(owners[run] == index) == len(points[index])
                           and not absorbed[index] and not trails[index] and aligned(index, direction)]
                if sum(len(points[index]) for index in members) >= min_points:
                    members = _grow_trail(members, points, absorbed, positive, tolerance, connected, aligned)
                    if len(members) > 1:
                        join(members)

    # A short trail may have only two clusters. Any two points are on a line,
    # so this relies on both clusters being aligned with it. Start from the
    # closest pairs, which are the least likely to skip over a cluster.
    def separation(pair):
        """Smallest distance between the points of two clusters."""
        return np.min(np.hypot(*(points[pair[0]][:, np.newaxis] - points[pair[1]]).T))

    for first, second in sorted(itertools.combinations(candidates, 2), key=separation):
        if any(absorbed[index] or trails[index] for index in (first, second)):
            continue
        xy = np.concatenate((points[first], points[second]))
        line = fit_line(*xy.T)
        if (np.max(line.distance(*xy.T)) <= tolerance
                and aligned(first, line.direction) and aligned(second, line.direction)
                and _is_continuous(line, points[first], points[second], connected)):
            join(_grow_trail([first, second], points, absorbed, positive, tolerance, connected, aligned))

    # Peaks that joined no trail go back to the clusters they came from.
    for index, origin in origins.items():
        if not absorbed[index] and not trails[index]:
            clusters[origin] = clusters[origin] + clusters[index]
            absorbed[index] = True

    keep = [index for index in range(len(clusters)) if not absorbed[index]]
    return [clusters[index] for index in keep], [trails[index] for index in keep]


def _merge_clusters(clusters, contamination, n_peaks, max_contamination, negative, trail):
    """Merge clusters whose mutual PSF-flux contamination exceeds the limit.

    Two clusters are merged when, at one cluster's peak, the summed
    contamination from the other cluster exceeds a ``max_contamination``
    fraction of that peak's own PSF flux.  Merging repeats until every
    surviving cluster's peaks are contaminated by less than the limit.  A
    trailed source and a cluster that holds a negative peak are never merged
    with each other, so that a trail crossing a dipole is preserved.

    Parameters
    ----------
    clusters : `list` [`list` [`int`]]
        Initial clusters, each a list of peak indices.
    contamination : `numpy.ndarray`
        ``(n_peaks, n_peaks)`` array where ``contamination[p, j]`` is the
        fractional PSF-flux contamination peak ``p`` imposes on peak ``j``.
    n_peaks : `int`
        Number of peaks.
    max_contamination : `float`
        Maximum fractional contamination a peak may receive from another
        cluster before the two clusters are merged.
    negative : `numpy.ndarray` [`bool`]
        Whether each peak is negative.
    trail : `numpy.ndarray` [`bool`]
        Whether each peak belongs to a trailed source.

    Returns
    -------
    clusters : `list` [`list` [`int`]]
        The merged clusters.
    """
    clusters = [list(cluster) for cluster in clusters]
    while True:
        owner = [0]*n_peaks
        for index, cluster in enumerate(clusters):
            for peak in cluster:
                owner[peak] = index
        is_trail = np.array([np.any(trail[cluster]) for cluster in clusters])
        has_negative = np.array([np.any(negative[cluster]) for cluster in clusters])
        merged = False
        for j in range(n_peaks):
            # Total contamination of peak j from each cluster; a peak is not
            # contaminated by its own cluster.
            received = np.array([contamination[cluster, j].sum() for cluster in clusters])
            received[owner[j]] = 0.0
            if is_trail[owner[j]]:
                received[has_negative] = 0.0
            if has_negative[owner[j]]:
                received[is_trail] = 0.0
            worst = int(np.argmax(received))
            if received[worst] > max_contamination:
                low, high = sorted((owner[j], worst))
                clusters[low] = clusters[low] + clusters[high]
                del clusters[high]
                merged = True
                break
        if not merged:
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


def _deblend_footprint(footprint, clusters, sigma, max_contamination=0.05, trails=None):
    """Extract every cluster of peaks from a footprint into new footprints.

    Nearby clusters are first merged when the PSF-flux contamination one would
    impose on the other exceeds ``max_contamination``; each remaining cluster
    is then extracted into its own footprint.  Peak amplitudes are the
    detection significance (``peak['significance']``), used as a proxy for
    relative flux.  A peak whose significance is not positive and finite is
    given the smallest usable significance in the footprint.  A cluster that
    absorbs a trailed source becomes a trailed source, and can never hold a
    negative peak.

    Parameters
    ----------
    footprint : `lsst.afw.detection.Footprint`
        The multi-peak footprint to deblend.
    clusters : `list` [`list` [`int`]]
        Clusters of peaks within the footprint, as rows into
        ``footprint.getPeaks()``.
    sigma : `float`
        Width (in pixels) of the 2D Gaussian used to weight each peak's
        influence on the footprint pixels.
    max_contamination : `float`, optional
        Maximum fractional PSF-flux contamination a source may receive from a
        neighboring cluster before the two are merged.
    trails : `list` [`bool`], optional
        Whether each of ``clusters`` is a trailed source; none are if `None`.

    Returns
    -------
    result : `_DeblendedFootprint` or `None`
        The parent footprint (kept on the original record) and the new
        footprints, or `None` if the footprint did not split into more than
        one cluster and holds no trailed source.  A footprint whose clusters
        all merged into one trailed source is returned unchanged as the
        parent, with no children.
    """
    if trails is None:
        trails = [False]*len(clusters)
    trail_peaks = {peak for cluster, trail in zip(clusters, trails) if trail for peak in cluster}
    peaks = footprint.getPeaks()
    n_peaks = len(peaks)
    peak_schema = peaks.getSchema()

    positions = np.array([(peak.getIx(), peak.getIy()) for peak in peaks], dtype=int)
    amplitudes = np.array([peak["significance"] for peak in peaks], dtype=float)
    negative = np.array([peak[_NEGATIVE_PEAK_FLAG] for peak in peaks], dtype=bool)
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

    clusters = _merge_clusters(clusters, contamination, n_peaks, max_contamination, negative,
                               np.isin(np.arange(n_peaks), list(trail_peaks)))
    trails = [any(peak in trail_peaks for peak in cluster) for cluster in clusters]

    # Extract every cluster into its own source; skip footprints that did not
    # split into more than one cluster.
    if len(clusters) < 2:
        if trails[0]:
            return _DeblendedFootprint(parent=footprint, children=[], trails=[True])
        return None

    # Assign every footprint pixel to the cluster of highest influence.
    # Influences are compared as logarithms, which stay finite at any
    # distance from the peaks, and only at the pixels of the footprint.
    bbox = footprint.getBBox()
    min_x, min_y = bbox.getMinX(), bbox.getMinY()
    footprint_mask = _spans_to_bool(footprint.getSpans(), bbox)
    rows_y, rows_x = np.nonzero(footprint_mask)
    log_amplitudes = np.log(amplitudes)

    def log_influence(index, x, y):
        """Logarithm of a cluster's influence at the pixels ``(x, y)``."""
        cluster = clusters[index]
        value = np.full(len(x), -np.inf)
        for peak in cluster:
            r_sq = (x - positions[peak, 0])**2 + (y - positions[peak, 1])**2
            np.logaddexp(value, log_amplitudes[peak] - r_sq*inv_two_sigma_sq, out=value)
        if trails[index]:
            # Spread a trail's influence along the segment between its end
            # peaks, so that a neighbor beside a gap between its crests does
            # not cut its footprint in two.
            rows = [peak for peak in cluster if peak in trail_peaks]
            line = fit_line(positions[rows, 0], positions[rows, 1])
            along = (positions[rows] - line.center) @ line.direction
            dx = x - line.center[0]
            dy = y - line.center[1]
            t = np.clip(dx*line.direction[0] + dy*line.direction[1], along.min(), along.max())
            d_sq = (dx - t*line.direction[0])**2 + (dy - t*line.direction[1])**2
            np.maximum(value, np.log(np.median(amplitudes[rows])) - d_sq*inv_two_sigma_sq, out=value)
        return value

    def assign(x, y, exclude=None):
        """Most influential cluster at each pixel, skipping ``exclude``."""
        candidates = [index for index in range(len(clusters)) if index != exclude]
        best = np.full(len(x), -np.inf)
        owner = np.full(len(x), candidates[0])
        for index in candidates:
            value = log_influence(index, x, y)
            better = value > best
            owner[better] = index
            best[better] = value[better]
        return owner

    labels = np.full(footprint_mask.shape, -1)
    labels[rows_y, rows_x] = assign(rows_x + min_x, rows_y + min_y)
    # Guarantee each cluster owns its own peak
    for index, cluster in enumerate(clusters):
        for peak in cluster:
            labels[positions[peak, 1] - min_y, positions[peak, 0] - min_x] = index
    # Give any piece of a trail holding none of its peaks to the next most
    # influential cluster.
    for index, cluster in enumerate(clusters):
        if not trails[index]:
            continue
        pieces, _ = ndimage.label(footprint_mask & (labels == index))
        held = [pieces[positions[peak, 1] - min_y, positions[peak, 0] - min_x] for peak in cluster]
        stray = (pieces > 0) & ~np.isin(pieces, held)
        if np.any(stray):
            stray_y, stray_x = np.nonzero(stray)
            labels[stray_y, stray_x] = assign(stray_x + min_x, stray_y + min_y, exclude=index)

    # One footprint per cluster, carrying that cluster's peaks.
    region = footprint.getRegion()
    footprints = []
    for index, cluster in enumerate(clusters):
        fp = _footprint_from_bool(footprint_mask & (labels == index), bbox, peak_schema, region)
        # Keep the peaks in the order they have in the original footprint.
        for peak in sorted(cluster):
            fp.getPeaks().append(peaks[peak])
        footprints.append(fp)

    # The first cluster stays on the original record; the rest are new records.
    return _DeblendedFootprint(parent=footprints[0], children=footprints[1:], trails=trails)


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
    compactClusterSpan = pexConfig.Field(
        dtype=float,
        default=1.5,
        doc="Clusters whose peaks span less than this distance (in PSF FWHM) "
            "will be treated as one point at their mean position."
    )
    minAlignment = pexConfig.Field(
        dtype=float,
        default=0.35,
        doc="Smallest alignment that a cluster of peaks may have with a line, "
            "within its uncertainty, to be kept together with other clusters "
            "as one trailed source. The alignment measures how elongated the "
            "difference image is along the line at the position of each peak: "
            "it is 1 on a long trail, 0 for a point source, and negative "
            "between the lobes of a dipole."
    )
    alignmentWindow = pexConfig.RangeField(
        dtype=float,
        default=1.5,
        min=0.0,
        inclusiveMin=False,
        doc="Width (sigma) of the Gaussian window that the alignment of each "
            "peak is measured in, in units of the PSF sigma. A wider window is "
            "less sensitive to noise, but includes more flux from neighbors."
    )
    minAlignmentCoverage = pexConfig.RangeField(
        dtype=float,
        default=0.6,
        min=0.0,
        max=1.0,
        inclusiveMax=True,
        doc="Smallest fraction of the alignment window that must be on the "
            "image and not masked NO_DATA. Peaks with less are never part of "
            "a trail with other clusters."
    )
    findTrails = pexConfig.ConfigurableField(
        target=FindGlintTrailsTask,
        doc="Subtask to find lines of positive peaks within a footprint, "
            "which are kept together as one trailed source. Peak "
            "positions are passed in units of the PSF FWHM, so its ``radius`` "
            "and ``threshold`` are in FWHM rather than pixels; ``threshold`` "
            "also limits how far any peak of a trail may lie from its line."
    )

    def setDefaults(self):
        super().setDefaults()
        self.findTrails.bad_flags = []
        # Larger than any footprint the size limits allow.
        self.findTrails.radius = 1000.0
        self.findTrails.min_points = 3
        # Determined empirically from injected trails, in units of the PSF
        # FWHM.
        self.findTrails.threshold = 0.35


class DeblendDifferenceFootprintsTask(pipeBase.Task):
    """Deblend merged difference-image footprints by clustering their peaks.

    Each footprint whose peaks split into more than one spatial cluster is
    replaced by one footprint per cluster: the first cluster stays on the
    original record and the rest become new diaSources.  Footprint pixels are
    assigned to the cluster of highest Gaussian-weighted influence.  Footprints
    that are too large or have too many peaks are left un-deblended.

    Clusters of positive peaks that lie along one line, and are elongated along
    it, are merged first, so that a trailed source is not split into several
    diaSources: the trailed source measurement handles them as long as their
    peaks share one footprint.  A trailed source that crosses a dipole is kept
    apart from it, and its footprint may then be in more than one piece.
    """

    ConfigClass = DeblendDifferenceFootprintsConfig
    _DefaultName = "deblendDifferenceFootprints"

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.makeSubtask("findTrails")
        self._lineSchema = lsst.afw.table.SourceTable.makeMinimalSchema()
        self._lineCentroidKey = lsst.afw.table.Point2DKey.addFields(
            self._lineSchema, "centroid", "Peak position, as pixel coordinates divided by the PSF FWHM", "")
        self._lineSchema.getAliasMap().set("slot_Centroid", "centroid")

    def run(self, diaSources, difference):
        """Deblend the multi-cluster footprints of a diaSource catalog.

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
            deblended, and for those left as detected because all their peaks
            belong to one trailed source.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            Results as a struct with attributes:

            ``diaSources``
                The updated catalog (`lsst.afw.table.SourceCatalog`).
        """
        sigma = difference.psf.computeShape(difference.psf.getAveragePosition()).getDeterminantRadius()
        fwhm = sigma*gaussian_sigma_to_fwhm
        linkingRadius = self.config.clusterRadius*fwhm
        isDeblendedKey = diaSources.schema.find("is_deblended").key
        isNegativeKey = diaSources.schema.find("is_negative").key
        difference.mask.addMaskPlane("NOT_DEBLENDED")
        notDeblendedBitmask = difference.mask.getPlaneBitMask("NOT_DEBLENDED")

        nFootprints = 0
        nChildren = 0
        nSkipped = 0
        nTrails = 0
        # Snapshot the records up front so appending children below does not
        # disturb this iteration.
        for source in list(diaSources):
            footprint = source.getFootprint()
            if footprint is None or len(footprint.getPeaks()) < 2:
                continue
            peaks = footprint.getPeaks()
            negative = np.array([peak[_NEGATIVE_PEAK_FLAG] for peak in peaks], dtype=bool)
            clusters = _cluster_peak_indices(peaks, linkingRadius)
            # A trail can still be extracted from a single cluster with
            # negative peaks.
            if len(clusters) < 2 and not np.any(negative):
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
            positions = np.array([(peak.getIx(), peak.getIy()) for peak in peaks], dtype=float)/fwhm
            bbox = footprint.getBBox()
            connected = functools.partial(_segment_on_mask, _spans_to_bool(footprint.getSpans(), bbox),
                                          np.array([bbox.getMinX(), bbox.getMinY()]), fwhm)
            alignments = _measure_alignments(difference, peaks, sigma, self.config.alignmentWindow*sigma,
                                             self.config.minAlignmentCoverage)
            clusters, trails = _merge_trail_clusters(clusters, positions, negative, self._findLines,
                                                     connected, self.findTrails.config.min_points,
                                                     self.findTrails.config.threshold,
                                                     self.config.compactClusterSpan,
                                                     self.config.clusterRadius,
                                                     alignments, self.config.minAlignment)
            result = _deblend_footprint(footprint, clusters, sigma, self.config.maxContamination, trails)
            if result is None:
                continue
            nTrails += sum(result.trails)
            if result.children:
                self._extractRecords(diaSources, source, result, isDeblendedKey, isNegativeKey)
                nFootprints += 1
                nChildren += len(result.children)
            else:
                # All of the peaks belong to one trailed source, left as
                # detected for the trailed source measurement.
                footprint.getSpans().setMask(difference.mask, notDeblendedBitmask)

        self.metadata["nDeblendedFootprints"] = nFootprints
        self.metadata["nDeblendedDiaSources"] = nChildren
        self.metadata["nSkipped"] = nSkipped
        self.metadata["nTrailedDiaSources"] = nTrails
        self.log.info("Deblended %d footprints into %d additional diaSources "
                      "(%d skipped, %d trailed sources kept together)",
                      nFootprints, nChildren, nSkipped, nTrails)
        return pipeBase.Struct(diaSources=diaSources)

    def _findLines(self, positions):
        """Find lines of points with the ``findTrails`` subtask.

        Parameters
        ----------
        positions : `numpy.ndarray`
            ``(n, 2)`` array of the points' positions, as pixel coordinates
            divided by the PSF FWHM.

        Returns
        -------
        lines : `list` [`list` [`int`]]
            Rows of ``positions`` on each line found.  A row may appear on
            more than one line.
        """
        catalog = lsst.afw.table.SourceCatalog(self._lineSchema)
        for x, y in positions:
            catalog.addNew().set(self._lineCentroidKey, lsst.geom.Point2D(x, y))
        rows = {record.getId(): row for row, record in enumerate(catalog)}
        trails = self.findTrails.run(catalog).trails
        return [[rows[sourceId] for sourceId in trail["id"]] for trail in trails]

    def _extractRecords(self, diaSources, source, result, isDeblendedKey, isNegativeKey):
        """Write one deblended footprint per cluster back to the catalog.

        The first cluster stays on ``source``; the rest become new records
        appended to ``diaSources``.  Every resulting record is flagged
        ``is_deblended``, and ``is_negative`` is set when all of that
        footprint's peaks are negative.  The ``merge_footprint_positive`` and
        ``merge_footprint_negative`` flags are set from the polarities of the
        peaks in each footprint.
        """
        records = [source] + [diaSources.addNew() for _ in result.children]
        negativePeakKey = result.parent.getPeaks().getSchema().find(_NEGATIVE_PEAK_FLAG).key
        for record, newFootprint in zip(records, [result.parent] + result.children):
            record.setFootprint(newFootprint)
            record.set(isDeblendedKey, True)
            peaks = newFootprint.getPeaks()
            record.set(isNegativeKey, all(peak.get(negativePeakKey) for peak in peaks))
            for polarity in ("positive", "negative"):
                record[f"merge_footprint_{polarity}"] = any(peak[f"merge_peak_{polarity}"] for peak in peaks)
