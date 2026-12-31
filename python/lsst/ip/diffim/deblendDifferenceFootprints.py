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

"""Deblend merged difference-image footprints by extracting trails, and then
clustering the remaining peaks.
"""

__all__ = ["DeblendDifferenceFootprintsConfig", "DeblendDifferenceFootprintsTask"]

import dataclasses

from astropy.stats import gaussian_sigma_to_fwhm
import numpy as np
from scipy.optimize import least_squares
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.special import erf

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
                & (cutout.variance.array > 0) & ((cutout.mask.array & bad) == 0))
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


def _is_aligned(alignments, angles, min_alignment):
    """Test whether peaks are elongated along lines, within the uncertainty.

    Parameters
    ----------
    alignments : `numpy.ndarray`
        ``(n, 3)`` array of the elongation of each peak; see
        `_measure_alignments`.
    angles : `float` or `numpy.ndarray`
        Angles of the lines from the x axis, in radians. If it's an array, it
        needs to have the same length ``n``.
    min_alignment : `float`
        Smallest alignment with a line of a peak that is elongated along it.

    Returns
    -------
    is_aligned : `numpy.ndarray` [`bool`]
        Whether each peak is elongated along each line. `False` for peaks that
        cannot be measured.
    """
    plus, cross, error = alignments.T
    return plus*np.cos(2*angles) + cross*np.sin(2*angles) + error >= min_alignment


def _find_lines(positions, alignments, tolerance, min_alignment):
    """Find the lines that pass through peaks elongated along them.

    A line is proposed through each pair of peaks. The peaks within
    ``tolerance`` of a line that are elongated along it are on the line, and a
    line is kept if both of the peaks that define it are.  Peaks that cannot be
    measured are on no line.

    Parameters
    ----------
    positions : `numpy.ndarray`
        ``(n, 2)`` array of the ``(x, y)`` positions of the peaks.
    alignments : `numpy.ndarray`
        ``(n, 3)`` array of the elongation of each peak; see
        `_measure_alignments`.
    tolerance : `float`
        Largest distance of a peak from a line it is on, in the units of
        ``positions``.
    min_alignment : `float`
        Smallest alignment with a line, within its uncertainty, of a peak that
        is on it.

    Returns
    -------
    pairs : `numpy.ndarray`
        ``(m, 2)`` array of the rows of the peaks that define each line.
    angles : `numpy.ndarray`
        Angle of each line from the x axis, in radians.
    on_line : `numpy.ndarray` [`bool`]
        ``(m, n)`` array of whether each peak is on each line.
    """
    pairs = np.stack(np.triu_indices(len(positions), 1), axis=-1)
    dx, dy = (positions[pairs[:, 1]] - positions[pairs[:, 0]]).T
    angles = np.arctan2(dy, dx)
    keep = (_is_aligned(alignments[pairs[:, 0]], angles, min_alignment)
            & _is_aligned(alignments[pairs[:, 1]], angles, min_alignment))
    pairs, angles = pairs[keep], angles[keep]
    dx, dy = np.moveaxis(positions - positions[pairs[:, 0], np.newaxis], -1, 0)
    distance = np.abs(dx*np.sin(angles)[:, np.newaxis] - dy*np.cos(angles)[:, np.newaxis])
    aligned = _is_aligned(alignments, angles[:, np.newaxis], min_alignment)
    return pairs, angles, (distance <= tolerance) & aligned


@dataclasses.dataclass
class _Trail:
    """Uniform line convolved with a Gaussian PSF.

    Parameters
    ----------
    center : `numpy.ndarray`
        ``(x, y)`` position of the center.
    angle : `float`
        Angle from the x axis, in radians.
    length : `float`
        Length of the line, in pixels.
    brightness : `float`
        Image value along the middle of a long trail.
    peaks : `numpy.ndarray`, optional
        Rows of the peaks of the footprint that belong to the trail.
    """

    center: np.ndarray
    angle: float
    length: float
    brightness: float
    peaks: np.ndarray = None

    def offsets(self, x, y):
        """Offsets of positions from the center along the line, and from the
        line.

        Parameters
        ----------
        x, y : `numpy.ndarray`
            Positions.

        Returns
        -------
        along, across : `numpy.ndarray`
            Offsets, in pixels.
        """
        dx, dy = x - self.center[0], y - self.center[1]
        cos, sin = np.cos(self.angle), np.sin(self.angle)
        return dx*cos + dy*sin, dy*cos - dx*sin

    def distance(self, x, y):
        """Distances of positions from the closest point of the trail.

        Parameters
        ----------
        x, y : `numpy.ndarray`
            Positions.

        Returns
        -------
        distance : `numpy.ndarray`
            Distances, in pixels.
        """
        along, across = self.offsets(x, y)
        return np.hypot(np.maximum(np.abs(along) - self.length/2, 0), across)

    def extend(self, positions):
        """Lengthen the trail to reach positions past its ends.

        Parameters
        ----------
        positions : `numpy.ndarray`
            ``(n, 2)`` array of the ``(x, y)`` positions to reach.
        """
        along = self.offsets(*positions.T)[0]
        start, end = min(np.min(along), -self.length/2), max(np.max(along), self.length/2)
        self.center = self.center + (start + end)/2*np.array([np.cos(self.angle), np.sin(self.angle)])
        self.length = end - start

    def model(self, x, y, sigma):
        """Image of the trail at some positions, and its derivatives.

        Parameters
        ----------
        x, y : `numpy.ndarray`
            Positions.
        sigma : `float`
            Width of the PSF, in pixels.

        Returns
        -------
        image : `numpy.ndarray`
            Values of the image.
        derivatives : `numpy.ndarray`
            ``(n, 5)`` array of the derivatives by the center x and y, angle,
            length, and brightness.
        """
        along, across = self.offsets(x, y)
        width = np.sqrt(2)*sigma
        ends = [(along + self.length/2)/width, (along - self.length/2)/width]
        profile = np.exp(-(across/width)**2)/2
        slopes = [2/np.sqrt(np.pi)/width*self.brightness*profile*np.exp(-end**2) for end in ends]
        profile *= erf(ends[0]) - erf(ends[1])
        image = self.brightness*profile
        by_along, by_across = slopes[0] - slopes[1], -2*across/width**2*image
        cos, sin = np.cos(self.angle), np.sin(self.angle)
        by_x, by_y = sin*by_across - cos*by_along, -cos*by_across - sin*by_along
        by_angle = across*by_along - along*by_across
        by_length = (slopes[0] + slopes[1])/2
        return image, np.stack([by_x, by_y, by_angle, by_length, profile], axis=-1)


def _fit_trail(x, y, image, variance, trail, sigma):
    """Fit a trail to pixels, with little weight for those of other sources.

    Parameters
    ----------
    x, y, image, variance : `numpy.ndarray`
        Positions, values and variances of the pixels.
    trail : `_Trail`
        First guess. Only pixels within 2 PSF FWHM of it are fitted.
    sigma : `float`
        Width of the PSF, in pixels.

    Returns
    -------
    trail : `_Trail`
        The fitted trail.
    """
    reach = 2*gaussian_sigma_to_fwhm*sigma
    near = trail.distance(x, y) < reach
    x, y, image, weight = x[near], y[near], image[near], 1/np.sqrt(variance[near])

    def residuals(parameters):
        return (_Trail(parameters[:2], *parameters[2:]).model(x, y, sigma)[0] - image)*weight

    def jacobian(parameters):
        return _Trail(parameters[:2], *parameters[2:]).model(x, y, sigma)[1]*weight[:, np.newaxis]

    # The pixels do not constrain the length beyond their own extent.
    upper = [np.inf, np.inf, np.inf, trail.length + 2*reach, np.inf]
    fit = least_squares(residuals, [*trail.center, trail.angle, trail.length, trail.brightness], jac=jacobian,
                        bounds=([-np.inf, -np.inf, -np.inf, 0, 0], upper), loss="soft_l1", f_scale=2,
                        x_scale=[1, 1, 2/trail.length, 1, trail.brightness], max_nfev=20)
    return _Trail(fit.x[:2], *fit.x[2:])


def _is_trail(x, y, image, variance, trail, positions, sigma, psf_error):
    """Test whether a trail describes the image better than point sources.

    Parameters
    ----------
    x, y, image, variance : `numpy.ndarray`
        Positions, values and variances of the pixels.
    trail : `_Trail`
        The fitted trail.
    positions : `numpy.ndarray`
        ``(n, 2)`` array of the positions of the peaks on the trail.
    sigma : `float`
        Width of the PSF, in pixels.
    psf_error : `float`
        Error of the PSF model, as a fraction of the brightness of a source.

    Returns
    -------
    is_trail : `bool`
        Whether the trail is the better model.
    """
    near = trail.distance(x, y) < gaussian_sigma_to_fwhm*sigma
    x, y, image, variance = x[near], y[near], image[near], variance[near]
    line = trail.model(x, y, sigma)[0]
    dx, dy = np.subtract.outer(x, positions[:, 0])/sigma, np.subtract.outer(y, positions[:, 1])/sigma
    point = np.exp(-(dx**2 + dy**2)/2)
    # The terms with the slopes of the PSF allow for errors of the positions.
    design = np.concatenate([point, dx*point, dy*point], axis=1)
    normal = design.T @ (design/variance[:, np.newaxis])
    # Keep the solution finite for peaks on masked pixels.
    normal[np.diag_indices_from(normal)] += 1e-6*np.max(np.diag(normal))
    points = design @ np.linalg.solve(normal, design.T @ (image/variance))
    variance = variance + (psf_error*np.maximum(line, points))**2
    # Limit the weight of pixels that neither model explains, and allow for
    # the number of parameters of each.
    costs = [np.sum(np.minimum((image - model)**2/variance, 9)) + parameters*np.log(len(x))
             for model, parameters in ((line, 5), (points, design.shape[1]))]
    return costs[0] < costs[1]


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


def _deblend_footprint(footprint, trails, sigma, linking_radius, max_contamination=0.05):
    """Extract trails and clusters of the other peaks into new footprints.

    The peaks that are not on trails are clustered, and nearby clusters are
    merged when the PSF-flux contamination one would impose on the other
    exceeds ``max_contamination``.  Each trail and each cluster is then
    extracted into its own footprint.  Peak amplitudes are the detection
    significance (``peak['significance']``), used as a proxy for relative
    flux.  A peak whose significance is not positive and finite is given the
    smallest usable significance in the footprint.

    Parameters
    ----------
    footprint : `lsst.afw.detection.Footprint`
        The multi-peak footprint to deblend.
    trails : `list` [`_Trail`]
        Trails, and residuals that look like them, in the footprint.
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
        The footprints of the trails, followed by those of the clusters.  This
        is only the original footprint if it holds a single source.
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

    on_trail = np.zeros(len(peaks), dtype=bool)
    for trail in trails:
        on_trail[trail.peaks] = True
    clusters = _merge_clusters(_cluster_peak_indices(positions, np.flatnonzero(~on_trail), linking_radius),
                               contamination, max_contamination)
    members = [trail.peaks for trail in trails] + clusters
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
        if index < len(trails):
            # A trail has the same influence all along its line, so that a
            # neighbor does not take the pixels between two of its peaks.
            return np.log(np.median(amplitudes[rows])) - trails[index].distance(x, y)**2*inv_two_sigma_sq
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
    trailTolerance = pexConfig.RangeField(
        dtype=float,
        default=0.35,
        min=0.0,
        inclusiveMin=False,
        doc="Largest distance of a peak from a line through two other peaks, "
            "in PSF FWHM, to count as on that line when searching for trails."
    )
    minAlignment = pexConfig.Field(
        dtype=float,
        default=0.35,
        doc="Smallest alignment that a peak may have with a line, within its "
            "uncertainty, to count as on that line when searching for trails. "
            "The alignment measures how elongated the difference image is "
            "along the line at the position of the peak: it is 1 on a long "
            "trail, 0 for a point source, and negative between the lobes of a "
            "dipole."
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
            "image and not masked NO_DATA. Peaks with less are not used when "
            "searching for trails."
    )
    psfError = pexConfig.RangeField(
        dtype=float,
        default=0.1,
        min=0.0,
        doc="Error of the PSF model, as a fraction of the brightness of a "
            "source. Smaller differences between the image and the models "
            "count less when testing whether a trail describes the image "
            "better than point sources."
    )
    maxTemplateRatio = pexConfig.RangeField(
        dtype=float,
        default=0.5,
        min=0.0,
        doc="Largest median flux of the template along a trail, as a fraction "
            "of that of the difference image. A line of peaks on brighter "
            "template flux is the residual of a badly subtracted source."
    )
    residualRadius = pexConfig.RangeField(
        dtype=float,
        default=2.5,
        min=0.0,
        doc="Peaks within this distance of a line that is the residual of a "
            "badly subtracted source, in PSF FWHM, are kept in the same "
            "diaSource, whether they are positive or negative."
    )


class DeblendDifferenceFootprintsTask(pipeBase.Task):
    """Deblend merged difference-image footprints by extracting trails, and
    then clustering the remaining peaks.

    Trails are found first, so that a trailed source is one diaSource however
    many peaks it has.  They are proposed by positive peaks that lie on one
    line and are elongated along it, and fitted to the image.  The peaks that
    are not on trails are then grouped into spatial clusters.

    A badly subtracted galaxy can also leave a line of positive peaks, often
    with negative ones beside it.  It differs from a trail in that the template
    is bright there.  Such a residual is kept as one diaSource, with both its
    positive and negative peaks.

    A footprint with more than one trail or cluster is replaced by one
    footprint for each: the first stays on the original record and the rest
    become new diaSources.  Footprint pixels are assigned to the trail or
    cluster of highest Gaussian-weighted influence.  The footprint of a trail
    that is crossed by another source may be in more than one piece.
    Footprints that are too large or have too many peaks are left un-deblended.
    """

    ConfigClass = DeblendDifferenceFootprintsConfig
    _DefaultName = "deblendDifferenceFootprints"

    def run(self, diaSources, difference, matchedTemplate):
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
            deblended, and for those left as detected because all their peaks
            belong to one trailed source or residual.
        matchedTemplate : `lsst.afw.image.ExposureF`
            Warped and PSF-matched template that was subtracted.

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
        nTrails = 0
        nResiduals = 0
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
            trails, residuals = self._findTrails(footprint, difference, matchedTemplate, sigma)
            nTrails += len(trails)
            nResiduals += len(residuals)
            footprints = _deblend_footprint(footprint, trails + residuals, sigma, linkingRadius,
                                            self.config.maxContamination)
            if len(footprints) > 1:
                self._extractRecords(diaSources, source, footprints, isDeblendedKey, isNegativeKey)
                nFootprints += 1
                nChildren += len(footprints) - 1
            elif trails or residuals:
                # All of the peaks belong to one source, left as detected.
                footprint.getSpans().setMask(difference.mask, notDeblendedBitmask)

        self.metadata["nDeblendedFootprints"] = nFootprints
        self.metadata["nDeblendedDiaSources"] = nChildren
        self.metadata["nSkipped"] = nSkipped
        self.metadata["nTrailedDiaSources"] = nTrails
        self.metadata["nResidualDiaSources"] = nResiduals
        self.log.info("Deblended %d footprints into %d additional diaSources "
                      "(%d skipped, %d trails, %d residuals of bad subtractions)",
                      nFootprints, nChildren, nSkipped, nTrails, nResiduals)
        return pipeBase.Struct(diaSources=diaSources)

    def _findTrails(self, footprint, difference, matchedTemplate, sigma):
        """Find the trails, and the residuals that look like them, in a
        footprint.

        The positions and alignments of the positive peaks propose lines.  The
        line with the most peaks is fitted to the pixels of the footprint, and
        is a trail if it describes them better than point sources do.  The
        peaks that the trail explains are then set aside, along with any that
        are elongated along the same line, and the search continues with the
        others.  A trail on bright template flux is a residual, and all of the
        peaks near it are set aside with it.

        Parameters
        ----------
        footprint : `lsst.afw.detection.Footprint`
            Footprint to search.
        difference : `lsst.afw.image.ExposureF`
            Difference image the footprint was detected on.
        matchedTemplate : `lsst.afw.image.ExposureF`
            Template that was subtracted.
        sigma : `float`
            Width of the PSF, in pixels.

        Returns
        -------
        trails : `list` [`_Trail`]
            The trails, each with the rows of its peaks.
        residuals : `list` [`_Trail`]
            The residuals of badly subtracted sources, each with the rows of
            its peaks.
        """
        fwhm = sigma*gaussian_sigma_to_fwhm
        peaks = footprint.getPeaks()
        positions = np.array([(peak.getIx(), peak.getIy()) for peak in peaks], dtype=float)
        values = np.array([peak.getPeakValue() for peak in peaks])
        free = np.array([not peak[_NEGATIVE_PEAK_FLAG] for peak in peaks]) & (values > 0)
        alignments = _measure_alignments(difference, peaks, sigma, self.config.alignmentWindow*sigma,
                                         self.config.minAlignmentCoverage)
        alignments[~free] = np.nan
        pairs, angles, on_line = _find_lines(positions, alignments, self.config.trailTolerance*fwhm,
                                             self.config.minAlignment)
        if len(pairs) == 0:
            return [], []
        y, x = footprint.getSpans().indices()
        x0, y0 = difference.getXY0()
        image, mask, variance = (plane.array[y - y0, x - x0] for plane in
                                 (difference.image, difference.mask, difference.variance))
        good = (np.isfinite(image) & np.isfinite(variance) & (variance > 0)
                & ((mask & difference.mask.getPlaneBitMask("NO_DATA")) == 0))
        pixels = x[good], y[good], image[good].astype(float), variance[good].astype(float)
        x0, y0 = matchedTemplate.getXY0()
        template = matchedTemplate.image.array[y[good] - y0, x[good] - x0]

        trails, residuals = [], []
        # Peaks of either sign that are not on a trail or residual yet.
        unassigned = np.ones(len(peaks), dtype=bool)
        usable = np.ones(len(pairs), dtype=bool)
        while np.any(usable):
            best = np.argmax(np.where(usable, np.sum(on_line & free, axis=1), 0))
            onLine = np.flatnonzero(on_line[best] & free)
            direction = np.array([np.cos(angles[best]), np.sin(angles[best])])
            along = positions[onLine] @ direction
            first, last = positions[onLine[[np.argmin(along), np.argmax(along)]]]
            # Detection smooths the image with a Gaussian of the PSF size, so
            # the peak values of a trail are lower than its brightness.
            trail = _fit_trail(*pixels, _Trail((first + last)/2, angles[best], np.ptp(along),
                                               np.sqrt(2)*np.median(values[onLine])), sigma)
            # A trail explains the peaks where it is at least half of the
            # smoothed image. The brightness of a trail is halved at its ends,
            # so extend it to include the peaks there.
            smoothed = _Trail(trail.center, trail.angle, trail.length + fwhm, trail.brightness/np.sqrt(2))
            explained = free & (smoothed.model(*positions.T, np.sqrt(2)*sigma)[0] > 0.5*values)
            # The brightness of a real trail can vary, so peaks can also be
            # much brighter than the fit, or past its ends. Unlike point
            # sources on the same line, they are elongated along it.
            across = trail.offsets(*positions.T)[1]
            explained |= (free & (np.abs(across) <= self.config.trailTolerance*fwhm)
                          & _is_aligned(alignments, trail.angle, self.config.minAlignment))
            trail.peaks = np.flatnonzero(explained)
            if (len(trail.peaks) > 1
                    and _is_trail(*pixels, trail, positions[trail.peaks], sigma, self.config.psfError)):
                core = trail.distance(*pixels[:2]) < fwhm/2
                if np.median(template[core]) > self.config.maxTemplateRatio*np.median(pixels[2][core]):
                    near = trail.distance(*positions.T) < self.config.residualRadius*fwhm
                    trail.peaks = np.flatnonzero(unassigned & near)
                    residuals.append(trail)
                else:
                    trail.extend(positions[trail.peaks])
                    trails.append(trail)
                unassigned[trail.peaks] = False
                free[trail.peaks] = False
                usable &= np.all(free[pairs], axis=1)
            # Other pairs of the same peaks would propose this line again.
            usable &= ~np.all(np.isin(pairs, onLine), axis=1)
        return trails, residuals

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
