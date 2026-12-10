#!/usr/bin/env python3

"""
SURFING_Scan_Rows_All.py  (replacement version, 2026-10)

Fit the standing wave (SW) of every scan-row spectrum in a two-dimensional
FITS file of scan rows (a ..._scmds00N.fit file) and write the fitted SW
model to ..._Fourier_fit00N.fit, which the second ORAC-DR pass uses inside
the emission gap.

This file replaces the fitting script of the same name in the GitHub
version of the SURFING pipeline (snapshot SURFING-pipeline20260921).
In the comments, "the original" means that GitHub version, and "the
Fourier-fit version" the earlier script SURFING_Scan_Rows_All_iter.py.dev
that produced the current archive (Table 2).  Arguments, input and
output are those of the original (same output name, array shape and
data type, header with the FS_WIDTH card), so Fourier_reduction needs
no change.  In addition the header gets SW* cards (fitter version,
observations used, gap), and a per-row table <obs>_swfit<nnn>.csv is
written beside the output.

The method is new.  Each change is marked "CHANGE" with a short reason and
its location in the report

    "Standing-wave correction of SURFING scan-row spectra: a tested
     replacement fitter, the errors that remain, and what to change in the
     pipeline" (sw_report_v4.pdf).

The changes are listed in Table 20.  Outline of the method:

- Velocity axis from the WCS; a file without a spectral axis is not fitted.
- Emission gap: the --exclude gap, merged with masked segments of the data
  that lie close to it.  For 12CO and 13CO, the other observations of the
  raster in the input directory are averaged, and a gap edge is widened
  where their mean shows emission beyond it.
- BOX smoothing width from the processing history, else measured.
- For each scan row: noise level from the high-frequency power spectrum; SW
  power spectrum tested against the correlated noise, which gives the prior,
  the band and the window; Bayesian ridge regression of a constant, a slope
  and sinusoids in windows on both sides of the gap; model evaluated at all
  channels.  Rows with a broad non-SW trend are logged and fitted as usual.
- Output initialized to zero, finite values only.
- Optional check figure of one row.

Dependencies: numpy, scipy, astropy, matplotlib.  scipy is new: the original
needs only numpy, astropy and matplotlib.

Report locations cited in the comments:
  Sec. 3.2    What the SW is like, and the proposed fitter
  Sec. 3.3    Band and window
  Sec. 4      Problem 2: line wings fitted as SW
  Sec. 5      Problem 3: broad baselines from before the SW step
  Sec. 10     Implementation: spikes, other software errors, and the replacement script
  App. B      Data details and settings of the proposed fitter
  App. E      Software versions and latent errors
  Table 2     Software versions and products
  Table 19    Software errors that changed the archive or need action
  Table 20    Changes made by the replacement script
  Fig. 2      Predictions of the original fit and the proposed fitter
  Fig. 4      Failures of the gap prediction against window length
  Fig. 6      Fits with the pipeline mask and with the widened fit mask
  Eq. (3)     in: What the SW is like, and the proposed fitter

Usage (as called by Fourier_reduction):
  python SURFING_Scan_Rows_All.py --input ./a..._scmds001.fit --outdir ./ \
      --min_cycles 5 --max_cycles 20 --exclude=-150.1:-4.0,10.0:157.2 \
      --shift 0.0 --plot_check --check_row 17
"""

from __future__ import annotations
import argparse
from dataclasses import dataclass, field
import glob
import hashlib
import math
from pathlib import Path
import re
import time

import numpy as np
import matplotlib

# CHANGE: non-interactive backend, so that the check plot needs no display
# when the pipeline runs in batch (Sec. 10).
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.io import fits
from numpy.polynomial import legendre
from scipy import linalg
from scipy.ndimage import correlate1d, maximum_filter1d

C_MS = 299_792_458.0  # m/s
VERSION = "claude-sw-1.10-final"

# Method settings.  These are the values evaluated in the report; changing
# them changes the method.

# BOX smoothing and noise level (Sec. 3.2, App. B)
SMOOTH_WIDTH_DEFAULT = 7       # BOX width if neither recorded nor measurable (recipe STANDING_WAVE_SMOOTH)
BOX_MAX_LAG = 150              # largest lag (channels) searched when measuring the BOX width
BOX_MIN_PAIRS_PER_LAG = 10     # a row enters the measurement with >= 10 x BOX_MAX_LAG free channel pairs
BOX_WARN_CHANNELS = 2          # warn if recorded and measured width differ by more than this ...
BOX_WARN_FRACTION = 0.3        # ... or by more than this fraction of the recorded width
NOISE_SW_CYCLES = 20.0         # SW frequency scale for the noise band: 20 cycles over the spectrum
NOISE_MIN_BINS = 16            # periodogram values needed in the first noise bands
NOISE_FEWEST_BINS = 8          # ... and at least this many in the last bands
NOISE_MIN_SEGMENT_CHANNELS = 3 # shortest free run (channels) used for the periodogram
NOISE_MIN_RESPONSE = 1.0e-3    # smallest BOX amplitude response that is divided out

# Noise bands, tried in turn until one has enough values: (lowest frequency, SW guard in SW
# scales, highest frequency, all NOISE_MIN_BINS needed?); frequencies in units of 1/(BOX width).
NOISE_BANDS = ((0.35, 10, 0.65, True), (0.35, 10, 0.70, True),
               (0.30, 8, 0.70, True), (0.30, 8, 0.70, False),
               # wide BOX: the guard of 8-10 SW scales exceeds the BOX passband
               (0.30, 2, 0.70, False))
NOISE_RATIO_TOLERANCE = 1.43   # accepted ratio of frequency- to time-domain noise (App. B)

# SW power spectrum (Sec. 3.2, App. B)
FALSE_DETECTION_PROBABILITY = 0.01  # false SW detection probability per search
SEGMENT_WIDTHS_KMS = (30.0, 60.0)   # sliding segments searched for non-stationary SW
MIN_RUN_KMS = 10.0             # free runs shorter than this are not searched
SEGMENT_MIN_CYCLES = 1.5       # a segment searches periods up to its width / 1.5
SPECTRUM_OVERSAMPLING = 3.0    # frequency step 1 / (3 x span of the free channels)
F_HI_MARGIN = 1.25             # detection band top: 1.25 x highest detected SW frequency
PRIOR_FLOOR = 0.1              # prior amplitude^2 at least 0.1 x its noise expectation
PRIOR_MAX_FILTER_BINS = 7      # prior amplitude: maximum over 7 neighbouring frequency bins
MIN_NOISE_CHECK_BINS = 10      # fewest frequency bins above the band for the noise re-check

# Bayesian ridge fit (Sec. 3.2, Sec. 3.3, App. B)
WINDOW_PERIODS = 2.0           # training window per side, in dominant SW periods
WINDOW_MIN_KMS = 10.0          # dominant period clipped to 10-60 km/s for the window; the lower
WINDOW_MAX_KMS = 60.0          # ... limit lies below every in-band period
DEFAULT_PERIOD_KMS = 15.0      # dominant period assumed if no SW is detected (window 30 km/s)
UNUSABLE_ROW_WINDOW_KMS = 15.0 # window of the constant model for rows without noise or SW spectrum
MIN_TRAINING_CHANNELS = 30     # fewest training channels for a ridge fit
MIN_FREE_CHANNELS = 100        # fewest free channels for a noise or trend estimate of a row
FIT_GRID_OVERSAMPLING = 2.0    # two grid frequencies per resolution element of the windows
GAMMA_GRID = np.logspace(-2, 1.5, 15)  # prior scale gamma: 15 values from 0.01 to 31.6
OFFSET_PRIOR_FACTOR = 10       # prior s.d. of the constant: 10 (|mean| + s.d.) of the training data
SLOPE_PRIOR_FACTOR = 5         # prior s.d. of the slope: 5 s.d. of the training data
PRIOR_VARIANCE_DIVISOR = 4.0   # coefficient prior variance gamma A_p^2 / 4 (Eq. (3))

# Broad-trend log (Sec. 5)
TREND_DEGREE = 3               # Legendre degree of the trend fit
TREND_LOG_THRESHOLD_K = 0.05   # rows with trend RMS above this (kelvin) are logged

# Emission gap and fit-mask widening (Sec. 4, Sec. 10)
MERGE_DISTANCE_KMS = 2.0       # masked segments closer than this to the gap join it
MASKED_ROW_FRACTION = 0.5      # a channel is a masked segment if > 50% of the rows are NaN there
MAX_GAP_FRACTION = 0.5         # an --exclude gap wider than half the spectrum is refused
LEAK_THRESHOLD_SIGMA = 3.0     # widening: detection threshold in noise units ...
LEAK_DETECT_KMS = 1.0          # ... tested within this distance of the gap edge ...
LEAK_SMOOTH_KMS = 0.5          # ... on the observation mean smoothed to this ...
LEAK_CAP_KMS = 8.0             # ... and walked outward at most this far
LEAK_NOISE_FAR_KMS = 20.0      # measured noise of the mean: this far from every mask ...
LEAK_NOISE_EDGE_KMS = 50.0     # ... and this far from the spectrum ends ...
LEAK_MIN_FAR_CHANNELS = 50     # ... using more than this many channels
MAD_TO_SIGMA = 1.4826          # median absolute deviation to Gaussian standard deviation
INTERP_FREE_FRACTION = 0.999   # an interpolated channel is free if its neighbours are free
LEAK_MIN_FILES = 3             # widening needs >= 3 files of the raster ...

# ... of 13CO ("02") or 12CO ("03") only: in C18O the widening harms more
# fits than it helps (Sec. 4).
LEAK_SUBSYSTEMS = ("02", "03")

# Raster keywords and their rounding (digits), so that float noise in the headers does not
# split a raster.
RASTER_KEY_DIGITS = {"MAP_PA": 2, "SCAN_PA": 2, "MAP_WDTH": 1, "MAP_HGHT": 1, "BASEC1": 4,
                     "BASEC2": 4, "SCAN_DY": 2}

OUTPUT_LIMIT = 999             # |model| limit of the original, for the FITS -> NDF step
TABLE_SIGNIFICANT_DIGITS = 6   # floats in the per-row table

# Numerical guards (they matter only for degenerate input)
CHOLESKY_NUGGETS = (0.0, 1e-6, 1e-4, 1e-2, 1e-1, 1.0)   # diagonal added if the correlation is singular
GRAM_DEGENERACY_TOLERANCE = 1e-12  # Gram determinant below this x cc ss: frequency unresolved, amplitude 0
EXPECTATION_FLOOR = 1e-30      # smallest noise expectation, so that power ratios stay finite
UNIFORM_GRID_TOLERANCE = 1e-9  # largest relative step deviation of a uniform velocity axis
GRID_EDGE_TOLERANCE = 1e-12    # relative rounding allowance at the top of the fit grid
VALUE_SCALE_FLOOR_K = 1e-12    # added to the training s.d., so that the prior s.d. is never zero

# Caches (they affect speed only, not results)
TRIG_CACHE_SIZE = 4            # cos/sin tables kept
GEOMETRY_CACHE_SIZE = 20000    # channel-set geometries kept
CACHE_KEY_DIGITS = 8           # rounding of the noise correlation in cache keys


# --------------------------- Velocity-axis helpers ---------------------------

def _unit_to_kms(values: np.ndarray, unit) -> np.ndarray | None:
    """Convert velocities in the given unit to km/s; None if the unit is unknown."""
    if unit is None:
        return None
    unit_text = str(unit).strip().lower()
    if unit_text in {"km/s", "km s-1", "km s^-1"}:
        return values
    if unit_text in {"m/s", "m s-1", "m s^-1"}:
        return values / 1000.0
    if unit_text in {"cm/s", "cm s-1", "cm s^-1"}:
        return values / 1e5
    return None


FREQ_UNIT_HZ = {"hz": 1.0, "khz": 1e3, "mhz": 1e6, "ghz": 1e9}


def has_spectral_axis(header) -> bool:
    """True if axis 2 gives a finite, monotonic velocity scale in known units."""
    # CHANGE (Table 19 error 3): the original fell back to channel
    # numbers and applied the km/s windows to them; such files are not fitted.
    try:
        vel_kms = build_velocity_axis(header, 2)
    except ValueError:
        return False
    return bool(np.all(np.isfinite(vel_kms)) and vel_kms[1] != vel_kms[0])


def build_velocity_axis(header, n_spec: int) -> np.ndarray:
    """Return velocity [km/s] of axis 2 from WCS; ValueError if there is none.

    Supported: linear FREQ, the velocity types VRAD/VOPT/VELO, and (as the
    original accepted it) no type with a velocity unit.  Non-linear
    algorithms (e.g. FREQ-LOG, FREQ-TAB, VELO-F2V) are rejected."""
    crval2 = header.get("CRVAL2")
    crpix2 = header.get("CRPIX2")
    cdelt2 = header.get("CDELT2")
    cd22 = header.get("CD2_2")
    pc22 = header.get("PC2_2")

    # CHANGE (App. E #12): the original read "CTYPE" instead of "CTYPE2".
    ctype2 = str(header.get("CTYPE2", "")).upper()
    cunit2 = header.get("CUNIT2")
    rest_freq = header.get("RESTFRQ", header.get("RESTFREQ"))

    if None in (crval2, crpix2) or (cd22 is None and cdelt2 is None):
        raise ValueError("no spectral WCS on axis 2")
    pixel = np.arange(1, n_spec + 1, dtype=float)
    if cd22 is not None:
        increment = cd22
    elif pc22 is not None and cdelt2 is not None:
        increment = pc22 * cdelt2
    else:
        increment = cdelt2
    world = crval2 + (pixel - crpix2) * increment

    if ctype2 == "FREQ":

        # FITS default unit of a frequency axis is Hz; RESTFRQ is in Hz.
        unit_scale = FREQ_UNIT_HZ.get(str(cunit2 or "Hz").strip().lower())
        if (unit_scale is None or rest_freq is None
                or not (np.isfinite(float(rest_freq)) and float(rest_freq) > 0)):
            raise ValueError(f"frequency axis with unit {cunit2!r} and rest frequency {rest_freq!r}")
        return C_MS * (1.0 - world * unit_scale / float(rest_freq)) / 1000.0

    velocity_type = (ctype2[:4] in ("VRAD", "VOPT", "VELO") and ctype2[4:] in ("", "-LSR", "-HEL", "-BAR")
                     or ctype2 in ("VRAD-LSR", "VOPT-LSR", "VELO-LSR"))
    if ctype2 and not velocity_type:
        raise ValueError(f"axis 2 type {ctype2!r} is not a supported velocity or frequency axis")
    if cunit2 is None and ctype2:
        cunit2 = "m/s"                  # FITS default unit of a velocity axis
    vel_kms = _unit_to_kms(world, cunit2)
    if vel_kms is None:
        raise ValueError(f"axis 2 ({ctype2!r}, unit {cunit2!r}) is not a velocity or frequency axis")
    return vel_kms


def channel_spacing_kms(vel_kms):
    """Channel spacing (km/s): median absolute step of the velocity axis."""
    return float(np.abs(np.median(np.diff(vel_kms))))


def in_interval(vel_kms, start_kms, end_kms):
    """True for the channels with start_kms <= velocity <= end_kms."""
    return (vel_kms >= start_kms) & (vel_kms <= end_kms)


def edge_crop_mask(vel_kms, edge_drop):
    """True except edge_drop km/s at each end of the spectrum."""
    keep = np.ones(vel_kms.size, bool)
    edge_drop_channels = int(edge_drop // channel_spacing_kms(vel_kms)) if edge_drop > 0 else 0
    if edge_drop_channels > 0:
        keep[:edge_drop_channels] = False
        keep[-edge_drop_channels:] = False
    return keep


def contiguous_runs(mask):
    """(start, stop) index pairs of the True runs of a boolean array."""
    true_index = np.flatnonzero(mask)
    if true_index.size == 0:
        return []
    run_breaks = np.flatnonzero(np.diff(true_index) > 1) + 1
    return [(int(run[0]), int(run[-1]) + 1) for run in np.split(true_index, run_breaks)]


# ------------------------------- Noise model ---------------------------------
# CHANGE (Sec. 3.2, App. B): the original had no noise model; the
# BOX-correlated noise now weights the fit and sets the detection thresholds.

def box_correlation(width):
    """Autocorrelation [0..width-1] of white noise after a width-channel boxcar,
    the analytic noise correlation of the BOX-smoothed row spectra."""
    return 1.0 - np.arange(width) / float(width)


def row_noise_variance(spec, free_mask, width=SMOOTH_WIDTH_DEFAULT, n_bins=NOISE_MIN_BINS,
                       min_response=NOISE_MIN_RESPONSE):
    """Per-channel noise variance of one BOX-smoothed row spectrum: median of
    the high-frequency periodogram of its free runs, divided by the BOX power
    response and scaled to the BOX output.  NaN if no band has enough values."""

    free_values = np.where(free_mask, spec, np.nan)
    kernel = np.full(width, 1.0 / width)
    edge_channels = width - 1

    # Drop width-1 channels at both ends of every free run (BOX edge effects).
    segments = []
    for run_start, run_stop in contiguous_runs(np.isfinite(free_values)):
        inner_start = min(run_stop, run_start + edge_channels)
        inner_stop = max(inner_start, run_stop - edge_channels)
        if inner_stop > inner_start:
            segments.append(free_values[inner_start:inner_stop])

    # SW frequency scale in units of 1/(BOX width); the band starts a guard
    # above it, so that SW power stays out of the estimate.
    sw_scale = width * NOISE_SW_CYCLES / max(1, free_values.size)
    limited_bins = min(n_bins, max(NOISE_FEWEST_BINS, int(math.ceil(n_bins / 2.0))))
    for band_floor, guard_factor, band_top, all_bins in NOISE_BANDS:
        band_bottom = max(band_floor, guard_factor * sw_scale)
        needed_bins = n_bins if all_bins else limited_bins
        ratios = []
        for segment in segments:
            if segment.size < NOISE_MIN_SEGMENT_CHANNELS:
                continue
            centred = segment - np.mean(segment)
            freq = np.fft.rfftfreq(segment.size)
            freq_box_units = width * freq
            in_band = (freq_box_units >= band_bottom) & (freq_box_units <= band_top) & (freq > 0)
            if not in_band.any():
                continue

            # Power response of the BOX at the band frequencies.
            response = np.abs(np.exp(-2j * np.pi * np.outer(freq[in_band], np.arange(width))) @ kernel) ** 2
            usable = response >= min_response ** 2

            # Periodogram divided by the response: the white-noise power before the BOX.
            power = np.abs(np.fft.rfft(centred)[in_band]) ** 2 / segment.size
            ratios.append(power[usable] / response[usable])

        ratios = np.concatenate(ratios) if ratios else np.empty(0)
        if ratios.size >= needed_bins:

            # Median / ln 2 is the mean of exponential values; times the
            # kernel power gives the variance after the BOX.
            return float(np.median(ratios) / math.log(2.0) * np.dot(kernel, kernel))
    return float("nan")


def history_box_width(header):
    """BOX width recorded in the processing history (KAPPA BLOCK BOX=[1,N])."""

    history_text = " ".join(str(line) for line in header.get("HISTORY", []))
    box_widths = re.findall(r"BOX=\[1,\s*(\d+)\]", history_text)
    return int(box_widths[-1]) if box_widths else None


def measure_box_width(rowspec, free_channels, max_lag=BOX_MAX_LAG):
    """BOX smoothing width of the row spectra, measured from the data: the
    autocorrelation of differenced BOX-smoothed noise has its minimum at a
    lag equal to the BOX width.  Used when the width is neither given by
    --smooth nor recorded, because Fourier_reduction does not pass it."""

    lag_sum = np.zeros(max_lag + 1)     # sum over rows of the normalized lag products
    lag_count = np.zeros(max_lag + 1)   # number of products per lag
    for j in range(rowspec.shape[1]):
        spec, free_mask = rowspec[:, j], free_channels[:, j]
        pair_free = free_mask[:-1] & free_mask[1:]
        if pair_free.sum() < BOX_MIN_PAIRS_PER_LAG * max_lag:
            continue

        # First differences of free channel pairs, mean removed.
        difference = np.full(spec.size, np.nan)
        difference[:-1][pair_free] = (spec[1:] - spec[:-1])[pair_free]
        difference -= np.nanmean(difference)
        variance = np.nanmean(difference * difference)

        # Autocorrelation of the differences at every lag.
        for lag in range(1, max_lag + 1):
            product = difference[:-lag] * difference[lag:]
            finite = np.isfinite(product)
            lag_sum[lag] += product[finite].sum() / variance
            lag_count[lag] += finite.sum()

    if not lag_count[1:].any():
        return SMOOTH_WIDTH_DEFAULT
    return int(np.argmin(lag_sum[1:] / np.maximum(lag_count[1:], 1)) + 1)


def banded_correlation(channel_index, noise_correlation, nugget=0.0):
    """Upper banded form of the noise correlation matrix over the given channels."""

    max_lag = len(noise_correlation) - 1
    n_channels = channel_index.size
    banded = np.zeros((max_lag + 1, n_channels))
    banded[max_lag] = 1.0 + nugget
    for offset in range(1, max_lag + 1):
        if offset >= n_channels:
            break
        lag = channel_index[offset:] - channel_index[:-offset]
        banded[max_lag - offset, offset:] = np.where(
            lag <= max_lag, noise_correlation[np.minimum(lag, max_lag)], 0.0)

    return banded


def banded_cholesky(channel_index, noise_correlation):
    """Banded Cholesky factor of the correlation matrix (O(n K^2), not O(n^3))
    and the log-determinant of the matrix."""

    for nugget in CHOLESKY_NUGGETS:
        try:
            factor = linalg.cholesky_banded(banded_correlation(channel_index, noise_correlation, nugget))
            return factor, 2.0 * np.sum(np.log(factor[-1]))
        except linalg.LinAlgError:
            continue
    raise linalg.LinAlgError("noise correlation is not positive definite")


# ------------------------- SW spectrum before the fit -------------------------
# CHANGE (Sec. 3.2, Sec. 3.3): the SW power spectrum of the free channels,
# tested against the noise, sets the band, the prior and the window.

# Caches of data-independent tables; they save time only, results do not
# depend on them.
_TRIG_CACHE: dict = {}
_GEOMETRY_CACHE: dict = {}


def _trig_table(vel_kms, frequencies):
    """cos/sin of every channel x frequency (one cached table serves all rows)."""

    cache_key = (vel_kms.size, float(vel_kms[0]), float(vel_kms[-1]), frequencies.size,
                 float(frequencies[0]), float(frequencies[-1]))
    trig_table = _TRIG_CACHE.get(cache_key)
    if trig_table is None:
        if len(_TRIG_CACHE) >= TRIG_CACHE_SIZE:
            _TRIG_CACHE.clear()

        phase = 2 * np.pi * np.outer(vel_kms - vel_kms.mean(), frequencies)
        trig_table = (np.cos(phase), np.sin(phase))
        _TRIG_CACHE[cache_key] = trig_table

    return trig_table


def _geometry(channel_index, cos_columns, sin_columns, noise_correlation, cache_key):
    """Data-independent part of the sinusoid fit (cached): the centred 2x2 Gram
    matrix per frequency and the exact noise expectation of the squared
    amplitude divided by the noise variance."""

    if cache_key is not None and cache_key in _GEOMETRY_CACHE:
        return _GEOMETRY_CACHE[cache_key]

    # cc, ss, cs: cos-cos, sin-sin and cos-sin products of the centred columns
    # summed over channels; gram_* directly (G = [[cc, cs], [cs, ss]]), noise_*
    # with the correlation between (N).
    cos_centred, sin_centred = cos_columns - cos_columns.mean(0), sin_columns - sin_columns.mean(0)
    gram_cc = (cos_centred * cos_centred).sum(0)
    gram_ss = (sin_centred * sin_centred).sum(0)
    gram_cs = (cos_centred * sin_centred).sum(0)
    gram_det = gram_cc * gram_ss - gram_cs ** 2
    gram_det = np.where(gram_det > GRAM_DEGENERACY_TOLERANCE * gram_cc * gram_ss, gram_det, np.inf)

    # Apply the correlation matrix to each column as one symmetric
    # one-dimensional correlation over the channel span (compiled,
    # instead of 2K array passes).
    max_lag = len(noise_correlation) - 1
    first_channel = int(channel_index.min())
    position = channel_index - first_channel
    n_span = int(channel_index.max()) - first_channel + 1
    correlation_weights = np.concatenate([noise_correlation[:0:-1], noise_correlation])

    def correlated(columns):
        """Columns multiplied by the noise correlation matrix of the channels."""

        padded = np.zeros((n_span, columns.shape[1]))
        padded[position] = columns

        return correlate1d(padded, correlation_weights, axis=0, mode="constant", cval=0.0)[position]

    correlated_cos = correlated(cos_centred)
    correlated_sin = correlated(sin_centred)
    noise_cc = (cos_centred * correlated_cos).sum(0)
    noise_ss = (sin_centred * correlated_sin).sum(0)
    noise_cs = (cos_centred * correlated_sin).sum(0)

    # Coefficient covariance G^-1 N G^-1 (inv_*: elements of G^-1); its trace
    # is the expectation of the squared amplitude.
    inv_cc, inv_ss, inv_cs = gram_ss / gram_det, gram_cc / gram_det, -gram_cs / gram_det
    var_cos = inv_cc * (inv_cc * noise_cc + inv_cs * noise_cs) + inv_cs * (inv_cc * noise_cs + inv_cs * noise_ss)
    var_sin = inv_cs * (inv_cs * noise_cc + inv_ss * noise_cs) + inv_ss * (inv_cs * noise_cs + inv_ss * noise_ss)
    geometry = (gram_cc, gram_ss, gram_cs, gram_det, np.maximum(var_cos + var_sin, EXPECTATION_FLOOR))
    if cache_key is not None:
        if len(_GEOMETRY_CACHE) > GEOMETRY_CACHE_SIZE:
            _GEOMETRY_CACHE.clear()
        _GEOMETRY_CACHE[cache_key] = geometry

    return geometry


def _is_uniform_grid(vel_kms):
    """True if the velocity axis has a constant channel spacing."""

    steps = np.diff(vel_kms)
    return bool(np.all(np.abs(steps - steps[0]) <= UNIFORM_GRID_TOLERANCE * abs(steps[0])))


def _amplitudes(vel_kms, group_spectra, channel_index, frequencies, first_freq, noise_correlation):
    """Sinusoid amplitudes of many rows sharing the given channels (one matrix
    product) at frequencies[first_freq:], and their noise expectation per
    unit noise variance."""

    cos_table, sin_table = _trig_table(vel_kms, frequencies)
    n_channels = channel_index.size
    cache_key_tail = (frequencies.size, float(frequencies[0]), float(frequencies[-1]), int(first_freq),
                      np.round(noise_correlation, CACHE_KEY_DIGITS).tobytes())
    if channel_index[-1] - channel_index[0] + 1 == n_channels and _is_uniform_grid(vel_kms):

        # A contiguous segment: a shift only rotates each (cos, sin) pair, so
        # every segment of the same length shares one cached geometry.
        cos_columns, sin_columns = cos_table[:n_channels, first_freq:], sin_table[:n_channels, first_freq:]
        values = group_spectra[channel_index[0]:channel_index[-1] + 1]
        cache_key = ("contiguous", n_channels) + cache_key_tail
        geometry_index = np.arange(n_channels)
    else:
        cos_columns, sin_columns = cos_table[channel_index, first_freq:], sin_table[channel_index, first_freq:]
        values = group_spectra[channel_index]
        channel_hash = hashlib.blake2b(np.ascontiguousarray(channel_index).tobytes(), digest_size=16).digest()
        cache_key = (channel_hash,) + cache_key_tail
        geometry_index = channel_index

    gram_cc, gram_ss, gram_cs, gram_det, expectation = _geometry(
        geometry_index, cos_columns, sin_columns, noise_correlation, cache_key)

    # Least-squares cos/sin coefficients of the centred data.
    centred = values - values.mean(axis=0)
    projection_cos, projection_sin = centred.T @ cos_columns, centred.T @ sin_columns
    coefficient_cos = (gram_ss * projection_cos - gram_cs * projection_sin) / gram_det
    coefficient_sin = (gram_cc * projection_sin - gram_cs * projection_cos) / gram_det
    return np.hypot(coefficient_cos, coefficient_sin), expectation


@dataclass
class RowSpectrum:
    """SW power spectrum of one row and the fit settings derived from it."""

    frequencies: np.ndarray        # cycles per km/s
    amplitude: np.ndarray          # sinusoid amplitude over all free channels
    noise_expectation: np.ndarray  # its noise expectation (squared amplitude)
    prior_amplitude: np.ndarray    # prior amplitude scale A_p per frequency
    f_lo: float                    # band of the fit (cycles per km/s)
    f_hi: float
    f_hi_search: float             # highest frequency searched
    dominant_period_kms: float     # period of the strongest detected SW in the band (NaN if none)

    def prior(self, freq):
        """Prior amplitude A_p interpolated to the given frequencies."""

        return np.interp(freq, self.frequencies, self.prior_amplitude)

    def noise_ratio_above_band(self):
        """Frequency-domain / time-domain noise variance above f_hi."""

        above_band = (self.frequencies > self.f_hi) & (self.frequencies <= self.f_hi_search)
        if above_band.sum() < MIN_NOISE_CHECK_BINS:
            return float("nan")
        power_ratio = self.amplitude[above_band] ** 2 / self.noise_expectation[above_band]
        return float(np.median(power_ratio) / math.log(2.0))


@dataclass
class GroupSpectra:
    """Noise-independent part of the SW spectra of rows sharing one free mask."""

    frequencies: np.ndarray
    f_lo: float
    f_hi_search: float
    span_kms: float                 # span of the whole spectrum
    threshold_whole: float          # detection threshold of the whole-row search
    amplitude_whole: np.ndarray     # (row, frequency) amplitudes over all free channels
    unit_expectation_whole: np.ndarray   # noise expectation per unit noise variance
    segment_spectra: list           # (first frequency, amplitudes, unit expectation, threshold)


def search_windows(free_runs, run_lengths_kms, channel_spacing):
    """(start, stop, width km/s) of every free run of at least MIN_RUN_KMS and
    of the sliding segments of SEGMENT_WIDTHS_KMS inside it, overlapping by half."""

    windows = []
    for (run_start, run_stop), run_kms in zip(free_runs, run_lengths_kms):
        if run_kms < MIN_RUN_KMS:
            continue
        windows.append((run_start, run_stop, run_kms))
        for segment_kms in SEGMENT_WIDTHS_KMS:
            segment_channels = int(round(segment_kms / channel_spacing))
            if run_stop - run_start <= segment_channels:
                continue
            starts = list(range(run_start, run_stop - segment_channels + 1, max(segment_channels // 2, 1)))
            if starts[-1] != run_stop - segment_channels:
                starts.append(run_stop - segment_channels)
            windows += [(start, start + segment_channels, segment_kms) for start in starts]
    return windows


def group_sw_spectra(vel_kms, group_spectra, free_mask, noise_correlation, max_lag):
    """Everything of the SW spectra of a group of rows that does not depend on
    the noise variance: amplitudes over all free channels and over sliding
    segments, their noise expectations and detection thresholds."""

    channel_spacing = channel_spacing_kms(vel_kms)
    free_index = np.flatnonzero(free_mask)
    free_runs = contiguous_runs(free_mask)
    run_lengths_kms = [(stop - start) * channel_spacing for start, stop in free_runs]
    longest_run_kms = max(run_lengths_kms)
    free_span_kms = float(np.ptp(vel_kms[free_index]))

    # Frequency grid: from one cycle over the longest free run (the band's
    # lower limit; --min_cycles is not used) up to the BOX and Nyquist limit.
    f_hi_search = min(1.0 / (2 * (max_lag + 1) * channel_spacing), 1.0 / (4 * channel_spacing))
    f_lo = 1.0 / longest_run_kms
    freq_step = 1.0 / (SPECTRUM_OVERSAMPLING * free_span_kms)
    frequencies = np.arange(f_lo, f_hi_search + 0.5 * freq_step, freq_step)

    # Whole-row search with a look-elsewhere corrected threshold.
    amplitude_whole, unit_expectation_whole = _amplitudes(
        vel_kms, group_spectra, free_index, frequencies, 0, noise_correlation)
    n_independent = max((f_hi_search - f_lo) * free_span_kms, 1.0)
    threshold_whole = math.log(n_independent / FALSE_DETECTION_PROBABILITY)

    # Amplitudes per window, at periods up to the window width / 1.5; the
    # threshold is corrected for the number of windows.
    windows = search_windows(free_runs, run_lengths_kms, channel_spacing)
    n_windows = max(len(windows), 1)
    segment_spectra = []
    for window_start, window_stop, window_kms in windows:
        eligible = np.flatnonzero((1.0 / frequencies) <= window_kms / SEGMENT_MIN_CYCLES)
        if eligible.size == 0:
            continue
        first_freq = int(eligible[0])
        amplitude, unit_expectation = _amplitudes(vel_kms, group_spectra, np.arange(window_start, window_stop),
                                                  frequencies, first_freq, noise_correlation)
        n_independent_window = max((f_hi_search - SEGMENT_MIN_CYCLES / window_kms) * window_kms, 1.0)
        segment_spectra.append((first_freq, amplitude, unit_expectation,
                                math.log(n_independent_window * n_windows / FALSE_DETECTION_PROBABILITY)))

    return GroupSpectra(frequencies, f_lo, f_hi_search, float(np.ptp(vel_kms)), threshold_whole,
                        amplitude_whole, unit_expectation_whole, segment_spectra)


def row_sw_spectrum(group, group_row, noise_variance, max_cycles, cap_band=False):
    """Detections, band, prior and dominant period of one row of a group.
    cap_band=True limits the band to the original one (k <= max_cycles)."""

    frequencies = group.frequencies
    amplitude = group.amplitude_whole[group_row]
    expectation = noise_variance * group.unit_expectation_whole

    # Envelope over the whole row and all segments: largest amplitude per
    # frequency (A_env) with its noise expectation (E_env), and the largest
    # power ratio relative to its threshold (excess > 1: detection).
    excess = (amplitude ** 2 / expectation) / group.threshold_whole
    amplitude_env, expectation_env = amplitude.copy(), expectation.copy()
    for first_freq, segment_amplitudes, segment_unit_expectation, threshold in group.segment_spectra:
        segment_amplitude = segment_amplitudes[group_row]
        segment_expectation = noise_variance * segment_unit_expectation
        larger = segment_amplitude > amplitude_env[first_freq:]
        amplitude_env[first_freq:] = np.where(larger, segment_amplitude, amplitude_env[first_freq:])
        expectation_env[first_freq:] = np.where(larger, segment_expectation, expectation_env[first_freq:])
        excess[first_freq:] = np.maximum(excess[first_freq:],
                                         (segment_amplitude ** 2 / segment_expectation) / threshold)

    # Detected peaks: local maxima of the excess above 1.
    peaks = []
    for i in np.flatnonzero(excess > 1.0):
        neighbour_lo, neighbour_hi = max(i - 1, 0), min(i + 2, frequencies.size)
        if excess[i] >= excess[neighbour_lo:neighbour_hi].max():
            peaks.append((float(frequencies[i]), float(amplitude_env[i])))

    # Band top: the band never drops below that of the original model
    # (k <= max_cycles); without the cap it extends to 1.25 x the highest
    # detection, which the noise re-check uses.
    original_band_top = max_cycles / group.span_kms
    f_hi_detect = (min(group.f_hi_search, F_HI_MARGIN * max(freq for freq, _ in peaks))
                   if peaks else original_band_top)
    f_hi = min(max(f_hi_detect, original_band_top), group.f_hi_search)
    if cap_band:

        # CHANGE (Sec. 3.3): SW with periods shorter than the original
        # band is detected but not modelled in the gap.
        f_hi = min(original_band_top, group.f_hi_search)

    # Prior amplitude A_p = sqrt(max(A_env^2 - E_env, 0.1 E_env)), maximum
    # over 7 neighbouring bins (App. B).
    prior_amplitude = maximum_filter1d(
        np.sqrt(np.maximum(amplitude_env ** 2 - expectation_env, PRIOR_FLOOR * expectation_env)),
        PRIOR_MAX_FILTER_BINS)

    # Dominant period: the in-band peak with the largest power above its noise expectation.
    in_band_peaks = [(freq, peak_amplitude) for freq, peak_amplitude in peaks if group.f_lo <= freq <= f_hi]
    dominant_period_kms = float("nan")
    if in_band_peaks:
        excess_power = [peak_amplitude ** 2 - np.interp(freq, frequencies, expectation_env)
                        for freq, peak_amplitude in in_band_peaks]
        dominant_period_kms = 1.0 / in_band_peaks[int(np.argmax(excess_power))][0]

    return RowSpectrum(frequencies, amplitude, expectation, prior_amplitude, group.f_lo, f_hi,
                       group.f_hi_search, dominant_period_kms)


def prepare_rows(vel_kms, rowspec, free_channels, noise_correlation, width, max_cycles):
    """Noise variance and SW spectrum of every row.  Rows with identical free
    masks share their spectrum computations.  Returns (noise variance,
    RowSpectrum) per row; the spectrum is None when a row is unusable."""

    prepared = [(float("nan"), None)] * rowspec.shape[1]
    rows_by_mask: dict = {}
    for j in range(rowspec.shape[1]):
        free_mask = free_channels[:, j]
        noise_variance = row_noise_variance(rowspec[:, j], free_mask, width)
        prepared[j] = (noise_variance, None)
        if np.isfinite(noise_variance) and noise_variance > 0 and free_mask.sum() >= MIN_FREE_CHANNELS:
            rows_by_mask.setdefault(free_mask.tobytes(), []).append(j)

    max_lag = len(noise_correlation) - 1
    for rows in rows_by_mask.values():
        free_mask = free_channels[:, rows[0]]
        group_spectra = np.where(free_mask[:, None], rowspec[:, rows], 0.0)
        group = group_sw_spectra(vel_kms, group_spectra, free_mask, noise_correlation, max_lag)
        for group_row, j in enumerate(rows):
            noise_variance = prepared[j][0]

            # Noise re-check: the noise above the detection band must agree
            # with the time-domain estimate, otherwise it is rescaled (App. B).
            ratio = row_sw_spectrum(group, group_row, noise_variance, max_cycles).noise_ratio_above_band()
            if np.isfinite(ratio) and not (1 / NOISE_RATIO_TOLERANCE <= ratio <= NOISE_RATIO_TOLERANCE):
                noise_variance *= ratio
            prepared[j] = (noise_variance, row_sw_spectrum(group, group_row, noise_variance, max_cycles,
                                                           cap_band=True))
    return prepared


# --------------------------- Bayesian ridge baseline --------------------------
# CHANGE (Sec. 3.2, Eq. (3), Fig. 2): a Bayesian ridge fit replaces the
# single best-RMS sinusoid, which could leave a large wave unconstrained inside the gap.

def sinusoid_columns(offset_kms, frequencies):
    """Design-matrix columns cos, sin (interleaved) of each frequency."""

    phase = 2 * np.pi * np.outer(offset_kms, np.atleast_1d(frequencies))
    columns = np.empty((offset_kms.size, 2 * phase.shape[1]))
    columns[:, 0::2] = np.cos(phase)
    columns[:, 1::2] = np.sin(phase)
    return columns


def training_mask(vel_kms, free_mask, gap, window_low_kms, window_high_kms):
    """Free channels within window_low_kms below and window_high_kms above the gap."""

    gap_start, gap_end = gap
    return free_mask & (((vel_kms >= gap_start - window_low_kms) & (vel_kms < gap_start))
                        | ((vel_kms > gap_end) & (vel_kms <= gap_end + window_high_kms)))


def constant_model(spec, train_mask):
    """Constant model at all channels: the mean of the training channels, 0 if there are none."""

    level = float(np.mean(spec[train_mask])) if train_mask.any() else 0.0
    return np.full(spec.size, level)


def window_width(sw_spectrum: RowSpectrum):
    """Training window per side (km/s): two dominant periods, the period
    clipped to 10-60 km/s, or two default periods if no SW is detected."""

    # CHANGE (Sec. 3.3, Fig. 4): the original 10-15 km/s window search never
    # ran (Table 19 error 6); two periods per side gave the fewest failures.
    if not np.isfinite(sw_spectrum.dominant_period_kms):
        return WINDOW_PERIODS * DEFAULT_PERIOD_KMS
    return WINDOW_PERIODS * float(np.clip(sw_spectrum.dominant_period_kms, WINDOW_MIN_KMS, WINDOW_MAX_KMS))


def model_frequency_grid(sw_spectrum: RowSpectrum, train_span):
    """Sinusoid frequencies of the ridge model: a grid over the band [f_lo, f_hi]
    with FIT_GRID_OVERSAMPLING points per resolution element of the windows."""

    if sw_spectrum.f_hi < sw_spectrum.f_lo:
        return np.empty(0)
    freq_step = 1.0 / (FIT_GRID_OVERSAMPLING * train_span)
    grid = np.arange(sw_spectrum.f_lo, sw_spectrum.f_hi + 0.5 * freq_step, freq_step)
    return grid[grid <= sw_spectrum.f_hi * (1 + GRID_EDGE_TOLERANCE)]


def whitened_products(train_index, train_design, train_values, noise_correlation):
    """X^T R^-1 X, X^T R^-1 y, y^T R^-1 y and log det R, for the design X, the
    training values y and the BOX noise correlation R of the training channels."""

    factor, log_det_correlation = banded_cholesky(train_index, noise_correlation)
    corr_inv_design = linalg.cho_solve_banded((factor, False), train_design)
    corr_inv_values = linalg.cho_solve_banded((factor, False), train_values)
    return (train_design.T @ corr_inv_design, train_design.T @ corr_inv_values,
            float(train_values @ corr_inv_values), log_det_correlation)


def gamma_search(train_index, train_design, train_values, noise_correlation, noise_variance, prior_amplitude):
    """Posterior solution and prior scale gamma of the largest marginal
    likelihood over GAMMA_GRID; None if no prior gives a valid fit.  The
    posterior mean of the coefficients is solution / noise_variance."""

    value_scale = float(np.std(train_values)) + VALUE_SCALE_FLOOR_K
    offset_slope_variance = [(OFFSET_PRIOR_FACTOR * (abs(train_values.mean()) + value_scale)) ** 2,
                             (SLOPE_PRIOR_FACTOR * value_scale) ** 2]
    sinusoid_prior_variance = np.repeat(prior_amplitude ** 2 / PRIOR_VARIANCE_DIVISOR, 2)
    design_gram, design_projection, values_norm, log_det_correlation = whitened_products(
        train_index, train_design, train_values, noise_correlation)
    n_train = train_index.size
    best = None
    for gamma in GAMMA_GRID:
        prior_variance = np.concatenate([offset_slope_variance, gamma * sinusoid_prior_variance])
        precision = design_gram / noise_variance + np.diag(1.0 / prior_variance)
        try:
            precision_factor = linalg.cho_factor(precision)
        except linalg.LinAlgError:
            continue
        solution = linalg.cho_solve(precision_factor, design_projection)
        log_evidence = -0.5 * (values_norm / noise_variance - design_projection @ solution / noise_variance ** 2
                               + n_train * math.log(noise_variance) + log_det_correlation
                               + np.sum(np.log(prior_variance))
                               + 2 * np.sum(np.log(np.diag(precision_factor[0]))))

        if best is None or log_evidence > best[0]:
            best = (log_evidence, solution, gamma)

    return None if best is None else best[1:]


def fit_baseline(vel_kms, spec, free_mask, gap, sw_spectrum: RowSpectrum, noise_correlation, noise_variance):
    """Bayesian ridge model of the SW over all channels (posterior mean), and
    the fit parameters written to the per-row table.

    A constant, a slope and sinusoids on a dense grid in [f_lo, f_hi] are
    fitted jointly to the training windows under a Gaussian prior (variance
    gamma A_p^2 / 4) with BOX-correlated noise; gamma is chosen by the
    marginal likelihood.  Too few training channels or no valid prior give a
    constant model."""

    window_kms = window_width(sw_spectrum)
    train_mask = training_mask(vel_kms, free_mask, gap, window_kms, window_kms)
    train_index = np.flatnonzero(train_mask)
    fit_parameters = {"window_kms": window_kms, "n_train": int(train_index.size), "prior_scale": float("nan")}
    if train_index.size < MIN_TRAINING_CHANNELS:
        return constant_model(spec, train_mask), dict(fit_parameters, status="constant: too few training channels")

    # Velocity offset from the gap centre; the slope is scaled to half the
    # span of the training channels.
    gap_centre = 0.5 * (gap[0] + gap[1])
    offset_kms = vel_kms - gap_centre
    train_offset, train_values = offset_kms[train_index], spec[train_index]
    train_span = float(np.ptp(train_offset))
    slope_scale = 0.5 * train_span
    grid = model_frequency_grid(sw_spectrum, train_span)

    def design_matrix(offsets):
        """Columns constant, scaled slope and the grid sinusoids at the given offsets."""

        return np.column_stack([np.ones(offsets.size), offsets / slope_scale, sinusoid_columns(offsets, grid)])

    best = gamma_search(train_index, design_matrix(train_offset), train_values, noise_correlation,
                        noise_variance, sw_spectrum.prior(grid))
    if best is None:
        return constant_model(spec, train_mask), dict(fit_parameters, status="constant: prior failure")

    solution, gamma = best
    return design_matrix(offset_kms) @ (solution / noise_variance), dict(fit_parameters, prior_scale=float(gamma),
                                                                          status="ridge")


def trend_rms(vel_kms, spec, free_mask):
    """RMS of the non-constant part of a degree-3 Legendre polynomial fitted
    to the free channels (broad non-SW baseline trend; logged only)."""

    # CHANGE (Sec. 5): the original did not detect broad trends.
    if free_mask.sum() < MIN_FREE_CHANNELS:
        return float("nan")
    scaled_vel = 2 * (vel_kms - vel_kms[free_mask].min()) / np.ptp(vel_kms[free_mask]) - 1
    coefficients = legendre.legfit(scaled_vel[free_mask], spec[free_mask], TREND_DEGREE)
    return float(np.std(legendre.legval(scaled_vel[free_mask], coefficients) - coefficients[0]))


# -------------------------- Validate exclusion zones -------------------------

def parse_windows(text_input: str) -> tuple[tuple[float, float], ...]:
    """Converts 'v1:v2,v3:v4,...' into ((v1, v2), (v3, v4),...) floats."""

    try:
        return tuple(tuple(float(value) for value in pair.split(":")) for pair in text_input.split(","))
    except ValueError:
        raise argparse.ArgumentTypeError(
            "Windows must be in the format 'start:end,start:end,..' using floating-point numbers.")


# ------------------------------ Emission mask ---------------------------------
# CHANGE (Sec. 4, Fig. 6): the original used only the --exclude gap, so
# emission beyond it was fitted as SW; the gap is widened from the mean of the raster.

@dataclass
class ScanRowFile:
    """One scan-row file: spectra (spec, row), velocity axis and its masks."""

    path: Path
    header: fits.Header
    spec_axis: int                  # axis of the spectra in the FITS array
    rowspec: np.ndarray             # (spec, row)
    vel_kms: np.ndarray
    gap: tuple                      # emission gap of this file (km/s)
    holes: list                     # masked segments (km/s) outside the gap
    free_channels: np.ndarray       # (spec, row) channels usable for the fit
    lbound: int                     # NDF row number of array row 0
    group_key: tuple                # identifies the raster
    row_noise: dict = field(default_factory=dict)   # row -> noise sigma (set for widening)


def subsystem_of(path):
    """Subsystem of a scan-row file, the third field of a<date>_<obs>_<subsystem>_scmds<nnn>.fit
    (01 C18O, 02 13CO, 03 12CO)."""

    return path.name.split("_")[2]


def smooth_valid(spec, n_channels):
    """Running mean over n_channels ignoring NaN (NaN where < n_channels/2 valid)."""

    finite = np.isfinite(spec)
    window_sum = np.convolve(np.where(finite, spec, 0.0), np.ones(n_channels), "same")
    window_count = np.convolve(finite.astype(float), np.ones(n_channels), "same")
    return np.where(finite & (window_count >= n_channels / 2), window_sum / np.maximum(window_count, 1), np.nan)


def emission_segments(vel_kms, rowspec, gap, edge_drop):
    """Gap merged with the masked segments of the data close to it, and the
    other masked segments (holes), in km/s."""

    # CHANGE (Sec. 10): segments within MERGE_DISTANCE_KMS of the --exclude gap
    # join it; others stay as holes in the training data.
    rows_with_data = np.isfinite(rowspec).sum(0) > MIN_FREE_CHANNELS
    segments = []
    if rows_with_data.any():
        mostly_masked = ((np.isnan(rowspec[:, rows_with_data]).mean(1) > MASKED_ROW_FRACTION)
                         & edge_crop_mask(vel_kms, edge_drop))
        segments = sorted((float(min(vel_kms[start], vel_kms[stop - 1])),
                           float(max(vel_kms[start], vel_kms[stop - 1])))
                          for start, stop in contiguous_runs(mostly_masked))
    gap_start, gap_end = gap

    # Merge until no segment lies within MERGE_DISTANCE_KMS of the gap.
    changed = True
    while changed:
        changed = False
        for segment_start, segment_end in list(segments):
            if segment_start <= gap_end + MERGE_DISTANCE_KMS and segment_end >= gap_start - MERGE_DISTANCE_KMS:
                gap_start, gap_end = min(gap_start, segment_start), max(gap_end, segment_end)
                segments.remove((segment_start, segment_end))
                changed = True

    return (gap_start, gap_end), segments


def scan_group_key(header):
    """Files that share a raster: same target, sub-scan and geometry (keywords rounded)."""

    geometry = tuple(None if header.get(keyword) is None else round(float(header.get(keyword)), digits)
                     for keyword, digits in RASTER_KEY_DIGITS.items())
    return (str(header.get("OBJECT", "")).strip(), header.get("NSUBSCAN")) + geometry


def load_scan_rows(path, exclude, edge_drop):
    """Spectra, velocity axis, gap, holes and free channels of one file."""

    with fits.open(path) as hdu_list:
        header = hdu_list[0].header.copy()
        data = np.asarray(hdu_list[0].data, dtype=float)
    if data.ndim != 2:
        raise ValueError(f"Expected a two-dimensional scan-row spectra; got shape {data.shape}")
    if not has_spectral_axis(header):
        raise ValueError(f"{path.name}: no spectral coordinate system; file not fitted")

    spec_axis, _ = detect_axes_order(data, header)
    rowspec = np.moveaxis(data, spec_axis, 0)
    vel_kms = build_velocity_axis(header, rowspec.shape[0]).astype(float)
    exclude_start = min(exclude[0][1], exclude[1][0])
    exclude_end = max(exclude[0][1], exclude[1][0])
    if exclude_end - exclude_start > MAX_GAP_FRACTION * float(np.ptp(vel_kms)):

        # CHANGE (Sec. 10): a gap covering most of the spectrum means a
        # malformed --exclude; the file is not fitted.
        raise ValueError(f"--exclude gives an emission gap {exclude_start}..{exclude_end} km/s, "
                         f"wider than half the spectrum")

    gap, holes = emission_segments(vel_kms, rowspec, (exclude_start, exclude_end), edge_drop)
    usable_channels = edge_crop_mask(vel_kms, edge_drop) & ~in_interval(vel_kms, *gap)
    free_channels = np.isfinite(rowspec) & usable_channels[:, None]
    return ScanRowFile(path=path, header=header, spec_axis=spec_axis, rowspec=rowspec, vel_kms=vel_kms,
                       gap=gap, holes=holes, free_channels=free_channels,
                       lbound=int(header.get("LBOUND1", 1)), group_key=scan_group_key(header))


def raster_members(target_file, exclude, edge_drop):
    """The target file and the other files of its raster in the same directory
    (same subsystem, scan geometry and sub-scan)."""

    # CHANGE (Sec. 10): the original fitted each file alone; the mask needs all
    # observations of the raster, which Fourier_reduction converts to FITS here beforehand.
    members = [target_file]
    pattern = f"a*_{subsystem_of(target_file.path)}_scmds0*.fit"
    for name in sorted(glob.glob(str(target_file.path.parent / pattern))):
        other_path = Path(name).resolve()
        if other_path == target_file.path:
            continue
        try:
            if scan_group_key(fits.getheader(other_path)) != target_file.group_key:
                continue
            members.append(load_scan_rows(other_path, exclude, edge_drop))
        except (OSError, ValueError):
            continue
    return members


def row_noise_sigma(scan_file, width):
    """Noise sigma per row (array index) of the rows with enough free channels."""

    row_noise = {}
    for j in range(scan_file.rowspec.shape[1]):
        free_mask = scan_file.free_channels[:, j]
        if free_mask.sum() > MIN_FREE_CHANNELS:
            noise_variance = row_noise_variance(scan_file.rowspec[:, j], free_mask, width)
            if np.isfinite(noise_variance) and noise_variance > 0:
                row_noise[j] = math.sqrt(noise_variance)
    return row_noise


@dataclass
class RowSums:
    """Running sums of one NDF row over the files of a raster."""

    value_sum: np.ndarray           # sum of the interpolated spectra per channel
    channel_count: np.ndarray       # number of files with a free channel there
    variance_sum: float = 0.0       # sum of the files' noise variances
    n_files: int = 0


def mean_of_observations(members, reference_vel_kms):
    """Mean row spectra of several files on a common velocity grid, matched by
    the NDF row number (lbound + j).  Used only to locate emission, which is
    fixed on the sky; the SW is never shared between observations.
    Returns {NDF row: (mean, sigma of the mean)} for rows seen in >= 2 files."""

    row_sums = {}
    for member in members:
        ascending_order = slice(None) if member.vel_kms[1] > member.vel_kms[0] else slice(None, None, -1)
        vel_sorted = member.vel_kms[ascending_order]
        for j, sigma in member.row_noise.items():
            spec_sorted = member.rowspec[ascending_order, j]
            free_sorted = member.free_channels[ascending_order, j]

            # Interpolate the free channels onto the common grid.
            spec_interp = np.interp(reference_vel_kms, vel_sorted[free_sorted], spec_sorted[free_sorted],
                                    left=np.nan, right=np.nan)
            free_interp = np.interp(reference_vel_kms, vel_sorted, free_sorted.astype(float),
                                    left=0.0, right=0.0) > INTERP_FREE_FRACTION
            sums = row_sums.setdefault(member.lbound + j, RowSums(np.zeros(reference_vel_kms.size),
                                                                  np.zeros(reference_vel_kms.size)))
            valid = free_interp & np.isfinite(spec_interp)
            sums.value_sum[valid] += spec_interp[valid]
            sums.channel_count[valid] += 1
            sums.variance_sum += sigma ** 2
            sums.n_files += 1

    means = {}
    for ndf_row, sums in row_sums.items():
        if sums.n_files >= 2:
            # Mean only where every file has a free channel.
            means[ndf_row] = (np.where(sums.channel_count == sums.n_files,
                                       sums.value_sum / np.maximum(sums.channel_count, 1), np.nan),
                              math.sqrt(sums.variance_sum) / sums.n_files)
    return means


def walk_edge(smoothed, in_segment, offset_kms, threshold):
    """Widening (km/s) beyond one segment edge, offset_kms being the distance
    beyond it: if the smoothed mean exceeds threshold within LEAK_DETECT_KMS,
    walk outward to the first negative value, another segment or LEAK_CAP_KMS."""

    # Channels beyond this edge, nearest first, up to the cap.
    walk_index = np.flatnonzero((offset_kms > 0) & (offset_kms <= LEAK_CAP_KMS))
    walk_index = walk_index[np.argsort(offset_kms[walk_index])]
    near_edge = walk_index[offset_kms[walk_index] <= LEAK_DETECT_KMS]
    near_finite = near_edge[np.isfinite(smoothed[near_edge])]
    widening = 0.0
    if not (near_finite.size and smoothed[near_finite].max() > threshold):
        return widening
    for channel in walk_index:
        if in_segment[channel] or (np.isfinite(smoothed[channel]) and smoothed[channel] < 0):
            break
        if np.isfinite(smoothed[channel]):
            widening = float(offset_kms[channel])

    return widening


def widen_segments(vel_kms, mean_spec, mean_sigma, segments, width):
    """Extension {"low": km/s, "high": km/s} of every masked segment for one
    mean spectrum (detect-then-walk rule, Sec. 4); the detection
    threshold is LEAK_THRESHOLD_SIGMA times the noise of the smoothed mean."""

    smooth_channels = max(1, int(round(LEAK_SMOOTH_KMS / channel_spacing_kms(vel_kms))))

    # Propagated noise of the smoothed mean (BOX-correlated over width channels).
    noise_level = mean_sigma * math.sqrt(min(width, smooth_channels) / smooth_channels)
    smoothed = smooth_valid(mean_spec, smooth_channels)

    # Measured scatter of the mean far from every mask, which includes SW
    # common to the observations; the larger of the two noise values is used.
    in_segment = np.zeros(vel_kms.size, bool)
    far_from_masks = edge_crop_mask(vel_kms, LEAK_NOISE_EDGE_KMS)
    for segment_start, segment_end in segments:
        in_segment |= in_interval(vel_kms, segment_start, segment_end)
        far_from_masks &= ~in_interval(vel_kms, segment_start - LEAK_NOISE_FAR_KMS,
                                       segment_end + LEAK_NOISE_FAR_KMS)
    far_values = smoothed[far_from_masks & np.isfinite(smoothed)]
    if far_values.size > LEAK_MIN_FAR_CHANNELS:
        noise_level = max(noise_level,
                          MAD_TO_SIGMA * float(np.median(np.abs(far_values - np.median(far_values)))))

    threshold = LEAK_THRESHOLD_SIGMA * noise_level
    return [{"low": walk_edge(smoothed, in_segment, segment_start - vel_kms, threshold),
             "high": walk_edge(smoothed, in_segment, vel_kms - segment_end, threshold)}
            for segment_start, segment_end in segments]


def emission_mask(target_file, exclude, edge_drop, width):
    """Gap of the raster, free channels and gap of every row of the target file
    after widening (Sec. 4).  Returns (members, gap, free channels,
    row gaps, number of widened rows).

    The fit gap is the union of the gaps of all files of the raster.  For
    12CO and 13CO rasters of at least LEAK_MIN_FILES files, the gap and the
    holes of each row are widened where the mean of the files shows emission
    at their edges."""

    vel_kms, n_row = target_file.vel_kms, target_file.rowspec.shape[1]
    members = raster_members(target_file, exclude, edge_drop)
    gap = (min(member.gap[0] for member in members), max(member.gap[1] for member in members))
    holes = sorted({hole for member in members for hole in member.holes})
    free_channels = target_file.free_channels & ~in_interval(vel_kms, *gap)[:, None]
    row_gaps = [gap] * n_row
    n_widened = 0

    # The file count includes parts of one observation stored as separate files.
    if len(members) < LEAK_MIN_FILES or subsystem_of(target_file.path) not in LEAK_SUBSYSTEMS:
        return members, gap, free_channels, row_gaps, n_widened
    for member in members:
        member.free_channels = member.free_channels & ~in_interval(member.vel_kms, *gap)[:, None]
        member.row_noise = row_noise_sigma(member, width)

    means = mean_of_observations(members, vel_kms)
    for j in range(n_row):
        row_mean = means.get(target_file.lbound + j)
        if row_mean is None:
            continue

        # Widen the gap and every hole of this row.
        extensions = widen_segments(vel_kms, row_mean[0], row_mean[1], [gap] + holes, width)
        row_gap = (gap[0] - extensions[0]["low"], gap[1] + extensions[0]["high"])
        free_channels[:, j] &= ~in_interval(vel_kms, *row_gap)
        for (hole_start, hole_end), hole_extension in zip(holes, extensions[1:]):
            free_channels[:, j] &= ~in_interval(vel_kms, hole_start - hole_extension["low"],
                                                hole_end + hole_extension["high"])
        row_gaps[j] = row_gap
        n_widened += any(extension["low"] or extension["high"] for extension in extensions)

    return members, gap, free_channels, row_gaps, n_widened


# ------------------------------- Axes utility --------------------------------

def detect_axes_order(data: np.ndarray, header) -> tuple[int, int]:
    """
    Return (spec_axis, row_axis) for a two-dimensional array using header NAXISn lengths.
    """

    shape = tuple(data.shape)
    naxis2 = header.get("NAXIS2")

    # Identify the spectral axis candidates matching NAXIS2.
    spec_candidates = [i for i, length in enumerate(shape) if (naxis2 is not None and length == naxis2)]
    spec_axis = spec_candidates[0] if spec_candidates else 0

    # The remaining axis is the row axis.
    remaining = [i for i in range(2) if i != spec_axis]
    return spec_axis, remaining[0]


# ----------------------------------- Main ------------------------------------

def parse_arguments():
    """Command-line arguments; those of the original, plus --smooth."""

    parser = argparse.ArgumentParser(description="Fit the standing wave of every scan-row spectrum.")
    parser.add_argument("--input", required=True, help="Path to input FITS file of scan rows")
    parser.add_argument("--outdir", default=str(Path.home() / "Desktop"),
                        help="Directory to save the Fourier_fit FITS file (default: ~/Desktop)")
    parser.add_argument("--min_cycles", type=int, default=5,
                        help="Accepted for compatibility; not used by the new fit")
    parser.add_argument("--max_cycles", type=int, default=20,
                        help="The frequency band never stops below max_cycles cycles across the spectrum")
    parser.add_argument("--edge_drop", type=float, default=50.0,
                        help="Velocity (km/s) interval to drop from each edge of the spectra")
    parser.add_argument("--shift", type=float, default=1.0, help="Vertical shift (K) if plotting a check figure")
    parser.add_argument("--plot_check", action="store_true",
                        help="If set, plot a check figure for row specified by --check_row")
    parser.add_argument("--check_row", type=int, default=20,
                        help="NDF row number (LBOUND1-based) for the optional check figure")
    parser.add_argument("--iterations", type=int, default=3,
                        help="Accepted for compatibility; the new fit is joint, not iterated")

    # CHANGE (App. E #13): the original default was reversed and
    # unused (the script crashed without --exclude).
    parser.add_argument("--exclude", type=parse_windows, default=((-150.0, -5.0), (20.0, 160.0)),
                        help="velocity (km/s) ranges either side of the emission formatted as v1:v2,v3:v4")
    parser.add_argument("--smooth", type=int, default=None,
                        help="recipe STANDING_WAVE_SMOOTH (BOX width in channels); "
                             "read from the history or measured if omitted")
    return parser.parse_args()


def resolve_box_width(target_file, smooth, edge_drop):
    """BOX width: --smooth, else the processing history, else measured."""

    # CHANGE (Sec. 10): the BOX width enters the noise model, and
    # Fourier_reduction does not pass it.
    width = smooth or history_box_width(target_file.header)
    crop_mask = edge_crop_mask(target_file.vel_kms, edge_drop)
    measured_width = measure_box_width(target_file.rowspec, np.isfinite(target_file.rowspec) & crop_mask[:, None])
    if width is None:
        width = measured_width
    elif abs(measured_width - width) > max(BOX_WARN_CHANNELS, BOX_WARN_FRACTION * width):
        print(f"[WARN] BOX width {width} (history or --smooth) differs from the measured {measured_width}")

    return width


def fit_row(vel_kms, spec, free_mask, row_gap, sw_spectrum, noise_correlation, noise_variance):
    """Model and fit parameters of one row; a row without noise level or SW
    spectrum gets a constant model, the mean of its training windows."""

    if sw_spectrum is not None:
        return fit_baseline(vel_kms, spec, free_mask, row_gap, sw_spectrum, noise_correlation, noise_variance)

    train_mask = training_mask(vel_kms, free_mask, row_gap, UNUSABLE_ROW_WINDOW_KMS, UNUSABLE_ROW_WINDOW_KMS)
    fit_parameters = {"window_kms": UNUSABLE_ROW_WINDOW_KMS, "n_train": int(train_mask.sum()),
                      "prior_scale": float("nan"), "status": "constant: no noise or SW spectrum"}
    return constant_model(spec, train_mask), fit_parameters


def row_record(ndf_row, row_gap, gap, noise_variance, sw_spectrum, fit_parameters, row_trend_rms):
    """One line of the per-row table."""

    no_spectrum = sw_spectrum is None

    # period_kms is the unclipped dominant period; window_kms uses it clipped.
    return {"ndf_row": ndf_row,
            "gap_lo_kms": row_gap[0],
            "gap_hi_kms": row_gap[1],
            "gap_widened": int(row_gap != gap),
            "sigma_K": math.sqrt(noise_variance) if noise_variance > 0 else float("nan"),
            "period_kms": float("nan") if no_spectrum else sw_spectrum.dominant_period_kms,
            "f_lo_per_kms": float("nan") if no_spectrum else sw_spectrum.f_lo,
            "f_hi_per_kms": float("nan") if no_spectrum else sw_spectrum.f_hi,
            **fit_parameters,
            "trend_rms_K": row_trend_rms,
            "trend_logged": int(row_trend_rms > TREND_LOG_THRESHOLD_K)}


def fit_rows(target_file, free_channels, row_gaps, gap, noise_correlation, width, max_cycles):
    """Fit every row of the target file.  Returns the model (spec, row) and one
    record per row for the per-row table."""

    vel_kms, rowspec = target_file.vel_kms, target_file.rowspec
    n_spec, n_row = rowspec.shape

    # CHANGE (Table 19 errors 1-2): the Fourier-fit version filled an
    # uninitialized array (fixed in the GitHub version); initialized to zero.
    out_rowspec = np.zeros((n_spec, n_row), dtype=float)
    prepared = prepare_rows(vel_kms, rowspec, free_channels, noise_correlation, width, max_cycles)
    report_every = max(1, n_row // 10)  # 10% progress steps
    n_trend_rows = 0
    row_records = []
    for row in range(n_row):
        noise_variance, sw_spectrum = prepared[row]
        spec = rowspec[:, row]
        out_rowspec[:, row], fit_parameters = fit_row(vel_kms, spec, free_channels[:, row], row_gaps[row],
                                                      sw_spectrum, noise_correlation, noise_variance)
        if (row % report_every) == 0:
            print(f"[{100.0 * row / n_row:5.1f}%] pixel {row + 1}/{n_row}")

        row_trend_rms = trend_rms(vel_kms, spec, free_channels[:, row])
        row_records.append(row_record(target_file.lbound + row, row_gaps[row], gap, noise_variance, sw_spectrum,
                                      fit_parameters, row_trend_rms))
        if row_trend_rms > TREND_LOG_THRESHOLD_K:
            n_trend_rows += 1
            print(f"[TREND] row {target_file.lbound + row}: broad baseline trend RMS {row_trend_rms:.3f} K "
                  f"(> {TREND_LOG_THRESHOLD_K} K); fitted as usual, gap prediction less reliable")

    # CHANGE (Table 19 errors 1-2): the original guard for the FITS -> NDF step,
    # now applied in place (the Fourier-fit version discarded its result).
    np.nan_to_num(out_rowspec, copy=False, nan=OUTPUT_LIMIT, neginf=-OUTPUT_LIMIT, posinf=OUTPUT_LIMIT)
    np.clip(out_rowspec, -OUTPUT_LIMIT, OUTPUT_LIMIT, out=out_rowspec)
    print(f"[INFO] Rows with a broad baseline trend: {n_trend_rows} of {n_row}")
    return out_rowspec, row_records


def write_fit(target_file, out_rowspec, out_path, exclude, members, gap):
    """Write the model with the input's axis order, data type and header."""

    # Same data type as the input file (BITPIX -32 for the pipeline files).
    out_dtype = np.float64 if target_file.header.get("BITPIX") == -64 else np.float32
    out_data = np.moveaxis(out_rowspec, 0, target_file.spec_axis).astype(out_dtype)
    edited_header = target_file.header.copy()

    # Record in the FITS header the velocity ranges where fitting occurred.
    fs_width_value = ",".join(f"{start_kms}:{end_kms}" for start_kms, end_kms in exclude)
    card = ("FS_WIDTH", fs_width_value, "[km/s] Fourier-series fitting ranges")
    if "DRGROUP" in edited_header:
        edited_header.insert("DRGROUP", card, after=True)
    else:
        edited_header.append(card)

    # CHANGE (Sec. 10): keywords record the fitter version, the files
    # used for the mask and the gap.
    edited_header["SWVERS"] = (VERSION, "SW fitter version")
    edited_header["SWNOBS"] = (len(members), "observations used for the emission mask")
    edited_header["SWGAPLO"] = (gap[0], "[km/s] emission gap lower edge (raster union)")
    edited_header["SWGAPHI"] = (gap[1], "[km/s] emission gap upper edge (raster union)")
    edited_header["SWOWNLO"] = (target_file.gap[0], "[km/s] this file's own gap lower edge")
    edited_header["SWOWNHI"] = (target_file.gap[1], "[km/s] this file's own gap upper edge")
    fits.PrimaryHDU(data=out_data, header=edited_header).writeto(out_path, overwrite=True)
    print(f"[WRITE] Baseline-subtracted array saved to: {out_path}")


def write_table(row_records, table_path):
    """Per-row table: one CSV line per row, floats to TABLE_SIGNIFICANT_DIGITS digits."""

    # CHANGE (Sec. 10): gap used and fit parameters per row; the name contains
    # neither "Fourier_fit" nor ".fit", so Fourier_reduction ignores it.
    columns = list(row_records[0]) if row_records else []
    with open(table_path, "w", newline="") as handle:
        handle.write(",".join(columns) + "\n")
        for record in row_records:
            handle.write(",".join(f"{record[column]:.{TABLE_SIGNIFICANT_DIGITS}g}"
                                  if isinstance(record[column], float)
                                  else str(record[column]) for column in columns) + "\n")
    print(f"[WRITE] Per-row gap and fit parameters saved to: {table_path}")


def plot_check(target_file, out_rowspec, row_gaps, check_row, edge_drop, shift, fig_dir, stem):
    """Check figure of one row: data, data - model and the shifted model.
    check_row is converted to an array index with LBOUND1 and kept inside the array."""

    # CHANGE (App. E #15): --check_row is the NDF row number (the driver passes the
    # middle of LBOUND1..UBOUND1); the original used it as an array index.
    check_index = min(max(int(check_row) - target_file.lbound, 0), target_file.rowspec.shape[1] - 1)
    ndf_row = target_file.lbound + check_index
    vel_kms = target_file.vel_kms
    spec_orig = target_file.rowspec[:, check_index]
    spec_filled = out_rowspec[:, check_index]
    trimmed = edge_crop_mask(vel_kms, edge_drop)
    plt.figure(figsize=(10, 5))
    plt.plot(vel_kms[trimmed], spec_orig[trimmed], lw=1.0, label="Original (trimmed)")

    # CHANGE (App. E #14): baselined = data - model (the original
    # plotted the residual with a sign error).
    plt.plot(vel_kms[trimmed], (spec_orig - spec_filled)[trimmed], lw=1.0, label="Baselined (trimmed)")
    plt.plot(vel_kms[trimmed], spec_filled[trimmed] + shift, lw=1.0, label=f"Baseline-fitted (+{shift:g} K)")
    plt.axvspan(*row_gaps[check_index], color="0.85", zorder=0)
    plt.xlabel("Velocity (km/s)")
    plt.ylabel(target_file.header.get("BUNIT", "Intensity"))
    plt.title(f"Check pixel (row={ndf_row}) - Bayesian ridge SW fit")
    plt.legend()
    fig_path = fig_dir / f"{stem}_check_{ndf_row}.png"
    plt.tight_layout()
    plt.savefig(fig_path, dpi=160)
    plt.close()
    print(f"[PLOT] Wrote check plot: {fig_path}")


def main():
    """Fit the scan rows of --input and write the model, the per-row table and
    the optional check figure to --outdir."""

    args = parse_arguments()
    in_path = Path(args.input).expanduser().resolve()
    out_dir = Path(args.outdir).expanduser()
    out_dir.mkdir(parents=True, exist_ok=True)
    start_time = time.time()

    try:
        target_file = load_scan_rows(in_path, args.exclude, args.edge_drop)
    except ValueError as error:

        # CHANGE (Table 19 error 3, Sec. 10): no output is
        # written, so the second pass fills this file by its own interpolation.
        raise SystemExit(f"[ERROR] {error}")

    width = resolve_box_width(target_file, args.smooth, args.edge_drop)
    noise_correlation = box_correlation(width)
    n_row = target_file.rowspec.shape[1]
    print(f"[INFO] Array shape (spec,row): {target_file.rowspec.shape}")
    print(f"[INFO] Velocity span: {target_file.vel_kms.min():.3f} .. {target_file.vel_kms.max():.3f} km/s; "
          f"BOX width {width} channels")

    # Emission mask from all observations of the raster.
    members, gap, free_channels, row_gaps, n_widened = emission_mask(target_file, args.exclude, args.edge_drop,
                                                                     width)
    print(f"[INFO] Emission gap {gap[0]:.2f} .. {gap[1]:.2f} km/s; {len(members)} observation(s) "
          f"of this raster; gap widened in {n_widened} of {n_row} rows")

    out_rowspec, row_records = fit_rows(target_file, free_channels, row_gaps, gap, noise_correlation, width,
                                        args.max_cycles)
    print(f"[DONE] Baseline removal finished in {time.time() - start_time:.1f}s for {n_row} spectra.")

    # CHANGE (App. E #11): written to --outdir (the original wrote
    # beside the input whenever the input path was absolute).
    out_name = in_path.name.replace("scmds0", "Fourier_fit0")
    write_fit(target_file, out_rowspec, out_dir / out_name, args.exclude, members, gap)
    write_table(row_records, out_dir / out_name.replace("Fourier_fit0", "swfit0").replace(".fit", ".csv"))

    # Create an optional plot to check the quality of the fitting.
    if args.plot_check:
        plot_check(target_file, out_rowspec, row_gaps, args.check_row, args.edge_drop, args.shift, out_dir,
                   in_path.stem)


if __name__ == "__main__":
    main()
