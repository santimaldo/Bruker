# -*- coding: utf-8 -*-
"""
Baseline correction for Kpopt pseudo-2D spectra.

In a Kpopt experiment every row is recorded at a different BSMS field and is
later shifted by ``kpopt_utils.shift_spectrum_by_bsms`` so that the peaks
line up. The signal-free regions used for the baseline are therefore given
in *corrected* ppm (after that shift), where the peaks do not move, and are
converted back to raw ppm row by row. The baseline is fitted and subtracted
on the unshifted row; the BSMS shift is applied afterwards, as usual.

Used by ``read_pseudo2Ddata_Kpopt_histeresis.py`` (``use_baseline``) and
checked with ``read_pseudo2Ddata_Kpopt_histeresis_baseline.py``. The method
and the checks to run are described in ``CLAUDE.md``.

@author: Santi
"""

import numpy as np

#: ppm per BSMS unit; the default of ``kpopt_utils.shift_spectrum_by_bsms``.
PPM_PER_BSMS = -1.1665e-2


def bsms_shift_ppm(ppmAxis, bsms, shift_factor=PPM_PER_BSMS):
    """
    ppm shift that ``shift_spectrum_by_bsms`` applies to a row.

    ``shift_spectrum_by_bsms`` moves the data by a whole number of points,
    so the real shift is that number times the ppm step, not exactly
    ``shift_factor * bsms``.

    Parameters
    ----------
    ppmAxis : np.ndarray
        ppm axis of the row (uniform).
    bsms : float
        BSMS value of the row.
    shift_factor : float, optional
        ppm per BSMS unit, as passed to ``shift_spectrum_by_bsms``.

    Returns
    -------
    float
        ``delta`` such that a feature at raw ppm ``x`` ends up at
        ``x + delta`` after the shift.
    """
    step = ppmAxis[1] - ppmAxis[0]
    n_shift = int(np.round(shift_factor * bsms / np.abs(step)))
    return n_shift * step


def region_mask(ppmAxis, regions, delta=0.0):
    """
    Points of a raw ppm axis that fall inside regions given in corrected ppm.

    Parameters
    ----------
    ppmAxis : np.ndarray
        Raw (unshifted) ppm axis.
    regions : list of [float, float]
        Regions in corrected ppm, limits in any order. Limits past the end
        of the axis are fine.
    delta : float, optional
        Shift of the row (see ``bsms_shift_ppm``): corrected = raw + delta.

    Returns
    -------
    np.ndarray of bool
        True for the points inside any region.
    """
    corrected = ppmAxis + delta
    mask = np.zeros(ppmAxis.shape, dtype=bool)
    for r in regions:
        mask |= (corrected >= min(r)) & (corrected <= max(r))
    return mask


def fit_baseline(ppmAxis, spec1d, mask, order):
    """
    Polynomial baseline fitted to the masked points of a spectrum.

    Parameters
    ----------
    ppmAxis : np.ndarray
        ppm axis of the spectrum.
    spec1d : np.ndarray
        Real-valued spectrum (pass real and imaginary parts separately).
    mask : np.ndarray of bool
        Points used for the fit (signal-free regions).
    order : int
        Polynomial order.

    Returns
    -------
    np.ndarray
        Baseline evaluated on the whole ``ppmAxis``.

    Notes
    -----
    Uses ``np.polynomial.Polynomial.fit``, which rescales ppm to [-1, 1]
    and so stays well conditioned at high orders. Between the regions the
    baseline is interpolated, and high orders can wander where there are no
    points: check how the integrals depend on ``order``.
    """
    poly = np.polynomial.Polynomial.fit(ppmAxis[mask], spec1d[mask], order)
    return poly(ppmAxis)


def baseline_correct_rows(ppmAxis, spec, bsms, regions, order,
                          shift_factor=PPM_PER_BSMS):
    """
    Subtract a polynomial baseline from every row of a Kpopt pseudo-2D.

    Parameters
    ----------
    ppmAxis : np.ndarray
        Raw (unshifted) ppm axis, shape (N_ppm,).
    spec : np.ndarray
        Real-valued spectra before the BSMS shift, shape (N_rows, N_ppm).
        Call once for the real part and once for the imaginary part.
    bsms : np.ndarray
        BSMS value of each row, shape (N_rows,).
    regions : list of [float, float]
        Signal-free regions in corrected ppm (after the BSMS shift).
    order : int
        Polynomial order.
    shift_factor : float, optional
        ppm per BSMS unit, as passed to ``shift_spectrum_by_bsms``.

    Returns
    -------
    corrected : np.ndarray
        ``spec - baseline``, shape (N_rows, N_ppm), still unshifted.
    baseline : np.ndarray
        Fitted baseline of each row, shape (N_rows, N_ppm).
    masks : np.ndarray of bool
        Points used for the fit in each row, shape (N_rows, N_ppm).
    rms_resid : np.ndarray
        RMS of ``spec - baseline`` inside the fit regions, shape (N_rows,).

    Raises
    ------
    ValueError
        If ``spec`` and ``bsms`` have different numbers of rows.
    """
    if spec.shape[0] != len(bsms):
        raise ValueError(f"{spec.shape[0]} rows but {len(bsms)} bsms values")
    baseline = np.zeros(spec.shape)
    masks = np.zeros(spec.shape, dtype=bool)
    rms_resid = np.zeros(spec.shape[0])
    for kk in range(spec.shape[0]):
        delta = bsms_shift_ppm(ppmAxis, bsms[kk], shift_factor)
        masks[kk] = region_mask(ppmAxis, regions, delta)
        baseline[kk] = fit_baseline(ppmAxis, spec[kk], masks[kk], order)
        rms_resid[kk] = np.std(spec[kk, masks[kk]] - baseline[kk, masks[kk]])
    return spec - baseline, baseline, masks, rms_resid


def baseline_correct_rows_snr(ppmAxis, spec, bsms, regions, order, min_snr=1,
                              low_snr_order=1, shift_factor=PPM_PER_BSMS):
    """
    Like :func:`baseline_correct_rows`, with a lower order in the noisy rows.

    The order is chosen row by row. The SNR of a row compares its baseline,
    fitted with ``order``, with the noise, both inside the fit regions. If it
    is below ``min_snr``, the row is fitted again with ``low_snr_order``.

    Parameters
    ----------
    ppmAxis, spec, bsms, regions, shift_factor
        As in :func:`baseline_correct_rows`.
    order : int
        Polynomial order of the rows with enough SNR.
    min_snr : float, optional
        SNR threshold. 0 uses ``order`` in every row.
    low_snr_order : int, optional
        Polynomial order of the rows below the threshold. Never higher than
        ``order``.

    Returns
    -------
    corrected, baseline, masks, rms_resid
        As in :func:`baseline_correct_rows`, with the order used in each row.
    snr : np.ndarray
        rms of the baseline divided by the rms of the residuals, inside the
        fit regions and for ``order``, shape (N_rows,).
    orders : np.ndarray of int
        Order used in each row, shape (N_rows,).
    """
    corrected, baseline, masks, rms_resid = baseline_correct_rows(
        ppmAxis, spec, bsms, regions, order, shift_factor)
    snr = np.array([np.sqrt(np.mean(b[m]**2)) for b, m in zip(baseline, masks)]) / rms_resid
    orders = np.full(len(spec), order)
    low = snr < min_snr
    if np.any(low):
        orders[low] = min(order, low_snr_order)
        corrected[low], baseline[low], _, rms_resid[low] = baseline_correct_rows(
            ppmAxis, spec[low], np.asarray(bsms)[low], regions, orders[low][0],
            shift_factor)
    return corrected, baseline, masks, rms_resid, snr, orders
