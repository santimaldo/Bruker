# Bruker repo: notes for Claude

## Baseline correction of Kpopt pseudo-2D spectra

Implementation: `kpopt_baseline.py` (`baseline_correct_rows`, built on
`bsms_shift_ppm`, `region_mask`, `fit_baseline`). Import it rather than copying
it into scripts. Users:
- `read_pseudo2Ddata_Kpopt_histeresis_baseline.py`: the check script (plots
  listed below).
- `read_pseudo2Ddata_Kpopt_histeresis.py`: applies it when `use_baseline = True`
  (off by default) with the same `baseline_regions` and `poly_order`, and
  writes the settings in the CSV header and figure title.

Reuse this method for any Kpopt-style experiment, where each row is shifted by
its BSMS value with `kpopt_utils.shift_spectrum_by_bsms`.

Method:
1. Start from TopSpin's processed 2D (`DatosProcesados2D`, real and imaginary),
   referenced with `ppmAxis -= ppmzero_at_central_bsms`. Keep only the first
   `len(read_bsms_field(path))` rows. Warn if that differs from the number of
   rows: SI(F1) may be smaller than TD1 and cut rows off.
2. Give the signal-free regions in **corrected** ppm (after the BSMS shift),
   where the peaks don't move. The shift can reach ~100 ppm across a sweep.
3. For each row, convert the regions to raw ppm with that row's shift.
   `shift_spectrum_by_bsms` shifts by a whole number of points, so use
   `n_shift * step`, not `shift_factor * bsms`; corrected = raw + delta.
4. Fit a polynomial (`np.polynomial.Polynomial.fit`, well conditioned) to the
   real and imaginary parts inside the regions, and subtract it from the
   **unshifted** row. Apply the BSMS shift only afterwards.
5. Let the regions run past both ends of the spectrum, so the polynomial is
   never extrapolated at the edges.

Checks to always produce and report:
- Example rows (first, last, largest and smallest signal) with the fitted
  baseline and the fit regions shaded.
- Maps of spectra against index, before and after correction, with a
  saturated diverging color scale (±~3% of max), plus how well the fit
  matches inside the regions for each row.
- Integrals against index before and after, for each integration range.
- **How much the integrals depend on the polynomial order** (scan orders 1–9).
  The baseline under the signal is interpolated across the signal gap, so
  high orders can swing small integrals by tens of percent. Prefer low
  orders (≤3–5) and report the sensitivity. Big peaks are usually robust.

Pitfall seen in expn 145 (2026-12-06_3.2mm_Li-KBr_DNP1): the baseline ripple
grows with the signal (a dip next to the main peak) and there is a step at a
fixed raw ppm. That points to a processing artifact (phase, first FID points)
rather than a smooth baseline, which a polynomial cannot fully remove.
