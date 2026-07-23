#!/opt/conda/bin/python3.10

"""
SURFING_Scan_rows_All_iter.py

Baseline every spectrum in a two-dimensional FITS comprising scan rows
in an observation using a masked Fourier fit.  For each spectrum,
choose the best single Fourier period with an integer number of cycles
between [min_cycles, max_cycles] across the spectrum.

- Build LSRK velocity axis from WCS.
- For each spectrum:
    * Exclude first/last N channels (edge_drop) + velocity windows:
    * For each cycles=k in [min_cycles..max_cycles]:
        Fit baseline = a0 + a1*cos(k*phi) + a2*sin(k*phi) on allowed channels.
        Choose k with smallest SSE on allowed channels.
    * Evaluate chosen baseline across ALL channels (extrapolate masked parts).
    * Subtract and store residual in the output cube.
- Save one duplicate FITS with "_baselined" appended to the name.
- Optionally plot a check figure for a chosen pixel (defaults off).

Usage:
  python SURFING_Scan_Rows_All.py --input cube.fit --outdir /path/to/save
"""

from __future__ import annotations
import argparse
from pathlib import Path
import time

import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits

C_MS = 299_792_458.0  # m/s

# --------------------------- Velocity-axis helpers ---------------------------

def _unit_to_kms(values: np.ndarray, unit) -> np.ndarray | None:
    if unit is None:
        return None
    u = str(unit).strip().lower()
    if u in {"km/s", "km s-1", "km s^-1"}:
        return values
    if u in {"m/s", "m s-1", "m s^-1"}:
        return values / 1000.0
    if u in {"cm/s", "cm s-1", "cm s^-1"}:
        return values / 1e5
    return None


def build_velocity_axis(header, n_spec: int) -> np.ndarray:
    """Return velocity [km/s] from WCS; fallback to relative channels if needed."""
    crval2 = header.get("CRVAL2")
    crpix2 = header.get("CRPIX2")
    cdelt2 = header.get("CDELT2")
    cd22   = header.get("CD2_2")
    pc22   = header.get("PC2_2")
    ctype2 = str(header.get("CTYPE", "")).upper()
    cunit2 = header.get("CUNIT2")
    rest   = header.get("RESTFRQ", header.get("RESTFREQ"))

    pix = np.arange(1, n_spec + 1, dtype=float)

    if cd22 is not None:
        inc = cd22
    elif pc22 is not None and cdelt2 is not None:
        inc = pc22 * cdelt2
    else:
        inc = cdelt2

    if None in (crval2, crpix2, inc):
        world = pix.copy()
        world_unit = None
    else:
        world = crval2 + (pix - crpix2) * inc
        world_unit = cunit2

    if any (k in ctype2 for k in ("VRAD", "VELO", "VOPT")):
        vel = _unit_to_kms(world, world_unit)
        if vel is not None:
            return vel

    if ("FREQ" in ctype2) and (rest is not None):
        nu = world
        nu0 = float(rest)
        v_ms = C_MS * (1.0 - (nu / nu0))
        return v_ms / 1000.0

    vel = _unit_to_kms(world, world_unit)
    if vel is not None:
        return vel

    return pix - (crpix2 if crpix2 is not None else 0.0)

# ----------------------- Best-period Fourier baseline ------------------------

def fit_best_period_baseline(
    vel_kms: np.ndarray,
    spec: np.ndarray,
    COS: np.ndarray,
    SIN: np.ndarray,
    min_cycles: int = 5,
    max_cycles: int = 100,
    edge_drop: float = 50.0,
    exclude_windows = ((-150.0, -5.0), (160.0, 20.0)),
#    exclude_windows: tuple[tuple[float, float], ...] = ()
) -> tuple[np.ndarray, np.ndarray, int, int, np.ndarray]:

    """
    Fit baseline = a0 + a1*cos(k*phi) + a2*sin(k*phi), pick k ∈ [min_cycles,max_cycles]
    with minimum SSE on allowed channels; return (baseline_all, residual_all, k_best, mask).
    """
    n = spec.size

    # Form a mask that sets the bad values (NaN in the FITS file)
    # to False.
    mask = ~np.isnan(spec)
    global edge_drop_channels
    edge_drop_channels = 0

    # Initialise the best-fitting parameters outside the loops.
    best_veloff = 5
    best_k = None
    best_baseline = None
    best_rmse = np.inf

    for veloff in range(10, 16):

        # Extend the emission region limits to give a 10 to 15 km/s
        # region either side that will be fitted.
        windows_lower = list(exclude_windows[0])
        windows_upper = list(exclude_windows[1])
        windows_lower[1] -= float(veloff)
        windows_upper[0] += float(veloff)
        exclude_baseline = [windows_lower, windows_upper]

        # Convert the edge drop from km/s to channels.
        if edge_drop > 0:

            # Calculate the spacing between adjacent channels
            channel_spacing = np.abs(np.median(np.diff(vel_kms)))

            # Calculate how many channels to drop (rounded down)
            edge_drop_channels = int(edge_drop // channel_spacing)

            # Apply edge drop by flipping the boundary channels to False
            if edge_drop_channels > 0:
                mask[:edge_drop_channels] = False
                mask[-edge_drop_channels:] = False

        # Mask the exclusion windows.  This should not be needed now if the
        # emission regions are already masked in the supplied FITS file
        # (as NaNs).
        for lo, hi in exclude_baseline:
            mask &= ~((vel_kms >= lo) & (vel_kms <= hi))
    
        # Map the velocity to phase over a full span (0..2π).
        vmin, vmax = float(np.min(vel_kms)), float(np.max(vel_kms))
        L = vmax - vmin if vmax > vmin else 1.0
        phi = 2.0 * np.pi * (vel_kms - vmin) / L

        # Use pre-computed cos/sin for all candidate k values.
        ks = np.arange(min_cycles, max_cycles + 1, dtype=int)
        cos_kphi = COS
        sin_kphi = SIN

        # Design matrix columns will be [1, cos(k*phi), sin(k*phi)].
        ones = np.ones_like(phi)

        # Utilise indices of used points once to reduce slicing overhead.
        idx = np.flatnonzero(mask)
        y = spec[idx]

        # Choose k that minimizes root-mean squared errors on masked data.
        for i, k in enumerate(ks):
            C = cos_kphi[i, idx]
            S = sin_kphi[i, idx]
            A = np.column_stack([ones[idx], C, S])  # (M,3)

            # Solve the fit by least squares.
            coef, *_ = np.linalg.lstsq(A, y, rcond=None)

            # Evaluate baseline over ALL channels.
            baseline_all = coef[0] * ones + coef[1] * cos_kphi[i] + coef[2] * sin_kphi[i]

            # Compute the RMS on the masked points.
            resid_masked = y - (coef[0] + coef[1] * C + coef[2] * S)
            valid_count = np.ma.count(resid_masked)
            if valid_count > 0:
                rmse = float(np.sqrt(np.ma.mean(resid_masked**2)))
            else:
                rmse = float('nan')

            if rmse < best_rmse:
                best_rmse = rmse
                best_k = int(k)
                best_baseline = baseline_all
                best_veloff = veloff

        if best_baseline is None:

            # Fallback: constant baseline (mean of used points)
            mu = float(y.mean()) if y.size else 0.0
            best_baseline = np.full_like(spec, mu, dtype=float)
            best_k = -1
            best_veloff = -1

    residual_all = spec - best_baseline
    return best_baseline, residual_all, best_k, best_veloff, mask

# ------------------------------- Axes utility --------------------------------

def detect_axes_order(data: np.ndarray, header) -> tuple[int,int]:
    """
    Return (spec_axis, row_axis) for a two-dimensional array using header NAXISn lengths.
    """
    shape = tuple(data.shape)
    n1, n2  = header.get("NAXIS1"), header.get("NAXIS2")

    # Identify the spectral/spatial axis candidates matching NAXIS2.
    spec_candidates = [i for i, L in enumerate(shape) if (n2 is not None and L == n2)]
    spec_axis = spec_candidates[0] if spec_candidates else 0

    # Extract all remaining axes that do not match the spec_axis.
    remaining = [i for i in range(2) if i != spec_axis]
    row_axis = remaining[0];

    return spec_axis, row_axis

# -------------------------- Validate exclusion zones -------------------------

def parse_windows(text_input: str) -> tuple[tuple[float, float], ...]:

    """Converts 'v1:v2,v3:v4,...' into ((v1, v2), (v3, v4),...) floats."""
    try:
        return tuple(
             tuple(float(x) for x in pair.split(":"))
             for pair in text_input.split(",")
        )
    except ValueError:
        raise argparse.ArgumentTypeError(
            "Windows must be in the format 'start:end,start:end,..' using floating-point numbers."
        )

# ----------------------------------- Main ------------------------------------

def main():
    ap = argparse.ArgumentParser(description="Baseline every spectrum in a FITS cube with best-period Fourier fit.")
    ap.add_argument("--input", required=True, help="Path to input FITS cube")
    ap.add_argument("--outdir", default=str(Path.home() / "Desktop"),
                    help="Directory to save the baselined duplicate FITS (default: ~/Desktop)")
    ap.add_argument("--min_cycles", type=int, default=5, help="Minimum cycles across spectrum for Fourier fit")
    ap.add_argument("--max_cycles", type=int, default=20, help="Maximum cycles across spectrum for Fourier fit")
    ap.add_argument("--edge_drop", type=float,default=50.0,
                    help="Velocity (km/s) interval to drop from each edge of the spectra")
    ap.add_argument("--shift", type=float, default=1.0, help="Vertical shift (K) if plotting a check figure")
    ap.add_argument("--plot_check", action="store_true",
                    help="If set, plot a check figure for row specified by --check_row")
    ap.add_argument("--check_row", type=int, default=20, help="row index for optional check figure")
    ap.add_argument("--iterations", type=int, default=3, help="number of fitting iterations")
    ap.add_argument("--exclude", type=parse_windows,default=None,
                    help="velocity (km/s) ranges either side of the emission formatted as v1:v2,v3:v4") 
    args = ap.parse_args()

    in_path = Path(args.input).expanduser().resolve()
    out_dir = Path(args.outdir).expanduser()
    out_dir.mkdir(parents=True, exist_ok=True)

    with fits.open(in_path, memmap=True) as hdul:
        hdu0 = hdul[0]
        header = hdu0.header
        data = hdu0.data

    if data.ndim != 2:
        raise ValueError(f"Expected a two-dimensional scan-row spectra; got shape {data.shape}")

    # Normalize to [spec, row] for processing.
    spec_axis, row_axis = detect_axes_order(data, header)
    rowspec = np.moveaxis(data, spec_axis, 0)  # (Nspec, Nrow)
    n_spec, n_row = rowspec.shape
    vel_kms = build_velocity_axis(header, n_spec).astype(float)

    print(f"[INFO] Array shape (spec,row): {rowspec.shape}")
    print(f"[INFO] Velocity span: {vel_kms.min():.3f} .. {vel_kms.max():.3f} km/s")
    print(f"[INFO] Best-period search: {args.min_cycles}..{args.max_cycles} cycles | edge_drop={args.edge_drop}")

    # Pre-allocate output (same dtype as input if float; else promote to float32)
    out_dtype = rowspec.dtype if np.issubdtype(rowspec.dtype, np.floating) else np.float32
    out_rowspec = np.zeros_like(rowspec, dtype=out_dtype)
    current_rowspec = np.zeros_like(rowspec, dtype=out_dtype)
    residual_rowspec = np.zeros_like(rowspec, dtype=out_dtype)

    # Precompute phase and trig tables once inside fit function? We recompute per pixel there
    # but trig tables depend only on velocity; we build inside fit_best_period_baseline anyway.
    ks   = np.arange(args.min_cycles, args.max_cycles + 1)
    vmin = vel_kms.min();  vmax = vel_kms.max()
    phi  = 2.0 * np.pi * (vel_kms - vmin) / (vmax - vmin)
    COS  = np.cos(np.outer(ks, phi))          # (K, N), built once
    SIN  = np.sin(np.outer(ks, phi))          # (K, N), built once

    t0 = time.time()
    report_every = max(1, (n_row) // 10)  # 10% progress steps

    # Loop through the iterations.
    for iter in range(1, 1 + args.iterations):
        if iter > 1:
            rowspec = residual_rowspec.copy()

        # Process every spectrum.
        for idx in range(n_row):
            spec = rowspec[:, idx].astype(float, copy=False)

            if args.exclude is not None:
                baseline, residual, k_best, v_best, _ = fit_best_period_baseline(
                    vel_kms, spec, COS, SIN,
                    min_cycles=args.min_cycles,
                    max_cycles=args.max_cycles,
                    edge_drop=args.edge_drop,
                    exclude_windows=args.exclude,
                )
            else:
                baseline, residual, k_best, v_best, _ = fit_best_period_baseline(
                    vel_kms, spec, COS, SIN,
                    min_cycles=args.min_cycles,
                    max_cycles=args.max_cycles,
                    edge_drop=args.edge_drop,
                )

            current_rowspec[:, idx] = baseline.astype(out_dtype, copy=False)
            residual_rowspec[:, idx] = residual.astype(out_dtype, copy=False)

            if (idx % report_every) == 0:
                pct = 100.0 * idx / n_row
                print(f"[{pct:5.1f}%] pixel {idx+1}/{n_row} | k_best={k_best} | v_best={v_best}")

        # Replace any NaN or infinity with a valid but non-physical value that
        # can be set to bad in a Starlink NDF.  Constrain other values that may
        # may be near the NaN, which when added exceed the floating-point range.
        np.nan_to_num(current_rowspec, copy=False, nan=999, neginf=-999, posinf=999)
        np.clip(current_rowspec, -999, 999, out=current_rowspec)

        out_rowspec = out_rowspec + current_rowspec

    elapsed = time.time() - t0
    print(f"[DONE] Baseline removal finished in {elapsed:.1f}s for {n_row} spectra.")

    # Move axes back to original order and write FITS file.
    out_data = np.moveaxis(out_rowspec, 0, spec_axis)
    out_name = Path(str(in_path).replace('scmds0', 'Fourier_fit0'))
    out_path = out_dir / out_name
    print(f"[DEBUG] output name is {out_name}")

    # Copy the original readonly header so that it may be edited for
    #the output FITS file.
    edited_header = header.copy()

    # Format each pair of velocities with a colon, then join them with
    # a comma.
    hdrval = "," . join(f"{x}:{y}" for x, y in args.exclude)
    card = ( "FS_WIDTH", hdrval, "[km/s] Fourier-series fitting ranges" )

    # Record in the FITS header the velocity ranges where fitting occurred.
    if "DRGROUP" in edited_header:
        edited_header.insert("DRGROUP", card, after=True)
    else:
        edited_header.append(card)

    # Create the output FITS file written with the edited headers.
    fits.PrimaryHDU(data=out_data, header=edited_header).writeto(out_path, overwrite=True)
    print(f"[WRITE] Baseline-subtracted array saved to: {out_path}")

    # Create an optional plot to check the quality of the fitting.
    if args.plot_check:
        r0 = int(args.check_row)
        spec_orig = rowspec[:, r0].astype(float)
        spec_filled = out_rowspec[:, r0].astype(float)
        resid = spec_orig - spec_filled

        # Display trim (omit first/last edge_drop velocities, which have to be converted
        # to channels to drop.
        sl = slice(edge_drop_channels, -edge_drop_channels) if args.edge_drop > 0 else slice(None)
        plt.figure(figsize=(10, 5))
        plt.plot(vel_kms[sl], spec_orig[sl], lw=1.0, label="Original (trimmed)")
        plt.plot(vel_kms[sl], resid[sl], lw=1.0, label="Baselined (trimmed)")
        plt.plot(vel_kms[sl], spec_filled[sl] + args.shift, lw=1.0,
                 label=f"Baseline-fitted (+{args.shift:g} K)")
        plt.xlabel("Velocity (km/s)")
        plt.ylabel(header.get("BUNIT", "Intensity"))
        plt.title(f"Check pixel (row={r0}) — Fourier best period {args.min_cycles}..{args.max_cycles}")
        plt.legend()
        fig_path = out_dir / f"{in_path.stem}_check_{r0}.png"
        plt.tight_layout(); plt.savefig(fig_path, dpi=160); plt.close()
        print(f"[PLOT] Wrote check plot: {fig_path}")

if __name__ == "__main__":
    main()
