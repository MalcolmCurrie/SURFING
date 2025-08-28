#!/usr/bin/env python
"""
SURFING_Full_Cube_All.py

Baseline every spectrum in a 3D FITS data cube using a masked Fourier fit.
For each (x,y) spectrum, choose the best single Fourier period with an
integer number of cycles between [min_cycles, max_cycles] across the spectrum.

- Build LSRK velocity axis from WCS.
- For each spectrum:
    * Exclude first/last N channels (edge_drop) + velocity windows:
        [-10, 20], [22, 26], [35, 50] km/s (configurable).
    * For each cycles=k in [min_cycles..max_cycles]:
        Fit baseline = a0 + a1*cos(k*phi) + a2*sin(k*phi) on allowed channels.
        Choose k with smallest SSE on allowed channels.
    * Evaluate chosen baseline across ALL channels (extrapolate masked parts).
    * Subtract and store residual in the output cube.
- Save one duplicate FITS with "_baselined" appended to the name.
- Optionally plot a check figure for a chosen pixel (defaults off).

Usage:
  python SURFING_Full_Cube_All.py --input cube.fit --outdir /path/to/save
"""

from __future__ import annotations
import argparse
from pathlib import Path
import time

import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits

C_MS = 299_792_458.0  # m/s

# --------------------------- Velocity axis helpers ---------------------------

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
    crval3 = header.get("CRVAL3")
    crpix3 = header.get("CRPIX3")
    cdelt3 = header.get("CDELT3")
    cd33   = header.get("CD3_3")
    pc33   = header.get("PC3_3")
    ctype3 = str(header.get("CTYPE3", "")).upper()
    cunit3 = header.get("CUNIT3")
    rest   = header.get("RESTFRQ", header.get("RESTFREQ"))

    pix = np.arange(1, n_spec + 1, dtype=float)

    if cd33 is not None:
        inc = cd33
    elif pc33 is not None and cdelt3 is not None:
        inc = pc33 * cdelt3
    else:
        inc = cdelt3

    if None in (crval3, crpix3, inc):
        world = pix.copy()
        world_unit = None
    else:
        world = crval3 + (pix - crpix3) * inc
        world_unit = cunit3

    if any(k in ctype3 for k in ("VRAD", "VELO", "VOPT")):
        vel = _unit_to_kms(world, world_unit)
        if vel is not None:
            return vel

    if ("FREQ" in ctype3) and (rest is not None):
        nu = world
        nu0 = float(rest)
        v_ms = C_MS * (1.0 - (nu / nu0))
        return v_ms / 1000.0

    vel = _unit_to_kms(world, world_unit)
    if vel is not None:
        return vel

    return pix - (crpix3 if crpix3 is not None else 0.0)

# ----------------------- Best-period Fourier baseline ------------------------

def fit_best_period_baseline(
    vel_kms: np.ndarray,
    spec: np.ndarray,
    min_cycles: int = 5,
    max_cycles: int = 20,
    edge_drop: int = 10,
    exclude_windows = ((-10.0, 20.0), (22.0, 26.0), (35.0, 50.0)),
) -> tuple[np.ndarray, np.ndarray, int, np.ndarray]:
    """
    Fit baseline = a0 + a1*cos(k*phi) + a2*sin(k*phi), pick k ∈ [min_cycles,max_cycles]
    with minimum SSE on allowed channels; return (baseline_all, residual_all, k_best, mask).
    """
    n = spec.size
    # mask of usable points
    mask = np.ones(n, dtype=bool)
    mask[:edge_drop] = False
    mask[-edge_drop:] = False
    for lo, hi in exclude_windows:
        mask &= ~((vel_kms >= lo) & (vel_kms <= hi))

    # Map velocity to phase over full span (0..2π)
    vmin, vmax = float(np.min(vel_kms)), float(np.max(vel_kms))
    L = vmax - vmin if vmax > vmin else 1.0
    phi = 2.0 * np.pi * (vel_kms - vmin) / L

    # Precompute cos/sin for all candidate k
    ks = np.arange(min_cycles, max_cycles + 1, dtype=int)
    cos_kphi = np.cos(np.outer(ks, phi))  # (K, N)
    sin_kphi = np.sin(np.outer(ks, phi))  # (K, N)

    # Choose k that minimizes SSE on masked data
    best_sse = np.inf
    best_k = int(ks[0])
    best_baseline = None

    # Design matrix columns will be [1, cos(k*phi), sin(k*phi)]
    ones = np.ones_like(phi)

    # indices of used points once to reduce slicing overhead
    idx = np.flatnonzero(mask)
    y = spec[idx]

    for i, k in enumerate(ks):
        C = cos_kphi[i, idx]
        S = sin_kphi[i, idx]
        A = np.column_stack([ones[idx], C, S])  # (M,3)
        # solve least squares
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        # evaluate baseline over ALL channels
        baseline_all = coef[0]*ones + coef[1]*cos_kphi[i] + coef[2]*sin_kphi[i]
        # compute SSE on masked points
        resid_masked = y - (coef[0] + coef[1]*C + coef[2]*S)
        sse = float(np.dot(resid_masked, resid_masked))
        if sse < best_sse:
            best_sse = sse
            best_k = int(k)
            best_baseline = baseline_all

    if best_baseline is None:
        # fallback: constant baseline (mean of used points)
        mu = float(y.mean()) if y.size else 0.0
        best_baseline = np.full_like(spec, mu, dtype=float)
        best_k = -1

    residual_all = spec - best_baseline
    return best_baseline, residual_all, best_k, mask

# ------------------------------- Axes utility --------------------------------

def detect_axes_order(data: np.ndarray, header) -> tuple[int,int,int]:
    """
    Return (spec_axis, y_axis, x_axis) for a 3D cube using header NAXISn lengths.
    """
    shape = tuple(data.shape)
    n1, n2, n3 = header.get("NAXIS1"), header.get("NAXIS2"), header.get("NAXIS3")
    spec_candidates = [i for i, L in enumerate(shape) if (n3 is not None and L == n3)]
    spec_axis = spec_candidates[0] if spec_candidates else 0
    remaining = [i for i in range(3) if i != spec_axis]
    if n2 is not None and shape[remaining[0]] == n2:
        y_axis = remaining[0]; x_axis = remaining[1]
    elif n2 is not None and shape[remaining[1]] == n2:
        y_axis = remaining[1]; x_axis = remaining[0]
    else:
        y_axis, x_axis = remaining[0], remaining[1]
    return spec_axis, y_axis, x_axis

# ----------------------------------- Main ------------------------------------

def main():
    ap = argparse.ArgumentParser(description="Baseline every spectrum in a FITS cube with best-period Fourier fit.")
    ap.add_argument("--input", required=True, help="Path to input FITS cube")
    ap.add_argument("--outdir", default=str(Path.home() / "Desktop"),
                    help="Directory to save the baselined duplicate FITS (default: ~/Desktop)")
    ap.add_argument("--min_cycles", type=int, default=5, help="Minimum cycles across spectrum for Fourier fit")
    ap.add_argument("--max_cycles", type=int, default=20, help="Maximum cycles across spectrum for Fourier fit")
    ap.add_argument("--edge_drop", type=int, default=10, help="Drop this many channels at each edge for fitting")
    ap.add_argument("--shift", type=float, default=1.0, help="Vertical shift (K) if plotting a check figure")
    ap.add_argument("--plot_check", action="store_true",
                    help="If set, plot a check figure for (x,y) specified by --check_x/--check_y")
    ap.add_argument("--check_x", type=int, default=60, help="x index for optional check figure")
    ap.add_argument("--check_y", type=int, default=25, help="y index for optional check figure")
    args = ap.parse_args()

    in_path = Path(args.input).expanduser().resolve()
    out_dir = Path(args.outdir).expanduser()
    out_dir.mkdir(parents=True, exist_ok=True)

    with fits.open(in_path, memmap=True) as hdul:
        hdu0 = hdul[0]
        header = hdu0.header
        data = hdu0.data

    if data.ndim != 3:
        raise ValueError(f"Expected a 3D cube; got shape {data.shape}")

    # Normalize to [spec, y, x] for processing
    spec_axis, y_axis, x_axis = detect_axes_order(data, header)
    cube = np.moveaxis(data, spec_axis, 0)  # (Nspec, Ny, Nx)
    n_spec, ny, nx = cube.shape
    vel_kms = build_velocity_axis(header, n_spec).astype(float)

    print(f"[INFO] Cube shape (spec,y,x): {cube.shape}")
    print(f"[INFO] Velocity span: {vel_kms.min():.3f} .. {vel_kms.max():.3f} km/s")
    print(f"[INFO] Best-period search: {args.min_cycles}..{args.max_cycles} cycles | edge_drop={args.edge_drop}")

    # Pre-allocate output (same dtype as input if float; else promote to float32)
    out_dtype = cube.dtype if np.issubdtype(cube.dtype, np.floating) else np.float32
    out_cube = np.empty_like(cube, dtype=out_dtype)

    # Flatten spatial for faster iteration
    cube_2d = cube.reshape(n_spec, ny * nx)
    out_2d  = out_cube.reshape(n_spec, ny * nx)

    # Precompute phase and trig tables once inside fit function? We recompute per pixel there
    # but trig tables depend only on velocity; we build inside fit_best_period_baseline anyway.

    t0 = time.time()
    report_every = max(1, (ny*nx)//20)  # 5% progress steps

    # Process every spectrum
    for idx in range(ny * nx):
        spec = cube_2d[:, idx].astype(float, copy=False)

        baseline, residual, k_best, _ = fit_best_period_baseline(
            vel_kms, spec,
            min_cycles=args.min_cycles,
            max_cycles=args.max_cycles,
            edge_drop=args.edge_drop,
        )
        out_2d[:, idx] = residual.astype(out_dtype, copy=False)

        if (idx % report_every) == 0:
            pct = 100.0 * idx / (ny * nx)
            print(f"[{pct:5.1f}%] pixel {idx+1}/{ny*nx} | k_best={k_best}")

    elapsed = time.time() - t0
    print(f"[DONE] Baseline removal finished in {elapsed:.1f}s for {ny*nx} spectra.")

    # Move axes back to original order and write FITS
    out_cube = out_2d.reshape(n_spec, ny, nx)
    out_data = np.moveaxis(out_cube, 0, spec_axis)  # restore original axis order
    out_name = f"{in_path.stem}_baselined{in_path.suffix}"
    out_path = out_dir / out_name
    fits.PrimaryHDU(data=out_data, header=header).writeto(out_path, overwrite=True)
    print(f"[WRITE] Baseline-subtracted cube saved to: {out_path}")

    # Optional check plot
    if args.plot_check:
        x0, y0 = int(args.check_x), int(args.check_y)
        spec_orig = cube[:, y0, x0].astype(float)
        spec_res  = out_cube[:, y0, x0].astype(float)
        # Display trim (omit first/last edge_drop channels)
        sl = slice(args.edge_drop, -args.edge_drop) if args.edge_drop > 0 else slice(None)
        plt.figure(figsize=(10, 5))
        plt.plot(vel_kms[sl], spec_orig[sl], lw=1.0, label="Original (trimmed)")
        plt.plot(vel_kms[sl], spec_res[sl] + args.shift, lw=1.0,
                 label=f"Baseline-subtracted (+{args.shift:g} K)")
        plt.xlabel("Velocity (km/s)")
        plt.ylabel(header.get("BUNIT", "Intensity"))
        plt.title(f"Check pixel (x={x0}, y={y0}) — Fourier best period {args.min_cycles}..{args.max_cycles}")
        plt.legend()
        fig_path = out_dir / f"{in_path.stem}_check_{x0}_{y0}.png"
        plt.tight_layout(); plt.savefig(fig_path, dpi=160); plt.close()
        print(f"[PLOT] Wrote check plot: {fig_path}")

if __name__ == "__main__":
    main()
