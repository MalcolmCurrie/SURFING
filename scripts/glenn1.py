import numpy as np
from scipy import signal, linalg
from astropy.io import fits
from astropy.wcs import WCS
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ExpSineSquared, RBF, WhiteKernel, ConstantKernel


# x: 1D array of velocities (or channel), y: 1D array of T_A*, mask: True where data exist
def interp_harmonic(x, y, K_max=5):
    x = np.asarray(x); y = np.asarray(y)

# Detrend
    p = np.polyfit(x, y, 1)
    trend = np.polyval(p, x)
    yd = y - trend

# Estimate the period via Lomb-Scargle.
# First obtain an array of evenly spaced values from a quarter to a
# half of the data range.
    f = np.linspace(1 / (x.ptp() * 4), 1 / (x.ptp() / 2), 5000)  # broad, adjust as needed
    pxx = signal.lombscargle(x, yd[m] - yd[m].mean(), 2 * np.pi * f)
    P = 1 / f[np.argmax(pxx)]

# Determine the number of coefficients in the sine/cosine terms (K) by 
# Bayesian Information Criterion (BIC).
    best = None
    for K in range(1, K_max + 1):
        Phi = [np.ones_like(x[m])]
        Phi.append(x[m])
        for k in range(1, K + 1):
            Phi.append(np.cos(2 * np.pi * k * x[m] / P))
            Phi.append(np.sin(2 * np.pi * k * x[m] / P))
        Xmat = np.column_stack(Phi)
        beta, _, _, _ = linalg.lstsq(Xmat, y[m])
        resid = y[m] - Xmat @ beta
        sigma2 = (resid @ resid) / (len(resid) - Xmat.shape[1])
        bic = len(resid) * np.log(sigma2) + Xmat.shape[1] * np.log(len(resid))
        if (best is None) or (bic < best[0]):
            best = (bic, K, beta)

# Refit with chosen K on all points for predictions plus standard error.
    K = best[1]
    Phi_all = [np.ones_like(x), x]
    for k in range(1, K + 1):
        Phi_all.append(np.cos(2 * np.pi * k * x / P))
        Phi_all.append(np.sin(2 * np.pi * k * x / P))
    Xall = np.column_stack(Phi_all)
    beta, _, _, _ = linalg.lstsq(Xall[m], y[m])

# Find the covariance for standard error.  @ is matrix multiplication.
    resid = y[m] - Xall[m] @ beta
    sigma2 = (resid @ resid) / (len(resid) - Xall.shape[1])
    Cov = sigma2 * linalg.inv(Xall[m].T @ Xall[m])

# Standard error at x: is the diagonal (X Cov X^T)^0.5, the
# linear model covariance.  Find the predicted y (yhat).
    se = np.sqrt(np.sum(Xall * (Cov @ Xall.T).T, axis=1))
    yhat = Xall @ beta
    return yhat, se, P, K


def interp_gp(x, y, mask, P_hint=None):
    x = np.asarray(x).reshape(-1,1); y = np.asarray(y); m = np.asarray(mask)
    if P_hint is None:

# Form a crude period estimate.
        f = np.linspace(1 / (x.max()-x.min()), 8 / (x.max()-x.min()), 3000)
        pxx = signal.lombscargle(x[m,0], y[m]-y[m].mean(), 2 * np.pi * f)
        P_hint = 1 / f[np.argmax(pxx)]

    kernel = ConstantKernel(1.0) * ExpSineSquared(length_scale=1.0, \
                                   periodicity=P_hint, \
                                   periodicity_bounds=(0.5 * P_hint, 2 * P_hint)) * \
             RBF(length_scale=10.0) + RBF(length_scale=50.0) + WhiteKernel(noise_level=1e-4)
    gp = GaussianProcessRegressor(kernel=kernel, alpha=0.0, normalize_y=True, n_restarts_optimizer=5)
    gp.fit(x[m], y[m])
    y_mean, y_std = gp.predict(x, return_std=True)
    return y_mean, y_std, gp.kernel_


file = fits.open( '../work_wave2/T3_xycz_b33.fit' )
flux_2d = file[0].data
meta = file[0].header
w = WCS(meta, naxis=1, relax=False, fix=False)

i = 0
for flux in flux_2d:
    i += 1
    vel = w.wcs_pix2world(np.arange(len(flux)), 0)[0]
    mask = ~np.isnan(flux)
    yhat, se, P, K = interp_harmonic(flux, vel, mask)
    print( i, K )

