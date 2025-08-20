import sys
import getopt
import numpy as np
import shutil
from scipy import signal, linalg
from astropy.io import fits
from astropy.wcs import WCS
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ExpSineSquared, RBF, WhiteKernel, ConstantKernel

def interp_harmonic(x, y, m, K_max=15):
    """
    interp_harmonic(x, y, m)

    Trigonometric interpolation

    Parameters
    ----------
    x : array_like
        One-dimensional spectral co-ordinates
    y : array_like
        One-dimensional spectrum T_A* data values
    m : array_of_bool
        One-dimensional mask where corresponding bad elements of
        y are flagged as False, and good values in y are set to True.

    Returns
    -------
    yhat: array of float64
       Predicted data value at each velocity
    se: array of float64
       Standard error at each velocity
    P: float64
       Strongest period from Lomb-Scargle periodogram
    K: integer The number of sine plus cosine coefficients (max is 15)

    Notes
    -----

    All three supplied arrays should have the same dimension,

    Written by GPT5 under instructions from Glenn White,

    """

    x = np.asarray(x); y = np.asarray(y)

# Detrend the baseline.
    p = np.polyfit(x, y, 1)
    trend = np.polyval(p, x)
    yd = y - trend

# Estimate the period via a Lomb-Scargle periodogram.
# First obtain an array of evenly spaced values from a quarter to a
# half of the data range. nel is the number of good values.
    nel = np.ma.compressed(x[m]).size
    f = np.linspace(1 / (x.ptp() * 4), 1 / (x.ptp() / 2), nel)
    pxx = signal.lombscargle(x[m], yd[m] - yd[m].mean(), 2 * np.pi * f)
    P = 1 / f[np.argmax(pxx)]

# Determine the number of coefficients in the sine/cosine terms (K) for the
# best-fitting Fourier series by the Bayesian Information Criterion (BIC).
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

# Refit with the chosen number of coefficients on all points for
# predictions in the missing region.  Use a least-squares solution
# to the linear matrix equation Xall @ y = beta.
    K = best[1]
    Phi_all = [np.ones_like(x), x]
    for k in range(1, K + 1):
        Phi_all.append(np.cos(2 * np.pi * k * x / P))
        Phi_all.append(np.sin(2 * np.pi * k * x / P))
    Xall = np.column_stack(Phi_all)
    beta, _, _, _ = linalg.lstsq(Xall[m], y[m])

# Find the covariance for standard error.  @ is matrix multiplication.
# linalg.inv inverts the matrix product of the coefficient matrix and
# its trnspose.
    resid = y[m] - Xall[m] @ beta
    sigma2 = (resid @ resid) / (len(resid) - Xall.shape[1])
    Cov = sigma2 * linalg.inv(Xall[m].T @ Xall[m])

# The standard error at x is the diagonal (X Cov X^T)^0.5, the
# linear model covariance.  Find the predicted y (yhat).
    se = np.sqrt(np.sum(Xall * (Cov @ Xall.T).T, axis=1))
    yhat = Xall @ beta
    return yhat, se, P, K


def interp_gp(x, y, mask, P_hint=None):
    x = np.asarray(x).reshape(-1,1); y = np.asarray(y); m = np.asarray(mask)
    if P_hint is None:

# Form a crude Lomb-Scargle period estimate.
        nel = np.ma.compressed(x[m]).size
        f = np.linspace(1 / (x.max() - x.min()), 8 / (x.max() - x.min()), nel)
        pxx = signal.lombscargle(x[m,0], y[m] - y[m].mean(), 2 * np.pi * f)
        P_hint = 1 / f[np.argmax(pxx)]

    kernel = ConstantKernel(1.0) * ExpSineSquared(length_scale=1.0, \
                                   periodicity=P_hint, \
                                   periodicity_bounds=(0.5 * P_hint, 2 * P_hint)) * \
             RBF(length_scale=10.0) + RBF(length_scale=50.0) + WhiteKernel(noise_level=1e-4)
    gp = GaussianProcessRegressor(kernel=kernel, alpha=0.0, normalize_y=True, n_restarts_optimizer=5)
    gp.fit(x[m], y[m])
    y_mean, y_std = gp.predict(x, return_std=True)
    return y_mean, y_std, gp.kernel_



def main(argv):

# Set global variables associated with command-line options.
    global debug
    debug = False
    infile = 'T3_xycz_b33fl.fit'
    outfile = 'wave_fitted.fit'

# Obtain the command-line arguments, if present.
    argv = sys.argv[1:]
    try:
        opts, args = getopt.getopt(argv, "di:o:",\
                                   ["debug", "input=", "output="])
    except getopt.GetoptError:
        sys.exit('Error getting options. The command line is:\n'  +
                 'glenn.py [--debug] [--input] [--output]')
    for opt, arg in opts:
        if opt in ( "-d", "--debug" ):
            debug = True
        if opt in ( "-i", "--input" ):
            infile =  arg
        if opt in ( "-o", "--output" ):
            outfile = arg

# Obtain the array of spectra along each scan row.
    if debug:
       print('Input file: ', infile)
       print('Output file: ', outfile)

    hdui = fits.open(infile)
    flux_2d = hdui[0].data

# Extract the WCS from the FITS headers,
    meta = hdui[0].header
    w = WCS(meta, naxis=1, relax=False, fix=False)

# Form a mask that sets the bad values (NaN is the FITS file)
# to False.
    mask_2d = ~np.isnan(flux_2d)

# Copy the data replacing the bad values with zero to avoid
# the linarg SVD from complaining.
    nmflux_2d = np.nan_to_num(flux_2d)
    fitted_flux = np.copy(flux_2d)

# Loop through all the scan rows.
    i = 0
    for flux in nmflux_2d:
        mask = mask_2d[i,:]
        if ( flux[mask].size > 0 ):
            vel = w.wcs_pix2world(np.arange(len(flux)), 0)[0]

            yhat, se, P, K = interp_harmonic(vel, flux, mask)
            if debug:
                print(f"{P:.2f}", i, K)

            fitted_flux[i] = yhat

        i += 1

# Update the data array in output FITS file.
    shutil.copy(infile, outfile)
    hduo = fits.open(outfile, mode='update')
    hduo[0].data = fitted_flux
    hduo.flush()
    hduo.close()
    hdui.close()


if __name__ == '__main__':
     main (sys.argv[1:])
