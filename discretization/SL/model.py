"""Polynomial baths and their continuum impurity spectra."""

import numpy as np

GAUSSIAN_FACTOR = 2


def coefficients(bath, scale, phase):
    """Return the coefficients of Gamma in ascending powers of omega / D."""
    if bath in ("two-orbital", "constant-phase"):
        mixing = 0.4
        if bath == "constant-phase":
            mixing *= np.exp(1j * phase)
        constant = [[1, mixing], [np.conj(mixing), 1]]
        linear = [[-0.15, -0.1 * mixing], [-0.1 * np.conj(mixing), 0.2]]
        quadratic = np.diag([-0.5, -0.4])
    elif bath == "three-orbital":
        constant = [[1, 0.25, 0.16], [0.25, 1, -0.14], [0.16, -0.14, 1]]
        linear = [[0.12, 0.20j, -0.06], [-0.20j, -0.18, 0.04 - 0.10j],
                  [-0.06, 0.04 + 0.10j, 0.08]]
        quadratic = np.diag([-0.20, -0.25, -0.30])
    else:
        raise ValueError(f"Unknown polynomial bath {bath!r}")
    return scale * np.array([constant, linear, quadratic])


def gamma_at(coeffs, x):
    x = np.asarray(x)[..., None, None]
    return coeffs[0] + x * (coeffs[1] + x * coeffs[2])


def write_gamma(directory, coeffs, band):
    positive = np.unique(np.r_[np.linspace(0.002, 1, 500), np.geomspace(1e-14, 0.01, 129)])
    x = np.r_[-positive[::-1], positive]
    gamma = gamma_at(coeffs, x)
    for i, j in np.ndindex(gamma.shape[1:]):
        name = directory / f"Gamma_{i + 1}{j + 1}"
        np.savetxt(f"{name}-re.dat", np.column_stack((band * x, gamma[:, i, j].real)), fmt="%.17g")
        if np.iscomplexobj(coeffs) and i != j:
            np.savetxt(f"{name}-im.dat", np.column_stack((band * x, gamma[:, i, j].imag)), fmt="%.17g")


def plotting_mesh(band, temperature):
    sigma = GAUSSIAN_FACTOR * temperature
    # The final pass updates |omega| < 100 sigma. Resolve its quadrature
    # throughout that region and six standard deviations beyond it.
    stop = min(0.999 * band, 106 * sigma)
    steps = max(1, int(np.ceil(4 * (stop / sigma))))
    central = np.linspace(0.0, stop, steps + 1)[1:]
    positive = band * np.r_[np.geomspace(1e-6, 1e-4, 120), np.linspace(1e-4, 0.12, 1200),
                            np.geomspace(0.12, 0.999, 256)]
    innermost = min(positive[0], temperature / 32)
    positive = np.unique(np.r_[innermost, central, positive])
    return np.r_[-positive[::-1], 0.0, positive]


def continuum(freq, eps, coeffs, band):
    """Exact continuous spectral density inside the hard band."""
    x = freq / band
    gamma = gamma_at(coeffs, x)
    logarithm = (np.log1p(x) - np.log1p(-x))[:, None, None]
    shift = (gamma * logarithm - 2 * (coeffs[1] + x[:, None, None] * coeffs[2])) / np.pi
    green = np.linalg.inv(freq[:, None, None] * np.eye(len(eps)) - np.diag(eps) - shift + 1j * gamma)
    return green @ gamma @ green.conj().swapaxes(1, 2) / np.pi
