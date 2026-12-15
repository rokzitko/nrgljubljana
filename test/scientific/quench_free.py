"""Exact quench dynamics of a noninteracting (U=0) impurity on a tight-binding chain.

For a quadratic Hamiltonian H = sum_ab h_ab c_a^dagger c_b of one spin species, the
grand-canonical equilibrium state of h_i at temperature T (k_B = 1, chemical potential
zero) has the correlation matrix C_ab = <c_a^dagger c_b> = [f(h_i)]_ba, with f the Fermi
function. After a sudden quench to h_f at t=0,

    <c_a^dagger c_b>(t) = [exp(-i h_f t) C^T exp(i h_f t)]_ba,

so the occupation of orbital 0 is n_0(t) = u(t)^* C u(t), u(t) = exp(-i h_f t)[0, :]. Each spin
species gives an independent contribution. This module needs only NumPy and handles chains of
hundreds of sites, so it applies to the Wilson chains of NRG calculations.
"""

from __future__ import annotations

import numpy as np


def chain_matrix(epsilon_d: float, V: float, zeta, t) -> np.ndarray:
    """One-body matrix of the impurity (orbital 0) coupled by V to a chain with onsite zeta and hoppings t."""
    zeta = np.asarray(zeta, dtype=float)
    t = np.asarray(t, dtype=float)
    if zeta.ndim != 1 or len(zeta) == 0 or len(t) != len(zeta) - 1:
        raise ValueError("zeta must be a nonempty sequence and len(t) must equal len(zeta) - 1")
    diagonal = np.concatenate(([float(epsilon_d)], zeta))
    hopping = np.concatenate(([float(V)], t))
    return np.diag(diagonal) + np.diag(hopping, 1) + np.diag(hopping, -1)


def fermi_correlation(h: np.ndarray, T: float) -> np.ndarray:
    """Return f(h) = [exp(h/T) + 1]^{-1}, evaluated stably for T > 0."""
    if not T > 0:
        raise ValueError("T must be strictly positive")
    energies, vectors = np.linalg.eigh(h)
    occupations = 0.5 * (1.0 - np.tanh(energies / (2.0 * T)))
    return (vectors * occupations) @ vectors.T


def occupation(h_initial: np.ndarray, h_final: np.ndarray, T: float, times, orbital: int = 0) -> np.ndarray:
    """Return the occupation of one spin species of ``orbital`` at the given times after the quench."""
    h_initial = np.asarray(h_initial, dtype=float)
    h_final = np.asarray(h_final, dtype=float)
    if h_initial.shape != h_final.shape or h_initial.ndim != 2 or h_initial.shape[0] != h_initial.shape[1]:
        raise ValueError("h_initial and h_final must be square matrices of equal size")
    times = np.asarray(times, dtype=float)
    if times.ndim != 1:
        raise ValueError("times must be one-dimensional")
    if not T > 0:
        raise ValueError("T must be strictly positive")
    initial_energies, initial_vectors = np.linalg.eigh(h_initial)
    occupations = 0.5 * (1.0 - np.tanh(initial_energies / (2.0 * T)))
    energies, vectors = np.linalg.eigh(h_final)
    # d(t) = sum_j u_j(t) c_j with u(t)_j = sum_k V_0k exp(-i E_k t) V_jk, so n(t) = u^dag C u with
    # C = W f(E_i) W^T. Projecting u on the initial eigenmodes, n(t) = sum_m f_m |(W^T u)_m|^2: O(N^2) per time.
    overlap = initial_vectors.T @ vectors  # <initial mode m | final mode k>
    amplitudes = vectors[orbital, :]
    result = []
    for time in times:
        projected = overlap @ (amplitudes * np.exp(-1j * energies * time))
        result.append(float(np.sum(occupations * np.abs(projected) ** 2)))
    return np.array(result)


def loschmidt(h_initial: np.ndarray, h_final: np.ndarray, T: float, times) -> np.ndarray:
    """Thermal amplitude Tr[rho_i exp(i H_i t) exp(-i H_f t)] for one spin species, without scalar energy offsets.

    The grand-canonical trace is det(1 - f_i + f_i exp(i h_i t) exp(-i h_f t)). Work in the initial
    eigenbasis to avoid exponentiating large negative energies divided by T. Multiply amplitudes for
    independent spin species before taking the squared modulus.
    """
    h_i, h_f = np.asarray(h_initial), np.asarray(h_final)
    if h_i.shape != h_f.shape or h_i.ndim != 2 or h_i.shape[0] != h_i.shape[1]:
        raise ValueError("h_initial and h_final must be square matrices of equal size")
    if not T > 0:
        raise ValueError("T must be strictly positive")
    ei, vi = np.linalg.eigh(h_i)
    ef, vf = np.linalg.eigh(h_f)
    overlap = vi.conj().T @ vf
    f = np.exp(-np.logaddexp(0.0, ei / T))
    empty = np.diag(1.0 - f)
    result = []
    for t in times:
        evolution = (overlap * np.exp(-1j * ef * t)) @ overlap.conj().T
        result.append(np.linalg.det(empty + (f * np.exp(1j * ei * t))[:, None] * evolution))
    return np.array(result)


def rlm_wide_band(epsilon_initial: float, epsilon_final: float, Gamma: float, T: float, times,
                  cutoff: float = 2000.0) -> np.ndarray:
    """Occupation n(t) of a spinless resonant level in the wide-band limit after epsilon_initial -> epsilon_final.

    The hybridization Gamma (half width of the level) is unchanged. With the scattering states of
    the initial Hamiltonian, d(t) = sum_eps A(eps, t) gamma_eps and

        n(t) = (Gamma/pi) int f(eps) |B(eps, t)|^2 d eps,
        B = g_i e^{-(i eps_f + Gamma) t} + g_f [e^{-i eps t} - e^{-(i eps_f + Gamma) t}],
        g_{i,f}(eps) = 1/(eps - eps_{i,f} + i Gamma),

    (Anders and Schiller, PRB 74, 245113 (2006), Eqs. (49)-(51)). n(0) and n(infinity) are the
    equilibrium occupations 1/2 - arctan(eps/Gamma)/pi at T = 0. The integral is evaluated on
    eps in [-cutoff Gamma, max(0, 40 T)] with a grid that resolves the Lorentzians (spacing Gamma/400), the Fermi edge (T/4)
    and the oscillation e^{-i eps t} (spacing 0.3/t); the tail beyond -cutoff Gamma, where
    |B|^2 -> 1/eps^2, is added analytically. T = 0 is allowed.
    """
    if not Gamma > 0 or T < 0 or cutoff <= 0:
        raise ValueError("need Gamma > 0, T >= 0 and cutoff > 0")
    lower = -cutoff * Gamma
    integrate = getattr(np, "trapezoid", None) or np.trapz
    out = []
    for t in np.asarray(times, dtype=float):
        h = min(Gamma / 400.0, 0.3 / t) if t > 0 else Gamma / 400.0
        if T > 0:
            edge = 40.0 * T
            coarse = np.linspace(lower, -edge, int(np.ceil((-edge - lower) / h)) + 1)
            fine = np.linspace(-edge, edge, int(np.ceil(2 * edge / min(h, T / 4))) + 1)
            segments = [coarse, fine] if -edge > lower else [np.linspace(lower, edge, int(np.ceil((edge - lower) / min(h, T / 4))) + 1)]
        else:
            segments = [np.linspace(lower, 0.0, int(np.ceil(-lower / h)) + 1)]
        total = 0.0
        # Long segments are integrated in overlapping chunks to bound the memory.
        segments = [seg[k:k + 1_000_001] for seg in segments for k in range(0, max(len(seg) - 1, 1), 1_000_000)]
        for eps in segments:
            gi = 1.0 / (eps - epsilon_initial + 1j * Gamma)
            gf = 1.0 / (eps - epsilon_final + 1j * Gamma)
            decay = np.exp(-(1j * epsilon_final + Gamma) * t)
            b = gi * decay + gf * (np.exp(-1j * eps * t) - decay)
            f = 0.5 * (1.0 - np.tanh(eps / (2.0 * T))) if T > 0 else np.ones_like(eps)
            total += integrate(f * np.abs(b) ** 2, eps)
        out.append(Gamma / np.pi * (total + 1.0 / (-lower)))
    return np.array(out)
