#!/usr/bin/env python3
"""Classical double-gate Poisson reference with Boltzmann or Fermi-Dirac charge."""

from dataclasses import dataclass

import numpy as np

KB_EV = 8.617333262145e-5
H2_2M0 = 0.0380998211
QE0 = 18.09512818
Q_E = 1.602176634e-19
EPS_SI = 11.7
EPS_OX = 3.9
D_EC = 3.1

_HERM_X, _HERM_W = np.polynomial.hermite.hermgauss(128)
_FD_LOG_WEIGHT = np.log(_HERM_W) + 2.0 * np.log(np.abs(_HERM_X)) + _HERM_X**2


def effective_dos_nm3(temperature):
    kt = KB_EV * temperature
    md = 6.0 ** (2.0 / 3.0) * np.cbrt(0.916 * 0.19 * 0.19)
    return 2.0 * (md * kt / (4.0 * np.pi * H2_2M0)) ** 1.5


def fermi_dirac_half(eta):
    eta = np.asarray(eta, dtype=float)
    out = np.empty_like(eta)
    low = eta < -30.0
    out[low] = np.exp(eta[low])
    if np.any(~low):
        z = _HERM_X[None, :]**2 - eta[~low, None]
        log_terms = _FD_LOG_WEIGHT[None, :] - np.logaddexp(0.0, z)
        out[~low] = 2.0 * np.sum(np.exp(log_terms), axis=1) / np.sqrt(np.pi)
    return out


@dataclass
class ClassicalPoint:
    vg: float
    ns_cm2: float
    centroid_nm: float
    iterations: int
    converged: bool
    residual_v: float
    max_eta: float


def _factor_poisson(eps_h, dz):
    m = eps_h.size - 1
    d = np.empty(m)
    e = np.empty(m - 1)
    for i in range(m):
        d[i] = (eps_h[i] + eps_h[i + 1]) / dz**2
        if i < m - 1:
            e[i] = -eps_h[i + 1] / dz**2
    cp = np.zeros(m)
    pivots = np.empty(m)
    cp[0] = e[0] / d[0]
    pivots[0] = d[0]
    for i in range(1, m):
        pivots[i] = d[i] - e[i - 1] * cp[i - 1]
        if i < m - 1:
            cp[i] = e[i] / pivots[i]
    return e, cp, pivots


def _solve_factored(e, cp, pivots, rhs):
    m = rhs.size
    dp = np.empty(m)
    x = np.empty(m)
    dp[0] = rhs[0] / pivots[0]
    for i in range(1, m):
        dp[i] = (rhs[i] - e[i - 1] * dp[i - 1]) / pivots[i]
    x[-1] = dp[-1]
    for i in range(m - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def solve_classical(vg, tsi_nm=5.0, tox_nm=1.5, temperature=300.0,
                    statistics="boltzmann", dz_nm=0.05, max_iter=500,
                    tol=1e-6):
    length = tsi_nm + 2.0 * tox_nm
    intervals = int(round(length / dz_nm))
    if abs(intervals * dz_nm - length) > 1e-10:
        raise ValueError("the stack thickness must be an integer multiple of dz_nm")
    n = intervals + 1
    z = np.arange(n) * dz_nm
    silicon = (z >= tox_nm - 1e-12) & (z <= tox_nm + tsi_nm + 1e-12)
    ec = np.where(silicon, 0.0, D_EC)
    eps = np.where(silicon, EPS_SI, EPS_OX)
    eps_h = 0.5 * (eps[:-1] + eps[1:])
    e, cp, pivots = _factor_poisson(eps_h, dz_nm)
    nc = effective_dos_nm3(temperature)
    kt = KB_EV * temperature
    phi = np.full(n, vg)
    density = np.zeros(n)
    alpha = 0.1
    previous_delta = 0.0
    previous_sign = 0
    previous_node = -1
    converged = False
    residual = np.inf

    for iteration in range(1, max_iter + 1):
        eta = (phi[1:-1] - ec[1:-1]) / kt
        if statistics == "boltzmann":
            density[1:-1] = nc * np.exp(np.clip(eta, -250.0, 4.0))
        elif statistics == "fermi_dirac":
            density[1:-1] = nc * fermi_dirac_half(eta)
        else:
            raise ValueError(f"unknown statistics: {statistics}")

        rhs = -QE0 * density[1:-1]
        rhs[0] += eps_h[0] * vg / dz_nm**2
        rhs[-1] += eps_h[-1] * vg / dz_nm**2
        phi_new = np.full(n, vg)
        phi_new[1:-1] = _solve_factored(e, cp, pivots, rhs)
        delta_nodes = np.abs(phi_new[1:-1] - phi[1:-1])
        node = int(np.argmax(delta_nodes)) + 1
        residual = float(delta_nodes[node - 1])
        if residual < tol:
            phi[1:-1] = phi_new[1:-1]
            converged = True
            break

        sign = 1 if phi_new[node] > phi[node] else -1
        if iteration > 1:
            oscillates = node == previous_node and sign != previous_sign
            if oscillates or residual > previous_delta:
                alpha = max(alpha * 0.5, 1e-3)
            else:
                alpha = min(alpha * 1.1, 0.1)
        previous_delta = residual
        previous_sign = sign
        previous_node = node
        update = np.clip(phi_new[1:-1] - phi[1:-1], -0.25, 0.25)
        phi[1:-1] += alpha * update

    ns_cm2 = float(np.sum(density) * dz_nm * 1e14)
    weights = np.sum(density)
    distance = np.minimum(np.abs(z - tox_nm), np.abs(z - (tox_nm + tsi_nm)))
    centroid = float(np.sum(density * distance) / weights) if weights else 0.0
    max_eta = float(np.max((phi[1:-1] - ec[1:-1]) / kt))
    return ClassicalPoint(vg, ns_cm2, centroid, iteration, converged,
                          residual, max_eta)


def solve_sweep(vgs, tsi_nm=5.0, temperature=300.0, statistics="boltzmann"):
    points = [solve_classical(float(vg), tsi_nm=tsi_nm, temperature=temperature,
                              statistics=statistics) for vg in vgs]
    ns = np.array([point.ns_cm2 for point in points])
    cgg = Q_E * np.gradient(ns * 1e4, np.asarray(vgs, dtype=float))
    return points, cgg
