"""Refined Aganagic-Shakirov invariants of star plumbings (details section G).

Data and formulae (all at q = e(1/N), N = K + 2b, t = q^b, b = beta + 1):
  [n] = sin(pi n / N) / sin(pi / N)
  g_l = prod_{m<b} [l+b+m]/[l+b-m]                    (metric)
  P_j(x1,x2): monic Rogers polynomials, P_0 = 1, P_1 = x1 + x2,
              P_{j+1} = (x1+x2) P_j - d_j x1 x2 P_{j-1},
              d_j = [j][j+2b-1]/([j+b-1][j+b])
  dim_l = P_l(t^{1/2} q^l, t^{-1/2})
  S~_{l,mu} = q^{-l mu/2} (dim_l/g_l) P_mu(t^{1/2} q^l, t^{-1/2}),  S = S~/sqrt((S~^2)_{00})
  T_l = q^{-l^2/4} t^{-l/2}
  tau(K,b) = [sum_l T_l^{-e0} prod_legs(S T^{-a1} S T^{-a2} ... )_l / (g_l S_{0l})] / S_{00}
  tau_inv = kappa^{-V} tau,  kappa = e^{-2 pi i c_b/8},  c_b = K (2b+1)/N,  V = #vertices

The leg convention is the refined Seifert/star formula: each leg is a chain of
framings a1, a2, ... starting next to the central vertex, each vertex of the chain
contributing a matrix S.
"""
import numpy as np


def qf(x, N):
    return np.exp(2j * np.pi * np.asarray(x, dtype=float) / N)


def qbr(x, N):
    """[x] = sin(pi x/N)/sin(pi/N)."""
    return np.sin(np.pi * np.asarray(x, dtype=float) / N) / np.sin(np.pi / N)


def ring(K, b):
    """The genus-one refined data (S, T, g) in the linear normalisation."""
    N = K + 2 * b
    j = np.arange(K + 1, dtype=float)
    # metric g_l
    lg = np.zeros(K + 1)
    for i in range(K):
        lg[i + 1] = lg[i] + np.log(abs(qbr(i + 1, N) * qbr(i + 2 * b, N) /
                                     (qbr(i + b, N) * qbr(i + b + 1, N))))
    g = np.exp(lg)
    d = np.zeros(K + 1)
    if K >= 1:
        d[1:] = qbr(j[1:], N) * qbr(j[1:] + 2 * b - 1, N) / (qbr(j[1:] + b - 1, N) * qbr(j[1:] + b, N))

    def P_all(x1, x2):
        """P_j(x1,x2) for j = 0..K, vectorised over the array x1 (x2 fixed or same shape)."""
        x1 = np.asarray(x1, dtype=complex)
        out = np.zeros(x1.shape + (K + 1,), dtype=complex)
        out[..., 0] = 1.0
        if K >= 1:
            out[..., 1] = x1 + x2
        for m in range(1, K):
            out[..., m + 1] = (x1 + x2) * out[..., m] - d[m] * x1 * x2 * out[..., m - 1]
        return out

    dim = P_all(qf(b / 2.0, N), qf(-b / 2.0, N))
    Pm = P_all(qf(b / 2.0 + j, N), qf(-b / 2.0, N))
    St = qf(-np.outer(j, j) / 2.0, N) * (dim / g)[:, None] * Pm
    s00 = 1.0 / np.sqrt(St[0, :] @ St[:, 0])
    S = s00 * St
    T = qf(-j * j / 4.0 - b * j / 2.0, N)
    return dict(S=S, T=T, g=g, dim=dim, s00=s00, K=K, b=b, N=N)


def leg_vector(R, chain):
    """S T^{-a1} S T^{-a2} ... applied as a row vector to S_{0,.}."""
    S, T = R['S'], R['T']
    v = S[0, :].copy()
    for a in reversed(chain):
        v = (v * T ** (-a)) @ S
    return v


def nverts(legs):
    return 1 + sum(len(l) for l in legs)


def tau(K, b, e0, legs):
    """The refined invariant divided by S_{00}."""
    R = ring(K, b)
    pr = np.ones(K + 1, dtype=complex)
    for ch in legs:
        pr = pr * leg_vector(R, ch)
    z = np.sum(R['T'] ** (-e0) * pr / (R['g'] * R['S'][0, :]))
    return z / R['s00']


def kappa(K, b):
    N = K + 2 * b
    return np.exp(-2j * np.pi * K * (2 * b + 1) / (N * 8.0))


def tau_inv(K, b, e0, legs):
    return tau(K, b, e0, legs) * kappa(K, b) ** (-nverts(legs))


# ---------------------------------------------------------------- the five spheres

SPHERES = {
    'Sigma(2,3,5)': dict(e0=-2, legs=[[-2], [-2, -2], [-2, -2, -2, -2]], P=30),
    'Sigma(2,3,7)': dict(e0=-1, legs=[[-2], [-3], [-7]], P=42),
    'Sigma(2,3,11)': dict(e0=-2, legs=[[-2], [-2, -2], [-2, -2, -2, -2, -3]], P=66),
    'Sigma(2,3,13)': dict(e0=-1, legs=[[-2], [-3], [-7, -2]], P=78),
    'Sigma(2,5,7)': dict(e0=-1, legs=[[-2], [-5], [-4, -2]], P=70),
}


def components(name, s_irr, s_triv):
    """(label, Chern-Simons value, power of N) for each component of the fit."""
    P = SPHERES[name]['P']
    return [(m, -(m * m) / (4.0 * P), s_irr) for m in LABELS[name]] + [(0, 0.0, s_triv)]


LABELS = {
    'Sigma(2,3,5)': [1, 7],
    'Sigma(2,3,7)': [1, 5, 11],
    'Sigma(2,3,11)': [1, 5, 7, 13, 19],
    'Sigma(2,3,13)': [1, 5, 7, 11, 17, 23],
    'Sigma(2,5,7)': [1, 3, 9, 11, 13, 23],
}
