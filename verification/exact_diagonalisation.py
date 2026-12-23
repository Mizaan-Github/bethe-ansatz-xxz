"""Exact diagonalisation of the periodic spin-1/2 XXZ chain.

H = -J sum_l [ (S+_l S-_{l+1} + S-_l S+_{l+1}) / 2 + Delta Sz_l Sz_{l+1} ],  J = hbar = 1

Energies are measured from the all-up state (E0 = -Delta L / 4). For each total
momentum K = 2 pi n / L, the spectrum of the sector with M flipped spins is returned.
"""
from itertools import combinations

import numpy as np


def sector_hamiltonian(L, M, delta):
    basis = list(combinations(range(L), M))
    index = {state: k for k, state in enumerate(basis)}
    H = np.zeros((len(basis), len(basis)))
    for state, k in index.items():
        down = set(state)
        for l in range(L):
            r = (l + 1) % L
            if (l in down) == (r in down):
                H[k, k] -= delta / 4
            else:
                H[k, k] += delta / 4
                flipped = tuple(sorted(down ^ {l, r}))
                H[index[flipped], k] -= 0.5
    return basis, index, H


def spectrum(L, M, delta):
    """Return {n: sorted excitation energies} for total momentum 2 pi n / L."""
    basis, index, H = sector_hamiltonian(L, M, delta)
    E0 = -delta * L / 4
    T = np.zeros_like(H)
    for state, k in index.items():
        T[index[tuple(sorted((x + 1) % L for x in state))], k] = 1
    out = {}
    powers = [np.linalg.matrix_power(T, j) for j in range(L)]
    for n in range(L):
        P = sum(np.exp(2j * np.pi * n * j / L) * powers[j] for j in range(L)) / L
        w, v = np.linalg.eigh(P)
        V = v[:, w > 0.5]
        out[n] = np.linalg.eigvalsh(V.conj().T @ H @ V) - E0 if V.size else np.array([])
    return out


if __name__ == "__main__":
    for n, energies in spectrum(4, 2, 0.5).items():
        print(f"K = 2 pi {n}/4 :", np.round(energies, 6))
