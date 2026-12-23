"""Two-magnon Bethe equations for the periodic XXZ chain, solved numerically.

With K = p1 + p2 = 2 pi n / L, periodicity gives exp(i p1 L) = A / A', where
A'/A = -(1 + e^{iK} - 2 Delta e^{i p2}) / (1 + e^{iK} - 2 Delta e^{i p1}).
Excitation energy: e2 = 2 Delta - cos p1 - cos p2.
"""
import numpy as np
from scipy.optimize import fsolve


def bethe_residual(p1, L, n, delta):
    K = 2 * np.pi * n / L
    s = 1 + np.exp(1j * K)
    return (np.exp(1j * p1 * L) * (s - 2 * delta * np.exp(1j * (K - p1)))
            + (s - 2 * delta * np.exp(1j * p1)))


def solve(L, n, delta, starts=24, seed=0):
    """Real and complex-conjugate solutions, without the unphysical p1 = p2 (mod 2 pi)."""
    K = 2 * np.pi * n / L
    f = lambda x: (lambda z: [z.real, z.imag])(bethe_residual(x[0] + 1j * x[1], L, n, delta))
    rng, found = np.random.default_rng(seed), {}
    guesses = [(a, b) for a in np.linspace(0, 2 * np.pi, starts, endpoint=False) for b in (0, .4, .9, 1.6)]
    for g in guesses:
        x, _, ok, _ = fsolve(f, np.array(g) + rng.normal(0, 1e-3, 2), full_output=True)
        p1 = x[0] + 1j * x[1]
        p2 = K - p1
        if ok != 1 or abs(bethe_residual(p1, L, n, delta)) > 1e-9:
            continue
        if abs(np.exp(1j * p1) - np.exp(1j * p2)) < 1e-4:
            continue  # wave function vanishes identically
        e = 2 * delta - np.cos(p1) - np.cos(p2)
        if abs(e.imag) < 1e-8:
            found[round(e.real, 7)] = (p1, p2)
    return dict(sorted(found.items()))


if __name__ == "__main__":
    from exact_diagonalisation import spectrum
    for L, delta in ((4, 0.5), (8, 0.5)):
        exact = spectrum(L, 2, delta)
        print(f"L = {L}, Delta = {delta}")
        for n in range(L):
            bethe = list(solve(L, n, delta))
            print(f"  n = {n}  Bethe {np.round(bethe, 5)}\n         exact {np.round(exact[n], 5)}")
