![Illustration: a chain of quantum spins](assets/banner.jpg)

# Bethe Ansatz for the XXZ spin chain

**Research internship, third year of the Bachelor in Physics.**
Mizaan Katchera · supervised by Jonathan Belletête · Laboratoire de Physique Théorique et Modélisation (LPTM), CY Cergy Paris Université · May to June 2023

[Report (PDF)](report/report.pdf)

The Heisenberg XXZ chain is a ring of quantum spins that interact with their nearest neighbours. The Bethe Ansatz solves it by writing the eigenstates as a superposition of plane waves.

## What the report covers

1. The XXZ Hamiltonian, written with ladder operators.
2. The energy of the state with all spins up.
3. The one-particle sector (one spin down) and its excitation energy, Δ − cos p.
4. The two-particle sector: scattering between the two particles and the Bethe equations.
5. A small numerical example with L = 4 and Δ = 1/2, solved in Python. The program is in [`special_case.py`](special_case.py).

## Correction (2026)

The numerical example in the report is wrong. Equations (35) and (36) swap the two amplitudes, and equation (38) has an extra factor i. The correct equation, with K = p₁ + p₂ = 2πn/L, is:

```
exp(i p1 L) = - (1 + exp(iK) - 2Δ exp(i p1)) / (1 + exp(iK) - 2Δ exp(i(K - p1)))
```

For L = 4, Δ = 1/2 and n = 1, it gives one excitation energy, 0.5, and not the six values of the report. The six energies of the two-particle sector come from all four values of n: -0.686, 0.5 (three times), 1 and 2.186.

[`verification/`](verification) solves the corrected equation and compares it with an exact diagonalisation. Both give the same energies for L = 4 and L = 8. The report itself is left as submitted.

![The energies from the Bethe equations match the exact ones for every momentum](assets/bethe.png)

## Files

| Path | Content |
|---|---|
| `report/report.pdf` | Full report |
| `verification/` | Corrected equations, checked by exact diagonalisation (2026) |
| `special_case.py` | Program of the numerical example |

Translated from French in 2026. The work itself is unchanged.
