# Conventions

The spatial dimension is d = 3 − 2ε. The time powers at both vertices include the shift δε. All expansions are at fixed generic δ. Take singular kinematic limits analytically before numerical substitution.

For the master integrals, u = E₂/E₁ and v = p/E₂ with 0 < u,v < 1. GPL[{a1,...,an},z] represents the Goncharov polylogarithm G(a1,...,an;z) of Section 6. This is a formal symbol. The master files use the normalized loop measure of Section 4, including the Euler factor. The separate time-transform Gamma factors for the mixed component enter the SK sum.

For the three reduced sums, E1 and E2 denote energies in units of p on the branch E1 > E2 > 1. For the reverse energy ordering exchange the energies. Use the limiting expressions for on-shell kinematics. The overall correlator normalization is factored out as in Section 8.

To restore the scale at fixed ratios, multiply the Laurent series by the following factor **before** expanding again.

| Series | Factor in Wolfram syntax |
| --- | --- |
| Both master vectors | `p^(-2 (1+delta) ep)` |
| phi4 | `p^(-1-2 (1+delta) ep)` |
| phi3 | `p^(1-2 (1+delta) ep)` |
| chi3 | `p^(3-2 (1+delta) ep)` |

Here ep stands for ε. For example, if q is the association from phi4.m, its finite term at general p is obtained from

```wl
Series[p^(-1-2 (1+delta) ep) (q[-1]/ep + q[0]), {ep,0,0}]
```
