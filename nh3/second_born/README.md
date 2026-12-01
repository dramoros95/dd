# M3CWZ + second Born (closure): first results for NH3

Code: `../nh3_b2.for`, a copy of `nh3_opt_claude.for` with the switch `ib2`. Theory: `../theory_second_born.md`.
Kinematics: Ei = 500 eV, Ee = 74 eV, θs = 6°, coplanar geometry. The 1e cross sections are for one component (1ex).

## What was added
- `FFQ`: the ejected-electron form factor F(Q) = ⟨φe|e^{iQ·r}|R_g Y_lμ⟩ for every channel and angle. It is the same
  quantity as `tfv+qsm` in the main loop (analytic Z=1 part + numerical Z(r) part), evaluated at any Q.
- Plane-wave first Born: f_B1 = −(2/K²)[F(K) − F(0)].
- Second Born with closure: f_B2 = (2/π²) ∫d³q [F(K)+F(0)−F(K_i)−F(K_f)] / [(q²−p0²−i0) K_i² K_f²],
  with p0² = ki² − 2w̄. The pole is treated by subtraction (principal value) + iπ residue.
- M3CWZ + B2 = T1/√π + c·f_B2. Here c is a single complex constant fitted between T1/√π and f_B1 over all channels and
  angles. It fixes the relative normalization and the phase convention.
- Input file `b2.inp` (optional): `ib2 wbar(eV) nqg`. Output file `b2_<orb>_..._w<10*wbar>.dat` with the columns:
  angle, M3CWZ, PWB1, PWB1+B2, M3CWZ+c·B2.

## Checks
| check | result |
|---|---|
| `ib2=0` vs stored 3a1 results | identical (max relative diff. 1.5e-10) |
| q grid, 4 / 6 / 8 points per panel | binary peak 0.09803 / 0.09820 / 0.09820: converged to < 0.1 % |
| M3CWZ ≈ c × PW first Born? | fit residual 1.6 % (3a1), 1.6 % (1e), 12 % (2a1) |
| w̄ = IP vs 2×IP (3a1) | binary-peak increase +10 % vs +6 %; recoil +4 % vs +11 % |

Not yet tested: the cut-off qmax = 3ki (the tail is expected to be small), and the H(1s) benchmark.

## Results (w̄ = IP of the orbital)
| orbital | binary peak M3CWZ → +B2 | binary height | recoil peak height | recoil/binary |
|---|---|---|---|---|
| 3a1 | 54.0° → 51.0° | +10 % | +4 % | 0.081 → 0.076 |
| 1e  | 51.7° → 49.2° | +12 % | +5 % | 0.055 → 0.052 |
| 2a1 | 44.2° → 39.5° | +39 % | +16 % | 0.181 → 0.150 |

Figures: `b2_3a1.png`, `b2_1e.png`, `b2_2a1.png` (left: M3CWZ ± B2; right: plane-wave Born ± B2).

## What this means
1. The second-order term is a correction of 5–40 %. It increases the binary peak more than the recoil peak, and moves
   the binary peak by 2.5–5° to **smaller** angles.
2. It therefore does **not** explain the recoil deficit (model 5–10× too small). The recoil/binary ratio even goes down
   slightly. It also does not explain the shift of the thesis BBK binary peak to larger angles (≈65°).
3. The M3CWZ amplitude is almost the plane-wave first-Born amplitude times a constant (residual 1.6 % for 3a1 and 1e).
   The projectile Coulomb waves change the shape very little at 500 eV; the shape comes from the ejected wave Z(r)
   and from the PCI Gamow factor.
4. Limits: closure with one w̄ (results depend on it by a few %); plane-wave projectile in T2; PCI in T2 only through
   the Gamow factor; frozen core with the point charge −1 for the projectile–core interaction (as `isr=0`).
