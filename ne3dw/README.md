# Ne 2p (e,2e) — DWBA code with a PCI factor (first step towards 3DW)

`ne2p_3dw.f90` (+ `coulfg.f`, the Coulomb-function routine taken from Ne2p-37-DW.for). Atomic units.

## Model
**Name.** This is the distorted-wave Born approximation (DWBA: all three continuum electrons are distorted waves)
with the electron–electron repulsion (PCI) applied only as a factor on |T|² (Gamow or Ward–Macek). It is NOT the full
3DW of Madison et al., where the Coulomb factor C_ee(r12) is inside the T-matrix integral (6D). With `ipci=0` it is
the plain DWBA; with `ipci=2` it is what Madison calls the 3DW in the Ward–Macek approximation. Below, "3DW" in the
file names and figures means this DWBA+PCI-factor model.

T = ⟨χs⁻(r1) χe⁻(r2) | 1/r12 − u2(r1) | φ2p(r2) χi⁺(r1)⟩, PCI factor on |T|².
- Incident and scattered electrons: distorted waves in the static potential of neutral Ne (`iproj=1`), or plane
  waves (`iproj=0`).
- Ejected electron: distorted wave in the static potential of Ne⁺ (asymptotic charge 1).
- u2: static potential of the active 2p electron (frozen core, V − U_i = 1/r12 − u2).
- Partial waves as in Madison & Al-Hagan / Chaluvada thesis Eqs. 22, 37–48: χ⁻* carries (−i)^l e^{+i(σ_l+δ_l)}.
- Projectile partial waves l ≤ `lproj` are summed; the rest is added exactly with the closed-form plane-wave
  Born term ("Born subtraction"): T = T_B + Σ_{li,ls≤L} [T_DW − T_PW], with T_B = (4π/K²)[M(K) − ρ2(K) M(0)].
- PCI: `ipci` = 0 none, 1 Gamow factor N_ee, 2 Ward–Macek (N_ee |1F1(iγ,1,−2ik12 r_ave)|²; total energy in a.u.).
- TDCS = Σ_{m0} 2 (ks ke/ki) |T|²/(2π)⁵ × PCI (the 6 electrons of 2p, no exchange).
- Orbitals: Clementi–Roetti (the same as in Ne2p-37-DW.for). The 2p norm on the grid is 0.99999.

## Compile / run
```
gfortran -O2 -ffree-line-length-none ne2p_3dw.f90 coulfg.f -std=legacy -o ne2p_3dw
./ne2p_3dw          # reads ne3dw.inp
```
Input file `ne3dw.inp` (namelist):
```
&inp es_fix=500.d0, ee=74.d0, ths=6.d0, phs=180.d0, lproj=45, lej=16, iproj=1, ipci=1,
     nang=73, ath0=0.d0, ath1=360.d0, rmax=60.d0, h=0.005d0, outfile='ne.dat' /
```
`ei` (incident energy) or `es_fix` (fixed scattered energy), `ee`, `eio` = 21.6 eV. Output columns: θe, TDCS (3DW),
TDCS (plane-wave projectile + DW ejected, with the same PCI), PCI factor.
`icheck=1` (with `iproj=0`): partial-wave plane-wave sum vs closed-form Born. `icheck=2`: Coulomb limit of the
ejected waves.

## Checks
| check | result |
|---|---|
| Partial-wave PW sum (L=90) vs closed-form Born, K = 1.66 | ratio 1.000–1.004 (phase < 0.005 rad) |
| Ejected DW with V = −1/r vs Coulomb F_l | max diff 1e-9–4e-11 (l ≥ 1), 3e-5 (l = 0); θ_l = σ_l |
| Convergence in lproj (20→45 at 150 eV, 30→60 at 500 eV) | < 2e-7 |

## First results (`runs/`, figure `ne2p_3dw_results.png`)
| kinematics | PCI | 3DW binary / recoil (R/B) | PW projectile (R/B) |
|---|---|---|---|
| Ei=150, Ee=10, θs=5° | Gamow | 70° / 210° (1.31) | 1.43 |
| Es=500, Ee=37, θs=6° | Gamow | 65° / 245° (0.49) | 0.41 |
| Es=500, Ee=74, θs=6° | Gamow | 55° / 240° (0.38) | 0.29 |

- Projectile distortion lowers the binary peak by 13–18 % and moves the recoil peak 5–20° to larger angles.
- With the ejected electron as an exact distorted wave, the Ne recoil peak is large (R/B 0.3–0.5 at Es = 500 eV).
  For comparison, M3CWZ for NH3 3a1 at the same kinematics gives R/B ≈ 0.08.

## Not yet included
Exchange (direct amplitude only), exchange-distortion and polarization potentials, exact (6D) PCI.
Not yet compared with experiment.

# True 3DW (`ne2p_3dw_true.f90`)
Exact Coulomb factor C(r12) inside the T-matrix (Madison 3DW; thesis Eq. 8):
T3DW = T_DWBA + ∫∫ X(r1) [C*(r12) − 1] (1/r12 − u2(r1)) Y(r2), computed for r1 < rbox (smooth taper to rbox),
with [C* − 1] = (C0 − 1) + [C*(r12) − C0] (exact multipole part + bounded 6D quadrature).
1F1(iγ,1,−iξ) from Kummer's ODE (RK4), checked against the series to 1e-8.
Compile: `gfortran -O3 -march=native -fopenmp -ffree-line-length-none ne2p_3dw_true.f90 coulfg.f -std=legacy -o ne2p_3dw_true`.
Extra input: `i3dw=1, rbox=20, lg=24, lpd=30, n2t=20, n2p=40, ng2=6, dr1=0.25, ftap=0.5`. About 30 s per angle on 4 cores.
Output columns: θe, TDCS 3DW, DWBA (no PCI), DWBA×Gamow, PW projectile + DW ejected + exact PCI, |C0|².

Checks: (icheck=3, C→1) box route reproduces T_DWBA to 0.1–0.3 %; grids (r2, r1, lg) < 0.1 %; rbox 20→30 0.5 %;
taper 0.3–0.7 ≤ 1 %.

Results vs digitized data (`elmir_ne/ne_true3dw_vs_exp.png`):
| case | 3DW binary / recoil | model/exp binary, recoil |
|---|---|---|
| Es=500, Ee=74, θs=6° | 0.198 at 50° / 0.072 at 230° | 0.53, 0.38 |
| E0=150, Ee=10, θs=15° | 0.20 / 0.15 | 0.07, 0.07 (data probably not θs=15°) |
| E0=150, Ee=10, θs=5° | 0.87 at 70° / 1.29 at 210° | 0.30, 0.57 |
Exchange not included yet.
