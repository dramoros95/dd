# Check of the distorted-wave code Ne2p-37-DW.for (Coulomb limit)

Test: put the distorting potential to pure Coulomb, V(r) = -1/r. The partial-wave matrix element `t2pDW`
(Numerov wave, l <= 14, matched at d = 10) must then equal the code's analytic Coulomb-wave matrix element
`t2p` times one constant, for every momentum p, ejection direction and m.
16 values of p and ejection angle, m = 0 and 1 (Ne 2p, Ee = 10 eV).

| phase factor of partial wave l | ratio t2pDW / t2p | relative spread |
|---|---|---|
| original: (-i)^l conj(qN), no Coulomb phase | 0.67 + 0.56i | **50 %** (wrong) |
| (-i)^l qN e^{+i sigma_l} | 1.0000 | 0.01 % |
| (-i)^l conj(qN) e^{+i sigma_l} | 1.0000 | 0.01 % |
| (-i)^l qN e^{-i sigma_l} | - | 125 % |
| (-i)^l conj(qN) e^{-i sigma_l} | - | 125 % |

- The original code does not include the Coulomb phase sigma_l (the function `asigma` exists but is never called).
  The relative phases of the partial waves are wrong, so the angular distribution is wrong, even in the Coulomb limit.
- In the Coulomb limit delta_l = 0, so this test cannot tell qN from conj(qN). qN = (F + C(G+iF))/u(d) contains
  e^{+i delta_l}, and the final state chi^-* needs e^{+i(sigma_l + delta_l)}. The correct factor is therefore
  **(-i)^l qN e^{+i sigma_l}** (variant 1).
- The same correction is needed in `TSDW` (scattered electron).

Files: `test_coulomb_limit.f` (driver), `ne2p_dw_functions_with_variants.f` (the original functions + `t2pFX`
with the 4 variants, switch `ivar` in COMMON /cv/).
Compile: `gfortran -O2 -std=legacy -ffixed-line-length-none test_coulomb_limit.f ne2p_dw_functions_with_variants.f`
