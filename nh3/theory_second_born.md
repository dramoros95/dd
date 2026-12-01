# Second-order (second Born) term for the M3CWZ model of NH3 (e,2e)

Theory note only; the code changes go in separate files. Atomic units throughout.
Template: Dal Cappello, Champion, Kada & Mansouri, PRA 83, 062716 (2011), Eq. (8),
rewritten here for single ionization.

## 1. Amplitude

T = T1(M3CWZ) + T2

- T1 is the present first-order amplitude, unchanged: Coulomb waves with variable charge Z(r)
  for the incident, scattered and ejected electrons, PCI factor C_ab, and Moccia one-centre orbitals.
- T2 is the second-order term: the projectile interacts twice with the target
  (electron or nucleus at each step).

## 2. Second-order term with closure

The intermediate projectile is a plane wave of momentum q. The sum over intermediate target
states is closed with an average excitation energy w̄:

T2 = (C/π²) ∫ d³q  N_ab · F(q) / [ (q² − p² − iε) K_i² K_f² ]

- K_i = k_i − q,  K_f = q − k_s,  K_i + K_f = K (the momentum transfer)
- p² = k_i² − 2w̄
- N_ab = Gamow factor of the PCI, the same one as in T1
- C = the normalization of T1, so that T1 and T2 add coherently

With one active electron and the core frozen, the interaction operator for each step is
(e^{iQ·r} − 1). The term −1 is the projectile–nucleus interaction (screened core + nucleus,
net charge seen by the active electron). Therefore:

F(q) = ⟨φ_e| (e^{iK_f·r} − 1)(e^{iK_i·r} − 1) |φ₀⟩
     = M(K) − M(K_i) − M(K_f) + M(0)

where M(Q) = ⟨φ_e⁻| e^{iQ·r} |φ₀⟩ is the ejected-electron form factor with the M3CWZ ejected
wave Z(r). **It is the same routine as in T1**, evaluated at other momenta.
The −M(K_i) − M(K_f) + M(0) terms describe a projectile–nucleus collision before or after the
ionization. This is the mechanism the first order does not have.

## 3. Points specific to M3CWZ

1. **Double counting.** In T1, the variable-charge incident and scattered waves already contain
   part of the projectile–ion interaction to all orders. T2 uses plane waves, so its
   projectile–nucleus part partly overlaps with T1. At 500 eV, η_s = 1/k_s ≈ 0.16, so the
   overlap is small. It is controlled by test 4 below.
2. **PCI.** C_ab is kept exactly in T1. In T2 it is replaced by its Gamow factor N_ab, as Dal
   Cappello et al. do; the full C_ab would need one more 3D Fourier transform for each q.
3. **Orientation average.** T2 is linear in the orbital, like T1. So the analytic average
   Σ_l Σ_m |T1_lm + T2_lm|² / (2l+1) stays exact, provided T2 is computed for each (l,m)
   component of the orbital.
4. **Non-orthogonality.** φ_e and φ₀ are not orthogonal, so M(0) ≠ 0 and F does not vanish
   when K_i → 0 or K_f → 0. The singularity 1/(K_i² K_f²) is still integrable in 3D, but the
   q grid must be refined around q = k_i and q = k_s.

## 4. Numerics

- **Pole.** 1/(q² − p² − iε) = PV + iπ δ(q² − p²): a principal value in |q| plus the
  on-shell angular integral at |q| = p.
- **Grids.** In |q|: 0 to about 2k_i, split at p, with a subtraction at the pole. In angles:
  Gauss–Legendre in cos θ_q and in φ_q. Estimate: 30 × 16 × 16 ≈ 8000 values of M(Q) per
  kinematic point.
- **Cost.** M(Q) is tabulated once on a (|Q|, θ_Q, φ_Q) grid for each (l,m) and interpolated.
- **w̄.** Scanned from the ionization potential of the orbital (10.9 eV for 3a1) to about twice
  that value. The results must be shown with that sensitivity.
- **Switch:** `ib2 = 0` gives first order only; `ib2 = 1` gives T1 + T2.

## 5. Validation

1. `ib2 = 0` reproduces the stored M3CWZ results exactly.
2. H(1s) with Z = 1 and plane waves: compare with the second Born results of Byron,
   Joachain & Piraux, J. Phys. B 13, L673 (1980).
3. Convergence of T2 with the q grid (±5 %) and stability of the pole treatment
   (choice of the subtraction point).
4. Double counting: compare T1 with plane-wave projectiles + T2 against M3CWZ T1 + T2.
5. NH3 at Ei = 500 eV, Ee = 74 eV, θs = −6°, for the 3a1, 1e and 2a1 orbitals. Check whether
   T2 shifts the binary peak away from the K direction and changes the recoil/binary ratio.

## References

- C. Dal Cappello et al., PRA 83, 062716 (2011): closure second Born, H2O, Eq. (8)
- C. Dal Cappello, A. Haddadou, F. Menas & A. C. Roy, J. Phys. B 44, 015204 (2011):
  second Born (e,2e) on H2O, q-integral technique
- M. Grin et al., J. Phys. B 33, 131 (2000): closure
- F. W. Byron Jr., C. J. Joachain & B. Piraux, J. Phys. B 13, L673 (1980): H second Born test
- A. Lahmam-Bennani et al., J. Phys. B 43, 105201 (2010): binary-peak shift needing second Born
- A. S. Kheifets et al., J. Phys. B 35, L15 (2002): 3C limits in first Born
