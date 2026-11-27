/-
Thermal input: the output covariance matrices are x–p block diagonal, their symplectic
invariants are Eq. (invariants), and the symplectic eigenvalues are Eq. (nu_thermal).
SM Sec. S4.4, first half.
-/
import ProbeBound.PSD

noncomputable section

namespace ProbeBound

open Matrix Real

variable {σ v : ℝ}

/-! ### Block structure and invariants -/

/-- The receiver's thermal-input covariance has no `x`–`p` correlations. -/
theorem VB_xpblock (σ φ v : ℝ) : xpblock (VB σ φ v) = 0 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [xpblock, VB, X, Y, Matrix.mul_apply, Fin.sum_univ_succ, Matrix.vecHead, Matrix.vecTail, Function.swap]

/-- The environment's thermal-input covariance has no `x`–`p` correlations. -/
theorem VE_xpblock (σ φ v : ℝ) : xpblock (VE σ φ v) = 0 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [xpblock, VE, Xc, Yc, Matrix.mul_apply, Fin.sum_univ_succ, Matrix.vecHead, Matrix.vecTail, Function.swap]

/-- `φ_c² = 8σ⁶M²`, Eq. (constants)–(identities). -/
lemma φc_sq_M (h4 : 4 * σ ^ 4 < 1) : (φc σ) ^ 2 = 8 * σ ^ 6 * (M σ) ^ 2 := by
  rw [φc_sq h4, M_sq h4]; ring

/-- `φ_c²/(4σ²) + 1/2 = M²/2`, used to put `V^B_x` in the form of Eq. (thermal_blocks). -/
lemma φc_sq_div (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) :
    (φc σ) ^ 2 / (4 * σ ^ 2) + 1 / 2 = (M σ) ^ 2 / 2 := by
  have hs : σ ≠ 0 := hσ.ne'
  have e : 8 * σ ^ 6 * (M σ) ^ 2 / (4 * σ ^ 2) = 2 * σ ^ 4 * (M σ) ^ 2 := by
    field_simp; ring
  rw [φc_sq_M h4, e]
  linear_combination (-1 / 2 : ℝ) * M_sq_sub_one h4

/-- `σ² + φ_c²/2 = σ² M²`, Eq. (thermal_blocks). -/
lemma σsq_add_φc (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) :
    σ ^ 2 + (φc σ) ^ 2 / 2 = σ ^ 2 * (M σ) ^ 2 := by
  rw [φc_sq_M h4]
  linear_combination (-σ ^ 2 : ℝ) * M_sq_sub_one h4

/-- `t_B = u² + ½φ_c² u + ¼M²`, Eq. (invariants). -/
theorem tInv_VB (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) :
    tInv (VB σ (φc σ) v) = (u σ v) ^ 2 + (φc σ) ^ 2 * u σ v / 2 + (M σ) ^ 2 / 4 := by
  have h1 := φc_sq_div hσ h4
  simp only [tInv, xblock, pblock, VB, X, Y, u]
  simp [Matrix.trace, Matrix.mul_apply, Fin.sum_univ_succ, Matrix.vecHead, Matrix.vecTail,
    Function.swap, Matrix.transpose_apply]
  linear_combination (1 / 2 : ℝ) * h1

/-- `d_B = ¼u²M²`, Eq. (invariants). -/
theorem dInv_VB (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) :
    dInv (VB σ (φc σ) v) = (u σ v) ^ 2 * (M σ) ^ 2 / 4 := by
  have h1 := φc_sq_div hσ h4
  simp only [dInv, xblock, pblock, VB, X, Y, u]
  simp [Matrix.det_fin_two, Matrix.mul_apply, Fin.sum_univ_succ, Matrix.vecHead, Matrix.vecTail,
    Function.swap, Matrix.transpose_apply]
  linear_combination (v + σ ^ 2) ^ 2 / 2 * h1

/-- `t_E = σ²(1+M²)w + σ⁴M²`, Eq. (invariants). -/
theorem tInv_VE (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) :
    tInv (VE σ (φc σ) v) = σ ^ 2 * (1 + (M σ) ^ 2) * w σ v + σ ^ 4 * (M σ) ^ 2 := by
  have h1 := σsq_add_φc hσ h4
  simp only [tInv, xblock, pblock, VE, Xc, Yc, w]
  simp [Matrix.trace, Matrix.mul_apply, Fin.sum_univ_succ, Matrix.vecHead, Matrix.vecTail,
    Function.swap, Matrix.transpose_apply]
  linear_combination (v + σ ^ 2 + 1 / (4 * σ ^ 2)) * h1

/-- `d_E = σ⁴M²w²`, Eq. (invariants). -/
theorem dInv_VE (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) :
    dInv (VE σ (φc σ) v) = σ ^ 4 * (M σ) ^ 2 * (w σ v) ^ 2 := by
  have h1 := σsq_add_φc hσ h4
  have hs : σ ≠ 0 := hσ.ne'
  simp only [dInv, xblock, pblock, VE, Xc, Yc, w]
  simp [Matrix.det_fin_two, Matrix.mul_apply, Fin.sum_univ_succ, Matrix.vecHead, Matrix.vecTail,
    Function.swap, Matrix.transpose_apply]
  linear_combination (σ ^ 2 * (v + 1 / (4 * σ ^ 2)) ^ 2) * h1

/-! ### From invariants to symplectic eigenvalues, Eq. (nu_general) -/

/-- `A_± = t_B ± 2√d_B` for `u ≥ 0`. -/
theorem Aplus_eq (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) (hv : 0 ≤ v) :
    Aplus σ v = tInv (VB σ (φc σ) v) + 2 * Real.sqrt (dInv (VB σ (φc σ) v)) := by
  rw [tInv_VB hσ h4, dInv_VB hσ h4]
  have hu : 0 ≤ u σ v := by unfold u; positivity
  have hM := (M_pos h4).le
  have : Real.sqrt ((u σ v) ^ 2 * (M σ) ^ 2 / 4) = u σ v * M σ / 2 := by
    rw [show (u σ v) ^ 2 * (M σ) ^ 2 / 4 = (u σ v * M σ / 2) ^ 2 by ring]
    exact Real.sqrt_sq (by positivity)
  rw [this]; unfold Aplus; ring

theorem Aminus_eq (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) (hv : 0 ≤ v) :
    Aminus σ v = tInv (VB σ (φc σ) v) - 2 * Real.sqrt (dInv (VB σ (φc σ) v)) := by
  rw [tInv_VB hσ h4, dInv_VB hσ h4]
  have hu : 0 ≤ u σ v := by unfold u; positivity
  have hM := (M_pos h4).le
  have : Real.sqrt ((u σ v) ^ 2 * (M σ) ^ 2 / 4) = u σ v * M σ / 2 := by
    rw [show (u σ v) ^ 2 * (M σ) ^ 2 / 4 = (u σ v * M σ / 2) ^ 2 by ring]
    exact Real.sqrt_sq (by positivity)
  rw [this]; unfold Aminus; ring

/-- `B_± = t_E ± 2√d_E` for `w ≥ 0`. -/
theorem Bplus_eq (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) (hv : 0 ≤ v) :
    Bplus σ v = tInv (VE σ (φc σ) v) + 2 * Real.sqrt (dInv (VE σ (φc σ) v)) := by
  rw [tInv_VE hσ h4, dInv_VE hσ h4]
  have hw : 0 ≤ w σ v := by unfold w; positivity
  have hM := (M_pos h4).le
  have : Real.sqrt (σ ^ 4 * (M σ) ^ 2 * (w σ v) ^ 2) = σ ^ 2 * M σ * w σ v := by
    rw [show σ ^ 4 * (M σ) ^ 2 * (w σ v) ^ 2 = (σ ^ 2 * M σ * w σ v) ^ 2 by ring]
    exact Real.sqrt_sq (by positivity)
  rw [this]; unfold Bplus; ring

theorem Bminus_eq (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) (hv : 0 ≤ v) :
    Bminus σ v = tInv (VE σ (φc σ) v) - 2 * Real.sqrt (dInv (VE σ (φc σ) v)) := by
  rw [tInv_VE hσ h4, dInv_VE hσ h4]
  have hw : 0 ≤ w σ v := by unfold w; positivity
  have hM := (M_pos h4).le
  have : Real.sqrt (σ ^ 4 * (M σ) ^ 2 * (w σ v) ^ 2) = σ ^ 2 * M σ * w σ v := by
    rw [show σ ^ 4 * (M σ) ^ 2 * (w σ v) ^ 2 = (σ ^ 2 * M σ * w σ v) ^ 2 by ring]
    exact Real.sqrt_sq (by positivity)
  rw [this]; unfold Bminus; ring

/-- Eq. (nu_general): if `ν_± = ½(√(t+2√d) ± √(t−2√d))` with `0 ≤ t − 2√d`, then
`ν₊² + ν₋² = t` and `ν₊ν₋ = √d`, so `ν₊²` and `ν₋²` are the two roots of `λ² − tλ + d`,
i.e. the eigenvalues of `V_x V_p`. -/
theorem nu_roots {t d : ℝ} (hd : 0 ≤ d) (ht : 2 * Real.sqrt d ≤ t) :
    let νp := (Real.sqrt (t + 2 * Real.sqrt d) + Real.sqrt (t - 2 * Real.sqrt d)) / 2
    let νm := (Real.sqrt (t + 2 * Real.sqrt d) - Real.sqrt (t - 2 * Real.sqrt d)) / 2
    νp ^ 2 + νm ^ 2 = t ∧ νp * νm = Real.sqrt d ∧
    (νp ^ 2) ^ 2 - t * νp ^ 2 + d = 0 ∧ (νm ^ 2) ^ 2 - t * νm ^ 2 + d = 0 := by
  intro νp νm
  have hs := Real.sqrt_nonneg d
  have h1 : 0 ≤ t + 2 * Real.sqrt d := by linarith
  have h2 : 0 ≤ t - 2 * Real.sqrt d := by linarith
  have e1 := Real.sq_sqrt h1
  have e2 := Real.sq_sqrt h2
  have ed := Real.sq_sqrt hd
  have hsum : νp ^ 2 + νm ^ 2 = t := by
    simp only [νp, νm]; nlinarith [e1, e2]
  have hprod : νp * νm = Real.sqrt d := by
    simp only [νp, νm]; nlinarith [e1, e2]
  refine ⟨hsum, hprod, ?_, ?_⟩
  · have : νp ^ 2 * νm ^ 2 = d := by rw [← mul_pow, hprod, ed]
    nlinarith [hsum, this]
  · have : νp ^ 2 * νm ^ 2 = d := by rw [← mul_pow, hprod, ed]
    nlinarith [hsum, this]

/-- The exact product `ν^E₊ ν^E₋ = σ² M w`, used in SM Sec. S4.4. -/
theorem νE_prod (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) (hv : 0 ≤ v) :
    νEp σ v * νEm σ v = σ ^ 2 * M σ * w σ v := by
  have hw : 0 ≤ w σ v := by unfold w; positivity
  have hM := (M_pos h4).le
  have hp : 0 ≤ Bplus σ v := by unfold Bplus; positivity
  have hm : 0 ≤ Bminus σ v := by unfold Bminus; positivity
  unfold νEp νEm
  have e1 := Real.sq_sqrt hp
  have e2 := Real.sq_sqrt hm
  have : Bplus σ v - Bminus σ v = 4 * σ ^ 2 * M σ * w σ v := by unfold Bplus Bminus; ring
  nlinarith [e1, e2, this]

end ProbeBound
