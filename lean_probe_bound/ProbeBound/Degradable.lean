/-
The degrading map of Eq. (degmap_X) satisfies the three conditions of Eq. (deg_cond) for every
φ ≥ φ_c (sufficiency half of SM Sec. S4.2).  In particular 𝒯_{φ_c} is degradable.
-/
import ProbeBound.Defs

noncomputable section

namespace ProbeBound

open Matrix Real

section algebra
variable {σ φ : ℝ}

lemma q_pos (hσ : 0 < σ) : 0 < q σ φ := by
  unfold q; positivity

lemma one_sub_pos (h : 4 * σ ^ 4 < 1) : 0 < 1 - 4 * σ ^ 4 := by linarith

lemma M_pos (h : 4 * σ ^ 4 < 1) : 0 < M σ := by
  unfold M; have := one_sub_pos h; positivity

/-- `M² = 1/(1 − 4σ⁴)`, Eq. (constants). -/
lemma M_sq (h : 4 * σ ^ 4 < 1) : (M σ) ^ 2 = 1 / (1 - 4 * σ ^ 4) := by
  unfold M
  rw [div_pow, one_pow, Real.sq_sqrt (one_sub_pos h).le]

/-- `M² − 1 = 4σ⁴ M²`, Eq. (identities). -/
lemma M_sq_sub_one (h : 4 * σ ^ 4 < 1) : (M σ) ^ 2 - 1 = 4 * σ ^ 4 * (M σ) ^ 2 := by
  rw [M_sq h]; have := one_sub_pos h; field_simp; ring

/-- `φ_c² = 8σ⁶/(1 − 4σ⁴)`, Eq. (cc_main). -/
lemma φc_sq (h : 4 * σ ^ 4 < 1) : (φc σ) ^ 2 = 8 * σ ^ 6 / (1 - 4 * σ ^ 4) := by
  unfold φc
  rw [mul_pow, mul_pow, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 8), M_sq h]
  ring

lemma φc_pos (hσ : 0 < σ) (h : 4 * σ ^ 4 < 1) : 0 < φc σ := by
  unfold φc; have := M_pos h; positivity

/-- `K = (1 − 4σ⁴)(1 − φ_c²/φ²) ≥ 0` for `φ ≥ φ_c`, Eq. (K_value). -/
lemma K_nonneg (hσ : 0 < σ) (h : 4 * σ ^ 4 < 1) (hφ : φc σ ≤ φ) : 0 ≤ K σ φ := by
  have hc := φc_pos hσ h
  have hφ0 : 0 < φ := lt_of_lt_of_le hc hφ
  have h1 := one_sub_pos h
  have hsq : (φc σ) ^ 2 ≤ φ ^ 2 := by nlinarith
  rw [φc_sq h] at hsq
  unfold K
  rw [div_le_iff₀ h1] at hsq
  have : 8 * σ ^ 6 / φ ^ 2 ≤ 1 - 4 * σ ^ 4 := by
    rw [div_le_iff₀ (by positivity)]; linarith
  linarith

/-- At the critical coupling `K = 0`: `𝒢` adds a single squeezed vacuum (SM Sec. S4.2). -/
lemma K_φc (hσ : 0 < σ) (h : 4 * σ ^ 4 < 1) : K σ (φc σ) = 0 := by
  have h1 := one_sub_pos h
  unfold K; rw [φc_sq h]; field_simp; ring

end algebra

/-! ### The three conditions of Eq. (deg_cond) -/

/-- First condition: `X_𝒢 X = Xᶜ`. -/
theorem XG_mul_X (hσ : 0 < σ) (hφ : φ ≠ 0) : XG σ φ * X φ = Xc := by
  have hq : q σ φ ≠ 0 := (q_pos hσ).ne'
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [XG, X, Xc, Matrix.mul_apply, Fin.sum_univ_succ, Matrix.vecHead, Matrix.vecTail, Function.swap] <;>
    field_simp <;> ring_nf <;> simp [q] <;> ring

/-- Second condition: `Y_𝒢 = Yᶜ − X_𝒢 Y X_𝒢ᵀ` is the diagonal matrix of Eq. (degmap). -/
theorem YG_eq (hσ : 0 < σ) (hφ : φ ≠ 0) : YG σ φ = YGdiag σ φ := by
  have hq : q σ φ ≠ 0 := (q_pos hσ).ne'
  have hs : σ ≠ 0 := hσ.ne'
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [YG, YGdiag, XG, Y, Yc, K, Matrix.mul_apply, Fin.sum_univ_succ, Matrix.vecHead, Matrix.vecTail, Function.swap] <;>
    field_simp <;> ring_nf <;> simp [q] <;> field_simp <;> ring

/-- `Λ = Ω − X_𝒢 Ω X_𝒢ᵀ` couples only the pairs `(1,3)` and `(2,4)`, Eq. (degmap_H). -/
def Λval (σ φ : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![0, 0, K σ φ, 0;
     0, 0, 0, 1;
     -K σ φ, 0, 0, 0;
     0, -1, 0, 0]

theorem Λ_eq (hσ : 0 < σ) (hφ : φ ≠ 0) : Λ σ φ = Λval σ φ := by
  have hq : q σ φ ≠ 0 := (q_pos hσ).ne'
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Λ, Λval, XG, Ω4, K, Matrix.mul_apply, Fin.sum_univ_succ, Matrix.vecHead, Matrix.vecTail, Function.swap] <;>
    field_simp <;> ring_nf <;> simp [q] <;> field_simp <;> ring

end ProbeBound
