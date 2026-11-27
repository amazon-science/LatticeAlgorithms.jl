/-
Properties of B_probe: the closed form of SM Sec. S4.5 and positivity on 0 < σ < 1/√2.
-/
import ProbeBound.Degradable

noncomputable section

namespace ProbeBound

open Real

variable {σ : ℝ} (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1)
include hσ h4

lemma M_gt_one' : 1 < M σ := by
  have hM := M_pos h4
  have h1 : 1 < (M σ) ^ 2 := by
    rw [M_sq h4, lt_div_iff₀ (one_sub_pos h4)]
    nlinarith [pow_pos hσ 4]
  by_contra hc
  push Not at hc
  have : (M σ) ^ 2 ≤ 1 := pow_le_one₀ hM.le hc
  linarith

/-- `σ² M = √(M² − 1)/2`, i.e. `(σ²M)² = (M+1)(M−1)/4`. -/
lemma σsqM_sq : (σ ^ 2 * M σ) ^ 2 = (M σ + 1) * (M σ - 1) / 4 := by
  have := M_sq_sub_one h4
  nlinarith [this]

/-- Closed form `B_probe = (M/2) log₂((M+1)/(M−1)) − log₂ e`, SM Sec. S4.5. -/
theorem Bprobe_eq :
    Bprobe σ = M σ / 2 * logb 2 ((M σ + 1) / (M σ - 1)) - logb 2 (exp 1) := by
  have hM1 := M_gt_one' hσ h4
  have hp : 0 < M σ + 1 := by linarith
  have hm : 0 < M σ - 1 := by linarith
  have hM := M_pos h4
  have he := exp_pos (1:ℝ)
  have hsq : logb 2 (σ ^ 2 * M σ) = (logb 2 (M σ + 1) + logb 2 (M σ - 1) - 2 * logb 2 2) / 2 := by
    have h1 : logb 2 ((σ ^ 2 * M σ) ^ 2) = 2 * logb 2 (σ ^ 2 * M σ) := by
      rw [Real.logb_pow]; push_cast; ring
    rw [σsqM_sq hσ h4, Real.logb_div (by positivity) (by norm_num), Real.logb_mul hp.ne' hm.ne',
      show (4:ℝ) = 2 ^ 2 by norm_num, Real.logb_pow] at h1
    push_cast at h1
    linarith
  unfold Bprobe g
  rw [show exp 1 * σ ^ 2 * M σ = exp 1 * (σ ^ 2 * M σ) by ring,
    Real.logb_mul he.ne' (by positivity), hsq]
  have e1 : (M σ - 1) / 2 + 1 = (M σ + 1) / 2 := by ring
  rw [e1, Real.logb_div hp.ne' (by norm_num), Real.logb_div hm.ne' (by norm_num),
    Real.logb_div hp.ne' hm.ne', Real.logb_self_eq_one (by norm_num)]
  ring

/-- `log((M+1)/(M−1)) > 2/M` for `M > 1`, from the series
`log(1 + 1/a) = 2 Σ_k (2k+1)⁻¹ (2a+1)^{−(2k+1)}` with `a = (M−1)/2`. -/
lemma log_ratio_gt : 2 / M σ < log ((M σ + 1) / (M σ - 1)) := by
  have hM1 := M_gt_one' hσ h4
  have hm : 0 < M σ - 1 := by linarith
  have hM := M_pos h4
  set a : ℝ := (M σ - 1) / 2 with ha
  have ha0 : 0 < a := by positivity
  have hs := Real.hasSum_log_one_add_inv ha0
  have e1 : 1 + a⁻¹ = (M σ + 1) / (M σ - 1) := by
    rw [ha]; field_simp; ring
  have e2 : 2 * a + 1 = M σ := by rw [ha]; ring
  rw [e1, e2] at hs
  have hnn : ∀ k : ℕ, 0 ≤ (2:ℝ) * (1 / (2 * (k:ℝ) + 1)) * (1 / M σ) ^ (2 * k + 1) := by
    intro k; positivity
  have h2 := sum_le_hasSum (Finset.range 2) (fun k _ => hnn k) hs
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.cast_zero, Nat.cast_one] at h2
  have hpos : 0 < (2:ℝ) * (1 / (2 * (1:ℝ) + 1)) * (1 / M σ) ^ (2 * 1 + 1) := by positivity
  have t0 : (2:ℝ) * (1 / (2 * (0:ℝ) + 1)) * (1 / M σ) ^ (2 * 0 + 1) = 2 / M σ := by
    norm_num; ring
  linarith

/-- `B_probe(σ) > 0` for `0 < σ < 1/√2`. -/
theorem Bprobe_pos : 0 < Bprobe σ := by
  have hM := M_pos h4
  have hlog := log_ratio_gt hσ h4
  have h2 : (0:ℝ) < log 2 := Real.log_pos (by norm_num)
  rw [Bprobe_eq hσ h4]
  simp only [Real.logb, Real.log_exp]
  rw [show M σ / 2 * (log ((M σ + 1) / (M σ - 1)) / log 2) - 1 / log 2
      = (M σ / 2 * log ((M σ + 1) / (M σ - 1)) - 1) / log 2 by ring]
  apply div_pos _ h2
  have : M σ / 2 * (2 / M σ) = 1 := by field_simp
  nlinarith [mul_lt_mul_of_pos_left hlog (by positivity : (0:ℝ) < M σ / 2)]

end ProbeBound
