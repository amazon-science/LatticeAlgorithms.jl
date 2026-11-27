/-
The limit `lim_{v→∞} I_c(𝒯_{φ_c}, τ_v) = B_probe(σ)`, Eq. (Brec).  SM Sec. S4.4, second half.

We do not use the asymptotic expansions (nu_asym)–(g_asym) of the paper; instead we write
  I_c = h(ν^B₊) + g(ν^B₋ − ½) − h(ν^E₊) − h(ν^E₋) + log₂(ν^B₊/w) − log₂(e σ² M),
with `h(ν) := g(ν − ½) − log₂(eν) → 0`, and use the exact product `ν^E₊ν^E₋ = σ²Mw`.
-/
import ProbeBound.Thermal

noncomputable section

namespace ProbeBound

open Filter Topology Real

/-! ### `h(ν) = g(ν − ½) − log₂(e ν) → 0` -/

/-- `h(ν) := g(ν − ½) − log₂(e ν)`; Eq. (g_asym) says `h(ν) = O(ν⁻²)`, we only need `h → 0`. -/
def hcorr (ν : ℝ) : ℝ := g (ν - 1 / 2) - logb 2 (exp 1 * ν)

lemma hcorr_mul_log_two {ν : ℝ} (hν : 1 / 2 < ν) :
    hcorr ν * log 2 =
      (ν + 1 / 2) * log (1 + (1 / 2) / ν) - (ν - 1 / 2) * log (1 + (-1 / 2) / ν) - 1 := by
  have hν0 : 0 < ν := by linarith
  have hp : 0 < ν + 1 / 2 := by linarith
  have hm : 0 < ν - 1 / 2 := by linarith
  have h2 : (0:ℝ) < log 2 := Real.log_pos (by norm_num)
  have f1 : 0 < 1 + (1 / 2) / ν := by positivity
  have f2 : 0 < 1 + (-1 / 2) / ν := by
    have : 1 + (-1 / 2) / ν = (ν - 1 / 2) / ν := by field_simp; ring
    rw [this]; positivity
  have e1 : log (ν + 1 / 2) = log ν + log (1 + (1 / 2) / ν) := by
    have : ν + 1 / 2 = ν * (1 + (1 / 2) / ν) := by field_simp
    rw [this, Real.log_mul hν0.ne' f1.ne']
  have e2 : log (ν - 1 / 2) = log ν + log (1 + (-1 / 2) / ν) := by
    have : ν - 1 / 2 = ν * (1 + (-1 / 2) / ν) := by field_simp; ring
    rw [this, Real.log_mul hν0.ne' f2.ne']
  have e0 : ν - 1 / 2 + 1 = ν + 1 / 2 := by ring
  unfold hcorr g
  simp only [Real.logb]
  rw [e0, Real.log_mul (exp_pos 1).ne' hν0.ne', Real.log_exp, e1, e2]
  field_simp
  ring

lemma tendsto_log_one_add_const_div (c : ℝ) :
    Tendsto (fun x : ℝ => log (1 + c / x)) atTop (𝓝 0) := by
  have h0 : Tendsto (fun x : ℝ => c / x) atTop (𝓝 0) :=
    (tendsto_const_nhds (x := c)).div_atTop (tendsto_id (α := ℝ))
  have h : Tendsto (fun x : ℝ => 1 + c / x) atTop (𝓝 1) := by
    have := (tendsto_const_nhds (x := (1:ℝ))).add h0
    rwa [add_zero] at this
  have := (Real.continuousAt_log (by norm_num : (1:ℝ) ≠ 0)).tendsto.comp h
  rw [Real.log_one] at this
  exact this

/-- `h(ν) → 0` as `ν → ∞`. -/
theorem tendsto_hcorr : Tendsto hcorr atTop (𝓝 0) := by
  have h2 : (0:ℝ) < log 2 := Real.log_pos (by norm_num)
  have hA : Tendsto (fun ν : ℝ => (ν + 1 / 2) * log (1 + (1 / 2) / ν)) atTop (𝓝 (1 / 2)) := by
    have h1 := Real.tendsto_mul_log_one_add_div_atTop (1 / 2 : ℝ)
    have h0 := (tendsto_log_one_add_const_div (1 / 2 : ℝ)).const_mul (1 / 2 : ℝ)
    have := h1.add h0
    rw [mul_zero, add_zero] at this
    refine this.congr (fun ν => ?_); ring
  have hB : Tendsto (fun ν : ℝ => (ν - 1 / 2) * log (1 + (-1 / 2) / ν)) atTop (𝓝 (-1 / 2)) := by
    have h1 := Real.tendsto_mul_log_one_add_div_atTop (-1 / 2 : ℝ)
    have h0 := (tendsto_log_one_add_const_div (-1 / 2 : ℝ)).const_mul (1 / 2 : ℝ)
    have := h1.sub h0
    rw [mul_zero, sub_zero] at this
    refine this.congr (fun ν => ?_); ring
  have hC : Tendsto (fun ν : ℝ => hcorr ν * log 2) atTop (𝓝 0) := by
    have := (hA.sub hB).sub (tendsto_const_nhds (x := (1:ℝ)))
    have e : (1 / 2 : ℝ) - (-1 / 2) - 1 = 0 := by norm_num
    rw [e] at this
    refine this.congr' ?_
    filter_upwards [eventually_gt_atTop (1 / 2 : ℝ)] with ν hν
    exact (hcorr_mul_log_two hν).symm
  have := hC.div_const (log 2)
  rw [zero_div] at this
  refine this.congr (fun ν => ?_)
  field_simp

/-- `g` is continuous at every `n > 0`. -/
lemma continuousAt_g {n : ℝ} (hn : 0 < n) : ContinuousAt g n := by
  unfold g
  have hf : ContinuousAt (fun x : ℝ => x + 1) n := continuousAt_id.add continuousAt_const
  have hg : ContinuousAt (logb 2) (n + 1) := Real.continuousAt_logb (by linarith)
  have h1 : ContinuousAt (fun x : ℝ => logb 2 (x + 1)) n :=
    ContinuousAt.comp (g := logb 2) (f := fun x : ℝ => x + 1) hg hf
  have h2 : ContinuousAt (fun x : ℝ => logb 2 x) n := Real.continuousAt_logb hn.ne'
  exact (hf.mul h1).sub (continuousAt_id.mul h2)

/-! ### The symplectic eigenvalues as `v → ∞` -/

variable {σ : ℝ}

lemma M_gt_one (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) : 1 < M σ := by
  have hM := M_pos h4
  have h1 : 1 < (M σ) ^ 2 := by
    rw [M_sq h4, lt_div_iff₀ (one_sub_pos h4)]
    nlinarith [pow_pos hσ 4]
  by_contra hc
  push Not at hc
  have : (M σ) ^ 2 ≤ 1 := pow_le_one₀ hM.le hc
  linarith

lemma tendsto_u : Tendsto (fun v => u σ v) atTop atTop := by
  unfold u; exact tendsto_atTop_add_const_right _ _ tendsto_id

lemma tendsto_w : Tendsto (fun v => w σ v) atTop atTop := by
  unfold w; exact tendsto_atTop_add_const_right _ _ tendsto_id

lemma eventually_u_pos : ∀ᶠ v in atTop, 0 < u σ v := (tendsto_u (σ := σ)).eventually_gt_atTop 0
lemma eventually_w_pos : ∀ᶠ v in atTop, 0 < w σ v := (tendsto_w (σ := σ)).eventually_gt_atTop 0

lemma u_pos (v : ℝ) (hv : 0 ≤ v) (hσ : 0 < σ) : 0 < u σ v := by unfold u; positivity
lemma w_pos (v : ℝ) (hv : 0 ≤ v) (hσ : 0 < σ) : 0 < w σ v := by unfold w; positivity

/-- `A₊/u² → 1`. -/
lemma tendsto_Aplus_div : Tendsto (fun v => Aplus σ v / (u σ v) ^ 2) atTop (𝓝 1) := by
  have h1 : Tendsto (fun v => (M σ / 2) / u σ v) atTop (𝓝 0) :=
    (tendsto_const_nhds (x := M σ / 2)).div_atTop (tendsto_u (σ := σ))
  have h2 : Tendsto (fun v => ((φc σ) ^ 2 / 2) / u σ v) atTop (𝓝 0) :=
    (tendsto_const_nhds (x := (φc σ) ^ 2 / 2)).div_atTop (tendsto_u (σ := σ))
  have h3 := (((tendsto_const_nhds (x := (1:ℝ))).add h1).pow 2).add h2
  norm_num at h3
  refine h3.congr' ?_
  filter_upwards [eventually_u_pos (σ := σ)] with v hv
  unfold Aplus
  field_simp

/-- `A₋/u² → 1`. -/
lemma tendsto_Aminus_div : Tendsto (fun v => Aminus σ v / (u σ v) ^ 2) atTop (𝓝 1) := by
  have h1 : Tendsto (fun v => (M σ / 2) / u σ v) atTop (𝓝 0) :=
    (tendsto_const_nhds (x := M σ / 2)).div_atTop (tendsto_u (σ := σ))
  have h2 : Tendsto (fun v => ((φc σ) ^ 2 / 2) / u σ v) atTop (𝓝 0) :=
    (tendsto_const_nhds (x := (φc σ) ^ 2 / 2)).div_atTop (tendsto_u (σ := σ))
  have h3 := (((tendsto_const_nhds (x := (1:ℝ))).sub h1).pow 2).add h2
  norm_num at h3
  refine h3.congr' ?_
  filter_upwards [eventually_u_pos (σ := σ)] with v hv
  unfold Aminus
  field_simp

lemma tendsto_sqrt_Aplus_div : Tendsto (fun v => Real.sqrt (Aplus σ v / (u σ v) ^ 2)) atTop (𝓝 1) := by
  have := (Real.continuous_sqrt.tendsto 1).comp (tendsto_Aplus_div (σ := σ))
  rw [Real.sqrt_one] at this
  exact this

lemma tendsto_sqrt_Aminus_div : Tendsto (fun v => Real.sqrt (Aminus σ v / (u σ v) ^ 2)) atTop (𝓝 1) := by
  have := (Real.continuous_sqrt.tendsto 1).comp (tendsto_Aminus_div (σ := σ))
  rw [Real.sqrt_one] at this
  exact this

/-- `√(A/u²) = √A / u` for `u > 0`. -/
lemma sqrt_div_u {A : ℝ} {v : ℝ} (hu : 0 < u σ v) :
    Real.sqrt (A / (u σ v) ^ 2) = Real.sqrt A / u σ v := by
  rw [Real.sqrt_div' _ (sq_nonneg _), Real.sqrt_sq hu.le]

/-- `ν^B₊ / u → 1`. -/
lemma tendsto_νBp_div_u : Tendsto (fun v => νBp σ v / u σ v) atTop (𝓝 1) := by
  have := ((tendsto_sqrt_Aplus_div (σ := σ)).add (tendsto_sqrt_Aminus_div (σ := σ))).div_const 2
  rw [show ((1:ℝ) + 1) / 2 = 1 by norm_num] at this
  refine this.congr' ?_
  filter_upwards [eventually_u_pos (σ := σ)] with v hv
  rw [sqrt_div_u hv, sqrt_div_u hv]
  unfold νBp
  ring

lemma Aplus_pos (h4 : 4 * σ ^ 4 < 1) (v : ℝ) (hv : 0 ≤ v) (hσ : 0 < σ) : 0 < Aplus σ v := by
  have hM := M_pos h4
  unfold Aplus u; positivity

lemma Aminus_nonneg (v : ℝ) (hv : 0 ≤ v) (hσ : 0 < σ) : 0 ≤ Aminus σ v := by
  unfold Aminus u; positivity

/-- `ν^B₋ → M/2`. -/
lemma tendsto_νBm (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) :
    Tendsto (fun v => νBm σ v) atTop (𝓝 (M σ / 2)) := by
  have hden := (tendsto_sqrt_Aplus_div (σ := σ)).add (tendsto_sqrt_Aminus_div (σ := σ))
  have := (tendsto_const_nhds (x := M σ)).div hden (by norm_num)
  rw [show M σ / (1 + 1) = M σ / 2 by norm_num] at this
  refine this.congr' ?_
  filter_upwards [eventually_u_pos (σ := σ), eventually_ge_atTop (0:ℝ)] with v hu hv
  -- νB₋ = (√A₊ − √A₋)/2 = (A₊ − A₋)/(2(√A₊ + √A₋)) = uM/(√A₊ + √A₋) = M/(√A₊/u + √A₋/u)
  simp only [Pi.div_apply]
  rw [sqrt_div_u hu, sqrt_div_u hu]
  have hAp := Aplus_pos h4 v hv hσ
  have hAm := Aminus_nonneg v hv hσ
  set a := Real.sqrt (Aplus σ v) with ha
  set b := Real.sqrt (Aminus σ v) with hb
  have ha2 : a ^ 2 = Aplus σ v := Real.sq_sqrt hAp.le
  have hb2 : b ^ 2 = Aminus σ v := Real.sq_sqrt hAm
  have hapos : 0 < a := Real.sqrt_pos.mpr hAp
  have hbnn : 0 ≤ b := Real.sqrt_nonneg _
  have hab : a + b ≠ 0 := by positivity
  have hdiff : Aplus σ v - Aminus σ v = 2 * u σ v * M σ := by unfold Aplus Aminus; ring
  unfold νBm
  rw [← ha, ← hb, ← add_div, div_div_eq_mul_div, div_eq_iff hab]
  linear_combination (-1 / 2 : ℝ) * (ha2 - hb2 + hdiff)

/-- `B₊/w → σ²(M+1)²`. -/
lemma tendsto_Bplus_div : Tendsto (fun v => Bplus σ v / w σ v) atTop (𝓝 (σ ^ 2 * (M σ + 1) ^ 2)) := by
  have h1 : Tendsto (fun v => (σ ^ 4 * (M σ) ^ 2) / w σ v) atTop (𝓝 0) :=
    (tendsto_const_nhds (x := σ ^ 4 * (M σ) ^ 2)).div_atTop (tendsto_w (σ := σ))
  have := (tendsto_const_nhds (x := σ ^ 2 * (M σ + 1) ^ 2)).add h1
  rw [add_zero] at this
  refine this.congr' ?_
  filter_upwards [eventually_w_pos (σ := σ)] with v hv
  unfold Bplus
  field_simp

/-- `B₋/w → σ²(M−1)²`. -/
lemma tendsto_Bminus_div : Tendsto (fun v => Bminus σ v / w σ v) atTop (𝓝 (σ ^ 2 * (M σ - 1) ^ 2)) := by
  have h1 : Tendsto (fun v => (σ ^ 4 * (M σ) ^ 2) / w σ v) atTop (𝓝 0) :=
    (tendsto_const_nhds (x := σ ^ 4 * (M σ) ^ 2)).div_atTop (tendsto_w (σ := σ))
  have := (tendsto_const_nhds (x := σ ^ 2 * (M σ - 1) ^ 2)).add h1
  rw [add_zero] at this
  refine this.congr' ?_
  filter_upwards [eventually_w_pos (σ := σ)] with v hv
  unfold Bminus
  field_simp

lemma tendsto_sqrt_Bplus_div (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) :
    Tendsto (fun v => Real.sqrt (Bplus σ v / w σ v)) atTop (𝓝 (σ * (M σ + 1))) := by
  have hM := M_pos h4
  have := (Real.continuous_sqrt.tendsto _).comp (tendsto_Bplus_div (σ := σ))
  have e : Real.sqrt (σ ^ 2 * (M σ + 1) ^ 2) = σ * (M σ + 1) := by
    rw [show σ ^ 2 * (M σ + 1) ^ 2 = (σ * (M σ + 1)) ^ 2 by ring]
    exact Real.sqrt_sq (by positivity)
  rw [e] at this
  exact this

lemma tendsto_sqrt_Bminus_div (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) :
    Tendsto (fun v => Real.sqrt (Bminus σ v / w σ v)) atTop (𝓝 (σ * (M σ - 1))) := by
  have hM1 := M_gt_one hσ h4
  have := (Real.continuous_sqrt.tendsto _).comp (tendsto_Bminus_div (σ := σ))
  have e : Real.sqrt (σ ^ 2 * (M σ - 1) ^ 2) = σ * (M σ - 1) := by
    rw [show σ ^ 2 * (M σ - 1) ^ 2 = (σ * (M σ - 1)) ^ 2 by ring]
    exact Real.sqrt_sq (by nlinarith)
  rw [e] at this
  exact this

/-- `√(B/w) = √B / √w` for `w > 0`. -/
lemma sqrt_div_w {B : ℝ} {v : ℝ} (hw : 0 < w σ v) :
    Real.sqrt (B / w σ v) = Real.sqrt B / Real.sqrt (w σ v) :=
  Real.sqrt_div' _ hw.le

/-- `ν^E₊ / √w → σ M`. -/
lemma tendsto_νEp_div (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) :
    Tendsto (fun v => νEp σ v / Real.sqrt (w σ v)) atTop (𝓝 (σ * M σ)) := by
  have := ((tendsto_sqrt_Bplus_div hσ h4).add (tendsto_sqrt_Bminus_div hσ h4)).div_const 2
  rw [show (σ * (M σ + 1) + σ * (M σ - 1)) / 2 = σ * M σ by ring] at this
  refine this.congr' ?_
  filter_upwards [eventually_w_pos (σ := σ)] with v hv
  rw [sqrt_div_w hv, sqrt_div_w hv]
  unfold νEp
  ring

/-- `ν^E₋ / √w → σ`. -/
lemma tendsto_νEm_div (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) :
    Tendsto (fun v => νEm σ v / Real.sqrt (w σ v)) atTop (𝓝 σ) := by
  have := ((tendsto_sqrt_Bplus_div hσ h4).sub (tendsto_sqrt_Bminus_div hσ h4)).div_const 2
  rw [show (σ * (M σ + 1) - σ * (M σ - 1)) / 2 = σ by ring] at this
  refine this.congr' ?_
  filter_upwards [eventually_w_pos (σ := σ)] with v hv
  rw [sqrt_div_w hv, sqrt_div_w hv]
  unfold νEm
  ring

lemma tendsto_sqrt_w : Tendsto (fun v => Real.sqrt (w σ v)) atTop atTop :=
  Real.tendsto_sqrt_atTop.comp (tendsto_w (σ := σ))

/-- `ν^B₊ → ∞`. -/
lemma tendsto_νBp : Tendsto (fun v => νBp σ v) atTop atTop := by
  have := (tendsto_νBp_div_u (σ := σ)).pos_mul_atTop one_pos (tendsto_u (σ := σ))
  refine this.congr' ?_
  filter_upwards [eventually_u_pos (σ := σ)] with v hv
  field_simp

/-- `ν^E₊ → ∞`. -/
lemma tendsto_νEp (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) : Tendsto (fun v => νEp σ v) atTop atTop := by
  have hM := M_pos h4
  have := (tendsto_νEp_div hσ h4).pos_mul_atTop (by positivity) (tendsto_sqrt_w (σ := σ))
  refine this.congr' ?_
  filter_upwards [eventually_w_pos (σ := σ)] with v hv
  have : Real.sqrt (w σ v) ≠ 0 := (Real.sqrt_pos.mpr hv).ne'
  field_simp

/-- `ν^E₋ → ∞`. -/
lemma tendsto_νEm (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) : Tendsto (fun v => νEm σ v) atTop atTop := by
  have := (tendsto_νEm_div hσ h4).pos_mul_atTop hσ (tendsto_sqrt_w (σ := σ))
  refine this.congr' ?_
  filter_upwards [eventually_w_pos (σ := σ)] with v hv
  have : Real.sqrt (w σ v) ≠ 0 := (Real.sqrt_pos.mpr hv).ne'
  field_simp

lemma u_eq_w_add (v : ℝ) : u σ v = w σ v + (σ ^ 2 - 1 / (4 * σ ^ 2)) := by
  unfold u w; ring

/-- `u / w → 1`. -/
lemma tendsto_u_div_w : Tendsto (fun v => u σ v / w σ v) atTop (𝓝 1) := by
  have h1 : Tendsto (fun v => (σ ^ 2 - 1 / (4 * σ ^ 2)) / w σ v) atTop (𝓝 0) :=
    (tendsto_const_nhds (x := σ ^ 2 - 1 / (4 * σ ^ 2))).div_atTop (tendsto_w (σ := σ))
  have := (tendsto_const_nhds (x := (1:ℝ))).add h1
  rw [add_zero] at this
  refine this.congr' ?_
  filter_upwards [eventually_w_pos (σ := σ)] with v hv
  rw [u_eq_w_add, add_div, div_self hv.ne']

/-- `ν^B₊ / w → 1`. -/
lemma tendsto_νBp_div_w : Tendsto (fun v => νBp σ v / w σ v) atTop (𝓝 1) := by
  have := (tendsto_νBp_div_u (σ := σ)).mul (tendsto_u_div_w (σ := σ))
  rw [mul_one] at this
  refine this.congr' ?_
  filter_upwards [eventually_u_pos (σ := σ), eventually_w_pos (σ := σ)] with v hu hw
  field_simp

/-! ### Assembly -/

lemma νBp_pos (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) (v : ℝ) (hv : 0 ≤ v) : 0 < νBp σ v := by
  unfold νBp
  have := Real.sqrt_pos.mpr (Aplus_pos h4 v hv hσ)
  have := Real.sqrt_nonneg (Aminus σ v)
  linarith

lemma νEp_pos (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) (v : ℝ) (hv : 0 ≤ v) : 0 < νEp σ v := by
  have hM := M_pos h4
  have hw := w_pos v hv hσ
  have hp : 0 < Bplus σ v := by unfold Bplus; positivity
  unfold νEp
  have := Real.sqrt_pos.mpr hp
  have := Real.sqrt_nonneg (Bminus σ v)
  linarith

lemma νEm_pos (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) (v : ℝ) (hv : 0 ≤ v) : 0 < νEm σ v := by
  have hM := M_pos h4
  have hw := w_pos v hv hσ
  have hprod := νE_prod hσ h4 hv
  have hp := νEp_pos hσ h4 v hv
  have : 0 < νEp σ v * νEm σ v := by rw [hprod]; positivity
  exact pos_of_mul_pos_right this hp.le

/-- The decomposition of `I_c` used for the limit, valid for `v ≥ 0`. -/
lemma IcThermal_decomp (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) (v : ℝ) (hv : 0 ≤ v) :
    IcThermal σ v = hcorr (νBp σ v) + g (νBm σ v - 1 / 2) - hcorr (νEp σ v) - hcorr (νEm σ v)
      + logb 2 (νBp σ v / w σ v) - logb 2 (exp 1 * σ ^ 2 * M σ) := by
  have hM := M_pos h4
  have hw := w_pos v hv hσ
  have hBp := νBp_pos hσ h4 v hv
  have hEp := νEp_pos hσ h4 v hv
  have hEm := νEm_pos hσ h4 v hv
  have hprod := νE_prod hσ h4 hv
  have he := exp_pos (1:ℝ)
  have hs2 : (0:ℝ) < σ ^ 2 := by positivity
  -- log₂(e νB₊) − log₂(e νE₊) − log₂(e νE₋) = log₂(νB₊/w) − log₂(e σ² M)
  have key : logb 2 (exp 1 * νBp σ v) - logb 2 (exp 1 * νEp σ v) - logb 2 (exp 1 * νEm σ v)
      = logb 2 (νBp σ v / w σ v) - logb 2 (exp 1 * σ ^ 2 * M σ) := by
    have hEE : logb 2 (νEp σ v) + logb 2 (νEm σ v)
        = logb 2 (σ ^ 2) + logb 2 (M σ) + logb 2 (w σ v) := by
      rw [← Real.logb_mul hEp.ne' hEm.ne', hprod, Real.logb_mul (by positivity) hw.ne',
        Real.logb_mul hs2.ne' hM.ne']
    rw [Real.logb_mul he.ne' hBp.ne', Real.logb_mul he.ne' hEp.ne', Real.logb_mul he.ne' hEm.ne',
      Real.logb_div hBp.ne' hw.ne', Real.logb_mul (by positivity) hM.ne',
      Real.logb_mul he.ne' hs2.ne']
    linarith
  unfold IcThermal hcorr
  linarith [key]

/-- **Eq. (Brec)**: `I_c(𝒯_{φ_c}, τ_v) → B_probe(σ)` as `v → ∞`. -/
theorem tendsto_IcThermal (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) :
    Tendsto (fun v => IcThermal σ v) atTop (𝓝 (Bprobe σ)) := by
  have hM1 := M_gt_one hσ h4
  have hM := M_pos h4
  have t1 : Tendsto (fun v => hcorr (νBp σ v)) atTop (𝓝 0) := tendsto_hcorr.comp tendsto_νBp
  have t2 : Tendsto (fun v => g (νBm σ v - 1 / 2)) atTop (𝓝 (g ((M σ - 1) / 2))) := by
    have hc : ContinuousAt g ((M σ - 1) / 2) := continuousAt_g (by linarith)
    have hlim : Tendsto (fun v => νBm σ v - 1 / 2) atTop (𝓝 ((M σ - 1) / 2)) := by
      have := (tendsto_νBm hσ h4).sub_const (1 / 2 : ℝ)
      rw [show M σ / 2 - 1 / 2 = (M σ - 1) / 2 by ring] at this
      exact this
    exact hc.tendsto.comp hlim
  have t3 : Tendsto (fun v => hcorr (νEp σ v)) atTop (𝓝 0) := tendsto_hcorr.comp (tendsto_νEp hσ h4)
  have t4 : Tendsto (fun v => hcorr (νEm σ v)) atTop (𝓝 0) := tendsto_hcorr.comp (tendsto_νEm hσ h4)
  have t5 : Tendsto (fun v => logb 2 (νBp σ v / w σ v)) atTop (𝓝 0) := by
    have hc : ContinuousAt (logb 2) 1 := Real.continuousAt_logb (by norm_num)
    have := hc.tendsto.comp (tendsto_νBp_div_w (σ := σ))
    rw [Real.logb_one] at this
    exact this
  have := ((((t1.add t2).sub t3).sub t4).add t5).sub
    (tendsto_const_nhds (x := logb 2 (exp 1 * σ ^ 2 * M σ)))
  have e : (0 + g ((M σ - 1) / 2) - 0 - 0 + 0 - logb 2 (exp 1 * σ ^ 2 * M σ)) = Bprobe σ := by
    unfold Bprobe; ring
  rw [e] at this
  refine this.congr' ?_
  filter_upwards [eventually_ge_atTop (0:ℝ)] with v hv
  exact (IcThermal_decomp hσ h4 v hv).symm

end ProbeBound
