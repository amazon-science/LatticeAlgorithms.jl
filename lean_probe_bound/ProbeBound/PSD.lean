/-
Third condition of Eq. (deg_cond): `H = Y_𝒢 + (i/2)Λ ≥ 0` for every `φ ≥ φ_c`, exhibited as
`H = Bᴴ B` with `B` of rank two.  SM Sec. S4.2, Eq. (degmap_H).

Row 0 of `B` carries the `(1,3)` block `K·w₁w₁ᴴ`, `w₁ = (σ, −i/2σ)`; row 1 the `(2,4)` block
`w₂w₂ᴴ`, `w₂ = (1/√(2q), −i√(q/2))`.  Both blocks are rank one: `H` is the covariance of a single
squeezed vacuum plus `K ≥ 0` times another, and at `φ = φ_c` (`K = 0`) a single squeezed vacuum.
-/
import ProbeBound.Degradable

noncomputable section

namespace ProbeBound

open Matrix Real
open scoped ComplexOrder

/-- The factor `B`, written with two real parameters `sK = √K`, `sq = √(q/2)`. -/
def Bfac' (σ sK sq : ℝ) : Matrix (Fin 2) (Fin 4) ℂ :=
  !![(sK * σ : ℝ), 0, (sK / (2 * σ) : ℝ) * Complex.I, 0;
     0, (1 / (2 * sq) : ℝ), 0, (sq : ℝ) * Complex.I]

theorem H_eq_factor' {σ φ sK sq : ℝ} (hσ : 0 < σ) (hφ0 : φ ≠ 0) (hq : 0 < q σ φ)
    (hsK : sK ^ 2 = K σ φ) (hsq : sq ^ 2 = q σ φ / 2) (hsq0 : sq ≠ 0) :
    H σ φ = (Bfac' σ sK sq)ᴴ * Bfac' σ sK sq := by
  have hs : σ ≠ 0 := hσ.ne'
  have hsK' : sK * sK = K σ φ := by rw [← hsK]; ring
  have hsq' : sq * sq = q σ φ / 2 := by rw [← hsq]; ring
  rw [H, YG_eq hσ hφ0, Λ_eq hσ hφ0]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [YGdiag, Λval, Bfac', Matrix.mul_apply, Fin.sum_univ_succ, Matrix.vecHead, Matrix.vecTail,
      Function.swap, Matrix.conjTranspose_apply, Complex.ext_iff, ← Complex.ofReal_pow,
      hsK, hsK', hsq, hsq'] <;>
    field_simp <;>
    ring_nf <;>
    (try simp [hsK, hsK', hsq, hsq', pow_two, Complex.mul_re, Complex.mul_im,
      Complex.ofReal_re, Complex.ofReal_im]) <;>
    (try constructor) <;> (try field_simp) <;> (try ring) <;> (try simp [pow_two] at hsK; nlinarith [hsK])

/-- The factor with `sK = √K`, `sq = √(q/2)`. -/
def Bfac (σ φ : ℝ) : Matrix (Fin 2) (Fin 4) ℂ :=
  Bfac' σ (Real.sqrt (K σ φ)) (Real.sqrt (q σ φ / 2))

theorem H_eq_factor {σ φ : ℝ} (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) (hφ : φc σ ≤ φ) :
    H σ φ = (Bfac σ φ)ᴴ * Bfac σ φ := by
  have hc := φc_pos hσ h4
  have hφ0 : φ ≠ 0 := (lt_of_lt_of_le hc hφ).ne'
  have hK := K_nonneg hσ h4 hφ
  have hq := q_pos (φ := φ) hσ
  exact H_eq_factor' hσ hφ0 hq (Real.sq_sqrt hK) (Real.sq_sqrt (by positivity))
    (Real.sqrt_pos.mpr (by positivity)).ne'

/-- Third condition of Eq. (deg_cond): `H ≥ 0` for every `φ ≥ φ_c`.  Together with
`XG_mul_X` and `YG_eq` this is the sufficiency half of Eq. (cc_main): `𝒯_φ` is degradable. -/
theorem H_posSemidef {σ φ : ℝ} (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) (hφ : φc σ ≤ φ) :
    (H σ φ).PosSemidef := by
  rw [H_eq_factor hσ h4 hφ]
  exact Matrix.posSemidef_conjTranspose_mul_self _

/-- The case used for the bound: `𝒯_{φ_c}` is degradable. -/
theorem H_posSemidef_φc {σ : ℝ} (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) : (H σ (φc σ)).PosSemidef :=
  H_posSemidef hσ h4 le_rfl

end ProbeBound
