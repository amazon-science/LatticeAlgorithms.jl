/-
The dilation of Eq. (record_main) really produces the Gaussian channels (X, Y) and (Xᶜ, Yᶜ)
of Eqs. (XY_rec)–(XY_env).  SM Sec. S4.1.
-/
import ProbeBound.Defs

noncomputable section

namespace ProbeBound

open Matrix

/-- `S_x S_pᵀ = I₄`: the symplectic condition for a block-diagonal `S`, SM Sec. S4.1. -/
theorem Sx_mul_Sp_transpose (φ : ℝ) : Sx φ * (Sp φ)ᵀ = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Sx, Sp, Matrix.mul_apply, Fin.sum_univ_four]

/-- Output covariance blocks `V_out^{xx} = S_x D_x S_xᵀ` etc., Eq. (Vout). -/
def VoutXX (σ φ Vxx : ℝ) : Matrix (Fin 4) (Fin 4) ℝ := Sx φ * Dx σ Vxx * (Sx φ)ᵀ
def VoutPP (σ φ Vpp : ℝ) : Matrix (Fin 4) (Fin 4) ℝ := Sp φ * Dp σ Vpp * (Sp φ)ᵀ
def VoutXP (φ Vxp : ℝ) : Matrix (Fin 4) (Fin 4) ℝ := Sx φ * Cxp Vxp * (Sp φ)ᵀ

/-- Restriction of the output covariance to the receiver's modes `(1,4)`, in the basis
`(x₁', x₄', p₁', p₄')`.  The `(p,x)` block is the transpose of the `(x,p)` block. -/
def restrictB (Vxx Vpp Vxp : Matrix (Fin 4) (Fin 4) ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![Vxx 0 0, Vxx 0 3, Vxp 0 0, Vxp 0 3;
     Vxx 3 0, Vxx 3 3, Vxp 3 0, Vxp 3 3;
     Vxp 0 0, Vxp 3 0, Vpp 0 0, Vpp 0 3;
     Vxp 0 3, Vxp 3 3, Vpp 3 0, Vpp 3 3]

/-- Restriction to the environment's modes `(2,3)`, basis `(x₂', x₃', p₂', p₃')`. -/
def restrictE (Vxx Vpp Vxp : Matrix (Fin 4) (Fin 4) ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![Vxx 1 1, Vxx 1 2, Vxp 1 1, Vxp 1 2;
     Vxx 2 1, Vxx 2 2, Vxp 2 1, Vxp 2 2;
     Vxp 1 1, Vxp 2 1, Vpp 1 1, Vpp 1 2;
     Vxp 1 2, Vxp 2 2, Vpp 2 1, Vpp 2 2]

/-- The receiver's output covariance for a general input covariance `V`: `X V Xᵀ + Y`. -/
def VBgen (σ φ : ℝ) (V : Matrix (Fin 2) (Fin 2) ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  X φ * V * (X φ)ᵀ + Y σ φ
/-- The environment's output covariance for a general input covariance `V`: `Xᶜ V Xᶜᵀ + Yᶜ`. -/
def VEgen (σ φ : ℝ) (V : Matrix (Fin 2) (Fin 2) ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  Xc * V * Xcᵀ + Yc σ φ

set_option maxHeartbeats 2000000 in
/-- Eq. (XY_rec): restricting `S V_in Sᵀ` to modes `(1,4)` gives `X V Xᵀ + Y`, for every
input covariance matrix `V`. -/
theorem receiver_channel (σ φ Vxx Vxp Vpp : ℝ) :
    restrictB (VoutXX σ φ Vxx) (VoutPP σ φ Vpp) (VoutXP φ Vxp) = VBgen σ φ (Vin Vxx Vxp Vpp) := by
  simp only [restrictB, VoutXX, VoutPP, VoutXP, VBgen, Vin]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Sx, Sp, Dx, Dp, Cxp, X, Y,
      Matrix.mul_apply, Fin.sum_univ_succ, Matrix.vecHead, Matrix.vecTail, Function.swap] <;> ring

set_option maxHeartbeats 2000000 in
/-- Eq. (XY_env): restricting `S V_in Sᵀ` to modes `(2,3)` gives `Xᶜ V Xᶜᵀ + Yᶜ`. -/
theorem environment_channel (σ φ Vxx Vxp Vpp : ℝ) :
    restrictE (VoutXX σ φ Vxx) (VoutPP σ φ Vpp) (VoutXP φ Vxp) = VEgen σ φ (Vin Vxx Vxp Vpp) := by
  simp only [restrictE, VoutXX, VoutPP, VoutXP, VEgen, Vin]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Sx, Sp, Dx, Dp, Cxp, Xc, Yc,
      Matrix.mul_apply, Fin.sum_univ_succ, Matrix.vecHead, Matrix.vecTail, Function.swap] <;> ring

end ProbeBound
