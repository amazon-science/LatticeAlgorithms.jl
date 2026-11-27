/-
Lean 4 certificate for the upper bound B_probe of
  "Tighter bounds on the quantum capacity of the additive Gaussian noise channel" (main_1117.tex).

This file: the definitions.  Every object below is a transcription of an equation of the
paper; the equation label is given in the docstring.  Conventions follow SM Sec. S1:
quadratures ordered x first, then p; vacuum covariance (1/2) I; N_σ adds σ² I.

Basis conventions used for the 4×4 matrices:
  receiver output B = modes (1,4):  (x₁', x₄', p₁', p₄')
  environment     E = modes (2,3):  (x₂', x₃', p₂', p₃')
  input           A             :  (x,  p)
-/
import Mathlib

noncomputable section

namespace ProbeBound

open Real Matrix

/-! ### The entropy function and the bounds, Eq. (bracket) and Eq. (Brec) -/

/-- `g(n) = (n+1) log₂(n+1) − n log₂ n`, Eq. (bracket) / Eq. (g_sm). -/
def g (n : ℝ) : ℝ := (n + 1) * logb 2 (n + 1) - n * logb 2 n

/-- `M = (1 − 4σ⁴)^{-1/2}`, Eq. (nu_thermal) / Eq. (constants). -/
def M (σ : ℝ) : ℝ := 1 / Real.sqrt (1 - 4 * σ ^ 4)

/-- `φ_c = √8 σ³ M`, Eq. (phic_def); `φ_c² = 8σ⁶/(1−4σ⁴)`, Eq. (cc_main). -/
def φc (σ : ℝ) : ℝ := Real.sqrt 8 * σ ^ 3 * M σ

/-- `B_probe(σ) = g((M−1)/2) − log₂(e σ² M)`, Eq. (Brec). -/
def Bprobe (σ : ℝ) : ℝ := g ((M σ - 1) / 2) - logb 2 (Real.exp 1 * σ ^ 2 * M σ)

/-- `f_NAJ(σ) = [log₂((1−σ²)/σ²)]₊`, Eq. (bracket). -/
def fNAJ (σ : ℝ) : ℝ := max (logb 2 ((1 - σ ^ 2) / σ ^ 2)) 0

/-- `f_FKG(σ) = [−log₂(eσ²) + 2 g((√(1+σ⁴) − 1)/2)]₊`, Eq. (bracket). -/
def fFKG (σ : ℝ) : ℝ :=
  max (-logb 2 (Real.exp 1 * σ ^ 2) + 2 * g ((Real.sqrt (1 + σ ^ 4) - 1) / 2)) 0

/-! ### The dilation, Eq. (record_main) / Eq. (S_Uphi), and the input covariance, Eq. (Vin) -/

/-- `S_x` of Eq. (S_Uphi): action of `U_φ` on `(x₁, x₂, x₃, x₄)`. -/
def Sx (φ : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![1, 1, 0, 0;
     0, 1, 0, 0;
     -1, -1, 1, 0;
     -φ, -φ, φ, 1]

/-- `S_p` of Eq. (S_Uphi): action of `U_φ` on `(p₁, p₂, p₃, p₄)`. -/
def Sp (φ : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![1, 0, 1, 0;
     -1, 1, 0, 0;
     0, 0, 1, -φ;
     0, 0, 0, 1]

/-- `D_x = diag(V_xx, σ², 1/4σ², 1/2)`, Eq. (Vin). -/
def Dx (σ Vxx : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![Vxx, 0, 0, 0;
     0, σ ^ 2, 0, 0;
     0, 0, 1 / (4 * σ ^ 2), 0;
     0, 0, 0, 1 / 2]

/-- `D_p = diag(V_pp, 1/4σ², σ², 1/2)`, Eq. (Vin). -/
def Dp (σ Vpp : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![Vpp, 0, 0, 0;
     0, 1 / (4 * σ ^ 2), 0, 0;
     0, 0, σ ^ 2, 0;
     0, 0, 0, 1 / 2]

/-- `C = diag(V_xp, 0, 0, 0)`, Eq. (Vin). -/
def Cxp (Vxp : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![Vxp, 0, 0, 0;
     0, 0, 0, 0;
     0, 0, 0, 0;
     0, 0, 0, 0]

/-- The input covariance matrix as a 2×2 block, Eq. (Vin). -/
def Vin (Vxx Vxp Vpp : ℝ) : Matrix (Fin 2) (Fin 2) ℝ := !![Vxx, Vxp; Vxp, Vpp]

/-! ### The extension and its complement as Gaussian channels, Eqs. (XY_rec), (XY_env)

All four matrices are written in the bases given at the top of the file: rows of `X`, `Y`
are `(x₁', x₄', p₁', p₄')`, rows of `Xc`, `Yc` are `(x₂', x₃', p₂', p₃')`, and columns of
`X`, `Xc` are the input quadratures `(x, p)`. -/

/-- `X = X_x ⊕ X_p` with `X_x = (1, −φ)ᵀ`, `X_p = (1, 0)ᵀ`, Eq. (XY_rec). -/
def X (φ : ℝ) : Matrix (Fin 4) (Fin 2) ℝ :=
  !![1, 0;
     -φ, 0;
     0, 1;
     0, 0]

/-- `Y = Y_x ⊕ Y_p`, Eq. (XY_rec). -/
def Y (σ φ : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![σ ^ 2, -φ * σ ^ 2, 0, 0;
     -φ * σ ^ 2, φ ^ 2 * σ ^ 2 + φ ^ 2 / (4 * σ ^ 2) + 1 / 2, 0, 0;
     0, 0, σ ^ 2, 0;
     0, 0, 0, 1 / 2]

/-- `Xᶜ = Xᶜ_x ⊕ Xᶜ_p` with `Xᶜ_x = (0, −1)ᵀ`, `Xᶜ_p = (−1, 0)ᵀ`, Eq. (XY_env). -/
def Xc : Matrix (Fin 4) (Fin 2) ℝ :=
  !![0, 0;
     -1, 0;
     0, -1;
     0, 0]

/-- `Yᶜ = Yᶜ_x ⊕ Yᶜ_p`, Eq. (XY_env). -/
def Yc (σ φ : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![σ ^ 2, -σ ^ 2, 0, 0;
     -σ ^ 2, σ ^ 2 + 1 / (4 * σ ^ 2), 0, 0;
     0, 0, 1 / (4 * σ ^ 2), 0;
     0, 0, 0, σ ^ 2 + φ ^ 2 / 2]

/-- The symplectic form `Ω = ((0,1),(−1,0)) ⊗ I₂` in the "x first" basis, Eq. (deg_cond_main). -/
def Ω4 : Matrix (Fin 4) (Fin 4) ℝ :=
  !![0, 0, 1, 0;
     0, 0, 0, 1;
     -1, 0, 0, 0;
     0, -1, 0, 0]

/-! ### The degrading map, Eqs. (degmap_X), (degmap) -/

/-- `q := φ² + 2σ² = 4σ²R`, the combination appearing in Eq. (degmap). -/
def q (σ φ : ℝ) : ℝ := φ ^ 2 + 2 * σ ^ 2

/-- `K = 1 − 4σ⁴ − 8σ⁶/φ²`, Eq. (K_value). -/
def K (σ φ : ℝ) : ℝ := 1 - 4 * σ ^ 4 - 8 * σ ^ 6 / φ ^ 2

/-- `X_𝒢` of Eq. (degmap_X): rows `(x₂', x₃', p₂', p₃')`, columns `(x₁', x₄', p₁', p₄')`. -/
def XG (σ φ : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![-4 * σ ^ 4, -4 * σ ^ 4 / φ, 0, 0;
     -2 * σ ^ 2 / q σ φ, φ / q σ φ, 0, 0;
     0, 0, -1, -2 * σ ^ 2 / φ;
     0, 0, 0, 0]

/-- `Y_𝒢 := Yᶜ − X_𝒢 Y X_𝒢ᵀ`, the second condition of Eq. (deg_cond). -/
def YG (σ φ : ℝ) : Matrix (Fin 4) (Fin 4) ℝ := Yc σ φ - XG σ φ * Y σ φ * (XG σ φ)ᵀ

/-- The claimed value of `Y_𝒢`, Eq. (degmap). -/
def YGdiag (σ φ : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![σ ^ 2 * K σ φ, 0, 0, 0;
     0, 1 / (2 * q σ φ), 0, 0;
     0, 0, K σ φ / (4 * σ ^ 2), 0;
     0, 0, 0, q σ φ / 2]

/-- `Λ := Ω − X_𝒢 Ω X_𝒢ᵀ`, Eq. (Lambda_full). -/
def Λ (σ φ : ℝ) : Matrix (Fin 4) (Fin 4) ℝ := Ω4 - XG σ φ * Ω4 * (XG σ φ)ᵀ

/-- `H := Y_𝒢 + (i/2) Λ`, the complete-positivity matrix of Eq. (deg_cond), as a complex matrix. -/
def H (σ φ : ℝ) : Matrix (Fin 4) (Fin 4) ℂ :=
  (YG σ φ).map (algebraMap ℝ ℂ) + ((Complex.I / 2) : ℂ) • (Λ σ φ).map (algebraMap ℝ ℂ)

/-! ### Thermal input, Eqs. (nu_thermal), (Ic_thermal), (thermal_blocks), (invariants) -/

/-- `u = v + σ²`. -/
def u (σ v : ℝ) : ℝ := v + σ ^ 2
/-- `w = v + 1/4σ²`. -/
def w (σ v : ℝ) : ℝ := v + 1 / (4 * σ ^ 2)

/-- `A_± = (u ± M/2)² + ½ φ_c² u`, Eq. (nu_thermal). -/
def Aplus (σ v : ℝ) : ℝ := (u σ v + M σ / 2) ^ 2 + (φc σ) ^ 2 * u σ v / 2
def Aminus (σ v : ℝ) : ℝ := (u σ v - M σ / 2) ^ 2 + (φc σ) ^ 2 * u σ v / 2
/-- `B_± = σ²(M ± 1)² w + σ⁴ M²`, Eq. (nu_thermal). -/
def Bplus (σ v : ℝ) : ℝ := σ ^ 2 * (M σ + 1) ^ 2 * w σ v + σ ^ 4 * (M σ) ^ 2
def Bminus (σ v : ℝ) : ℝ := σ ^ 2 * (M σ - 1) ^ 2 * w σ v + σ ^ 4 * (M σ) ^ 2

/-- `ν^B_± = ½(√A₊ ± √A₋)`, Eq. (nu_thermal). -/
def νBp (σ v : ℝ) : ℝ := (Real.sqrt (Aplus σ v) + Real.sqrt (Aminus σ v)) / 2
def νBm (σ v : ℝ) : ℝ := (Real.sqrt (Aplus σ v) - Real.sqrt (Aminus σ v)) / 2
/-- `ν^E_± = ½(√B₊ ± √B₋)`, Eq. (nu_thermal). -/
def νEp (σ v : ℝ) : ℝ := (Real.sqrt (Bplus σ v) + Real.sqrt (Bminus σ v)) / 2
def νEm (σ v : ℝ) : ℝ := (Real.sqrt (Bplus σ v) - Real.sqrt (Bminus σ v)) / 2

/-- `I_c(𝒯_{φ_c}, τ_v) = Σ_± [g(ν^B_± − ½) − g(ν^E_± − ½)]`, Eq. (Ic_thermal). -/
def IcThermal (σ v : ℝ) : ℝ :=
  g (νBp σ v - 1 / 2) + g (νBm σ v - 1 / 2) - g (νEp σ v - 1 / 2) - g (νEm σ v - 1 / 2)

/-- Receiver covariance for the thermal input `v I₂` at coupling `φ`: `X (vI) Xᵀ + Y`. -/
def VB (σ φ v : ℝ) : Matrix (Fin 4) (Fin 4) ℝ := X φ * (v • (1 : Matrix (Fin 2) (Fin 2) ℝ)) * (X φ)ᵀ + Y σ φ
/-- Environment covariance for the thermal input `v I₂`: `Xᶜ (vI) Xᶜᵀ + Yᶜ`. -/
def VE (σ φ v : ℝ) : Matrix (Fin 4) (Fin 4) ℝ := Xc * (v • (1 : Matrix (Fin 2) (Fin 2) ℝ)) * Xcᵀ + Yc σ φ

/-- The `x` block (modes 1,4) of a 4×4 matrix in the `(x,x,p,p)` ordering. -/
def xblock (V : Matrix (Fin 4) (Fin 4) ℝ) : Matrix (Fin 2) (Fin 2) ℝ := !![V 0 0, V 0 1; V 1 0, V 1 1]
/-- The `p` block (modes 1,4). -/
def pblock (V : Matrix (Fin 4) (Fin 4) ℝ) : Matrix (Fin 2) (Fin 2) ℝ := !![V 2 2, V 2 3; V 3 2, V 3 3]
/-- The `x`–`p` cross block. -/
def xpblock (V : Matrix (Fin 4) (Fin 4) ℝ) : Matrix (Fin 2) (Fin 2) ℝ := !![V 0 2, V 0 3; V 1 2, V 1 3]

/-- `t = tr(V_x V_p)` and `d = det V_x det V_p` for an `x`–`p` block-diagonal covariance,
Eq. (nu_general). -/
def tInv (V : Matrix (Fin 4) (Fin 4) ℝ) : ℝ := trace (xblock V * pblock V)
def dInv (V : Matrix (Fin 4) (Fin 4) ℝ) : ℝ := det (xblock V) * det (pblock V)

end ProbeBound
