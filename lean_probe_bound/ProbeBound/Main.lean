/-
The trust boundary and the final theorem.

Mathlib has no theory of bosonic Gaussian channels or of quantum capacities.  Everything that
the paper takes from the quantum-information literature is therefore stated here as a
*hypothesis* (a field of `UpperBoundInterface`), never as a Lean `axiom`.  The theorem
`Q_le_Bprobe` is a kernel-checked deduction from these hypotheses together with the
sorry-free algebra and analysis of the other files.
-/
import ProbeBound.Symplectic
import ProbeBound.Degradable
import ProbeBound.PSD
import ProbeBound.Thermal
import ProbeBound.Limit
import ProbeBound.Properties

noncomputable section

namespace ProbeBound

open Filter Topology

/-- The quantum-information inputs to the upper bound, SM Sec. S4 and the main text around
Eqs. (deg_cond_main)–(Brec).  `Q` stands for `Q(𝒩_σ)` and `QT` for `Q(𝒯_{φ_c})`.

* `dataProcessing`: `𝒯_{φ_c}` is an extension of `𝒩_σ` (tracing out the probe mode 4 of the
  dilation (Tc_main) returns `𝒩_σ`), so `Q(𝒩_σ) ≤ Q(𝒯_{φ_c})`.

* `thermalLimit`: `𝒯_{φ_c}` is degradable, because the Gaussian map `(X_𝒢, Y_𝒢)` of
  Eq. (degmap_X) satisfies the three conditions of Eq. (deg_cond) — these are the machine-checked
  theorems `XG_mul_X`, `YG_eq` and `H_posSemidef_φc`, with `(X, Y)`, `(Xᶜ, Yᶜ)` themselves
  derived from the dilation in `receiver_channel`, `environment_channel`.  For a degradable
  channel the capacity is the single-letter coherent information [Devetak–Shor 2005]; for a
  Gaussian degradable channel the supremum is attained on Gaussian inputs
  [Wolf–Pérez-García–Giedke 2007]; concavity of `I_c` for degradable channels
  [Yard–Hayden–Devetak 2008] and the Gaussian-mixture identity (mixture_main_alt) reduce it to
  thermal inputs `τ_v` with `I_c(𝒯_{φ_c}, τ_v)` nondecreasing in `v`, so
  `Q(𝒯_{φ_c}) = lim_{v→∞} I_c(𝒯_{φ_c}, τ_v)`.  Finally `I_c(𝒯_{φ_c}, τ_v) = S(B) − S(E)` with the
  Gaussian entropy `S = Σ g(ν_k − ½)` over the symplectic eigenvalues, which for the x–p
  block-diagonal covariances (`VB_xpblock`, `VE_xpblock`) are the square roots of the
  eigenvalues of `V_x V_p`, whose trace and determinant are `tInv_VB`, …, `dInv_VE`; the
  resulting `ν^{B,E}_±` of Eq. (nu_thermal) are the roots certified by `nu_roots`.  The value
  of `I_c(𝒯_{φ_c}, τ_v)` is therefore the Lean function `IcThermal σ v`. -/
structure UpperBoundInterface (σ : ℝ) where
  /-- `Q(𝒩_σ)` -/
  Q : ℝ
  /-- `Q(𝒯_{φ_c})` -/
  QT : ℝ
  /-- `Q(𝒩_σ) ≤ Q(𝒯_{φ_c})` (data processing for the extension). -/
  dataProcessing : Q ≤ QT
  /-- `Q(𝒯_{φ_c}) = lim_{v→∞} I_c(𝒯_{φ_c}, τ_v)`. -/
  thermalLimit : Tendsto (fun v => IcThermal σ v) atTop (𝓝 QT)

variable {σ : ℝ}

/-- `Q(𝒯_{φ_c}) = B_probe(σ)`, Eq. (Brec). -/
theorem QT_eq_Bprobe (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) (I : UpperBoundInterface σ) :
    I.QT = Bprobe σ :=
  tendsto_nhds_unique I.thermalLimit (tendsto_IcThermal hσ h4)

/-- **Main theorem**, Eq. (Brec): `Q(𝒩_σ) ≤ B_probe(σ)` for `0 < σ < 1/√2`. -/
theorem Q_le_Bprobe (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) (I : UpperBoundInterface σ) :
    I.Q ≤ Bprobe σ :=
  (QT_eq_Bprobe hσ h4 I) ▸ I.dataProcessing

/-- The bound is nontrivial on the whole interval: `0 < B_probe(σ)` for `0 < σ < 1/√2`. -/
theorem Bprobe_pos' (hσ : 0 < σ) (h4 : 4 * σ ^ 4 < 1) : 0 < Bprobe σ := Bprobe_pos hσ h4

/-- The condition `4σ⁴ < 1` is `σ < 1/√2`. -/
theorem four_sigma_pow_lt_iff (hσ : 0 < σ) : 4 * σ ^ 4 < 1 ↔ σ < 1 / Real.sqrt 2 := by
  have h2 : (0:ℝ) < Real.sqrt 2 := by positivity
  have hs : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  constructor
  · intro h
    by_contra hc
    push_neg at hc
    have : 1 / Real.sqrt 2 ≤ σ := hc
    have h1 : (1 / Real.sqrt 2) ^ 4 ≤ σ ^ 4 := by gcongr
    have : (1 / Real.sqrt 2) ^ 4 = 1 / 4 := by
      rw [div_pow, one_pow, show (4:ℕ) = 2 * 2 by norm_num, pow_mul, hs]; norm_num
    linarith
  · intro h
    have h1 : σ ^ 4 < (1 / Real.sqrt 2) ^ 4 := by gcongr
    have : (1 / Real.sqrt 2) ^ 4 = 1 / 4 := by
      rw [div_pow, one_pow, show (4:ℕ) = 2 * 2 by norm_num, pow_mul, hs]; norm_num
    linarith

end ProbeBound
