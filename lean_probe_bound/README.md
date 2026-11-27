# Lean 4 certificate for the upper bound `B_probe`

Machine-checked companion to SM Sec. S4 of *Tighter bounds on the quantum capacity of the
additive Gaussian noise channel* (`main_1117.tex`): the derivation of

    Q(N_σ) ≤ Q(T_{φ_c}) = B_probe(σ) := g((M−1)/2) − log₂(e σ² M),   M = (1 − 4σ⁴)^{-1/2},

for `0 < σ < 1/√2`, Eq. (Brec).

## What is checked and what is assumed

Mathlib has no theory of bosonic Gaussian channels or quantum capacities. The certificate
therefore follows the "explicit semantic interface" pattern: results taken from the
quantum-information literature are fields of a `structure` (hypotheses), never Lean `axiom`s,
and the kernel checks the deduction from those hypotheses. No file contains `sorry`.

**Hypotheses** (`ProbeBound/Main.lean`, `UpperBoundInterface σ`):

| field | content | source |
|---|---|---|
| `dataProcessing` | `Q(N_σ) ≤ Q(T_{φ_c})` because `Tr_F ∘ T_{φ_c} = N_σ` | data processing |
| `thermalLimit` | `Q(T_{φ_c}) = lim_{v→∞} I_c(T_{φ_c}, τ_v)`, with `I_c(T_{φ_c}, τ_v)` given by the Lean function `IcThermal σ v` of Eq. (Ic_thermal) | Devetak–Shor 2005 (degradable ⇒ single-letter); Wolf–Pérez-García–Giedke 2007 (Gaussian extremality); Yard–Hayden–Devetak 2008 (concavity) + Eq. (mixture_main_alt) (thermal inputs suffice); `S(Gaussian) = Σ g(ν_k − ½)` |

The precondition of `thermalLimit`, that `T_{φ_c}` *is* degradable, is not assumed: it is the
machine-checked content of `Degradable.lean`.

**Machine-checked** (sorry-free; `AxiomCheck.lean` lists only `propext, Classical.choice, Quot.sound`):

| file | paper | statement |
|---|---|---|
| `Symplectic.lean` | Eq. (S_Uphi), (Vin)–(XY_env) | `S_x S_pᵀ = I`; restricting `S V_in Sᵀ` to modes (1,4) gives `X V Xᵀ + Y`, to modes (2,3) gives `Xᶜ V Xᶜᵀ + Yᶜ`, for every input covariance `V` |
| `Degradable.lean` | Eq. (deg_cond), (degmap_X)–(degmap_H) | for every `φ ≥ φ_c`: `X_𝒢 X = Xᶜ`, `Yᶜ − X_𝒢 Y X_𝒢ᵀ = diag(σ²K, 1/2q, K/4σ², q/2)`, and `H = Y_𝒢 + (i/2)(Ω − X_𝒢 Ω X_𝒢ᵀ) ⪰ 0` (exhibited as `Bᴴ B`); `K ≥ 0 ⇔ φ ≥ φ_c`; `K(φ_c) = 0` |
| `Thermal.lean` | Eq. (thermal_blocks)–(invariants), (nu_general) | thermal-input covariances are x–p block diagonal; `t_B, d_B, t_E, d_E`; `A_± = t_B ± 2√d_B`, `B_± = t_E ± 2√d_E`; `ν_±` of Eq. (nu_thermal) satisfy `ν₊² + ν₋² = t`, `ν₊ν₋ = √d`, hence are roots of `λ² − tλ + d`; `ν^E₊ν^E₋ = σ²Mw` |
| `Limit.lean` | Eq. (Brec) | `lim_{v→∞} IcThermal σ v = B_probe(σ)` |
| `Properties.lean` | SM Sec. S4.5 | `B_probe = (M/2) log₂((M+1)/(M−1)) − log₂ e`; `B_probe(σ) > 0` on `0 < σ < 1/√2` |
| `Main.lean` | Eq. (Brec) | `Q_le_Bprobe : UpperBoundInterface σ → Q ≤ B_probe σ` |

Not formalised: the *necessity* half of Eq. (cc_main) (no degrading map exists for `φ < φ_c`),
the monotonicity `Q(T_{φ_c}) ≤ Q(T_φ)`, the `1/v` correction coefficient `C(σ)`, the comparisons
with `f_NAJ`, `f_FKG`, and SM Sec. S5 (Petz). None of these enters the validity of the bound.

## Build

```bash
export PATH="$HOME/.elan/bin:$PATH"
lake exe cache get          # Mathlib oleans, once
lake build                  # must end "Build completed successfully"
lake env lean ProbeBound/AxiomCheck.lean   # must show no sorryAx
```

Toolchain `leanprover/lean4:v4.36.0`, Mathlib tag `v4.36.0` (pinned in `lakefile.toml` and
`lake-manifest.json`; do not float).

## AI statement

The Lean files were drafted with Anthropic Claude Fable 5.1 from the equations of the paper
and iterated against the Lean compiler; the author reviewed every statement for fidelity to the
paper. Correctness of the proofs is established by the Lean kernel, not by the model.
