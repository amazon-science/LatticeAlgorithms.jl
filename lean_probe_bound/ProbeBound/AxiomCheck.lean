/-
Axiom audit.  Every `#print axioms` below must list only
  propext, Classical.choice, Quot.sound
and in particular no `sorryAx`.  `lake env lean ProbeBound/AxiomCheck.lean` prints them.
-/
import ProbeBound.Main

namespace ProbeBound

-- SM Sec. S4.1: the dilation produces (X, Y) and (Xᶜ, Yᶜ)
#print axioms Sx_mul_Sp_transpose
#print axioms receiver_channel
#print axioms environment_channel

-- SM Sec. S4.2 (sufficiency): the degrading map
#print axioms XG_mul_X
#print axioms YG_eq
#print axioms H_posSemidef
#print axioms H_posSemidef_φc
#print axioms K_nonneg
#print axioms K_φc

-- SM Sec. S4.4: thermal input, invariants and eigenvalues
#print axioms VB_xpblock
#print axioms VE_xpblock
#print axioms tInv_VB
#print axioms dInv_VB
#print axioms tInv_VE
#print axioms dInv_VE
#print axioms Aplus_eq
#print axioms Bminus_eq
#print axioms nu_roots
#print axioms νE_prod

-- SM Sec. S4.4: the limit, Eq. (Brec)
#print axioms tendsto_hcorr
#print axioms tendsto_IcThermal

-- SM Sec. S4.5: closed form and positivity
#print axioms Bprobe_eq
#print axioms Bprobe_pos

-- the final theorem
#print axioms QT_eq_Bprobe
#print axioms Q_le_Bprobe

end ProbeBound
