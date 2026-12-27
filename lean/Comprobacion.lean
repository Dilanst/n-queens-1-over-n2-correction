import Puente
import FormulaSegundo
import ExistenciaC2

/-! Shows the statements and the axioms on which their proofs depend.
Usage: `lake env lean Comprobacion.lean` after `lake build`. -/

#print Elemental.Enunciado
#print ReinasSegundo.FormulaSegundo
#check @Puente.final
#print axioms Puente.final
#check @ReinasSegundo.formulaSegundo
#print axioms ReinasSegundo.formulaSegundo
