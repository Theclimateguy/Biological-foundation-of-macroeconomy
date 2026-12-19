import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination

namespace Separation

-- X is target output, e is target effort, C is the stock primitive's
-- derivative times the coefficient of (stationary effort - actual effort).
theorem iff_split (P X w e S g C : ℝ) :
    (∀ E : ℝ, (X-w)*e-(P-w)*E = C*(S-E)-g*(E-e)*(P-X)) ↔
    (C = P-w-g*(P-X) ∧ C*(e-S)= e*(P-X)) := by
  constructor
  · intro h
    have h0 := h 0
    have h1 := h 1
    have ht := h e
    constructor <;> linarith
  · rintro ⟨hc, he⟩ E
    linear_combination he + (E-e)*hc

theorem grove {q x v h : ℝ} (hv : v ≠ 0) (hh : h ≠ 0) (e : ℝ) :
    (1+q/v-2*q)-((1-v*q)+(x-(1-v*q))*e) =
    ((v-1)/h)*(h*((1-x)*(1-e)-q/v))-v*(e-(1-1/v))*(x-(1-q)) := by
  field_simp
  ring

theorem lyapunov {x q : ℝ} (hx : x < 1) (hq : q ≠ 0) (e r : ℝ) :
    (x-(1-q))*((1-e)-r/(1-x))+(e-(1-r/q))*(x-(1-q)) =
    -r*(x-(1-q))^2/((1-x)*q) := by
  have hn : 1-x ≠ 0 := (sub_pos.mpr hx).ne'
  field_simp
  ring

end Separation
#print axioms Separation.iff_split
#print axioms Separation.grove
#print axioms Separation.lyapunov
