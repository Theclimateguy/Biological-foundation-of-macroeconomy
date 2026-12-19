import Mathlib.Tactic.LinearCombination
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace Accumulation

-- On an interval, equality at two genuinely different harvest rates fixes both coefficients.
theorem identify (a p b h s r k c d : ℝ) (hd : c ≠ d)
    (hc : h*(a*(p-c)-b) = s*(p-c-r*k))
    (he : h*(a*(p-d)-b) = s*(p-d-r*k)) :
    h*a = s ∧ h*b = s*r*k := by
  have hz : (h*a-s)*(d-c) = 0 := by linarith
  have h1 := sub_eq_zero.mp ((mul_eq_zero.mp hz).resolve_right (sub_ne_zero.mpr hd.symm))
  exact ⟨h1, by linear_combination (p-c)*h1 - hc⟩

-- Characterization with fixed calendar and reported gross output.
theorem calendar {a r : ℝ} (ha : a ≠ 0) (hr : r ≠ 0)
    (p b h k c d : ℝ) (hd : c ≠ d) :
    (h*(a*(p-c)-b) = p-c-r*k ∧ h*(a*(p-d)-b) = p-d-r*k) ↔
    (h = 1/a ∧ k = (b/a)/r) := by
  constructor
  · rintro ⟨h1,h2⟩
    obtain ⟨he,hb⟩ := identify a p b h 1 r k c d hd (by simpa using h1) (by simpa using h2)
    have hh := (eq_div_iff ha).mpr he
    refine ⟨hh, ?_⟩
    rw [hh] at hb
    field_simp at hb ⊢
    linarith
  · rintro ⟨rfl,rfl⟩
    constructor <;> field_simp

-- If R = B/A is differentiated along the original path, the multiplier is A R'.
theorem replacement {x R : ℝ → ℝ} {t a p c b u : ℝ}
    (hx : HasDerivAt x (a*(p-c)-b) t) (hR : HasDerivAt R u (x t))
    (hb : b = a*R (x t)) :
    HasDerivAt (fun v => R (x v)) ((a*u)*(p-c-R (x t))) t := by
  rw [hb] at hx
  rw [show a*u*(p-c-R (x t)) = u*(a*(p-c)-a*R (x t)) by ring]
  exact hR.comp t hx

-- Changing only the recorded stock does not change A R'.
theorem invariance {j : ℝ} (hj : j ≠ 0) (a u : ℝ) :
    (j*a)*(u/j) = a*u := by field_simp

-- A single equation records only the fate-adjusted total harvest.
theorem exchange (a p b c d u v z : ℝ) :
    (a*p-b-u*(c+z)-v*(d-z)) - (a*p-b-u*c-v*d) = (v-u)*z := by ring

-- For the quadratic example the chord gives an exact non-negative slack.
theorem pulse (x c r : ℝ) :
    x*((1-x)*x-r) - (1-x)*x*c - ((1-x)*(x-c)^2-r*x) =
      (1-x)*c*(x-c) := by ring

end Accumulation
#print axioms Accumulation.identify
#print axioms Accumulation.calendar
#print axioms Accumulation.replacement
#print axioms Accumulation.invariance
#print axioms Accumulation.exchange
#print axioms Accumulation.pulse
