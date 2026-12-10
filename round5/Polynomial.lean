prelude
import Init.Core

namespace Polynomial

def bx (a b : Bool) : Bool := bif a then !b else b

def bm (a b : Bool) : Bool := bif a then b else false

theorem bx_zero {a b : Bool} (ha : a = false) (hb : b = false) : bx a b = false := by
  subst a
  subst b
  rfl

theorem bm_zero (a : Bool) {b : Bool} (hb : b = false) : bm a b = false := by
  subst b
  cases a <;> rfl

theorem boolean_idempotent (a : Bool) : bm a a = a := by
  cases a <;> rfl

theorem distribute (a b c : Bool) : bm a (bx b c) = bx (bm a b) (bm a c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem associate (a b c : Bool) : bm a (bm b c) = bm (bm a b) c := by
  cases a <;> cases b <;> cases c <;> rfl

-- A conditional equation may be multiplied by the indicator of its fiber.
theorem condition_lift (a p : Bool) (h : a = true → p = false) : bm a p = false := by
  cases a with
  | false => rfl
  | true => exact h rfl

theorem fiber_split (a p : Bool) : bx (bm a p) (bm (!a) p) = p := by
  cases a <;> cases p <;> rfl

theorem glue_zero (a : Bool) {p : Bool}
    (h1 : a = true → p = false) (h0 : a = false → p = false) : p = false := by
  cases a with
  | false => exact h0 rfl
  | true => exact h1 rfl

#print axioms bx_zero
#print axioms bm_zero
#print axioms boolean_idempotent
#print axioms distribute
#print axioms associate
#print axioms condition_lift
#print axioms fiber_split
#print axioms glue_zero
end Polynomial
