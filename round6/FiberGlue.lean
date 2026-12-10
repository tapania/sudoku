prelude
import Init.Core
namespace FiberGlue

def bx (a b : Bool) : Bool := bif a then !b else b
def bm (a b : Bool) : Bool := bif a then b else false

theorem condition_product (a : Bool) {l b : Bool} (h : l = b) : bm a (bx l b) = false := by
  subst b
  cases l <;> cases a <;> rfl

theorem glue_binary (l p : Bool) (h0 : l = false → p = false) (h1 : l = true → p = false) : p = false := by
  cases l with
  | false => exact h0 rfl
  | true => exact h1 rfl

theorem glue_failed (l p : Bool) (bad : l = false → False) (h : l = true → p = false) : p = false := by
  cases l with
  | false => exact False.elim (bad rfl)
  | true => exact h rfl

theorem glue_cover {I : Type} (p : Bool) (C : I → Prop)
    (cover : Exists C) (h : ∀ i, C i → p = false) : p = false := by
  cases cover with
  | intro i hi => exact h i hi

theorem glue_two_covers {I J : Type} (p : Bool) (C : I → Prop) (D : J → Prop)
    (coverC : Exists C) (coverD : Exists D)
    (h : ∀ i j, C i → D j → p = false) : p = false := by
  cases coverC with
  | intro i hi =>
    cases coverD with
    | intro j hj => exact h i j hi hj

theorem sum_zero {a b : Bool} (ha : a = false) (hb : b = false) : bx a b = false := by
  subst a
  subst b
  rfl

#print axioms condition_product
#print axioms glue_binary
#print axioms glue_failed
#print axioms glue_cover
#print axioms glue_two_covers
#print axioms sum_zero
end FiberGlue
