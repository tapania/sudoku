prelude
import Init.Core
import Init.Data.Int.Basic
import Init.Data.Nat.Div.Basic
namespace Theta

def bx (a b : Bool) : Bool := bif a then !b else b
def bm (a b : Bool) : Bool := bif a then b else false
def sign (b : Bool) : Int := bif b then -1 else 1
def ind (b : Bool) : Int := bif b then 1 else 0

theorem sign_mul (a b : Bool) : sign (bx a b) = sign a * sign b := by
  cases a <;> cases b <;> rfl

theorem marginal (q l : Bool) :
    sign q + sign (bx q l) = 2 * sign q * ind (!l) := by
  cases q <;> cases l <;> rfl

theorem phase_minus (q l : Bool) :
    sign q - sign (bx q l) = 2 * sign q * ind l := by
  cases q <;> cases l <;> rfl

theorem phase_interpolation (q0 q1 t : Bool) :
    bx q0 (bm t (bx q0 q1)) = (bif t then q1 else q0) := by
  cases q0 <;> cases q1 <;> cases t <;> rfl

theorem gauss_pair (q l m : Bool) :
    sign q + sign (bx q m) + sign (bx q l) + sign (bx (bx (bx q l) m) true)
      = 2 * sign (bx q (bm l m)) := by
  cases q <;> cases l <;> cases m <;> rfl

theorem rectangle_indicator (a b : Bool) :
    ind (!(bm a b)) = ind (!a) + ind (!b) - ind (bm (!a) (!b)) := by
  cases a <;> cases b <;> rfl

-- The nonzero witness on each side refutes a purported zero product cover.
theorem rectangle_cover {I J : Type} (a : I → Bool) (b : J → Bool)
    (h : ∀ i j, bm (a i) (b j) = false)
    (dec : Or (Exists (fun i => a i = true)) (Exists (fun i => a i = true) → False)) :
    (∀ i, a i = false) ∨ (∀ j, b j = false) := by
  cases dec with
  | inl ha =>
    apply Or.inr
    cases ha with
    | intro i hi =>
      intro j
      have hh := h i j
      rw [hi] at hh
      exact hh
  | inr ha =>
    apply Or.inl
    intro i
    cases hi : a i with
    | false => rfl
    | true => exact False.elim (ha ⟨i, hi⟩)

theorem rank_cover_step (a b : Bool) (ha : a = false) (hb : b = false) : bx a b = false := by
  subst a
  subst b
  rfl

-- Abstract symmetric relation underlying the quadratic colon Galois connection.
def Perp {X : Type} (R : X → X → Prop) (A : X → Prop) (b : X) : Prop :=
  ∀ a, A a → R a b

theorem double_contains {X : Type} (R : X → X → Prop)
    (sym : ∀ a b, R a b → R b a) (A : X → Prop) (a : X) (ha : A a) :
    Perp R (Perp R A) a := by
  intro b hb
  exact sym a b (hb a ha)

theorem triple_perp {X : Type} (R : X → X → Prop)
    (sym : ∀ a b, R a b → R b a) (A : X → Prop) (b : X) :
    Perp R (Perp R (Perp R A)) b ↔ Perp R A b := by
  apply Iff.intro
  case mp =>
    intro h a ha
    exact h a (double_contains R sym A a ha)
  case mpr =>
    intro h a ha
    exact sym b a (ha b h)

theorem modular_zero (n m : Nat) (lt : n < m) (zero : n % m = 0) : n = 0 := by
  rw [Nat.mod_eq_of_lt lt] at zero
  exact zero

#print axioms double_contains
#print axioms triple_perp
#print axioms modular_zero
#print axioms sign_mul
#print axioms marginal
#print axioms phase_minus
#print axioms phase_interpolation
#print axioms gauss_pair
#print axioms rectangle_indicator
#print axioms rectangle_cover
#print axioms rank_cover_step
end Theta
