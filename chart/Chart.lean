prelude
import Init.Core
namespace ShtukaChart
universe u v

def bxor (a b : Bool) : Bool := if a then !b else b

theorem xor_eq_of_diff_eq (a b c d : Bool)
    (h : bxor a c = bxor b d) : bxor a b = bxor c d := by
  cases a <;> cases b <;> cases c <;> cases d <;> first | rfl | exact False.elim (Bool.noConfusion h)

-- A shared right-hand side is evaluated pointwise at the chosen branch.
def rhs {A : Type u} (p q : A → Bool) (x : A) : Bool := bxor (p x) (q x)
theorem shared_rhs {A : Type u} (p q : A → Bool) (a : A) : rhs p q a = bxor (p a) (q a) := rfl

theorem eliminate_rhs (f pivot old target : Bool) (h : pivot = target) (hf : bxor f pivot = old) : f = bxor old target := by
  cases f <;> cases pivot <;> cases old <;> cases target <;> first | rfl | exact False.elim (Bool.noConfusion h) | exact False.elim (Bool.noConfusion hf)

-- An impossible local unit pattern cannot be the selected placement.
theorem unsupported {A : Type u} (value : A → Bool) (a : A)
    (h : ∀ x, value x = true → x = a → False) : value a = false := by
  cases hv : value a with
  | false => rfl
  | true => exact False.elim (h a hv rfl)

-- Backward masks quantify over a suffix; extending by one block is OR.
def support {A : Type u} {B : Type v} (valid : A → B → Prop) (a : A) : Prop := Exists (fun b => valid a b)
theorem backward_step {A : Type u} {B C : Type v} (valid : A → B → C → Prop) (a : A) :
    Exists (fun p : B × C => valid a p.1 p.2) ↔ Exists (fun b => support (fun a c => valid a b c) a) :=
  ⟨fun h => Exists.elim h (fun p hp => ⟨p.1,⟨p.2,hp⟩⟩),
   fun h => Exists.elim h (fun b hb => Exists.elim hb (fun c hc => ⟨(b,c),hc⟩))⟩

theorem intersect_support {A : Type u} {B : Type v} (p q : A → B → Prop) (a : A)
    (h : Exists (fun b => p a b ∧ q a b)) : support p a ∧ support q a :=
  Exists.elim h (fun b hb => ⟨⟨b,hb.1⟩,⟨b,hb.2⟩⟩)

theorem empty_upper_prunes {A : Type u} (exact upper : A → Prop)
    (h : ∀ a, exact a → upper a) (e : ∀ a, Not (upper a)) : ∀ a, Not (exact a) :=
  fun a ha => e a (h a ha)

-- Gluing evaluations on the union of two spans: differences across two
-- representations lie in the intersection, where functionals must agree.
theorem gluing_independent (left right left' right' : Bool)
    (agreement : bxor left left' = bxor right right') :
    bxor left right = bxor left' right' := xor_eq_of_diff_eq left right left' right' agreement

#print axioms xor_eq_of_diff_eq
#print axioms shared_rhs
#print axioms eliminate_rhs
#print axioms unsupported
#print axioms backward_step
#print axioms intersect_support
#print axioms empty_upper_prunes
#print axioms gluing_independent
end ShtukaChart
