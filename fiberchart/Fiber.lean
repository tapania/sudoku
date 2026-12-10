prelude
import Init.Core
namespace ShtukaFiber
universe u v

def bxor (a b : Bool) : Bool := if a then !b else b

def exact3 (a b c : Bool) : Bool :=
  if a then (!b && !c) else bxor b c

theorem ternary_parity (a b : Bool) :
  exact3 a b (!(bxor a b)) = (!(a && b)) := by
  cases a <;> cases b <;> rfl

theorem ternary_forced (b c : Bool) :
  exact3 true b c = (!b && !c) := rfl

-- Aligned shared observable: when it is 1, both private bits are forced;
-- when it is 0, neither private bit is constrained by these groups.
theorem aligned (s a b : Bool) :
  (exact3 s a (!(bxor s a)) && exact3 s b (!(bxor s b))) =
  (if s then (!a && !b) else true) := by
  cases s <;> cases a <;> cases b <;> rfl

-- Opposite polarities: exactly one private bit is forced in either fiber.
theorem opposed (s a b : Bool) :
  (exact3 s a (!(bxor s a)) && exact3 (!s) b (!(bxor (!s) b))) =
  (if s then !a else !b) := by
  cases s <;> cases a <;> cases b <;> rfl

-- Distinct one-hot labels give linearly independent differences from a
-- common base, at each private coordinate. The recursive XOR formulation
-- is on arbitrary finite lists, not restricted to ternary groups.
def parity (xs : List Bool) : Bool :=
  match xs with
  | .nil => false
  | .cons x rest => bxor x (parity rest)

def allZero (xs : List Bool) : Prop :=
  match xs with
  | .nil => True
  | .cons x rest => x = false ∧ allZero rest

theorem parity_absent (xs : List Bool) : allZero xs → parity xs = false := by
  induction xs with
  | nil => exact fun _ => rfl
  | cons x rest ih =>
    intro h
    have hx : x = false := h.1
    have hr : allZero rest := h.2
    rw [parity, hx, ih hr]
    rfl

theorem unit_private_coordinate (xs : List Bool) (h : allZero xs) :
    parity (.cons true xs) = true := by
  rw [parity, parity_absent xs h]
  rfl

-- Safe prefix merging: any continuations depending only on the common
-- signature can be interchanged. No uniqueness assumption is needed.
theorem merge_future {A : Type u} {B : Type v} {S : Type} (sig : A → S)
    (accept : S → B → Prop) (a a' : A) (b : B) (h : sig a = sig a') :
    accept (sig a) b ↔ accept (sig a') b := by rw [h]

theorem split_product {A : Type u} {B : Type v} (p : A → Prop) (q : B → Prop) :
    Exists (fun x : A × B => p x.1 ∧ q x.2) ↔
    (Exists p ∧ Exists q) :=
  ⟨fun h => Exists.elim h (fun x hx => ⟨⟨x.1,hx.1⟩,⟨x.2,hx.2⟩⟩),
   fun h => Exists.elim h.1 (fun a ha => Exists.elim h.2 (fun b hb => ⟨(a,b),⟨ha,hb⟩⟩))⟩

#print axioms ternary_parity
#print axioms ternary_forced
#print axioms aligned
#print axioms opposed
#print axioms parity_absent
#print axioms unit_private_coordinate
#print axioms merge_future
#print axioms split_product
end ShtukaFiber
