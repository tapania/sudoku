prelude
import Init.Data.Nat.Basic
namespace Meta

def bx (a b : Bool) : Bool := bif a then !b else b

theorem anchor_identity (a b a0 b0 : Bool) :
  bx (bx (bx a b0) (bx a0 b)) (bx a0 b0) = bx a b := by
  cases a <;> cases b <;> cases a0 <;> cases b0 <;> rfl

theorem homogeneous_anchor : bx (bx true true) true = true := rfl

theorem left_cost {a b b0 : Nat} (h : b0 ≤ b) : a+b0 ≤ a+b :=
  Nat.add_le_add_left h a

theorem right_cost {a a0 b : Nat} (h : a0 ≤ a) : a0+b ≤ a+b :=
  Nat.add_le_add_right h b

theorem anchor_cost {a a0 b b0 : Nat} (ha : a0 ≤ a) (hb : b0 ≤ b) : a0+b0 ≤ a+b :=
  Nat.le_trans (Nat.add_le_add_right ha b0) (Nat.add_le_add_left hb a)

theorem cached_guard {X : Type} (S A C : X → Prop)
  (sound : ∀ x, S x → A x → C x) (implies : ∀ x, C x → A x) :
  ∀ x, S x → (A x ↔ C x) := by
  intro x hs
  exact Iff.intro (sound x hs) (implies x)

theorem joint_cache {X : Type} (S A B C D : X → Prop)
  (ha : ∀ x, S x → A x → C x) (hb : ∀ x, S x → B x → D x) :
  ∀ x, S x → A x → B x → C x ∧ D x := by
  intro x hs h1 h2
  exact And.intro (ha x hs h1) (hb x hs h2)

theorem exact_cover {X I : Type} (S : X → Prop) (C : I → X → Prop) (E : X → Prop)
  (cover : ∀ x, S x → Exists (fun i => C i x)) (sound : ∀ i x, S x → C i x → E x) :
  ∀ x, S x → E x := by
  intro x hs
  cases cover x hs with
  | intro i hi => exact sound i x hs hi

def bm (a b : Bool) : Bool := bif a then b else false

theorem learn_guard (g p : Bool) (h : g = true → p = false) : bm g p = false := by
  cases g with
  | false => rfl
  | true => rw [h rfl]; rfl

#print axioms learn_guard
#print axioms anchor_identity
#print axioms homogeneous_anchor
#print axioms left_cost
#print axioms right_cost
#print axioms anchor_cost
#print axioms cached_guard
#print axioms joint_cache
#print axioms exact_cover
end Meta
