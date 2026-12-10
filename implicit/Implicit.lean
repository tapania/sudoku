prelude
import Init.Core
import Init.Data.Nat.Basic
import Init.Data.List.Basic
import Layers

namespace Implicit
open Layers
universe u
variable {A : Type u}

-- Bilinear transport of a span: every generator image is representable,
-- and the map is additive and preserves zero.
theorem span_transport (zero : A) (add : A → A → A)
    (G H : A → Prop) (f : A → A) (fz : f zero = zero)
    (fa : ∀ a b, f (add a b) = add (f a) (f b))
    (fg : ∀ a, G a → Span zero add H (f a))
    {x : A} (hx : Span zero add G x) : Span zero add H (f x) := by
  induction hx with
  | gen h => exact fg _ h
  | zero => rw [fz]; exact Span.zero
  | add _ _ h1 h2 => rw [fa]; exact Span.add h1 h2

theorem span_flatten (zero : A) (add : A → A → A) (G H : A → Prop)
    (hg : ∀ a, G a → Span zero add H a) {x : A} (hx : Span zero add G x) :
    Span zero add H x := by
  induction hx with
  | gen h => exact hg _ h
  | zero => exact Span.zero
  | add _ _ h1 h2 => exact Span.add h1 h2

def prodGen (mul : A → A → A) (G C : A → Prop) (x : A) : Prop :=
  Exists (fun g => Exists (fun c => G g ∧ C c ∧ x = mul g c))

-- The key implicit-product identity, for any left-linear multiplication.
-- No tensor coordinates or finite dimension assumptions are used.
theorem product_span (zero : A) (add mul : A → A → A) (G B C : A → Prop)
    (mz : ∀ c, mul zero c = zero)
    (ma : ∀ a b c, mul (add a b) c = add (mul a c) (mul b c))
    (gb : ∀ g, G g → Span zero add B g)
    {x : A} (hx : Span zero add (prodGen mul G C) x) :
    Span zero add (prodGen mul B C) x := by
  apply span_flatten zero add (prodGen mul G C) (prodGen mul B C) _ hx
  intro a ha
  exact Exists.elim ha (fun g hg => Exists.elim hg (fun c hc =>
    Eq.mpr (congrArg (Span zero add (prodGen mul B C)) hc.2.2)
      (span_transport zero add B (prodGen mul B C) (fun z => mul z c) (mz c)
        (fun p q => ma p q c) (fun b hb => Span.gen ⟨b,c,hb,hc.2.1,rfl⟩) (gb g hc.1))))

theorem product_span_eq (zero : A) (add mul : A → A → A) (G B C : A → Prop)
    (mz : ∀ c, mul zero c = zero)
    (ma : ∀ a b c, mul (add a b) c = add (mul a c) (mul b c))
    (gb : ∀ g, G g → Span zero add B g)
    (bg : ∀ b, B b → Span zero add G b) (x : A) :
    Span zero add (prodGen mul G C) x ↔ Span zero add (prodGen mul B C) x :=
  ⟨product_span zero add mul G B C mz ma gb, product_span zero add mul B G C mz ma bg⟩

-- The transpose compression preserves the annihilator exactly.
theorem same_annihilator (zero : A) (add : A → A → A) (G B : A → Prop)
    (gb : ∀ g, G g → Span zero add B g) (bg : ∀ b, B b → Span zero add G b)
    (q : A → Bool) (qz : q zero = false) (qa : ∀ a b, q (add a b) = bx (q a) (q b)) :
    (∀ g, G g → q g = false) ↔ (∀ b, B b → q b = false) :=
  ⟨fun h b hb => span_zero zero add G q qz qa h (bg b hb),
   fun h g hg => span_zero zero add B q qz qa h (gb g hg)⟩

-- Hadamard multiplication over F2 really is left-linear.
theorem bit_distrib (a b c : Bool) : (bx a b && c) = bx (a && c) (b && c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem hadamard_left_linear {I : Type u} (a b c : I → Bool) :
    (fun i => bx (a i) (b i) && c i) = (fun i => bx (a i && c i) (b i && c i)) :=
  funext (fun i => bit_distrib (a i) (b i) (c i))

-- A suffix basis of actual rows detects precisely all extendible prefixes.
theorem suffix_basis (zero : A) (add : A → A → A) (G : A → Prop) (bs : List A)
    (gb : ∀ g, G g → Span zero add (fun b => b ∈ bs) g) (sub : ∀ b, b ∈ bs → G b)
    (q : A → Bool) (qz : q zero = false) (qa : ∀ a b, q (add a b) = bx (q a) (q b)) :
    Exists (fun g => G g ∧ q g = true) ↔ Exists (fun b => b ∈ bs ∧ q b = true) := by
  constructor
  case mp =>
    intro h
    apply Exists.elim h
    intro g hg
    have hh := layer_hit zero add q qz qa bs g (gb g hg.1) hg.2
    have nz : count q bs ≠ 0 := by
      intro eq
      rw [eq] at hh
      exact Nat.not_succ_le_zero _ hh
    exact positive_witness q bs nz
  case mpr =>
    intro h
    exact Exists.elim h (fun b hb => ⟨b,sub b hb.1,hb.2⟩)

-- A finite family of distinct extendible prefixes accounts for disjoint
-- nonempty completion blocks. These lemmas use only the counts of blocks.
def sumN : List Nat → Nat
  | [] => 0
  | a::as => a + sumN as

theorem positive_blocks (xs : List Nat) (h : ∀ a, a ∈ xs → 1 ≤ a) : xs.length ≤ sumN xs := by
  induction xs with
  | nil => exact Nat.zero_le _
  | cons a xs ih =>
    have ha := h a (List.Mem.head _)
    have hx := ih (fun b hb => h b (List.Mem.tail _ hb))
    have hh := Nat.add_le_add ha hx
    exact Eq.mp (congrArg (fun z => z ≤ a + sumN xs) (Nat.add_comm 1 xs.length)) hh

theorem capped_prefix_blocks (k : Nat) (xs omitted : List Nat)
    (h : ∀ a, a ∈ xs → 1 ≤ a)
    (full : omitted = [] ∨ k ≤ xs.length) :
    cap k (sumN xs + sumN omitted) = cap k (sumN xs) := by
  cases full with
  | inl he => subst omitted; rfl
  | inr hk =>
    have h1 := Nat.le_trans hk (positive_blocks xs h)
    have h2 := Nat.le_trans h1 (Nat.le_add_right (sumN xs) (sumN omitted))
    exact Eq.trans (cap_full k _ h2) (Eq.symm (cap_full k _ h1))

-- Equality on a suffix spanning set is equality on every valid suffix.
-- Thus restricting a residual function at the next choice is well-defined
-- on its compressed evaluation coordinates.
theorem linear_agree (zero : A) (add : A → A → A) (G : A → Prop)
    (q r : A → Bool) (qz : q zero = false) (rz : r zero = false)
    (qa : ∀ a b, q (add a b) = bx (q a) (q b))
    (ra : ∀ a b, r (add a b) = bx (r a) (r b))
    (ag : ∀ a, G a → q a = r a) {x : A} (hx : Span zero add G x) : q x = r x := by
  induction hx with
  | gen h => exact ag _ h
  | zero => exact Eq.trans qz (Eq.symm rz)
  | add _ _ h1 h2 => rw [qa,ra,h1,h2]

-- If every pair of actual representatives is orthogonal, all pairs are.
theorem two_sided_zero (zero : A) (add : A → A → A) (G H B C : A → Prop)
    (pair : A → A → Bool)
    (leftz : ∀ y, pair zero y = false) (rightz : ∀ x, pair x zero = false)
    (leftadd : ∀ a b y, pair (add a b) y = bx (pair a y) (pair b y))
    (rightadd : ∀ x a b, pair x (add a b) = bx (pair x a) (pair x b))
    (gb : ∀ g, G g → Span zero add B g) (hc : ∀ h, H h → Span zero add C h)
    (q : ∀ b c, B b → C c → pair b c = false)
    (x y : A) (hx : G x) (hy : H y) : pair x y = false := by
  apply span_zero zero add B (fun z => pair z y) (leftz y) (fun a b => leftadd a b y) _ (gb x hx)
  intro b hb
  exact span_zero zero add C (pair b) (rightz b) (rightadd b) (fun c h => q b c hb h) (hc y hy)

-- A nonzero binary rank-one cut is exactly a Cartesian product of two
-- supported sets; here rank one is expressed by the vanishing minors.
theorem rank_one_rectangle {L R : Type u} (f : L → R → Bool) (a0 : L) (b0 : R)
    (pivot : f a0 b0 = true)
    (minor : ∀ a b, (f a b && f a0 b0) = (f a b0 && f a0 b))
    (a : L) (b : R) : f a b = (f a b0 && f a0 b) := by
  have h := minor a b
  cases e : f a b <;> simpa [e,pivot] using h

#print axioms linear_agree
#print axioms two_sided_zero
#print axioms rank_one_rectangle
#print axioms span_transport
#print axioms span_flatten
#print axioms product_span
#print axioms product_span_eq
#print axioms same_annihilator
#print axioms hadamard_left_linear
#print axioms suffix_basis
#print axioms positive_blocks
#print axioms capped_prefix_blocks
end Implicit
