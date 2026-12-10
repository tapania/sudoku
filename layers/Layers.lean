prelude
import Init.Core
import Init.Data.Nat.Basic
import Init.Data.List.Basic

namespace Layers
universe u
variable {A : Type u}

-- A finite family of rows, including duplicates, is a list of distinct
-- occurrence IDs mapped to vectors. We use abstract vector operations here.
def bx (a b : Bool) : Bool := if a then !b else b
inductive Span (zero : A) (add : A → A → A) (G : A → Prop) : A → Prop where
  | gen {a : A} : G a → Span zero add G a
  | zero : Span zero add G zero
  | add {a b : A} : Span zero add G a → Span zero add G b → Span zero add G (add a b)

-- Every linear functional that vanishes on generators vanishes on the span.
theorem span_zero (zero : A) (add : A → A → A) (G : A → Prop)
    (q : A → Bool) (qzero : q zero = false)
    (qadd : ∀ a b, q (add a b) = bx (q a) (q b))
    (hG : ∀ a, G a → q a = false) {x : A} (h : Span zero add G x) : q x = false :=
  Span.rec (motive := fun a _ => q a = false)
    (fun h => hG _ h) qzero
    (fun _ _ ha hb => Eq.trans (qadd _ _) (Eq.trans (congrArg (fun z => bx z (q _)) ha)
      (congrArg (fun z => bx false z) hb))) h

-- Use a recursive count with exactly one unit per occurrence, not per vector.
def count (q : A → Bool) : List A → Nat
  | [] => 0
  | a::as => if q a then Nat.succ (count q as) else count q as

def total (q : A → Bool) : List (List A) → Nat
  | [] => 0
  | a::as => count q a + total q as

theorem count_zero (q : A → Bool) (xs : List A) (h : count q xs = 0) :
    ∀ a, a ∈ xs → q a = false := by
  induction xs with
  | nil => intro a ha; cases ha
  | cons x xs ih =>
    cases hx : q x with
    | false =>
      have h' : count q xs = 0 := by simpa [count,hx] using h
      intro a ha
      cases ha with
      | head => exact hx
      | tail _ hm => exact ih h' a hm
    | true => simp [count,hx] at h

-- For a row in a layer's span, its positive evaluation implies that layer
-- contains at least one positively evaluated row.
theorem layer_hit (zero : A) (add : A → A → A)
    (q : A → Bool) (qzero : q zero = false)
    (qadd : ∀ a b, q (add a b) = bx (q a) (q b))
    (xs : List A) (x : A) (h : Span zero add (fun a => a ∈ xs) x)
    (hit : q x = true) : 1 ≤ count q xs := by
  cases e : count q xs with
  | zero =>
    have f := span_zero zero add (fun a => a ∈ xs) q qzero qadd (count_zero q xs e) h
    exact False.elim (Bool.noConfusion (Eq.trans (Eq.symm hit) f))
  | succ n => exact Nat.succ_le_succ (Nat.zero_le n)

-- If an omitted row hits a continuation, every layer hits it too.
theorem layers_hit (zero : A) (add : A → A → A)
    (q : A → Bool) (qzero : q zero = false)
    (qadd : ∀ a b, q (add a b) = bx (q a) (q b))
    (ls : List (List A)) (x : A) (hit : q x = true)
    (h : ∀ xs, xs ∈ ls → Span zero add (fun a => a ∈ xs) x) : ls.length ≤ total q ls := by
  induction ls with
  | nil => exact Nat.zero_le _
  | cons xs ls ih =>
    have h1 := layer_hit zero add q qzero qadd xs x (h xs (List.Mem.head _)) hit
    have h2 := ih (fun ys e => h ys (List.Mem.tail _ e))
    have hh := Nat.add_le_add h2 h1
    exact Eq.mp (congrArg (fun n => ls.length + 1 ≤ n) (Nat.add_comm (total q ls) (count q xs))) hh

-- A nonzero omitted count produces an actual row with true evaluation.
theorem positive_witness (q : A → Bool) (xs : List A) (h : count q xs ≠ 0) :
    Exists (fun x => x ∈ xs ∧ q x = true) := by
  induction xs with
  | nil => exact False.elim (h rfl)
  | cons x xs ih =>
    cases hx : q x with
    | true => exact ⟨x,List.Mem.head _,hx⟩
    | false =>
      have h' : count q xs ≠ 0 := fun e => h (by simpa [count,hx] using e)
      exact Exists.elim (ih h') (fun y hy => ⟨y,List.Mem.tail _ hy.1,hy.2⟩)

def cap (k n : Nat) : Nat := if k ≤ n then k else n

theorem cap_full (k n : Nat) (h : k ≤ n) : cap k n = k := by simp [cap,h]

-- The total original count splits into disjoint layers plus omitted rows.
-- If an omitted row hits, at least length(ls) retained rows hit. Thus the
-- truncated count is unchanged; otherwise even the exact count is unchanged.
theorem saturated_layers (zero : A) (add : A → A → A)
    (q : A → Bool) (qzero : q zero = false)
    (qadd : ∀ a b, q (add a b) = bx (q a) (q b))
    (ls : List (List A)) (omitted : List A)
    (h : ∀ x, x ∈ omitted → ∀ xs, xs ∈ ls → Span zero add (fun a => a ∈ xs) x) :
    cap ls.length (total q ls + count q omitted) = cap ls.length (total q ls) := by
  cases e : count q omitted with
  | zero => rw [Nat.add_zero]
  | succ n =>
    have hh : count q omitted ≠ 0 := fun hz => Nat.noConfusion (Eq.trans (Eq.symm e) hz)
    exact Exists.elim (positive_witness q omitted hh) (fun x hx =>
      let hl := layers_hit zero add q qzero qadd ls x hx.2 (h x hx.1)
      let hr : ls.length ≤ total q ls + Nat.succ n := Nat.le_trans hl (Nat.le_add_right _ _)
      Eq.trans (cap_full _ _ hr) (Eq.symm (cap_full _ _ hl)))

-- Capped counts commute with sums: fixed suffixes can be split by the
-- next label, then their preserved capped counts recombined.
theorem cap_add (k a b : Nat) : cap k (a+b) = cap k (cap k a + cap k b) := by
  cases (inferInstance : Decidable (k ≤ a)) with
  | isTrue ha =>
    have h1 : k ≤ a+b := Nat.le_trans ha (Nat.le_add_right a b)
    have h2 : k ≤ k+cap k b := Nat.le_add_right k _
    rw [cap_full _ _ h1, cap_full _ _ ha, cap_full _ _ h2]
  | isFalse ha =>
    cases (inferInstance : Decidable (k ≤ b)) with
    | isTrue hb =>
      have h1 : k ≤ a+b := Nat.le_trans hb (by rw [Nat.add_comm]; exact Nat.le_add_right b a)
      have h2 : k ≤ cap k a+k := by rw [Nat.add_comm]; exact Nat.le_add_right k _
      rw [cap_full _ _ h1, cap_full _ _ hb, cap_full _ _ h2]
    | isFalse hb =>
      have h1 : cap k a = a := by simp [cap,ha]
      have h2 : cap k b = b := by simp [cap,hb]
      rw [h1,h2]

def sumNat (f : A → Nat) : List A → Nat
  | [] => 0
  | a::as => f a + sumNat f as

theorem cap_sum_transport (k : Nat) (f g : A → Nat) (xs : List A)
    (h : ∀ a, cap k (f a) = cap k (g a)) :
    cap k (sumNat f xs) = cap k (sumNat g xs) := by
  induction xs with
  | nil => rfl
  | cons a xs ih =>
    exact Eq.trans (cap_add k (f a) (sumNat f xs))
      (Eq.trans (congrArg (cap k) (Eq.trans (congrArg (fun z => z + cap k (sumNat f xs)) (h a)) (congrArg (fun z => cap k (g a) + z) ih)))
        (Eq.symm (cap_add k (g a) (sumNat g xs))))

-- Any weighted approximation with the same multiplicative lower or upper
-- bound for each branch has that bound for the sum. Integer scalings are
-- used to express rational inequalities without extra library dependencies.
theorem scaled_sum (f g : A → Nat) (u v : Nat) (xs : List A)
    (h : ∀ a, u*f a ≤ v*g a) : u*sumNat f xs ≤ v*sumNat g xs := by
  induction xs with
  | nil => simp [sumNat]
  | cons a xs ih =>
    change u*(f a+sumNat f xs) ≤ v*(g a+sumNat g xs)
    rw [Nat.mul_add,Nat.mul_add]
    exact Nat.add_le_add (h a) ih

-- A weighted hit contributes at least the minimum weight of its layer.
def weightCount (q : A → Bool) (w : A → Nat) : List A → Nat
  | [] => 0
  | a::as => (if q a then w a else 0)+weightCount q w as

theorem weighted_hit (q : A → Bool) (w : A → Nat) (xs : List A)
    (x : A) (hx : x ∈ xs) (hit : q x = true) : w x ≤ weightCount q w xs := by
  induction xs with
  | nil => cases hx
  | cons a as ih =>
    cases hx with
    | head =>
      change w x ≤ (if q x then w x else 0)+weightCount q w as
      rw [hit]; exact Nat.le_add_right _ _
    | tail _ hm =>
      have h1 := ih hm
      have h2 : weightCount q w as ≤ (if q a then w a else 0)+weightCount q w as := by
        rw [Nat.add_comm]; exact Nat.le_add_right _ _
      exact Nat.le_trans h1 h2

-- If each member of a layer has weight at least b, and a vector in its
-- span evaluates to true, the layer contributes at least b.
theorem weighted_layer_bound (zero : A) (add : A → A → A)
    (q : A → Bool) (qzero : q zero = false)
    (qadd : ∀ a b, q (add a b) = bx (q a) (q b))
    (w : A → Nat) (b : Nat) (xs : List A) (x : A)
    (hmin : ∀ y, y ∈ xs → b ≤ w y)
    (hspan : Span zero add (fun a => a ∈ xs) x) (hit : q x = true) :
    b ≤ weightCount q w xs := by
  have h := layer_hit zero add q qzero qadd xs x hspan hit
  have nz : count q xs ≠ 0 := by
    intro eq
    rw [eq] at h
    exact Nat.not_succ_le_zero _ h
  exact Exists.elim (positive_witness q xs nz) (fun y hy => Nat.le_trans (hmin y hy.1) (weighted_hit q w xs y hy.1 hy.2))

def weightTotal (q : A → Bool) (w : A → Nat) : List (List A) → Nat
  | [] => 0
  | a::as => weightCount q w a + weightTotal q w as

-- The earlier layers of a greedy weighted insertion each contribute at
-- least the inserted row's weight; including its own row yields the
-- integer inequality underlying sensitivity <= 1/layer index.
theorem weighted_layers_bound (zero : A) (add : A → A → A)
    (q : A → Bool) (qzero : q zero = false)
    (qadd : ∀ a b, q (add a b) = bx (q a) (q b))
    (w : A → Nat) (b : Nat) (ls : List (List A)) (x : A)
    (hmin : ∀ xs, xs ∈ ls → ∀ y, y ∈ xs → b ≤ w y)
    (hspan : ∀ xs, xs ∈ ls → Span zero add (fun a => a ∈ xs) x)
    (hit : q x = true) : ls.length*b ≤ weightTotal q w ls := by
  induction ls with
  | nil => simp [weightTotal]
  | cons xs ls ih =>
    have h1 := weighted_layer_bound zero add q qzero qadd w b xs x
      (hmin xs (List.Mem.head _)) (hspan xs (List.Mem.head _)) hit
    have h2 := ih (fun ys e => hmin ys (List.Mem.tail _ e)) (fun ys e => hspan ys (List.Mem.tail _ e))
    change (ls.length+1)*b ≤ weightCount q w xs + weightTotal q w ls
    rw [Nat.add_mul,Nat.one_mul,Nat.add_comm (ls.length*b) b]
    exact Nat.add_le_add h1 h2

#print axioms cap_add
#print axioms cap_sum_transport
#print axioms scaled_sum
#print axioms weighted_hit
#print axioms weighted_layer_bound
#print axioms weighted_layers_bound
#print axioms span_zero
#print axioms layer_hit
#print axioms layers_hit
#print axioms positive_witness
#print axioms saturated_layers
end Layers
