prelude
import Init.Core
import Init.Data.Nat.Basic
import Init.Data.List.Basic
import Layers

namespace Dual
open Layers
universe u
variable {A : Type u}

-- Both relaxations contain all exact signatures; their spans can be intersected.
theorem span_intersection_upper (zero : A) (add : A → A → A)
    (G U V : A → Prop)
    (gu : ∀ a, G a → Span zero add U a)
    (gv : ∀ a, G a → Span zero add V a)
    (x : A) (hx : Span zero add G x) :
    Span zero add U x ∧ Span zero add V x := by
  induction hx with
  | gen h => exact ⟨gu _ h, gv _ h⟩
  | zero => exact ⟨Span.zero, Span.zero⟩
  | add _ _ h1 h2 => exact ⟨Span.add h1.1 h2.1, Span.add h1.2 h2.2⟩

-- No witness outside a span is a sufficient certificate of exactness.
-- The negative oracle must certify its whole query, not merely fail to find a hit.
theorem outside_certificate (zero : A) (add : A → A → A)
    (G W : A → Prop) (sub : ∀ a, W a → G a)
    (dec : ∀ a, Decidable (Span zero add W a))
    (noOutside : ¬ Exists (fun x => G x ∧ ¬ Span zero add W x))
    (x : A) : Span zero add G x ↔ Span zero add W x := by
  constructor
  case mp =>
    intro h
    induction h with
    | gen hg => exact (match dec _ with | isTrue h => h | isFalse h => False.elim (noOutside ⟨_,hg,h⟩))
    | zero => exact Span.zero
    | add _ _ h1 h2 => exact Span.add h1 h2
  case mpr =>
    intro h
    induction h with
    | gen hg => exact Span.gen (sub _ hg)
    | zero => exact Span.zero
    | add _ _ h1 h2 => exact Span.add h1 h2

-- A lower span meeting the intersection of sound upper spans is exact.
theorem sandwich (zero : A) (add : A → A → A) (G L U V : A → Prop)
    (lower : ∀ a, L a → G a)
    (gu : ∀ a, G a → Span zero add U a)
    (gv : ∀ a, G a → Span zero add V a)
    (closed : ∀ a, Span zero add U a → Span zero add V a → Span zero add L a)
    (x : A) : Span zero add G x ↔ Span zero add L x := by
  constructor
  case mp =>
    intro h
    have hh := span_intersection_upper zero add G U V gu gv x h
    exact closed x hh.1 hh.2
  case mpr =>
    intro h
    induction h with
    | gen hg => exact Span.gen (lower _ hg)
    | zero => exact Span.zero
    | add _ _ h1 h2 => exact Span.add h1 h2

theorem congr2 {X Y Z : Type u} (f : X → Y → Z) {a b : X} {c d : Y} (h : a = b) (g : c = d) : f a c = f b d := by
  cases h; cases g; rfl

def prod (a b : A → Bool) : A → Bool := fun i => a i && b i

theorem frobenius_idempotent (a : A → Bool) : prod a a = a :=
  funext (fun i => by cases h : a i <;> simp [prod,h])

theorem prod_distrib (a b c : A → Bool) :
    prod (fun i => bx (a i) (b i)) c = (fun i => bx (prod a c i) (prod b c i)) :=
  funext (fun i => by change (bx (a i) (b i) && c i) = bx (a i && c i) (b i && c i); cases a i <;> cases b i <;> cases c i <;> rfl)

-- Every generated product is constant on indistinguishable coordinate types.
inductive Generated (G : (A → Bool) → Prop) : (A → Bool) → Prop where
  | gen {a} : G a → Generated G a
  | zero : Generated G (fun _ => false)
  | add {a b} : Generated G a → Generated G b → Generated G (fun i => bx (a i) (b i))
  | mul {a b} : Generated G a → Generated G b → Generated G (prod a b)

theorem equal_types (G : (A → Bool) → Prop) (i j : A)
    (same : ∀ a, G a → a i = a j) {v : A → Bool} (h : Generated G v) : v i = v j := by
  induction h with
  | gen h => exact same _ h
  | zero => rfl
  | add _ _ h1 h2 => exact congr2 bx h1 h2
  | mul _ _ h1 h2 => unfold prod; rw [h1,h2]

theorem zero_type (G : (A → Bool) → Prop) (i : A)
    (same : ∀ a, G a → a i = false) {v : A → Bool} (h : Generated G v) : v i = false := by
  induction h with
  | gen h => exact same _ h
  | zero => rfl
  | add _ _ h1 h2 => exact Eq.trans (congr2 bx h1 h2) rfl
  | mul _ _ h1 h2 => unfold prod; rw [h1,h2]; rfl

-- Low-degree moment support bound, rebuilt using core Lean and Boolean
-- parity instead of depending on omega or the full standard library.
def keep (p : A → Bool) : List A → List A
  | [] => []
  | a::as => if p a then a::keep p as else keep p as

def distinct : List A → Prop
  | [] => True
  | a::as => (∀ b, b ∈ as → a ≠ b) ∧ distinct as

def par (q : A → Bool) : List A → Bool
  | [] => false
  | a::as => bx (q a) (par q as)

def tagtest (tag : Nat → A → Bool) : List Nat → A → Bool
  | [], _ => true
  | i::is, x => tag i x && tagtest tag is x

def ZeroBelow (tag : Nat → A → Bool) (xs : List A) (d : Nat) : Prop :=
  ∀ is : List Nat, is.length < d → par (tagtest tag is) xs = false

theorem keep_mem (p : A → Bool) (xs : List A) {x : A} (h : x ∈ keep p xs) : x ∈ xs := by
  induction xs with
  | nil => cases h
  | cons a xs ih =>
    cases e : p a with
    | false => exact List.Mem.tail _ (ih (by simpa [keep,e] using h))
    | true =>
      have h' : x ∈ a::keep p xs := by simpa [keep,e] using h
      cases h' with
      | head => exact List.Mem.head _
      | tail _ hm => exact List.Mem.tail _ (ih hm)

theorem keep_distinct (p : A → Bool) (xs : List A) (h : distinct xs) : distinct (keep p xs) := by
  induction xs with
  | nil => trivial
  | cons a xs ih =>
    cases e : p a with
    | false => simpa [keep,e] using ih h.2
    | true =>
      have t : distinct (a::keep p xs) := ⟨fun b hb => h.1 b (keep_mem p xs hb), ih h.2⟩
      simpa [keep,e] using t

theorem keep_nonempty (p : A → Bool) (xs : List A) (x : A) (hm : x ∈ xs) (hp : p x = true) : keep p xs ≠ [] := by
  induction xs with
  | nil => cases hm
  | cons a xs ih =>
    cases hm with
    | head => simp [keep,hp]
    | tail _ h =>
      cases e : p a with
      | true => simp [keep,e]
      | false => simpa [keep,e] using ih h

theorem length_partition (p : A → Bool) (xs : List A) :
    (keep p xs).length + (keep (fun x => !p x) xs).length = xs.length := by
  induction xs with
  | nil => rfl
  | cons a xs ih =>
    cases e : p a
    case false =>
      simp [keep,e,List.length_cons]
      rw [← Nat.add_assoc, ih]
    case true =>
      simp [keep,e,List.length_cons]
      rw [Nat.add_comm (keep p xs).length 1]
      rw [Nat.add_assoc]
      rw [ih]
      exact Nat.add_comm _ _

theorem par_keep (p q : A → Bool) (xs : List A) :
    par q (keep p xs) = par (fun x => p x && q x) xs := by
  induction xs with
  | nil => rfl
  | cons a xs ih => cases e : p a <;> simp [keep,par,e,bx,ih]

theorem par_split (p q : A → Bool) (xs : List A) :
    bx (par q (keep p xs)) (par q (keep (fun x => !p x) xs)) = par q xs := by
  induction xs with
  | nil => rfl
  | cons a xs ih =>
    cases e : p a <;> cases h : q a <;>
      cases l : par q (keep p xs) <;> cases r : par q (keep (fun x => !p x) xs) <;>
      cases z : par q xs <;> simp_all [keep,par,bx]

theorem yes_zero (tag : Nat → A → Bool) (xs : List A) (d i : Nat)
    (h : ZeroBelow tag xs (d+1)) : ZeroBelow tag (keep (tag i) xs) d := by
  intro is hi
  rw [par_keep]
  exact h (i::is) (Nat.succ_lt_succ hi)

theorem no_zero (tag : Nat → A → Bool) (xs : List A) (d i : Nat)
    (h : ZeroBelow tag xs (d+1)) : ZeroBelow tag (keep (fun x => !tag i x) xs) d := by
  intro is hi
  have hy := yes_zero tag xs d i h is hi
  have ht := h is (Nat.lt_trans hi (Nat.lt_succ_self d))
  have he := par_split (tag i) (tagtest tag is) xs
  rw [hy,ht] at he
  exact he

theorem moment_support (tag : Nat → A → Bool)
    (sep : ∀ a b : A, a ≠ b → Exists (fun i => tag i a ≠ tag i b))
    (d : Nat) (xs : List A) (nd : distinct xs) (ne : xs ≠ [])
    (h : ZeroBelow tag xs d) : 2^d ≤ xs.length := by
  induction d generalizing xs with
  | zero => cases xs with
    | nil => exact False.elim (ne rfl)
    | cons a rest => exact Nat.succ_le_succ (Nat.zero_le _)
  | succ d ih =>
    cases xs with
    | nil => exact False.elim (ne rfl)
    | cons a rest =>
      cases rest with
      | nil =>
        have e := h [] (Nat.zero_lt_succ d)
        exact False.elim (Bool.noConfusion e)
      | cons b tail =>
        have hab : a ≠ b := nd.1 b (List.Mem.head _)
        cases sep a b hab with
        | intro i hi =>
          let zs := a::b::tail
          have ha : a ∈ zs := List.Mem.head _
          have hb : b ∈ zs := List.Mem.tail _ (List.Mem.head _)
          have hy : keep (tag i) zs ≠ [] := by
            cases ea : tag i a <;> cases eb : tag i b
            case false.false => exact False.elim (hi (ea.trans eb.symm))
            case false.true => exact keep_nonempty (tag i) zs b hb eb
            case true.false => exact keep_nonempty (tag i) zs a ha ea
            case true.true => exact False.elim (hi (ea.trans eb.symm))
          have hn : keep (fun x => !tag i x) zs ≠ [] := by
            cases ea : tag i a <;> cases eb : tag i b
            case false.false => exact False.elim (hi (ea.trans eb.symm))
            case false.true => exact keep_nonempty (fun x => !tag i x) zs a ha (by simp [ea])
            case true.false => exact keep_nonempty (fun x => !tag i x) zs b hb (by simp [eb])
            case true.true => exact False.elim (hi (ea.trans eb.symm))
          have l := ih (keep (tag i) zs) (keep_distinct _ zs nd) hy (yes_zero tag zs d i h)
          have r := ih (keep (fun x => !tag i x) zs) (keep_distinct _ zs nd) hn (no_zero tag zs d i h)
          have e := length_partition (tag i) zs
          have hh := Nat.add_le_add l r
          rw [e] at hh
          rw [Nat.pow_succ,Nat.mul_two]
          exact hh

-- The degree cutoff: if the extended support (including the zero type as
-- needed) has fewer than 2^(k+1) points, it cannot annihilate all degrees <= k.
theorem degree_cutoff (tag : Nat → A → Bool)
    (sep : ∀ a b : A, a ≠ b → Exists (fun i => tag i a ≠ tag i b))
    (k : Nat) (xs : List A) (nd : distinct xs)
    (small : xs.length < 2^(k+1)) (h : ZeroBelow tag xs (k+1)) : xs = [] :=
  by
    cases xs with
    | nil => rfl
    | cons a rest =>
      have ne : a::rest ≠ [] := by intro eq; cases eq
      exact False.elim (Nat.not_le_of_lt small (moment_support tag sep (k+1) (a::rest) nd ne h))

-- Adding the zero type cancels the empty moment without changing any
-- nonempty monomial. This is the exact cutoff used by logarithmic power closure.
theorem nonempty_moment_cutoff (tag : Nat → A → Bool)
    (sep : ∀ a b : A, a ≠ b → Exists (fun i => tag i a ≠ tag i b))
    (z : A) (zeroTag : ∀ i, tag i z = false)
    (k : Nat) (xs : List A) (nd : distinct xs) (notZero : z ∉ xs)
    (small : xs.length + 1 < 2^(k+1))
    (h : ∀ is : List Nat, is ≠ [] → is.length < k+1 → par (tagtest tag is) xs = false) : xs = [] := by
  cases e : par (tagtest tag []) xs with
  | false =>
    apply degree_cutoff tag sep k xs nd (Nat.lt_trans (Nat.lt_succ_self _) small)
    intro is hi
    cases is with
    | nil => exact e
    | cons a rest => exact h (a::rest) (by intro eq; cases eq) hi
  | true =>
    have nd' : distinct (z::xs) := ⟨fun b hb eq => by subst b; exact notZero hb, nd⟩
    have hz : ZeroBelow tag (z::xs) (k+1) := by
      intro is hi
      cases is with
      | nil => change bx true (par (tagtest tag []) xs) = false; rw [e]; rfl
      | cons a rest =>
        have q := h (a::rest) (by intro eq; cases eq) hi
        change bx (tagtest tag (a::rest) z) (par (tagtest tag (a::rest)) xs) = false
        rw [q]
        simp [tagtest,zeroTag,bx]
    have bad := degree_cutoff tag sep k (z::xs) nd' small hz
    cases bad

-- A true continuation is a linear combination of upper-space coordinates.
-- Thus representative layers in the larger coordinate space are valid even
-- without computing the exact suffix span. This uses occurrence lists.
def evalCoords (is : List Nat) (r : Nat → Bool) : Bool := par (fun i => r i) is

theorem bx_mix (a b c d : Bool) : bx (bx a b) (bx c d) = bx (bx a c) (bx b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> rfl

theorem eval_zero (is : List Nat) : evalCoords is (fun _ => false) = false := by
  induction is with
  | nil => rfl
  | cons i is ih => exact ih

theorem eval_add (is : List Nat) (a b : Nat → Bool) :
    evalCoords is (fun i => bx (a i) (b i)) = bx (evalCoords is a) (evalCoords is b) := by
  induction is with
  | nil => rfl
  | cons i is ih =>
    change bx (bx (a i) (b i)) (evalCoords is (fun j => bx (a j) (b j))) = bx (bx (a i) (evalCoords is a)) (bx (b i) (evalCoords is b))
    rw [ih]
    exact bx_mix (a i) (b i) (evalCoords is a) (evalCoords is b)

theorem upper_layers (is : List Nat)
    (ls : List (List (Nat → Bool))) (omitted : List (Nat → Bool))
    (h : ∀ x, x ∈ omitted → ∀ rows, rows ∈ ls →
      Span (fun _ => false) (fun a b i => bx (a i) (b i)) (fun a => a ∈ rows) x) :
    cap ls.length (total (evalCoords is) ls + count (evalCoords is) omitted) = cap ls.length (total (evalCoords is) ls) :=
  saturated_layers (fun _ => false) (fun a b i => bx (a i) (b i))
    (evalCoords is) (eval_zero is) (eval_add is) ls omitted h

#print axioms span_intersection_upper
#print axioms outside_certificate
#print axioms sandwich
#print axioms frobenius_idempotent
#print axioms prod_distrib
#print axioms equal_types
#print axioms zero_type
#print axioms moment_support
#print axioms degree_cutoff
#print axioms nonempty_moment_cutoff
#print axioms upper_layers
end Dual
