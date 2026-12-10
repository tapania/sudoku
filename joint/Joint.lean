prelude
import Init.Core
import Init.Data.Nat.Basic
import Init.Data.List.Basic

namespace Joint
universe u
abbrev Set (A : Type u) := A → Prop

-- A projected edge is a bundle of mutually exclusive placements.
def Observed {A : Type u} (sel B : Set A) : Prop := Exists (fun x => sel x ∧ B x)

theorem bundle_transport {A : Type u} (sel B C : Set A)
    (h : ∀ x, B x → C x) : Observed sel B → Observed sel C :=
  fun hb => Exists.elim hb (fun x hx => ⟨x,hx.1,h x hx.2⟩)

theorem singleton_bundle {A : Type u} (sel B : Set A) (a : A)
    (h : ∀ x, B x ↔ x = a) : Observed sel B ↔ sel a :=
  ⟨fun hb => Exists.elim hb (fun x hx => Eq.mp (congrArg sel ((h x).mp hx.2)) hx.1),
   fun ha => ⟨a,ha,(h a).mpr rfl⟩⟩

-- Common consequences of all members of an exhaustive group are sound.
theorem consensus {A : Type u} (G : Set A) (L : Set A) (q : Prop)
    (cover : Exists (fun a => G a ∧ L a)) (h : ∀ a, G a → L a → q) : q :=
  Exists.elim cover (fun a ha => h a ha.1 ha.2)

theorem failed_literal (p : Prop) (h : p → Not p) : Not p := fun hp => h hp hp

theorem equivalence_quotient (p q : Prop) (a : p → q) (b : q → p) : p ↔ q := ⟨a,b⟩

-- For an exact-one group, repeated same-color literals forbid that color.
theorem repeated_color (a b : Prop) (same : a ↔ b) (mutex : a → b → False) : Not a :=
  fun ha => mutex ha (same.mp ha)

theorem complement_exhausts (a b c : Prop) (ex : a ∨ b)
    (h1 : a → c → False) (h2 : b → c → False) : Not c :=
  fun hc => Or.elim ex (fun ha => h1 ha hc) (fun hb => h2 hb hc)

-- A persistent configuration set may be split into one and the remainder.
theorem disjoint_branch {A : Type u} (Allowed : Set A) (p : A → Bool) (x : A) :
    Allowed x ↔ (Allowed x ∧ p x = true) ∨ (Allowed x ∧ p x = false) := by
  cases h : p x with
  | false => exact ⟨fun a => Or.inr ⟨a,rfl⟩,fun a => Or.elim a And.left And.left⟩
  | true => exact ⟨fun a => Or.inl ⟨a,rfl⟩,fun a => Or.elim a And.left And.left⟩

theorem branch_exclusive {A : Type u} (p : A → Bool) (x : A) (a : p x = true) (b : p x = false) : False :=
  Bool.noConfusion (Eq.trans a.symm b)

-- A projection-only propagator need not run if its input is unchanged.
theorem unchanged_projection {A B C : Type u} (proj : A → B) (infer : B → C)
    (x y : A) (h : proj x = proj y) : infer (proj x) = infer (proj y) := congrArg infer h

-- In the Boolean function algebra, the nonlinear remainder of an exact-one
-- constraint consists of pair products. Verify this characterization for
-- arbitrary list lengths using an inductive at-most-one predicate.
def anyTrue : List Bool → Bool
  | .nil => false
  | .cons x xs => x || anyTrue xs

def bxor (a b : Bool) : Bool := if a then !b else b

def parity : List Bool → Bool
  | .nil => false
  | .cons x xs => bxor x (parity xs)

def mutex : List Bool → Prop
  | .nil => True
  | .cons x xs => (x = true → anyTrue xs = false) ∧ mutex xs

def countTrue : List Bool → Nat
  | .nil => 0
  | .cons x xs => if x then Nat.succ (countTrue xs) else countTrue xs

theorem any_false_count (xs : List Bool) (h : anyTrue xs = false) : countTrue xs = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    cases x with
    | false => exact ih h
    | true => exact False.elim (Bool.noConfusion h)

theorem zero_count_any_false (xs : List Bool) (h : countTrue xs = 0) : anyTrue xs = false := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    cases x with
    | false => exact ih h
    | true => exact False.elim (Nat.noConfusion h)

theorem false_parity (xs : List Bool) (h : anyTrue xs = false) : parity xs = false := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    cases x with
    | false => exact ih h
    | true => exact False.elim (Bool.noConfusion h)

theorem parity_mutex_one (xs : List Bool) (h : parity xs = true) (m : mutex xs) : countTrue xs = 1 := by
  induction xs with
  | nil => exact False.elim (Bool.noConfusion h)
  | cons x xs ih =>
    cases x with
    | false => exact ih h m.2
    | true => exact congrArg Nat.succ (any_false_count xs (m.1 rfl))

theorem zero_count_mutex (xs : List Bool) (h : countTrue xs = 0) : mutex xs := by
  induction xs with
  | nil => exact True.intro
  | cons x xs ih =>
    cases x with
    | false => exact ⟨fun h => False.elim (Bool.noConfusion h),ih h⟩
    | true => exact False.elim (Nat.noConfusion h)

theorem one_parity_mutex (xs : List Bool) (h : countTrue xs = 1) : parity xs = true ∧ mutex xs := by
  induction xs with
  | nil => exact False.elim (Nat.noConfusion h)
  | cons x xs ih =>
    cases x with
    | false => exact ⟨(ih h).1,⟨fun a => False.elim (Bool.noConfusion a),(ih h).2⟩⟩
    | true =>
      have hz : countTrue xs = 0 := Nat.succ.inj h
      have ha := zero_count_any_false xs hz
      exact ⟨congrArg (fun x => !x) (false_parity xs ha),⟨fun _ => ha,zero_count_mutex xs hz⟩⟩

theorem exact_one_equiv (xs : List Bool) : countTrue xs = 1 ↔ parity xs = true ∧ mutex xs :=
  ⟨one_parity_mutex xs,fun h => parity_mutex_one xs h.1 h.2⟩

-- A pair product vanishes iff one of the two disjoint branches holds.
theorem conflict_split (a b : Bool) : (a && b) = false ↔ (a = false) ∨ (a = true ∧ b = false) := by
  cases a with
  | false => exact ⟨fun _ => Or.inl rfl,fun _ => rfl⟩
  | true => exact ⟨fun h => Or.inr ⟨rfl,h⟩,fun h => Or.elim h (fun h => False.elim (Bool.noConfusion h)) And.right⟩

theorem conflict_split_disjoint (a b : Bool) (h : a = false) (j : a = true ∧ b = false) : False :=
  Bool.noConfusion (Eq.trans h.symm j.1)

-- XOR combinations of vanishing equations vanish, so eliminating quadratic
-- coordinates by row operations is sound. The affine consequences may be
-- substituted in the original equations without losing a valid witness.
theorem xor_zero (a b : Bool) (ha : a = false) (hb : b = false) : bxor a b = false :=
  Eq.trans (congrArg (fun x => bxor x b) ha) hb

theorem restrict_sound {A : Type u} (valid eqn : A → Prop) (h : ∀ x, valid x → eqn x) (x : A) :
    valid x ↔ valid x ∧ eqn x := ⟨fun hx => ⟨hx,h x hx⟩,And.left⟩

#print axioms bundle_transport
#print axioms singleton_bundle
#print axioms consensus
#print axioms failed_literal
#print axioms equivalence_quotient
#print axioms repeated_color
#print axioms complement_exhausts
#print axioms disjoint_branch
#print axioms branch_exclusive
#print axioms unchanged_projection
#print axioms any_false_count
#print axioms zero_count_any_false
#print axioms false_parity
#print axioms parity_mutex_one
#print axioms zero_count_mutex
#print axioms one_parity_mutex
#print axioms exact_one_equiv
#print axioms conflict_split
#print axioms conflict_split_disjoint
#print axioms xor_zero
#print axioms restrict_sound
end Joint
