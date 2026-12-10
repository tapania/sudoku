prelude
import Init.Core
import Init.Data.Nat.Basic
import Layers

namespace Closure

def compress (q a x : Nat) : Nat := if x = q then a else x

theorem compress_lt (q a x : Nat) (ha : a < q+1) (hx : x < q+1) (hne : x ≠ a) : compress q a x < q := by
  cases (inferInstance : Decidable (x = q)) with
  | isTrue h =>
    have hh : a ≠ q := fun e => hne (h.trans e.symm)
    have hb := Nat.lt_of_le_of_ne (Nat.le_of_lt_succ ha) hh
    simpa [compress,h] using hb
  | isFalse h =>
    have hb := Nat.lt_of_le_of_ne (Nat.le_of_lt_succ hx) h
    simpa [compress,h] using hb

theorem compress_inj (q a x y : Nat) (hx : x ≠ a) (hy : y ≠ a)
    (h : compress q a x = compress q a y) : x = y := by
  cases (inferInstance : Decidable (x = q)) with
  | isTrue ex =>
    cases (inferInstance : Decidable (y = q)) with
    | isTrue ey => exact ex.trans ey.symm
    | isFalse ey =>
      have h' : a = y := by simpa [compress,ex,ey] using h
      exact False.elim (hy h'.symm)
  | isFalse ex =>
    cases (inferInstance : Decidable (y = q)) with
    | isTrue ey =>
      have h' : x = a := by simpa [compress,ex,ey] using h
      exact False.elim (hx h')
    | isFalse ey => simpa [compress,ex,ey] using h

-- A finite injection into q colors has at most q inputs. No pigeonhole
-- axiom: inductively remove the final color and rename q into its place.
theorem capacity (q m : Nat) (f : Nat → Nat)
    (bound : ∀ i, i < m → f i < q)
    (inj : ∀ i j, i < m → j < m → f i = f j → i = j) : m ≤ q := by
  induction q generalizing m f with
  | zero =>
    cases m with
    | zero => exact Nat.le_refl 0
    | succ m => exact False.elim (Nat.not_lt_zero _ (bound 0 (Nat.zero_lt_succ m)))
  | succ q ih =>
    cases m with
    | zero => exact Nat.zero_le _
    | succ m =>
      have last := Nat.lt_succ_self m
      have ne : ∀ i, i < m → f i ≠ f m := by
        intro i hi he
        have e := inj i m (Nat.lt_trans hi last) last he
        exact (Nat.ne_of_lt hi) e
      have b : ∀ i, i < m → compress q (f m) (f i) < q :=
        fun i hi => compress_lt q (f m) (f i) (bound m last) (bound i (Nat.lt_trans hi last)) (ne i hi)
      have j : ∀ i j, i < m → j < m → compress q (f m) (f i) = compress q (f m) (f j) → i = j :=
        fun i j hi hj e => inj i j (Nat.lt_trans hi last) (Nat.lt_trans hj last) (compress_inj q (f m) (f i) (f j) (ne i hi) (ne j hj) e)
      exact Nat.succ_le_succ (ih m (fun i => compress q (f m) (f i)) b j)

theorem gate_bad_impossible (q : Nat) (f : Nat → Nat)
    (bound : ∀ i, i < q+1 → f i < q)
    (inj : ∀ i j, i < q+1 → j < q+1 → f i = f j → i = j) : False :=
  Nat.not_succ_le_self q (capacity q (q+1) f bound inj)

-- A failed matching (or any certified capacity obstruction) can eliminate
-- an entire observation coordinate, and all linear combinations inherit it.
open Layers

theorem prune_coordinate {A : Type} (G : (A → Bool) → Prop) (i : A)
    (h : ∀ v, G v → v i = false) {v : A → Bool}
    (hv : Span (fun _ => false) (fun a b j => bx (a j) (b j)) G v) : v i = false := by
  induction hv with
  | gen hg => exact h _ hg
  | zero => rfl
  | add _ _ h1 h2 => change bx _ _ = false; rw [h1,h2]; rfl

-- Every proper-edge relaxation can be defeated by an exclusive unit witness
-- for each candidate prefix. Its span must contain every generator.
theorem all_units {A : Type} (G : A → Prop) (zero : A) (add : A → A → A)
    (unit : Nat → A) (h : ∀ i, G (unit i)) (i : Nat) : Span zero add G (unit i) :=
  Span.gen (h i)

#print axioms compress_lt
#print axioms compress_inj
#print axioms capacity
#print axioms gate_bad_impossible
#print axioms prune_coordinate
#print axioms all_units
end Closure

namespace IdealClosure
universe u
variable {A : Type u}
def plus (f g : A → Bool) : A → Bool := fun x => Layers.bx (f x) (g x)
def times (f g : A → Bool) : A → Bool := fun x => f x && g x
inductive Ideal (G : (A → Bool) → Prop) : (A → Bool) → Prop where
  | zero : Ideal G (fun _ => false)
  | gen {f} : G f → Ideal G f
  | add {f g} : Ideal G f → Ideal G g → Ideal G (plus f g)
  | mul {f} (g : A → Bool) : Ideal G f → Ideal G (times f g)

def bad : List (A → Bool) → A → Bool
  | [], _ => false
  | f::fs, x => f x || bad fs x

theorem mono (G H : (A → Bool) → Prop) (sub : ∀ f, G f → H f) {f : A → Bool}
    (hf : Ideal G f) : Ideal H f := by
  induction hf with
  | zero => exact Ideal.zero
  | gen h => exact Ideal.gen (sub _ h)
  | add _ _ h1 h2 => exact Ideal.add h1 h2
  | mul g _ h => exact Ideal.mul g h

theorem bool_or (f g : A → Bool) : (fun x => f x || g x) = plus (plus f g) (times f g) :=
  funext (fun x => by change (f x || g x) = Layers.bx (Layers.bx (f x) (g x)) (f x && g x); cases f x <;> cases g x <;> rfl)

theorem bad_in_ideal (gs : List (A → Bool)) : Ideal (fun g => g ∈ gs) (bad gs) := by
  induction gs with
  | nil => exact Ideal.zero
  | cons g gs ih =>
    have h : Ideal (fun f => f ∈ g::gs) g := Ideal.gen (List.Mem.head _)
    have t : Ideal (fun f => f ∈ g::gs) (bad gs) := mono _ _ (fun _ hm => List.Mem.tail _ hm) ih
    change Ideal (fun f => f ∈ g::gs) (fun x => g x || bad gs x)
    rw [bool_or]
    exact Ideal.add (Ideal.add h t) (Ideal.mul (bad gs) h)

-- Complete Boolean-function ideal. No degree or succinctness claim.
theorem complete (gs : List (A → Bool)) (f : A → Bool)
    (h : ∀ x, bad gs x = false → f x = false) : Ideal (fun g => g ∈ gs) f := by
  have he : times (bad gs) f = f := funext (fun x => by
    change (bad gs x && f x) = f x
    cases e : bad gs x with
    | false => rw [h x e]; rfl
    | true => rfl)
  rw [← he]
  exact Ideal.mul f (bad_in_ideal gs)

-- Every certificate is sound for any point at which the generators vanish.
theorem sound (G : (A → Bool) → Prop) (x : A) (h : ∀ g, G g → g x = false)
    {f : A → Bool} (hf : Ideal G f) : f x = false := by
  induction hf with
  | zero => rfl
  | gen hg => exact h _ hg
  | add _ _ h1 h2 => change Layers.bx _ _ = false; rw [h1,h2]; rfl
  | mul g _ h1 => change (_ && g x) = false; rw [h1]; rfl

#print axioms bad_in_ideal
#print axioms complete
#print axioms sound
end IdealClosure
