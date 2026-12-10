import Lean

namespace Frobenius
universe u
variable {R : Type u}

-- Explicit algebraic assumptions, not axioms added to Lean. They hold in the
-- group algebra F₂[(F₂)^n], or the isomorphic square-zero polynomial algebra.
structure Laws (add mul : R → R → R) (z o : R) : Prop where
  addAssoc : ∀ a b c, add (add a b) c = add a (add b c)
  addComm : ∀ a b, add a b = add b a
  addZero : ∀ a, add a z = a
  addSelf : ∀ a, add a a = z
  mulAssoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mulComm : ∀ a b, mul a b = mul b a
  mulOne : ∀ a, mul a o = a
  mulZero : ∀ a, mul a z = z
  distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)

variable (add mul : R → R → R) (z o : R) (L : Laws add mul z o)

include L in
theorem right_distrib (a b c : R) :
    mul (add a b) c = add (mul a c) (mul b c) := by
  rw [L.mulComm (add a b) c, L.distrib, L.mulComm c a, L.mulComm c b]

include L in
theorem square_add (a b : R) :
    mul (add a b) (add a b) = add (mul a a) (mul b b) := by
  rw [L.distrib, right_distrib add mul z o L a b a,
    right_distrib add mul z o L a b b, L.mulComm b a]
  calc
    add (add (mul a a) (mul a b)) (add (mul a b) (mul b b)) =
        add (mul a a) (add (mul a b) (add (mul a b) (mul b b))) := L.addAssoc _ _ _
    _ = add (mul a a) (add (add (mul a b) (mul a b)) (mul b b)) := by rw [L.addAssoc (mul a b) (mul a b)]
    _ = add (mul a a) (mul b b) := by rw [L.addSelf, L.addComm z, L.addZero]

-- A polynomial written as a list of involutory monomials. Duplicate
-- monomials are permitted; cancellation is in characteristic two.
def polySum (add : R → R → R) (z : R) : List R → R
  | [] => z
  | x :: xs => add x (polySum add z xs)

def parityScalar (z o : R) (n : Nat) : R := if n % 2 = 0 then z else o

include L in
theorem square_poly (xs : List R) (h : ∀ x, x ∈ xs → mul x x = o) :
    mul (polySum add z xs) (polySum add z xs) = parityScalar z o xs.length := by
  induction xs with
  | nil => simp [polySum, parityScalar, L.mulZero]
  | cons x xs ih =>
    have hx := h x (by simp)
    have ht := ih (fun y hy => h y (by simp [hy]))
    simp only [polySum, List.length_cons]
    rw [square_add add mul z o L, hx, ht]
    by_cases he : xs.length % 2 = 0
    · have ho : (xs.length + 1) % 2 ≠ 0 := by omega
      simp [parityScalar, he, ho, L.addZero]
    · have ho : (xs.length + 1) % 2 = 0 := by omega
      simp [parityScalar, he, ho, L.addSelf]

-- Frobenius gauge operation: add ANY polynomial multiple of a square-zero
-- pivot to another factor. The product is unchanged, with no branching.
include L in
theorem gauge (p q a : R) (hp : mul p p = z) :
    mul p (add q (mul a p)) = mul p q := by
  rw [L.distrib, L.mulComm a p, ← L.mulAssoc, hp, L.mulComm z a, L.mulZero, L.addZero]

include L in
theorem dependent_even (p a : R) (hp : mul p p = z) : mul p (mul a p) = z := by
  rw [L.mulComm a p, ← L.mulAssoc, hp, L.mulComm z a, L.mulZero]

-- Two translated odd units cancel, leaving only the translation.
include L in
theorem odd_cancel (p a : R) (hp : mul p p = o) : mul p (mul a p) = a := by
  rw [L.mulComm a p, ← L.mulAssoc, hp, L.mulComm o a, L.mulOne]

-- A local logarithmic generator is an involution.
include L in
theorem jet_unit (p : R) (hp : mul p p = z) :
    mul (add o p) (add o p) = o := by
  rw [square_add add mul z o L, hp, L.mulOne, L.addZero]

-- Product of commuting involutions: repeating a generator cancels regardless
-- of intervening factors. This underlies XOR of canonical log coordinates.
include L in
theorem cancel_generator (g p : R) (hg : mul g g = o) :
    mul g (mul p g) = p := odd_cancel add mul z o L g p hg

-- Log coordinates are binary exponents of commuting involutions.
def bitFactor (o g : R) (b : Bool) : R := if b then g else o

include L in
theorem bit_merge (g : R) (hg : mul g g = o) (a b : Bool) :
    mul (bitFactor o g a) (bitFactor o g b) = bitFactor o g (Bool.xor a b) := by
  cases a <;> cases b <;> simp [bitFactor, hg, L.mulOne, L.mulComm o g]

include L in
theorem mul_four (a b c d : R) :
    mul (mul a b) (mul c d) = mul (mul a c) (mul b d) := by
  calc
    mul (mul a b) (mul c d) = mul a (mul b (mul c d)) := L.mulAssoc _ _ _
    _ = mul a (mul (mul b c) d) := by rw [L.mulAssoc b c d]
    _ = mul a (mul (mul c b) d) := by rw [L.mulComm b c]
    _ = mul a (mul c (mul b d)) := by rw [L.mulAssoc c b d]
    _ = mul (mul a c) (mul b d) := (L.mulAssoc _ _ _).symm

def logEval (mul : R → R → R) (o : R) : List (R × Bool) → R
  | [] => o
  | (g,b) :: xs => mul (bitFactor o g b) (logEval mul o xs)

include L in
theorem log_merge (xs : List (R × Bool × Bool))
    (h : ∀ t, t ∈ xs → mul t.1 t.1 = o) :
    mul (logEval mul o (xs.map fun t => (t.1,t.2.1)))
      (logEval mul o (xs.map fun t => (t.1,t.2.2))) =
    logEval mul o (xs.map fun t => (t.1,Bool.xor t.2.1 t.2.2)) := by
  induction xs with
  | nil => simp [logEval, L.mulOne]
  | cons t xs ih =>
    have ht := h t (by simp)
    have hr := ih (fun y hy => h y (by simp [hy]))
    rcases t with ⟨g,a,b⟩
    simp only [List.map_cons, logEval]
    rw [mul_four add mul z o L, bit_merge add mul z o L g ht, hr]

-- A zero parity is an impossibility certificate only with the promise.
theorem zero_under_unique (n : Nat) (h : n ≤ 1) (p : n % 2 = 0) : n = 0 := by omega
theorem odd_has_solution (n : Nat) (p : n % 2 = 1) : 0 < n := by omega

-- A higher-degree monomial can be selected only if it is disjoint from
-- previous selections. A selected matching covers exactly its union.
def Disjoint (a b : Nat → Bool) : Prop := ∀ i, ¬ (a i = true ∧ b i = true)
def union (a b : Nat → Bool) : Nat → Bool := fun i => a i || b i

theorem selected_cover (a b : Nat → Bool) (h : Disjoint a b) (i : Nat) :
    (if a i then 1 else 0 : Nat) + (if b i then 1 else 0 : Nat) =
    (if union a b i then 1 else 0 : Nat) := by
  have hd := h i
  cases ha : a i <;> cases hb : b i <;> simp_all [union]

#print axioms square_poly
#print axioms gauge
#print axioms odd_cancel
#print axioms jet_unit
#print axioms log_merge
#print axioms zero_under_unique
#print axioms selected_cover
end Frobenius
