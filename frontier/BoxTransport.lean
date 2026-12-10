import Lean

namespace BoxTransport
universe u v
variable {A : Type u} {B : Type v}

-- A finite-sum semantics for local tensor contractions. Integer identities
-- also descend to any residue ring; the implementation uses F2, GF256 and
-- Z/(2^k). This file does not formalize field construction or matrix rank.
def sum (xs : List A) (f : A → Int) : Int :=
  match xs with
  | [] => 0
  | a :: as => f a + sum as f

theorem sum_congr (xs : List A) (f g : A → Int) (h : ∀ a, f a = g a) :
    sum xs f = sum xs g := by
  induction xs with
  | nil => rfl
  | cons a xs ih => simp [sum,h,ih]

theorem sum_zero (xs : List A) : sum xs (fun _ => 0) = 0 := by
  induction xs with
  | nil => rfl
  | cons a xs ih => simp [sum,ih]

theorem sum_add (xs : List A) (f g : A → Int) :
    sum xs (fun a => f a + g a) = sum xs f + sum xs g := by
  induction xs with
  | nil => simp [sum]
  | cons a xs ih => simp only [sum,ih]; omega

theorem sum_mul_right (xs : List A) (f : A → Int) (c : Int) :
    sum xs f * c = sum xs (fun a => f a * c) := by
  induction xs with
  | nil => simp [sum]
  | cons a xs ih => simp [sum,Int.add_mul,ih]

theorem sum_swap (xs : List A) (ys : List B) (f : A → B → Int) :
    sum xs (fun a => sum ys (f a)) = sum ys (fun b => sum xs (fun a => f a b)) := by
  induction xs with
  | nil => simp [sum,sum_zero]
  | cons a xs ih =>
    simp only [sum]
    rw [ih, sum_add]

-- Factoring a bond and absorbing one factor into the neighbouring tensor
-- preserves its contraction against every possible external environment.
theorem gauge (xs : List A) (ks : List B) (u : A → B → Int)
    (v : B → Int) (w : A → Int) :
    sum xs (fun a => sum ks (fun k => u a k * v k) * w a) =
      sum ks (fun k => sum xs (fun a => u a k * w a) * v k) := by
  calc
    _ = sum xs (fun a => sum ks (fun k => (u a k * w a) * v k)) := by
      apply sum_congr
      intro a
      rw [sum_mul_right]
      apply sum_congr
      intro k
      rw [Int.mul_assoc, Int.mul_comm (v k) (w a), ← Int.mul_assoc]
    _ = sum ks (fun k => sum xs (fun a => (u a k * w a) * v k)) := sum_swap xs ks _
    _ = _ := by
      apply sum_congr
      intro k
      exact (sum_mul_right xs (fun a => u a k * w a) (v k)).symm

-- A nonzero sum always has a nonzero summand. Hence conditioned nonzero
-- coefficients can guide witness reconstruction even over signed rings.
theorem nonzero_child (xs : List A) (f : A → Int) (h : sum xs f ≠ 0) :
    ∃ a ∈ xs, f a ≠ 0 := by
  induction xs with
  | nil => simp [sum] at h
  | cons a xs ih =>
    by_cases ha : f a = 0
    · have ht : sum xs f ≠ 0 := by simpa [sum,ha] using h
      obtain ⟨b,hb,hf⟩ := ih ht
      exact ⟨b,by simp [hb],hf⟩
    · exact ⟨a,by simp,ha⟩

-- A partition interface fixes a box cell through the singleton intersection.
-- A given clue can therefore be imposed independently on the two interfaces.
theorem clue_split {R C D : Type} (row : R → D → Prop) (col : C → D → Prop)
    (grid : R → C → D)
    (h : ∀ i j d, grid i j = d ↔ row i d ∧ col j d)
    (i : R) (j : C) (d : D) : grid i j = d ↔ row i d ∧ col j d := h i j d

theorem box_unique {R C D : Type} (row : R → D → Prop) (col : C → D → Prop)
    (g₁ g₂ : R → C → D)
    (h₁ : ∀ i j d, g₁ i j = d ↔ row i d ∧ col j d)
    (h₂ : ∀ i j d, g₂ i j = d ↔ row i d ∧ col j d) : g₁ = g₂ := by
  funext i j
  exact ((h₂ i j (g₁ i j)).mpr ((h₁ i j (g₁ i j)).mp rfl)).symm

def pow2 (n : Nat) : Int := Int.ofNat (2^n)

theorem pow2_add (a b : Nat) : pow2 (a+b) = pow2 a * pow2 b := by
  unfold pow2
  rw [Nat.pow_add] <;> rfl

-- A channel assignment with total valuation e >= requested precision k
-- has identically zero contribution modulo 2^k, for every environment.
theorem valuation_filter (k e : Nat) (a : Int) (h : k ≤ e) :
    ∃ t : Int, pow2 e * a = pow2 k * t := by
  have he : e = k + (e-k) := by omega
  refine ⟨pow2 (e-k)*a, ?_⟩
  calc
    pow2 e * a = pow2 (k+(e-k))*a := congrArg (fun n : Nat => pow2 n*a) he
    _ = pow2 k*(pow2 (e-k)*a) := by rw [pow2_add,Int.mul_assoc]

-- Explicit count bound: no wraparound ambiguity at sufficiently high precision.
theorem bounded_residue_zero (m q : Nat) (h : m < q) (z : m % q = 0) : m = 0 := by
  simpa [Nat.mod_eq_of_lt h] using z

#print axioms gauge
#print axioms nonzero_child
#print axioms box_unique
#print axioms valuation_filter
#print axioms bounded_residue_zero
end BoxTransport
