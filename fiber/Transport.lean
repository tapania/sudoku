import Completion

namespace Transport

def bx (a b : Bool) : Bool := if a then !b else b
def sgn (a : Bool) : Int := if a then -1 else 1

-- Exact local transport, including arbitrary affine boundary predicates A,B.
theorem pair_integral (a b c : Bool) :
    sgn c + sgn (bx c a) + sgn (bx c b) + sgn (bx (bx (bx c a) b) true) =
      2 * sgn (bx c (a && b)) := by
  cases a <;> cases b <;> cases c <;> decide

theorem radical_integral (l c : Bool) :
    sgn c + sgn (bx c l) = if l then 0 else 2 * sgn c := by
  cases l <;> cases c <;> decide

def pow2 (n : Nat) : Int := Int.ofNat (2^n)

theorem pow2_add (x y : Nat) : pow2 (x+y) = pow2 x * pow2 y := by
  unfold pow2
  rw [Nat.pow_add] <;> rfl

-- Free block of rank 2p and nullity r gives the scalar 2^(p+r).
-- This is the exact arithmetic pruning criterion d=2p+r >= 2k-1.
theorem valuation_prune (p r k : Nat) (a : Int)
    (h : 2*k ≤ 2*p+r+1) : ∃ t : Int, pow2 (p+r)*a = pow2 k*t := by
  have hk : k ≤ p+r := by omega
  have he : p+r = k+(p+r-k) := by omega
  refine ⟨pow2 (p+r-k)*a, ?_⟩
  calc
    pow2 (p+r)*a = pow2 (k+(p+r-k))*a := congrArg (fun n : Nat => pow2 n*a) he
    _ = pow2 k*(pow2 (p+r-k)*a) := by rw [pow2_add, Int.mul_assoc]

universe u
variable {A : Type u}

def amp (xs : List A) (phase : A → Bool) : Int :=
  match xs with
  | [] => 0
  | x::xs => sgn (phase x) + amp xs phase

theorem amp_count (xs : List A) (phase : A → Bool) :
    amp xs phase = (xs.length : Int) - 2*((xs.filter phase).length : Int) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    cases h : phase x <;> simp [amp,sgn,List.filter,h,ih] <;> omega

theorem even_moment (xs : List A) (phase : A → Bool)
    (h0 : ∃ z : Int, (xs.length : Int) = 4*z)
    (h1 : ∃ z : Int, amp xs phase = 4*z) :
    (xs.filter phase).length % 2 = 0 := by
  obtain ⟨a,ha⟩ := h0
  obtain ⟨b,hb⟩ := h1
  have e := amp_count xs phase
  omega

-- The zero/one/quadratic monomial probes already guarantee detection
-- below the sharp threshold of eight distinct labels. No sampling premise.
theorem mod4_detect_small (tag : Nat → A → Bool)
    (sep : ∀ a b : A, a ≠ b → ∃ i, tag i a ≠ tag i b)
    (xs : List A) (nd : xs.Nodup) (small : xs.length < 8)
    (h0 : ∃ z : Int, (xs.length : Int) = 4*z)
    (h1 : ∀ i, ∃ z : Int, amp xs (tag i) = 4*z)
    (h2 : ∀ i j, ∃ z : Int, amp xs (fun x => tag i x && tag j x) = 4*z) :
    xs = [] := by
  apply Completion.moments_complete_bounded tag sep 2 xs nd (by simpa using small)
  intro is hlen
  cases is with
  | nil =>
    obtain ⟨z,hz⟩ := h0
    change (xs.filter (fun _ => true)).length % 2 = 0
    rw [Completion.filter_true]
    omega
  | cons i rest =>
    cases rest with
    | nil =>
      have eq : Completion.test tag [i] = tag i := by
        funext x
        cases e : tag i x <;> simp [Completion.test,e]
      rw [eq]
      exact even_moment xs (tag i) h0 (h1 i)
    | cons j rest =>
      cases rest with
      | nil =>
        have eq : Completion.test tag [i,j] = (fun x => tag i x && tag j x) := by
          funext x
          cases a : tag i x <;> cases b : tag j x <;> simp [Completion.test,a,b]
        rw [eq]
        exact even_moment xs (fun x => tag i x && tag j x) h0 (h2 i j)
      | cons k rest => simp at hlen; omega

-- A difference of phase evaluations isolates one positive monomial test.
-- Iteration of this identity gives the higher precision finite-difference
-- formula with a factor 2 per selected phase monomial.
theorem amp_difference (xs : List A) (p q : A → Bool) :
    amp xs q - amp xs (fun x => bx (q x) (p x)) =
      2*amp (xs.filter p) q := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    cases hp : p x <;> cases hq : q x <;> simp [amp,bx,sgn,List.filter,hp,hq] at ih ⊢ <;> omega

-- Signed indicator decomposition, valid for any phase/weight.
def weighted (xs : List A) (p : A → Bool) (w : A → Int) : Int :=
  match xs with
  | [] => 0
  | x::xs => (if p x then w x else 0) + weighted xs p w

theorem puncture (xs : List A) (p h : A → Bool) (w : A → Int)
    (inside : ∀ x, h x = true → p x = true) :
    weighted xs p w - weighted xs h w = weighted xs (fun x => p x && !(h x)) w := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    have hp := inside x
    cases a : p x <;> cases b : h x <;> simp [weighted,a,b] at hp ⊢ <;> omega

-- Algebra of the low-precision random phase oracle: translating by any
-- fixed quadratic correction is an involution on coefficient functions.
theorem phase_translation (a b : Nat → Bool) :
    (fun i => bx (bx (a i) (b i)) (b i)) = a := by
  funext i
  cases ha : a i <;> cases hb : b i <;> simp [bx,ha,hb]

#print axioms pair_integral
#print axioms radical_integral
#print axioms valuation_prune
#print axioms amp_difference
#print axioms mod4_detect_small
#print axioms puncture
#print axioms phase_translation
end Transport
