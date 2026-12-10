import Lean

namespace Completion

-- Split an exact natural count into disjoint subproblems. An odd count
-- supplies an odd child, without assuming uniqueness.
theorem odd_child (counts : List Nat) (h : counts.sum % 2 = 1) :
    ∃ c ∈ counts, c % 2 = 1 := by
  induction counts with
  | nil => simp at h
  | cons c cs ih =>
    by_cases hc : c % 2 = 1
    · exact ⟨c, by simp, hc⟩
    · have ht : cs.sum % 2 = 1 := by
        simp only [List.sum_cons] at h
        omega
      obtain ⟨a, ha, ho⟩ := ih ht
      exact ⟨a, by simp [ha], ho⟩

-- A bound on the number of solutions makes exact modular counting complete.
theorem bounded_mod_zero (count modulus : Nat) (h : count < modulus) :
    count % modulus = 0 ↔ count = 0 := by
  rw [Nat.mod_eq_of_lt h]

-- The integer correction survives at one lower bit of precision.
theorem gauge_lift (p q a c : Int) (hp : p*p = 2*c) :
    p*q = p*(q-a*p) + 2*(a*c) := by
  have hpa : p*(a*p) = a*(p*p) := by ac_rfl
  have h2 : a*(2*c) = 2*(a*c) := by ac_rfl
  rw [Int.mul_sub, hpa, hp, h2]
  omega

universe u
variable {A : Type u}

-- A label query is a conjunction of positive Boolean coordinate tests.
def test (tag : Nat → A → Bool) (is : List Nat) (x : A) : Bool :=
  is.all (fun i => tag i x)

def ZeroBelow (tag : Nat → A → Bool) (xs : List A) (d : Nat) : Prop :=
  ∀ is : List Nat, is.length < d → (xs.filter (test tag is)).length % 2 = 0

theorem filter_conj (xs : List A) (p q : A → Bool) :
    (xs.filter p).filter q = xs.filter (fun x => p x && q x) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    cases hp : p x <;> cases hq : q x <;> simp [List.filter, hp, hq, ih]

theorem filter_partition (xs : List A) (p q : A → Bool) :
    ((xs.filter p).filter q).length + ((xs.filter (fun x => !p x)).filter q).length =
      (xs.filter q).length := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    cases hp : p x <;> cases hq : q x <;> simp [List.filter, hp, hq] at ih ⊢ <;> omega

theorem filter_true (xs : List A) : xs.filter (fun _ => true) = xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [List.filter, ih]

theorem yes_zero (tag : Nat → A → Bool) (xs : List A) (d i : Nat)
    (h : ZeroBelow tag xs (d+1)) : ZeroBelow tag (xs.filter (tag i)) d := by
  intro is hi
  have h' := h (i::is) (by simp; omega)
  rw [filter_conj]
  exact h'

theorem no_zero (tag : Nat → A → Bool) (xs : List A) (d i : Nat)
    (h : ZeroBelow tag xs (d+1)) : ZeroBelow tag (xs.filter (fun x => !(tag i x))) d := by
  intro is hi
  have hy := yes_zero tag xs d i h is hi
  have ht := h is (by omega)
  have he := filter_partition xs (tag i) (test tag is)
  omega

-- A nonempty family of distinct binary labels with every moment below d
-- vanishing must contain at least 2^d labels. Separation is explicit.
theorem moment_support_bound (tag : Nat → A → Bool)
    (sep : ∀ a b : A, a ≠ b → ∃ i, tag i a ≠ tag i b)
    (d : Nat) (xs : List A) (nd : xs.Nodup) (hne : xs ≠ [])
    (h : ZeroBelow tag xs d) : 2^d ≤ xs.length := by
  induction d generalizing xs with
  | zero =>
    cases xs with
    | nil => contradiction
    | cons x xs => simp
  | succ d ih =>
    have he := h [] (by simp)
    have heven : xs.length % 2 = 0 := by
      change (xs.filter (fun _ => true)).length % 2 = 0 at he
      simpa only [filter_true] using he
    cases xs with
    | nil => contradiction
    | cons a rest =>
      cases rest with
      | nil => simp at heven
      | cons b tail =>
        have hab : a ≠ b := by
          intro eq
          subst b
          simp at nd
        obtain ⟨i, hi⟩ := sep a b hab
        let zs := a::b::tail
        let y := zs.filter (tag i)
        let n := zs.filter (fun x => !(tag i x))
        have hy : y ≠ [] := by
          cases ha : tag i a <;> cases hb : tag i b <;> simp_all [y, zs]
        have hn : n ≠ [] := by
          cases ha : tag i a <;> cases hb : tag i b <;> simp_all [n, zs]
        have hdy : y.Nodup := nd.filter _
        have hdn : n.Nodup := nd.filter _
        have ly := ih y hdy hy (yes_zero tag zs d i h)
        have ln := ih n hdn hn (no_zero tag zs d i h)
        have hp : y.length + n.length = zs.length := by
          simpa only [y,n,filter_true] using filter_partition zs (tag i) (fun _ => true)
        rw [Nat.pow_succ]
        change 2^d * 2 ≤ zs.length
        omega

-- For a known count bound below 2^(k+1), the degree <= k moments
-- are complete for emptiness. This is a contrapositive of the bound.
theorem moments_complete_bounded (tag : Nat → A → Bool)
    (sep : ∀ a b : A, a ≠ b → ∃ i, tag i a ≠ tag i b)
    (k : Nat) (xs : List A) (nd : xs.Nodup)
    (small : xs.length < 2^(k+1)) (h : ZeroBelow tag xs (k+1)) : xs = [] := by
  by_cases hn : xs = []
  · exact hn
  · have hb := moment_support_bound tag sep (k+1) xs nd hn h
    omega

#print axioms odd_child
#print axioms bounded_mod_zero
#print axioms gauge_lift
#print axioms moment_support_bound
#print axioms moments_complete_bounded
end Completion
