import Lean

namespace Incidence
universe u
variable {X : Type u}

-- An exact semantic count on finite points, with multiplicity.
def cnt (p : X → Bool) : List X → Nat
  | [] => 0
  | x :: xs => (if p x then 1 else 0) + cnt p xs

def allTests : List (X → Bool) → X → Bool
  | [], _ => true
  | p :: ps, x => p x && allTests ps x

theorem cnt_filter (xs : List X) (p q : X → Bool) :
    cnt q (xs.filter p) = cnt (fun x => p x && q x) xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    cases hp : p x <;> cases hq : q x <;> simp [List.filter,cnt,hp,hq,ih]

theorem cnt_partition (xs : List X) (p q : X → Bool) :
    cnt q xs = cnt (fun x => p x && q x) xs + cnt (fun x => !p x && q x) xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    cases hp : p x <;> cases hq : q x <;> simp [cnt,hp,hq] <;> omega

theorem cnt_true (xs : List X) : cnt (fun _ => true) xs = xs.length := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [cnt,ih]; omega

-- Executable signed incidence reference evaluator. The negative branch
-- is an intersection with the hole; the full branch omits this test.
-- Optimized implementation represents these sets by affine flats instead
-- of lists of points and chooses signed or positive local covers.
def signedCount (xs : List X) : List (X → Bool) → Int
  | [] => (xs.length : Int)
  | p :: ps => signedCount xs ps - signedCount (xs.filter (fun x => !p x)) ps

theorem signed_exact (xs : List X) (ps : List (X → Bool)) :
    signedCount xs ps = (cnt (allTests ps) xs : Int) := by
  induction ps generalizing xs with
  | nil => simp [signedCount,allTests,cnt_true]
  | cons p ps ih =>
    rw [signedCount, ih xs, ih (xs.filter (fun x => !p x)), cnt_filter]
    have hp := cnt_partition xs p (allTests ps)
    change (↑(cnt (allTests ps) xs) : Int) - ↑(cnt (fun x => !p x && allTests ps x) xs) = ↑(cnt (fun x => p x && allTests ps x) xs)
    omega

theorem cnt_zero_iff (xs : List X) (p : X → Bool) :
    cnt p xs = 0 ↔ ∀ x ∈ xs, p x = false := by
  induction xs with
  | nil => simp [cnt]
  | cons a xs ih =>
    constructor
    · intro hz x hx
      have ha : p a = false := by
        cases h : p a <;> simp [cnt,h] at hz ⊢ <;> omega
      have ht : cnt p xs = 0 := by simpa [cnt,ha] using hz
      simp only [List.mem_cons] at hx
      rcases hx with e | e
      · subst x; exact ha
      · exact (ih.mp ht) x e
    · intro h
      have ha := h a (by simp)
      have ht : cnt p xs = 0 := ih.mpr (fun x hx => h x (by simp [hx]))
      simp [cnt,ha,ht]

theorem signed_zero_iff (xs : List X) (ps : List (X → Bool)) :
    signedCount xs ps = 0 ↔ ∀ x ∈ xs, allTests ps x = false := by
  rw [signed_exact]
  have h : ((cnt (allTests ps) xs : Int) = 0) ↔ cnt (allTests ps) xs = 0 := by omega
  exact h.trans (cnt_zero_iff xs (allTests ps))

-- Count-guided self reduction partitions a candidate universe into two
-- disjoint lists. A positive root count always has a positive child.
theorem cnt_append (p : X → Bool) (xs ys : List X) :
    cnt p (xs ++ ys) = cnt p xs + cnt p ys := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [cnt,ih,Nat.add_assoc]

theorem signed_positive_child (xs ys : List X) (ps : List (X → Bool))
    (h : 0 < signedCount (xs ++ ys) ps) :
    0 < signedCount xs ps ∨ 0 < signedCount ys ps := by
  rw [signed_exact,cnt_append] at h
  rw [signed_exact,signed_exact]
  omega

-- Affine image normalization: if every observable quotient point has
-- the same fiber multiplicity m, count on the quotient once and scale.
def repeatFiber (m : Nat) : List X → List X
  | [] => []
  | x :: xs => List.replicate m x ++ repeatFiber m xs

theorem cnt_replicate (m : Nat) (p : X → Bool) (x : X) :
    cnt p (List.replicate m x) = m * (if p x then 1 else 0) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    simp [List.replicate_succ,cnt,ih,Nat.succ_mul,Nat.add_comm]

theorem fiber_count (m : Nat) (xs : List X) (p : X → Bool) :
    cnt p (repeatFiber m xs) = m * cnt p xs := by
  induction xs with
  | nil => simp [repeatFiber,cnt]
  | cons x xs ih => simp [repeatFiber,cnt_append,cnt_replicate,ih,cnt,Nat.mul_add]

theorem shared_image (m n : Nat) (xs : List X) (p : X → Bool) :
    n * cnt p (repeatFiber m xs) = m * cnt p (repeatFiber n xs) := by
  rw [fiber_count,fiber_count]
  ac_rfl

theorem power_filter (d k a : Nat) (h : k ≤ d) :
    ∃ b : Nat, 2^d*a = 2^k*b := by
  have he : d = k + (d-k) := by omega
  refine ⟨2^(d-k)*a, ?_⟩
  calc
    2^d*a = 2^(k+(d-k))*a := congrArg (fun t : Nat => 2^t*a) he
    _ = 2^k*(2^(d-k)*a) := by rw [Nat.pow_add,Nat.mul_assoc]

theorem affine_filter (d k : Nat) (xs : List X) (p : X → Bool) (h : k ≤ d) :
    ∃ b : Nat, cnt p (repeatFiber (2^d) xs) = 2^k*b := by
  rw [fiber_count]
  exact power_filter d k _ h

-- For a linear label on an affine d-flat, its true-count is either 0,
-- 2^d (constant) or 2^(d-1) (nonconstant). All are even for d>=2.
theorem jet_filter (d a : Nat) (hd : 2 ≤ d)
    (h : a = 0 ∨ a = 2^d ∨ a = 2^(d-1)) : a % 2 = 0 := by
  rcases h with e | e | e
  · simp [e]
  · subst a
    obtain ⟨b,hb⟩ := power_filter d 1 1 (by omega)
    simp at hb
    omega
  · subst a
    obtain ⟨b,hb⟩ := power_filter (d-1) 1 1 (by omega)
    simp at hb
    omega

-- Sudoku encoding: exact one-hot cells imply that a house of s cells
-- has total digit-count s. If all s digit counts are odd, they are all 1.
theorem odd_counts_lower (xs : List Nat) (h : ∀ a ∈ xs, a % 2 = 1) :
    xs.length ≤ xs.sum := by
  induction xs with
  | nil => simp
  | cons a xs ih =>
    have ha := h a (by simp)
    have ht := ih (fun b hb => h b (by simp [hb]))
    simp only [List.length_cons,List.sum_cons]
    omega

theorem odd_house_exact (xs : List Nat) (h : ∀ a ∈ xs, a % 2 = 1)
    (total : xs.sum = xs.length) : ∀ a ∈ xs, a = 1 := by
  induction xs with
  | nil => simp
  | cons a xs ih =>
    have ha := h a (by simp)
    have ht : ∀ b ∈ xs, b % 2 = 1 := fun b hb => h b (by simp [hb])
    have lb := odd_counts_lower xs ht
    simp only [List.sum_cons,List.length_cons] at total
    have e : a = 1 := by omega
    have et : xs.sum = xs.length := by omega
    intro b hb
    simp only [List.mem_cons] at hb
    exact hb.elim (fun q => q.trans e) (ih ht et b)

-- Anchor bit equals one XOR parity of other digits. On the allowed
-- weight-0 or weight-1 branches this gives exactly one selected digit.
theorem anchor_exact (n : Nat) (h : n ≤ 1) : (1 - n % 2) + n = 1 := by omega

-- Balance and complement join for arbitrary finite houses.
theorem balanced_disjoint (H : List X) (a b : X → Bool)
    (disj : ∀ x, a x = true → b x = false) :
    cnt (fun x => a x || b x) H = cnt a H + cnt b H := by
  induction H with
  | nil => rfl
  | cons x xs ih =>
    have h := disj x
    cases ha : a x <;> cases hb : b x <;> simp [cnt,ha,hb] at h ⊢ <;> omega

theorem balanced_complement (H : List X) (a : X → Bool) :
    cnt a H + cnt (fun x => !a x) H = H.length := by
  induction H with
  | nil => rfl
  | cons x xs ih => cases ha : a x <;> simp [cnt,ha] <;> omega

theorem complement_join (a b : X → Bool) :
    (∀ x, (a x || b x) = true ∧ (a x && b x) = false) ↔
    (∀ x, b x = !a x) := by
  constructor
  · intro h x
    have hx := h x
    cases ha : a x <;> cases hb : b x <;> simp_all
  · intro h x
    rw [h x]
    cases a x <;> decide

#print axioms signed_exact
#print axioms signed_zero_iff
#print axioms signed_positive_child
#print axioms fiber_count
#print axioms shared_image
#print axioms affine_filter
#print axioms jet_filter
#print axioms odd_house_exact
#print axioms anchor_exact
#print axioms balanced_disjoint
#print axioms balanced_complement
#print axioms complement_join
end Incidence
