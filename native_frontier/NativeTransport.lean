import Lean

namespace NativeTransport
universe u v w
variable {A : Type u} {B : Type v} {C : Type w}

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

theorem sum_mul_left (xs : List A) (f : A → Int) (c : Int) :
    c * sum xs f = sum xs (fun a => c * f a) := by
  rw [Int.mul_comm, sum_mul_right]
  apply sum_congr
  intro a
  exact Int.mul_comm _ _

theorem sum_swap (xs : List A) (ys : List B) (f : A → B → Int) :
    sum xs (fun a => sum ys (f a)) = sum ys (fun b => sum xs (fun a => f a b)) := by
  induction xs with
  | nil => simp [sum,sum_zero]
  | cons a xs ih => simp only [sum]; rw [ih, sum_add]

-- A factorization survives arbitrary diagonal filters/weights.
theorem diagonal_transport (ks : List C) (u : A → C → Int) (v : C → B → Int)
    (r : A → Int) (c : B → Int) (a : A) (b : B) :
    r a * sum ks (fun k => u a k * v k b) * c b =
      sum ks (fun k => (r a * u a k) * (v k b * c b)) := by
  rw [sum_mul_left,sum_mul_right]
  apply sum_congr
  intro k
  ac_rfl

-- Unsupported labels cannot occur in a global assignment; iterating this
-- implication is the semantic basis of box/band GAC and cycle filtering.
theorem local_support {I : Type} {L : Type} (P : (I → L) → Prop)
    (Q : (I → L) → Prop) (h : ∀ x, P x → Q x)
    (i : I) (a : L) (bad : ¬ ∃ x, Q x ∧ x i = a) :
    ¬ ∃ x, P x ∧ x i = a := by
  intro hx
  obtain ⟨x,hp,ha⟩ := hx
  exact bad ⟨x,h x hp,ha⟩

-- Any global assignment projects to a closed walk in each local cycle.
def closedWalk {I : Type} {L : Type} (next : I → I)
    (edge : I → L → L → Prop) (x : I → L) : Prop :=
  ∀ i, edge i (x i) (x (next i))

theorem cycle_reject {I : Type} {L : Type} (next : I → I)
    (edge : I → L → L → Prop) (global : (I → L) → Prop)
    (sound : ∀ x, global x → closedWalk next edge x)
    (i : I) (a : L) (bad : ¬ ∃ x, closedWalk next edge x ∧ x i = a) :
    ¬ ∃ x, global x ∧ x i = a :=
  local_support global (closedWalk next edge) sound i a bad

-- A fused triangle is a bilinear form at each remaining index. Factoring its
-- first matrix exposes the shared rank parameter, independently of field.
theorem bilinear_factor (is : List A) (js : List B) (ks : List C)
    (u : A → C → Int) (v : C → B → Int) (b : A → Int) (c : B → Int) :
    sum is (fun i => sum js (fun j => (sum ks (fun k => u i k * v k j)) * (b i * c j))) =
      sum ks (fun k => (sum is (fun i => u i k * b i)) * (sum js (fun j => v k j * c j))) := by
  calc
    _ = sum is (fun i => sum ks (fun k => sum js (fun j => (u i k * b i) * (v k j * c j)))) := by
      apply sum_congr
      intro i
      calc
        _ = sum js (fun j => sum ks (fun k => (u i k * b i) * (v k j * c j))) := by
          apply sum_congr
          intro j
          rw [sum_mul_right]
          apply sum_congr
          intro k
          ac_rfl
        _ = _ := sum_swap js ks _
    _ = sum ks (fun k => sum is (fun i => sum js (fun j => (u i k * b i) * (v k j * c j)))) :=
      sum_swap is ks _
    _ = _ := by
      apply sum_congr
      intro k
      rw [sum_mul_right]
      apply sum_congr
      intro i
      exact (sum_mul_left js (fun j => v k j * c j) (u i k * b i)).symm

-- Fourth-root pair moment: the number of copies of a label in either
-- half of a fourth moment is 0,1,2. Orthogonality tests equality of counts.
def reRoot (k : Nat) : Int := if k % 4 = 0 then 1 else if k % 4 = 2 then -1 else 0
def imRoot (k : Nat) : Int := if k % 4 = 1 then 1 else if k % 4 = 3 then -1 else 0

theorem fourth_root_orthogonality : ∀ a b : Fin 3,
    (let d := 4 + a.val - b.val
     reRoot 0 + reRoot d + reRoot (2*d) + reRoot (3*d)) = (if a=b then 4 else 0) ∧
    (let d := 4 + a.val - b.val
     imRoot 0 + imRoot d + imRoot (2*d) + imRoot (3*d)) = 0 := by decide

-- If every node has the same unordered pair of labels, a binary mask of
-- node-wise exchanges generates the other ordered pair. This is the core
-- combinatorial argument for the 2^d upper bound on pair multiplicity.
def choose {I : Type} {L : Type} (x y : I → L) (s : I → Bool) : I → L :=
  fun i => if s i then y i else x i

theorem recombination {I : Type} {L : Type} (x y z w : I → L)
    (h : ∀ i, (z i = x i ∧ w i = y i) ∨ (z i = y i ∧ w i = x i)) :
    ∃ s : I → Bool, z = choose x y s ∧ w = choose y x s := by
  classical
  let s : I → Bool := fun i => if z i = x i ∧ w i = y i then false else true
  refine ⟨s, ?_, ?_⟩
  · funext i
    by_cases q : z i = x i ∧ w i = y i
    · simpa [choose,s,q] using q.1
    · have h' := (h i).resolve_left q
      simpa [choose,s,q] using h'.1
  · funext i
    by_cases q : z i = x i ∧ w i = y i
    · simpa [choose,s,q] using q.2
    · have h' := (h i).resolve_left q
      simpa [choose,s,q] using h'.2

#print axioms diagonal_transport
#print axioms local_support
#print axioms cycle_reject
#print axioms bilinear_factor
#print axioms fourth_root_orthogonality
#print axioms recombination
end NativeTransport
