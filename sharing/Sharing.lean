import Lean

namespace Sharing
universe u v
variable {Cell : Type u} {Row : Type v}

-- A cover is a set of selected rows, each contained in the remaining
-- universe, with exactly one selected row covering each remaining cell.
def Cover (inc : Row → Cell → Prop) (U : Cell → Prop) (S : Row → Prop) : Prop :=
  (∀ r, S r → ∀ c, inc r c → U c) ∧
  (∀ c, U c → ∃ r, S r ∧ inc r c ∧ ∀ s, S s → inc s c → s = r)

theorem peel (inc : Row → Cell → Prop) (U : Cell → Prop) (S : Row → Prop)
    (r : Row) (h : Cover inc U S) (hr : S r) :
    Cover inc (fun c => U c ∧ ¬ inc r c) (fun s => S s ∧ s ≠ r) := by
  constructor
  · intro s hs c hc
    refine ⟨h.1 s hs.1 c hc, ?_⟩
    intro hrc
    obtain ⟨t, _, _, hu⟩ := h.2 c (h.1 s hs.1 c hc)
    exact hs.2 ((hu s hs.1 hc).trans (hu r hr hrc).symm)
  · intro c hc
    obtain ⟨s, hs, hsc, hu⟩ := h.2 c hc.1
    have hne : s ≠ r := by
      intro e
      subst s
      exact hc.2 hsc
    exact ⟨s, ⟨hs,hne⟩, hsc, fun t ht htc => hu t ht.1 htc⟩

theorem extend (inc : Row → Cell → Prop) (U : Cell → Prop) (S : Row → Prop)
    (r : Row) (fits : ∀ c, inc r c → U c)
    (h : Cover inc (fun c => U c ∧ ¬ inc r c) S) :
    Cover inc U (fun s => s = r ∨ S s) := by
  constructor
  · intro s hs c hc
    rcases hs with e | hs
    · subst s; exact fits c hc
    · exact (h.1 s hs c hc).1
  · intro c hc
    by_cases hr : inc r c
    · refine ⟨r, Or.inl rfl, hr, ?_⟩
      intro t ht htc
      rcases ht with e | ht
      · exact e
      · exact False.elim ((h.1 t ht c htc).2 hr)
    · obtain ⟨s, hs, hsc, hu⟩ := h.2 c ⟨hc,hr⟩
      refine ⟨s, Or.inr hs, hsc, ?_⟩
      intro t ht htc
      rcases ht with e | ht
      · subst t; exact False.elim (hr htc)
      · exact hu t ht htc

-- Independent residual universes may be multiplied rather than explored
-- as a Cartesian product of search branches.
theorem combine (inc : Row → Cell → Prop) (U V : Cell → Prop) (S T : Row → Prop)
    (disj : ∀ c, U c → ¬ V c) (hs : Cover inc U S) (ht : Cover inc V T) :
    Cover inc (fun c => U c ∨ V c) (fun r => S r ∨ T r) := by
  constructor
  · intro r hr c hc
    exact hr.elim (fun h => Or.inl (hs.1 r h c hc)) (fun h => Or.inr (ht.1 r h c hc))
  · intro c hc
    rcases hc with hu | hv
    · obtain ⟨r, hr, hrc, unique⟩ := hs.2 c hu
      refine ⟨r, Or.inl hr, hrc, ?_⟩
      intro s hsel hsc
      exact hsel.elim (fun h => unique s h hsc) (fun h => False.elim (disj c hu (ht.1 s h c hsc)))
    · obtain ⟨r, hr, hrc, unique⟩ := ht.2 c hv
      refine ⟨r, Or.inr hr, hrc, ?_⟩
      intro s hsel hsc
      exact hsel.elim (fun h => False.elim (disj c (hs.1 s h c hsc) hv)) (fun h => unique s h hsc)

-- Exact model family semantics for inside/outside propagation.
abbrev Model := Nat → Prop
abbrev Family := Model → Prop
def Live (F : Family) : Prop := ∃ m, F m
def Has (F : Family) (a : Nat) : Prop := ∃ m, F m ∧ m a
def HasPair (F : Family) (a b : Nat) : Prop := ∃ m, F m ∧ m a ∧ m b
def Union (F G : Family) : Family := fun m => F m ∨ G m
def Join (F G : Family) : Family := fun m =>
  ∃ x y, F x ∧ G y ∧ m = (fun k => x k ∨ y k)
def Tag (a : Nat) (F : Family) : Family := fun m =>
  ∃ x, F x ∧ m = (fun k => k = a ∨ x k)

theorem support_union (F G : Family) (a : Nat) :
    Has (Union F G) a ↔ Has F a ∨ Has G a := by
  constructor
  · rintro ⟨m, hm, ha⟩
    exact hm.elim (fun h => Or.inl ⟨m,h,ha⟩) (fun h => Or.inr ⟨m,h,ha⟩)
  · intro h
    rcases h with ⟨m,hm,ha⟩ | ⟨m,hm,ha⟩
    · exact ⟨m,Or.inl hm,ha⟩
    · exact ⟨m,Or.inr hm,ha⟩

theorem support_join (F G : Family) (a : Nat) (hf : Live F) (hg : Live G) :
    Has (Join F G) a ↔ Has F a ∨ Has G a := by
  constructor
  · rintro ⟨m,⟨x,y,hx,hy,e⟩,ha⟩
    subst m
    exact ha.elim (fun h => Or.inl ⟨x,hx,h⟩) (fun h => Or.inr ⟨y,hy,h⟩)
  · intro h
    rcases h with ⟨x,hx,ha⟩ | ⟨y,hy,ha⟩
    · obtain ⟨y,hy⟩ := hg
      exact ⟨_,⟨x,y,hx,hy,rfl⟩,Or.inl ha⟩
    · obtain ⟨x,hx⟩ := hf
      exact ⟨_,⟨x,y,hx,hy,rfl⟩,Or.inr ha⟩

-- Every context of a live residual state may be combined with every
-- residual model. This edge lemma explains exact pair support extraction.
theorem edge_pairs (C S : Family) (a b : Nat) (hne : b ≠ a)
    (hc : Live C) (hs : Live S) :
    HasPair (Join C (Tag a S)) a b ↔ Has C b ∨ Has S b := by
  constructor
  · rintro ⟨m,⟨x,y,hx,⟨z,hz,ey⟩,em⟩,_,hb⟩
    subst m
    subst y
    rcases hb with hb | e | hb
    · exact Or.inl ⟨x,hx,hb⟩
    · exact False.elim (hne e)
    · exact Or.inr ⟨z,hz,hb⟩
  · intro h
    rcases h with ⟨x,hx,hb⟩ | ⟨z,hz,hb⟩
    · obtain ⟨z,hz⟩ := hs
      exact ⟨_,⟨x,_,hx,⟨z,hz,rfl⟩,rfl⟩,Or.inr (Or.inl rfl),Or.inl hb⟩
    · obtain ⟨x,hx⟩ := hc
      exact ⟨_,⟨x,_,hx,⟨z,hz,rfl⟩,rfl⟩,Or.inr (Or.inl rfl),Or.inr (Or.inr hb)⟩

-- Reverse differentiation at a shared node: two context contributions
-- can be merged before propagation, over any semiring (Nat instance here).
theorem merge_adjoints (a b c : Nat) : (a+b)*c = a*c+b*c := Nat.add_mul a b c

theorem product_adjoint (a b da db ctx : Nat) :
    ctx*(da*b+a*db) = (ctx*b)*da+(ctx*a)*db := by
  rw [Nat.mul_add]
  ac_rfl

-- In a uniform field grid, a nonzero affine slope has at most one root.
-- This is the counting part of the multilinear Schwartz-Zippel induction.
variable {A : Type u}
theorem fiber_budget (q : Nat) (bad : A → Bool) (f : A → Nat) (xs : List A)
    (h : ∀ x ∈ xs, f x ≤ if bad x then q else 1) :
    (xs.map f).sum ≤ q * (xs.filter bad).length + xs.length := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have hx := h x (by simp)
    have ht := ih (fun y hy => h y (by simp [hy]))
    cases e : bad x with
    | false =>
      simp [e] at hx
      simp [List.filter,e,List.sum_cons]
      omega
    | true =>
      simp [e] at hx
      simp [List.filter,e,List.sum_cons,Nat.mul_succ]
      omega

theorem degree_budget (q n d b t : Nat)
    (h : b ≤ d * q^n) (ht : t ≤ q*b + q^(n+1)) :
    t ≤ (d+1)*q^(n+1) := by
  calc
    t ≤ q*b + q^(n+1) := ht
    _ ≤ q*(d*q^n)+q^(n+1) := Nat.add_le_add_right (Nat.mul_le_mul_left q h) _
    _ = (d+1)*q^(n+1) := by rw [Nat.add_mul, Nat.one_mul, Nat.pow_succ]; ac_rfl

-- A binary coordinate tree is an explicit multilinear polynomial.
inductive Poly (F : Type u) : Nat → Type u where
  | constant : F → Poly F 0
  | split {n : Nat} : Poly F n → Poly F n → Poly F (n+1)

def polyEval {F : Type u} (add mul : F → F → F) :
    {n : Nat} → Poly F n → (Fin n → F) → F
  | _, .constant c, _ => c
  | _, .split a b, x => add (polyEval add mul a (fun i => x i.succ))
                            (mul (x 0) (polyEval add mul b (fun i => x i.succ)))

def polyNonzero {F : Type u} (z : F) : {n : Nat} → Poly F n → Prop
  | _, .constant c => c ≠ z
  | _, .split a b => polyNonzero z a ∨ polyNonzero z b

-- Nonzero coefficients cannot vanish identically on a two-point grid.
-- linearTwo is the elementary two-distinct-roots property of a field.
theorem poly_identity {F : Type u} (z p0 p1 : F) (add mul : F → F → F)
    (linearTwo : ∀ a b, add a (mul p0 b) = z → add a (mul p1 b) = z → a = z ∧ b = z)
    {n : Nat} (p : Poly F n)
    (h : ∀ x : Fin n → F, polyEval add mul p x = z) : ¬ polyNonzero z p := by
  induction p with
  | constant c =>
    have e := h (fun _ => z)
    exact fun hn => hn e
  | @split n a b iha ihb =>
    have both : ∀ x : Fin n → F, polyEval add mul a x = z ∧ polyEval add mul b x = z := by
      intro x
      have h0 := h (Fin.cases p0 x)
      have h1 := h (Fin.cases p1 x)
      simp only [polyEval, Fin.cases_zero, Fin.cases_succ] at h0 h1
      exact linearTwo _ _ h0 h1
    intro hn
    exact hn.elim (iha (fun x => (both x).1)) (ihb (fun x => (both x).2))

-- Every cover of a partition with no crossing row restricts to covers
-- of both parts. Together with combine this gives exact AND factorization.
theorem separate (inc : Row → Cell → Prop) (U V : Cell → Prop) (S : Row → Prop)
    (disj : ∀ c, U c → ¬ V c)
    (h : Cover inc (fun c => U c ∨ V c) S)
    (noCross : ∀ r, S r → (∀ c, inc r c → U c) ∨ (∀ c, inc r c → V c)) :
    Cover inc U (fun r => S r ∧ ∀ c, inc r c → U c) ∧
    Cover inc V (fun r => S r ∧ ∀ c, inc r c → V c) := by
  constructor
  · constructor
    · intro r hr c hc; exact hr.2 c hc
    · intro c hc
      obtain ⟨r, hr, hrc, hu⟩ := h.2 c (Or.inl hc)
      have fit : ∀ k, inc r k → U k := by
        rcases noCross r hr with hl | hl
        · exact hl
        · exact False.elim (disj c hc (hl c hrc))
      exact ⟨r,⟨hr,fit⟩,hrc,fun s hs hsc => hu s hs.1 hsc⟩
  · constructor
    · intro r hr c hc; exact hr.2 c hc
    · intro c hc
      obtain ⟨r, hr, hrc, hu⟩ := h.2 c (Or.inr hc)
      have fit : ∀ k, inc r k → V k := by
        rcases noCross r hr with hl | hl
        · exact False.elim (disj c (hl c hrc) hc)
        · exact hl
      exact ⟨r,⟨hr,fit⟩,hrc,fun s hs hsc => hu s hs.1 hsc⟩

-- If two minimum-cost models differ on a coordinate, its weight is the
-- difference of the two minimum costs with that coordinate removed.
-- Thus conditioned on all other weights there is at most one bad value.
theorem isolation_threshold {T : Type u} (has : T → Bool) (rest : T → Nat)
    (w : Nat) (x y : T) (hx : has x = true) (hy : has y = false)
    (ox : ∀ z, rest x + w ≤ rest z + (if has z then w else 0))
    (oy : ∀ z, rest y ≤ rest z + (if has z then w else 0)) :
    (∀ z, has z = true → rest x ≤ rest z) ∧
    (∀ z, has z = false → rest y ≤ rest z) ∧ w = rest y - rest x := by
  refine ⟨?_, ?_, ?_⟩
  · intro z hz
    have e := ox z
    simp [hz] at e
    omega
  · intro z hz
    have e := oy z
    simpa [hz] using e
  · have a := ox y
    have b := oy x
    simp [hy] at a
    simp [hx] at b
    omega

-- Weighted characteristic-two gauge: for a general pivot keep the scalar
-- correction; the old square-zero gauge is its zero-augmentation case.
theorem corrected_gauge {F : Type u} (add mul : F → F → F) (z : F)
    (dist : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (comm : ∀ a b, mul a b = mul b a)
    (addAssoc : ∀ a b c, add (add a b) c = add a (add b c))
    (self : ∀ a, add a a = z) (zero : ∀ a, add a z = a)
    (p q a : F) :
    add (mul p (add q (mul a p))) (mul a (mul p p)) = mul p q := by
  rw [dist, comm a p, ← assoc, comm (mul p p) a, addAssoc, self, zero]

#print axioms peel
#print axioms extend
#print axioms combine
#print axioms edge_pairs
#print axioms product_adjoint
#print axioms fiber_budget
#print axioms degree_budget
#print axioms poly_identity
#print axioms separate
#print axioms isolation_threshold
#print axioms corrected_gauge
end Sharing
