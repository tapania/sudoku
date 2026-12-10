import Lean

namespace CutConductor
universe u
variable {V : Type u}

-- Elementary abelian 2-group: no finiteness or dimension assumed here.
structure XorLaws (op : V → V → V) (z : V) : Prop where
  assoc : ∀ a b c, op (op a b) c = op a (op b c)
  comm : ∀ a b, op a b = op b a
  zero : ∀ a, op a z = a
  cancelSelf : ∀ a, op a a = z

theorem translate_twice (op : V → V → V) (z : V) (h : XorLaws op z)
    (a x : V) : op a (op a x) = x := by
  rw [← h.assoc, h.cancelSelf, h.comm z x, h.zero]

def Closed (op : V → V → V) (P : V → Prop) : Prop :=
  ∀ a b, P a → P b → P (op a b)

def Cut (op : V → V → V) (A B : V → Prop) (r p : V) : Prop :=
  A p ∧ B (op r p)

-- This is the algebraic core of the conductor theorem: the affine cut
-- intersection is exactly a translate of the intersection of subspaces.
theorem cut_coset (op : V → V → V) (z : V) (h : XorLaws op z)
    (A B : V → Prop) (ha : Closed op A) (hb : Closed op B)
    (r p0 p : V) (h0 : Cut op A B r p0) :
    Cut op A B r p ↔ A (op p0 p) ∧ B (op p0 p) := by
  have shift : ∀ x, op (op r p0) (op p0 x) = op r x := by
    intro x
    rw [h.assoc, translate_twice op z h]
  constructor
  · intro hp
    refine ⟨ha p0 p h0.1 hp.1, ?_⟩
    have he : op (op r p0) (op r p) = op p0 p := by
      calc
        op (op r p0) (op r p) = op (op p0 r) (op r p) := by rw [h.comm r p0]
        _ = op p0 (op r (op r p)) := h.assoc _ _ _
        _ = op p0 p := by rw [translate_twice op z h]
    rw [← he]
    exact hb _ _ h0.2 hp.2
  · intro hp
    refine ⟨?_, ?_⟩
    · have h' := ha _ _ h0.1 hp.1
      rw [translate_twice op z h] at h'
      exact h'
    · have h' := hb _ _ h0.2 hp.2
      rw [shift] at h'
      exact h'

-- An explicit finite cover of A ∩ B transports to a finite cover of the cut.
-- In F₂^n the intersection has 2^λ points, where λ = dim(A ∩ B).
theorem cut_enumeration (op : V → V → V) (z : V) (h : XorLaws op z)
    (A B : V → Prop) (ha : Closed op A) (hb : Closed op B)
    (r p0 : V) (h0 : Cut op A B r p0) (xs : List V)
    (covers : ∀ x, A x ∧ B x → x ∈ xs) (p : V) (hp : Cut op A B r p) :
    p ∈ xs.map (op p0) := by
  have hm := covers (op p0 p) ((cut_coset op z h A B ha hb r p0 p h0).mp hp)
  have he : op p0 (op p0 p) = p := translate_twice op z h p0 p
  exact List.mem_map.mpr ⟨op p0 p, hm, he⟩

-- DP states are existentially reachable partial sums, not assignment tuples.
def Reach (op : V → V → V) (z : V) : List (V → Prop) → V → Prop
  | [], s => s = z
  | D :: ds, s => ∃ x p, D x ∧ Reach op z ds p ∧ op x p = s

def Join (op : V → V → V) (A B : V → Prop) (r : V) : Prop :=
  ∃ a b, A a ∧ B b ∧ op a b = r

theorem reach_split (op : V → V → V) (z : V) (h : XorLaws op z)
    (as bs : List (V → Prop)) (r : V) :
    Reach op z (as ++ bs) r ↔ Join op (Reach op z as) (Reach op z bs) r := by
  induction as generalizing r with
  | nil =>
    change Reach op z bs r ↔ ∃ a b, a = z ∧ Reach op z bs b ∧ op a b = r
    constructor
    · intro hr
      exact ⟨z, r, rfl, hr, (h.comm z r).trans (h.zero r)⟩
    · rintro ⟨a, b, ha, hb, hr⟩
      subst a
      rw [h.comm z b, h.zero] at hr
      rwa [← hr]
  | cons D ds ih =>
    change (∃ x p, D x ∧ Reach op z (ds ++ bs) p ∧ op x p = r) ↔
      ∃ a b, (∃ x p, D x ∧ Reach op z ds p ∧ op x p = a) ∧ Reach op z bs b ∧ op a b = r
    constructor
    · rintro ⟨x, p, hx, hp, hr⟩
      obtain ⟨a, b, ha, hb, hab⟩ := (ih p).mp hp
      exact ⟨op x a, b, ⟨x, a, hx, ha, rfl⟩, hb, by rw [h.assoc, hab, hr]⟩
    · rintro ⟨a, b, ⟨x, p, hx, hp, hxp⟩, hb, hr⟩
      exact ⟨x, op p b, hx, (ih _).mpr ⟨p, b, hp, hb, rfl⟩, by rw [← h.assoc, hxp, hr]⟩

-- Sound and complete pruning: any superset of actual suffix sums may be used.
theorem cut_prune_exact (op : V → V → V) (A B S : V → Prop) (r : V)
    (superset : ∀ b, B b → S b) :
    Join op A B r ↔ Join op (fun a => A a ∧ ∃ b, S b ∧ op a b = r) B r := by
  constructor
  · rintro ⟨a, b, ha, hb, hr⟩
    exact ⟨a, b, ⟨ha, b, superset b hb, hr⟩, hb, hr⟩
  · rintro ⟨a, b, ha, hb, hr⟩
    exact ⟨a, b, ha.1, hb, hr⟩

-- An exact future assignment cannot complete two unequal prefix sums.
-- Consequently a width bound is not a guarantee of small width.
theorem distinct_prefixes (op : V → V → V) (z : V) (h : XorLaws op z)
    (a b suffix r : V) (ha : op a suffix = r) (hb : op b suffix = r) : a = b := by
  have he : op suffix a = op suffix b := by rw [h.comm suffix a, h.comm suffix b, ha, hb]
  have hh := congrArg (op suffix) he
  simpa only [translate_twice op z h] using hh

-- Dense interactions force a crossing variable on at least one side.
-- Formalized separately from the identification of crossing count with rank.
theorem dense_crossing {Var Clause : Type u} (sideV : Var → Bool) (sideC : Clause → Bool)
    (incident : Var → Clause → Prop)
    (dense : ∀ a b, sideV a ≠ sideV b → ∃ c, incident a c ∧ incident b c) :
    (∀ v, sideV v = true → ∃ c, incident v c ∧ sideV v ≠ sideC c) ∨
    (∀ v, sideV v = false → ∃ c, incident v c ∧ sideV v ≠ sideC c) := by
  classical
  by_cases bad : ∃ a, sideV a = true ∧ ¬ ∃ c, incident a c ∧ sideV a ≠ sideC c
  · right
    obtain ⟨a, ha, hnone⟩ := bad
    intro b hb
    obtain ⟨c, hac, hbc⟩ := dense a b (by rw [ha, hb]; decide)
    have hc : sideV a = sideC c := by
      by_cases he : sideV a = sideC c
      · exact he
      · exact False.elim (hnone ⟨c, hac, he⟩)
    exact ⟨c, hbc, by rw [hb, ← hc, ha]; decide⟩
  · left
    intro v hv
    by_cases good : ∃ c, incident v c ∧ sideV v ≠ sideC c
    · exact good
    · exact False.elim (bad ⟨v, hv, good⟩)

#print axioms cut_coset
#print axioms cut_enumeration
#print axioms reach_split
#print axioms cut_prune_exact
#print axioms distinct_prefixes
#print axioms dense_crossing
end CutConductor
