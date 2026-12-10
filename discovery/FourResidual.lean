import Lean

namespace FourResidual

universe u v
variable {Cell : Type u} {House : Type v}

inductive Digit4 where
  | a | b | c | d
  deriving DecidableEq

def weight (b : Bool) : Nat := if b then 1 else 0

def complement (a b c : Cell → Bool) : Cell → Bool :=
  fun p => !(a p || b p || c p)

def Disjoint (a b : Cell → Bool) : Prop :=
  ∀ p, ¬ (a p = true ∧ b p = true)

def count4 (cells : Fin 4 → Cell) (a : Cell → Bool) : Nat :=
  weight (a (cells 0)) + weight (a (cells 1)) +
  weight (a (cells 2)) + weight (a (cells 3))

def OnePerHouse (houses : House → Fin 4 → Cell) (a : Cell → Bool) : Prop :=
  ∀ h, count4 (houses h) a = 1

def Respects (clue : Cell → Option Digit4) (digit : Digit4) (a : Cell → Bool) : Prop :=
  ∀ p k, clue p = some k → a p = decide (k = digit)

theorem local_partition (a b c : Bool)
    (hab : ¬ (a = true ∧ b = true))
    (hac : ¬ (a = true ∧ c = true))
    (hbc : ¬ (b = true ∧ c = true)) :
    weight a + weight b + weight c + weight (!(a || b || c)) = 1 := by
  cases a <;> cases b <;> cases c <;> simp_all [weight]

theorem complement_house (houses : House → Fin 4 → Cell)
    (a b c : Cell → Bool)
    (ha : OnePerHouse houses a) (hb : OnePerHouse houses b)
    (hc : OnePerHouse houses c)
    (hab : Disjoint a b) (hac : Disjoint a c) (hbc : Disjoint b c) :
    OnePerHouse houses (complement a b c) := by
  intro h
  have e0 := local_partition _ _ _ (hab (houses h 0)) (hac (houses h 0)) (hbc (houses h 0))
  have e1 := local_partition _ _ _ (hab (houses h 1)) (hac (houses h 1)) (hbc (houses h 1))
  have e2 := local_partition _ _ _ (hab (houses h 2)) (hac (houses h 2)) (hbc (houses h 2))
  have e3 := local_partition _ _ _ (hab (houses h 3)) (hac (houses h 3)) (hbc (houses h 3))
  have ea := ha h
  have eb := hb h
  have ec := hc h
  simp only [count4, complement] at ea eb ec ⊢
  omega

theorem complement_clues (clue : Cell → Option Digit4)
    (a b c : Cell → Bool)
    (ha : Respects clue .a a) (hb : Respects clue .b b)
    (hc : Respects clue .c c) :
    Respects clue .d (complement a b c) := by
  intro p k hk
  unfold complement
  rw [ha p k hk, hb p k hk, hc p k hk]
  cases k <;> decide

structure Solution (houses : House → Fin 4 → Cell) (clue : Cell → Option Digit4)
    (a b c d : Cell → Bool) : Prop where
  oneA : OnePerHouse houses a
  oneB : OnePerHouse houses b
  oneC : OnePerHouse houses c
  oneD : OnePerHouse houses d
  givenA : Respects clue .a a
  givenB : Respects clue .b b
  givenC : Respects clue .c c
  givenD : Respects clue .d d
  cover : ∀ p, weight (a p) + weight (b p) + weight (c p) + weight (d p) = 1

-- The fundamental completion theorem is independent of board size.
theorem three_complete (houses : House → Fin 4 → Cell) (clue : Cell → Option Digit4)
    (a b c : Cell → Bool)
    (ha : OnePerHouse houses a) (hb : OnePerHouse houses b) (hc : OnePerHouse houses c)
    (ga : Respects clue .a a) (gb : Respects clue .b b) (gc : Respects clue .c c)
    (hab : Disjoint a b) (hac : Disjoint a c) (hbc : Disjoint b c) :
    Solution houses clue a b c (complement a b c) := by
  exact ⟨ha, hb, hc, complement_house houses a b c ha hb hc hab hac hbc,
    ga, gb, gc, complement_clues clue a b c ga gb gc,
    fun p => local_partition _ _ _ (hab p) (hac p) (hbc p)⟩

-- For an initially valid pair, triangle support in just one remaining
-- exact digit domain is equivalent to global extendibility.
theorem pair_projection_exact (houses : House → Fin 4 → Cell) (clue : Cell → Option Digit4)
    (a b : Cell → Bool)
    (ha : OnePerHouse houses a) (hb : OnePerHouse houses b)
    (ga : Respects clue .a a) (gb : Respects clue .b b)
    (hab : Disjoint a b) :
    (∃ c, OnePerHouse houses c ∧ Respects clue .c c ∧ Disjoint a c ∧ Disjoint b c) ↔
    (∃ c d, Solution houses clue a b c d) := by
  constructor
  · intro h
    obtain ⟨c, hc, gc, hac, hbc⟩ := h
    exact ⟨c, complement a b c, three_complete houses clue a b c ha hb hc ga gb gc hab hac hbc⟩
  · intro h
    obtain ⟨c, d, hs⟩ := h
    refine ⟨c, hs.oneC, hs.givenC, ?_, ?_⟩
    · intro p hbad
      have wa : weight (a p) = 1 := by simp [weight, hbad.1]
      have wc : weight (c p) = 1 := by simp [weight, hbad.2]
      have hh := hs.cover p
      omega
    · intro p hbad
      have wb : weight (b p) = 1 := by simp [weight, hbad.1]
      have wc : weight (c p) = 1 := by simp [weight, hbad.2]
      have hh := hs.cover p
      omega

-- On a uniquely solvable residual puzzle, any pair surviving this frozen
-- initial triangle test must equal the corresponding pair of the solution.
theorem unique_pair_forced (houses : House → Fin 4 → Cell) (clue : Cell → Option Digit4)
    (a0 b0 c0 d0 : Cell → Bool)
    (unique : ∀ a b c d, Solution houses clue a b c d →
      a = a0 ∧ b = b0 ∧ c = c0 ∧ d = d0)
    (a b : Cell → Bool)
    (ha : OnePerHouse houses a) (hb : OnePerHouse houses b)
    (ga : Respects clue .a a) (gb : Respects clue .b b)
    (hab : Disjoint a b)
    (support : ∃ c, OnePerHouse houses c ∧ Respects clue .c c ∧ Disjoint a c ∧ Disjoint b c) :
    a = a0 ∧ b = b0 := by
  obtain ⟨c, d, hs⟩ := (pair_projection_exact houses clue a b ha hb ga gb hab).mp support
  have e := unique a b c d hs
  exact ⟨e.1, e.2.1⟩

#print axioms three_complete
#print axioms pair_projection_exact
#print axioms unique_pair_forced
end FourResidual
