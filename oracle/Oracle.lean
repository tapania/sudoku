import Lean

namespace Oracle

def bx (a b : Bool) : Bool := if a then !b else b

theorem bx_comm (a b : Bool) : bx a b = bx b a := by
  cases a <;> cases b <;> decide

theorem bx_cancel (a b c : Bool) (h : bx a c = bx b c) : a = b := by
  cases a <;> cases b <;> cases c <;> simp_all [bx]

-- The first/second-degree lift determines the pair once oriented by a
-- separating coordinate. This is the algebraic core of the Sidon property.
theorem oriented_pair (a b c d : Nat → Bool) (i : Nat)
    (ha : a i = false) (hb : b i = true)
    (hc : c i = false) (hd : d i = true)
    (lin : ∀ j, bx (a j) (b j) = bx (c j) (d j))
    (quad : ∀ j, bx (a i && a j) (b i && b j) =
                 bx (c i && c j) (d i && d j)) :
    a = c ∧ b = d := by
  have he : b = d := by
    funext j
    have h := quad j
    simpa [ha,hb,hc,hd,bx] using h
  subst d
  exact ⟨funext (fun j => bx_cancel (a j) (c j) (b j) (lin j)),rfl⟩

-- A separating coordinate is enough; swapping endpoints leaves every
-- pair moment unchanged. No probability assumptions.
theorem pair_collision (a b c d : Nat → Bool) (i : Nat)
    (sep : a i ≠ b i)
    (lin : ∀ j, bx (a j) (b j) = bx (c j) (d j))
    (quad : ∀ j, bx (a i && a j) (b i && b j) =
                 bx (c i && c j) (d i && d j)) :
    (a = c ∧ b = d) ∨ (a = d ∧ b = c) := by
  have lr : ∀ j, bx (a j) (b j) = bx (d j) (c j) := by
    intro j
    rw [bx_comm (d j) (c j)]
    exact lin j
  have qr : ∀ j, bx (a i && a j) (b i && b j) =
      bx (d i && d j) (c i && c j) := by
    intro j
    rw [bx_comm (d i && d j) (c i && c j)]
    exact quad j
  have ll : ∀ j, bx (b j) (a j) = bx (c j) (d j) := by
    intro j
    rw [bx_comm (b j) (a j)]
    exact lin j
  have ql : ∀ j, bx (b i && b j) (a i && a j) =
      bx (c i && c j) (d i && d j) := by
    intro j
    rw [bx_comm (b i && b j) (a i && a j)]
    exact quad j
  have lb : ∀ j, bx (b j) (a j) = bx (d j) (c j) := by
    intro j
    rw [bx_comm (b j) (a j)]
    exact lr j
  have qb : ∀ j, bx (b i && b j) (a i && a j) =
      bx (d i && d j) (c i && c j) := by
    intro j
    rw [bx_comm (b i && b j) (a i && a j)]
    exact qr j
  have eq := lin i
  cases ha : a i <;> cases hb : b i <;> cases hc : c i <;> cases hd : d i <;>
    simp [ha,hb,hc,hd,bx] at sep eq
  all_goals first
    | exact Or.inl (oriented_pair a b c d i ha hb hc hd lin quad)
    | exact Or.inr (oriented_pair a b d c i ha hb hd hc lr qr)
    | exact Or.inr ⟨(oriented_pair b a c d i hb ha hc hd ll ql).2,
                      (oriented_pair b a c d i hb ha hc hd ll ql).1⟩
    | exact Or.inl ⟨(oriented_pair b a d c i hb ha hd hc lb qb).2,
                      (oriented_pair b a d c i hb ha hd hc lb qb).1⟩

def sgn (a : Bool) : Int := if a then -1 else 1

-- Rank-one quadratic phase has an exact four-character decomposition.
theorem rank_one_phase (a b : Bool) :
    2 * sgn (a && b) = 1 + sgn a + sgn b - sgn (bx a b) := by
  cases a <;> cases b <;> decide

-- A Walsh butterfly separates the two coefficient fibers exactly.
theorem walsh_even (a b : Int) : (a+b)+(a-b) = 2*a := by omega
theorem walsh_odd (a b : Int) : (a+b)-(a-b) = 2*b := by omega

-- Integer seed-count form of the singleton lower bound after a union bound.
theorem singleton_lower (hits single collisions : Nat)
    (h : hits ≤ single + collisions) : hits - collisions ≤ single := by omega

#print axioms oriented_pair
#print axioms pair_collision
#print axioms rank_one_phase
#print axioms walsh_even
#print axioms walsh_odd
#print axioms singleton_lower
end Oracle
