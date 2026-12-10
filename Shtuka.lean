import Lean

namespace Shtuka

universe u v w
variable {D : Type u} {T : Type v} {Cell : Type w}

abbrev Rel (D : Type u) (T : Type v) := D → D → T → T → Prop

def Global (R : Rel D T) (x : D → T) : Prop :=
  ∀ i j, i ≠ j → R i j (x i) (x j)

def Conditional (R : Rel D T) (i j k : D) (a b c : T) : Prop :=
  R i k a c ∧ R j k b c

def Path (R : Rel D T) : Rel D T := fun i j a b =>
  R i j a b ∧ ∀ k, i ≠ k → j ≠ k → ∃ c, Conditional R i j k a b c

theorem path_sound (R : Rel D T) (x : D → T) (h : Global R x) :
    Global (Path R) x := by
  intro i j hij
  exact ⟨h i j hij, fun k hik hjk => ⟨x k, h i k hik, h j k hjk⟩⟩

theorem path_contracts (R : Rel D T) (i j : D) (a b : T)
    (h : Path R i j a b) : R i j a b := h.1

def Coverage (R : Rel D T) (occ : T → Cell → Prop) : Rel D T := fun i j a b =>
  Path R i j a b ∧ ∀ c, ¬ occ a c → ¬ occ b c →
    ∃ k, i ≠ k ∧ j ≠ k ∧ ∃ t, Conditional R i j k a b t ∧ occ t c

theorem coverage_sound (R : Rel D T) (occ : T → Cell → Prop)
    (x : D → T) (h : Global R x) (cover : ∀ c, ∃ k, occ (x k) c) :
    Global (Coverage R occ) x := by
  intro i j hij
  refine ⟨path_sound R x h i j hij, ?_⟩
  intro c ha hb
  obtain ⟨k, hk⟩ := cover c
  have hik : i ≠ k := by
    intro e
    exact ha (e.symm ▸ hk)
  have hjk : j ≠ k := by
    intro e
    exact hb (e.symm ▸ hk)
  exact ⟨k, hik, hjk, x k, ⟨h i k hik, h j k hjk⟩, hk⟩

-- A list of residual domains with a proposed constant modular value per domain.
abbrev Domains := List (List Nat × Nat)

def Picks : Domains → Nat → Prop
  | [], n => n = 0
  | (values, _) :: rest, n =>
      ∃ v, v ∈ values ∧ ∃ t, Picks rest t ∧ n = v + t

def Certificate (m : Nat) : Domains → Prop
  | [] => True
  | (values, residue) :: rest =>
      (∀ v, v ∈ values → v % m = residue % m) ∧ Certificate m rest

def predicted : Domains → Nat
  | [] => 0
  | (_, residue) :: rest => residue + predicted rest

-- The central certificate theorem works for every modulus, not just primes.
theorem residue_sound (m : Nat) (ds : Domains) (n : Nat)
    (hc : Certificate m ds) (hp : Picks ds n) :
    n % m = predicted ds % m := by
  induction ds generalizing n with
  | nil =>
    change n = 0 at hp
    subst n
    rfl
  | cons p rest ih =>
    obtain ⟨values, residue⟩ := p
    change (∀ v, v ∈ values → v % m = residue % m) ∧ Certificate m rest at hc
    change ∃ v, v ∈ values ∧ ∃ t, Picks rest t ∧ n = v + t at hp
    obtain ⟨v, hv, t, ht, hn⟩ := hp
    subst n
    change (v + t) % m = (residue + predicted rest) % m
    calc
      (v + t) % m = (v % m + t % m) % m := Nat.add_mod v t m
      _ = (residue % m + predicted rest % m) % m := by
        rw [hc.1 v hv, ih t hc.2 ht]
      _ = (residue + predicted rest) % m := (Nat.add_mod residue (predicted rest) m).symm

theorem residue_reject (m : Nat) (ds : Domains) (n : Nat)
    (hc : Certificate m ds) (hne : n % m ≠ predicted ds % m) :
    ¬ Picks ds n := fun hp => hne (residue_sound m ds n hc hp)

-- Checkable finite example: parity admits the target, mod 4 rejects it.
theorem mod4_example_cert : Certificate 4 [([0,4],0)] := by
  change (∀ v : Nat, v ∈ [0,4] → v % 4 = 0 % 4) ∧ True
  constructor
  · intro v hv
    simp at hv
    rcases hv with h | h <;> subst v <;> decide
  · trivial

example : ¬ Picks [([0,4],0)] 2 :=
  residue_reject 4 _ 2 mod4_example_cert (by decide)

-- A finite closure cannot eliminate a real global solution, however often applied.
def iterate (step : Rel D T → Rel D T) : Nat → Rel D T → Rel D T
  | 0, R => R
  | n+1, R => step (iterate step n R)

theorem iterate_sound (step : Rel D T → Rel D T)
    (preserves : ∀ R (x : D → T), Global R x → Global (step R) x)
    (R : Rel D T) (x : D → T) (h : Global R x) (n : Nat) :
    Global (iterate step n R) x := by
  induction n with
  | zero => exact h
  | succ n ih => exact preserves _ x ih

-- A genuine global witness gives a conditional support for each remaining digit.
theorem conditional_sound (R : Rel D T) (x : D → T) (h : Global R x)
    (i j k : D) (hik : i ≠ k) (hjk : j ≠ k) :
    Conditional R i j k (x i) (x j) (x k) := ⟨h i k hik, h j k hjk⟩

#print axioms path_sound
#print axioms coverage_sound
#print axioms residue_reject
#print axioms iterate_sound
end Shtuka
