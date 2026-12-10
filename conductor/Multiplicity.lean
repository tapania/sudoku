import Lean

namespace Multiplicity
universe u
variable {M : Type u}

-- A factor in a graded, truncated algebra. Terms carry a lower degree bound.
structure Factor (M : Type u) where
  terms : List M
  ord : Nat

def orders (fs : List (Factor M)) : Nat := (fs.map Factor.ord).sum

def Lower (degree : M → Nat) (fs : List (Factor M)) : Prop :=
  ∀ f, f ∈ fs → ∀ t, t ∈ f.terms → f.ord ≤ degree t

def Product (mul : M → M → Option M) (one : M) : List (Factor M) → M → Prop
  | [], t => t = one
  | f :: fs, t => ∃ a b, a ∈ f.terms ∧ Product mul one fs b ∧ mul a b = some t

def leading (degree : M → Nat) (f : Factor M) : Factor M :=
  ⟨f.terms.filter (fun t => decide (degree t = f.ord)), f.ord⟩

-- A surviving monomial of a product has degree at least the sum of orders.
theorem product_lower (mul : M → M → Option M) (one : M) (degree : M → Nat)
    (unit : degree one = 0)
    (graded : ∀ a b t, mul a b = some t → degree t = degree a + degree b)
    (fs : List (Factor M)) (t : M) (lo : Lower degree fs) (hp : Product mul one fs t) :
    orders fs ≤ degree t := by
  induction fs generalizing t with
  | nil =>
    change t = one at hp
    subst t
    simp [orders, unit]
  | cons f fs ih =>
    obtain ⟨a, b, ha, hb, hab⟩ := hp
    have hl := lo f (by simp) a ha
    have ht := ih b (fun g hg x hx => lo g (by simp [hg]) x hx) hb
    have hd := graded a b t hab
    simp only [orders, List.map_cons, List.sum_cons] at ht ⊢
    omega

-- If the sum of local orders exceeds the ambient degree budget, no term
-- survives. This is the nilpotence obstruction, before coefficient cancellation.
theorem order_excess (mul : M → M → Option M) (one : M) (degree : M → Nat)
    (unit : degree one = 0)
    (graded : ∀ a b t, mul a b = some t → degree t = degree a + degree b)
    (n : Nat) (bound : ∀ t, degree t ≤ n) (fs : List (Factor M))
    (lo : Lower degree fs) (excess : n < orders fs) (t : M) :
    ¬ Product mul one fs t := by
  intro hp
  have hl := product_lower mul one degree unit graded fs t lo hp
  have hd := bound t
  omega

-- At the critical order, every contributing monomial must come from the
-- leading homogeneous component of every factor.
theorem leading_exact (mul : M → M → Option M) (one : M) (degree : M → Nat)
    (unit : degree one = 0)
    (graded : ∀ a b t, mul a b = some t → degree t = degree a + degree b)
    (fs : List (Factor M)) (t : M) (lo : Lower degree fs)
    (critical : degree t = orders fs) (hp : Product mul one fs t) :
    Product mul one (fs.map (leading degree)) t := by
  induction fs generalizing t with
  | nil => exact hp
  | cons f fs ih =>
    obtain ⟨a, b, ha, hb, hab⟩ := hp
    have hl := lo f (by simp) a ha
    have tailLo : Lower degree fs := fun g hg x hx => lo g (by simp [hg]) x hx
    have ht := product_lower mul one degree unit graded fs b tailLo hb
    have hd := graded a b t hab
    have hc : degree t = f.ord + orders fs := by simpa [orders] using critical
    have ea : degree a = f.ord := by omega
    have eb : degree b = orders fs := by omega
    refine ⟨a, b, ?_, ih b tailLo eb hb, hab⟩
    simp [leading, ha, ea]

-- Single-coordinate group algebra identity. A dual number a+bY has Y^2=0;
-- coefficients are in F₂. The tensor product extends this to all coordinates.
def dm (a b : Bool × Bool) : Bool × Bool :=
  (a.1 && b.1, Bool.xor (a.1 && b.2) (a.2 && b.1))
def basis (a : Bool) : Bool × Bool := (true, a)
theorem basis_xor (a b : Bool) : dm (basis a) (basis b) = basis (Bool.xor a b) := by
  cases a <;> cases b <;> decide

#print axioms product_lower
#print axioms order_excess
#print axioms leading_exact
#print axioms basis_xor
end Multiplicity
