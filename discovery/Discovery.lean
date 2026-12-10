import Lean

namespace Discovery

-- Counts per cell and target occupancy (0 or 1) agree modulo 2.
def ParityCounts : List Nat → List Nat → Prop
  | [], [] => True
  | c :: cs, t :: ts => t ≤ 1 ∧ c % 2 = t ∧ ParityCounts cs ts
  | _, _ => False

theorem parity_lower (cs ts : List Nat) (h : ParityCounts cs ts) :
    ts.sum ≤ cs.sum := by
  induction cs generalizing ts with
  | nil =>
    cases ts with
    | nil => simp
    | cons t ts => exact False.elim h
  | cons c cs ih =>
    cases ts with
    | nil => exact False.elim h
    | cons t ts =>
      change t ≤ 1 ∧ c % 2 = t ∧ ParityCounts cs ts at h
      have ht := Nat.mod_le c 2
      have hr := ih ts h.2.2
      simp only [List.sum_cons]
      omega

-- Exact cover is parity conservation plus total weight equality.
theorem parity_exact (cs ts : List Nat) (h : ParityCounts cs ts)
    (hs : cs.sum = ts.sum) : cs = ts := by
  induction cs generalizing ts with
  | nil =>
    cases ts with
    | nil => rfl
    | cons t ts => exact False.elim h
  | cons c cs ih =>
    cases ts with
    | nil => exact False.elim h
    | cons t ts =>
      change t ≤ 1 ∧ c % 2 = t ∧ ParityCounts cs ts at h
      have ht := Nat.mod_le c 2
      have hr := parity_lower cs ts h.2.2
      simp only [List.sum_cons] at hs
      have he : c = t := by omega
      have hsum : cs.sum = ts.sum := by omega
      rw [he, ih ts h.2.2 hsum]

universe u
variable {V : Type u}

-- A single permissible translation of a representative.
structure Move (op : V → V → V) where
  base : V
  delta : V
  domain : V → Prop
  valid : domain base
  stable : ∀ x, domain x → domain (op x delta)

def total (op : V → V → V) (z : V) : List V → V
  | [] => z
  | x :: xs => op x (total op z xs)

theorem moved_valid (op : V → V → V) (m : Move op) :
    m.domain (op m.base m.delta) := m.stable _ m.valid

-- Lifting theorem: after choosing quotient representatives, a decomposition
-- of their target discrepancy into allowed translations repairs the sum.
theorem lift_sum (op : V → V → V) (z : V)
    (assoc : ∀ a b c, op (op a b) c = op a (op b c))
    (comm : ∀ a b, op a b = op b a)
    (ident : op z z = z)
    (ms : List (Move op)) :
    total op z (ms.map (fun m => op m.base m.delta)) =
      op (total op z (ms.map Move.base)) (total op z (ms.map Move.delta)) := by
  induction ms with
  | nil => exact ident.symm
  | cons m ms ih =>
    simp only [List.map_cons, total, ih]
    let A := total op z (ms.map Move.base)
    let B := total op z (ms.map Move.delta)
    change op (op m.base m.delta) (op A B) = op (op m.base A) (op m.delta B)
    calc
      op (op m.base m.delta) (op A B) = op m.base (op m.delta (op A B)) := assoc _ _ _
      _ = op m.base (op (op m.delta A) B) := congrArg (op m.base) (assoc _ _ _).symm
      _ = op m.base (op (op A m.delta) B) := by rw [comm m.delta A]
      _ = op m.base (op A (op m.delta B)) := congrArg (op m.base) (assoc _ _ _)
      _ = op (op m.base A) (op m.delta B) := (assoc _ _ _).symm

theorem lift_target (op : V → V → V) (z : V)
    (assoc : ∀ a b c, op (op a b) c = op a (op b c))
    (comm : ∀ a b, op a b = op b a) (ident : op z z = z)
    (ms : List (Move op)) (target : V)
    (h : op (total op z (ms.map Move.base)) (total op z (ms.map Move.delta)) = target) :
    total op z (ms.map (fun m => op m.base m.delta)) = target :=
  (lift_sum op z assoc comm ident ms).trans h

-- Pointwise domain membership, with matching list lengths.
def Selects : List (V → Prop) → List V → Prop
  | [], [] => True
  | D :: ds, x :: xs => D x ∧ Selects ds xs
  | _, _ => False

def StableDomains (op : V → V → V) : List (V → Prop) → List (V → Prop) → Prop
  | [], [] => True
  | D :: ds, H :: hs => (∀ x h, D x → H h → D (op x h)) ∧ StableDomains op ds hs
  | _, _ => False

def Feasible (op : V → V → V) (z : V) (ds : List (V → Prop)) (r : V) : Prop :=
  ∃ xs, Selects ds xs ∧ total op z xs = r

theorem shift_selects (op : V → V → V) (ds hs : List (V → Prop))
    (xs ys : List V) (hstable : StableDomains op ds hs)
    (hx : Selects ds xs) (hy : Selects hs ys) :
    Selects ds (List.zipWith op xs ys) := by
  induction ds generalizing hs xs ys with
  | nil =>
    cases xs with
    | nil => trivial
    | cons x xs => exact False.elim hx
  | cons D ds ih =>
    cases hs with
    | nil => exact False.elim hstable
    | cons H hs =>
      cases xs with
      | nil => exact False.elim hx
      | cons x xs =>
        cases ys with
        | nil => exact False.elim hy
        | cons y ys =>
          exact ⟨hstable.1 x y hx.1 hy.1, ih hs xs ys hstable.2 hx.2 hy.2⟩

theorem zip_total (op : V → V → V) (z : V)
    (assoc : ∀ a b c, op (op a b) c = op a (op b c))
    (comm : ∀ a b, op a b = op b a) (ident : op z z = z)
    (xs ys : List V) (h : xs.length = ys.length) :
    total op z (List.zipWith op xs ys) = op (total op z xs) (total op z ys) := by
  induction xs generalizing ys with
  | nil =>
    cases ys with
    | nil => exact ident.symm
    | cons y ys => simp at h
  | cons x xs ih =>
    cases ys with
    | nil => simp at h
    | cons y ys =>
      have hl : xs.length = ys.length := by simpa using h
      simp only [List.zipWith, total, ih ys hl]
      calc
        op (op x y) (op (total op z xs) (total op z ys)) =
            op x (op y (op (total op z xs) (total op z ys))) := assoc _ _ _
        _ = op x (op (op y (total op z xs)) (total op z ys)) := congrArg (op x) (assoc _ _ _).symm
        _ = op x (op (op (total op z xs) y) (total op z ys)) := by rw [comm y (total op z xs)]
        _ = op x (op (total op z xs) (op y (total op z ys))) := congrArg (op x) (assoc _ _ _)
        _ = op (op x (total op z xs)) (op y (total op z ys)) := (assoc _ _ _).symm

theorem selects_length (ds : List (V → Prop)) (xs : List V) (h : Selects ds xs) :
    ds.length = xs.length := by
  induction ds generalizing xs with
  | nil =>
    cases xs with
    | nil => rfl
    | cons x xs => exact False.elim h
  | cons D ds ih =>
    cases xs with
    | nil => exact False.elim h
    | cons x xs => simpa using ih xs h.2

theorem stable_length (op : V → V → V) (ds hs : List (V → Prop))
    (h : StableDomains op ds hs) : ds.length = hs.length := by
  induction ds generalizing hs with
  | nil =>
    cases hs with
    | nil => rfl
    | cons H hs => exact False.elim h
  | cons D ds ih =>
    cases hs with
    | nil => exact False.elim h
    | cons H hs => simpa using ih hs h.2

-- Exact quotient feasibility. The kernel-decomposition hypothesis is
-- instantiated by H = sum of the translation subgroups H_i.
-- The map can be any additive homomorphism, not just an F2 projection.
theorem quotient_exact {W : Type u} (op : V → V → V) (z : V)
    (qop : W → W → W) (qz : W) (pi : V → W)
    (assoc : ∀ a b c, op (op a b) c = op a (op b c))
    (comm : ∀ a b, op a b = op b a) (ident : op z z = z)
    (hom : ∀ a b, pi (op a b) = qop (pi a) (pi b))
    (homz : pi z = qz) (ds hs : List (V → Prop))
    (stable : StableDomains op ds hs)
    (kernel : ∀ a b, pi a = pi b → ∃ ys, Selects hs ys ∧ op a (total op z ys) = b)
    (r : V) :
    Feasible op z ds r ↔
    Feasible qop qz (ds.map (fun D q => ∃ x, D x ∧ pi x = q)) (pi r) := by
  have mapTotal : ∀ xs : List V, pi (total op z xs) = total qop qz (xs.map pi) := by
    intro xs
    induction xs with
    | nil => exact homz
    | cons x xs ih => simp only [total, List.map_cons, hom, ih]
  have forward : ∀ (ds : List (V → Prop)) (xs : List V), Selects ds xs →
      Selects (ds.map (fun D q => ∃ x, D x ∧ pi x = q)) (xs.map pi) := by
    intro ds xs h
    induction ds generalizing xs with
    | nil =>
      cases xs with
      | nil => trivial
      | cons x xs => exact False.elim h
    | cons D ds ih =>
      cases xs with
      | nil => exact False.elim h
      | cons x xs => exact ⟨⟨x, h.1, rfl⟩, ih xs h.2⟩
  have backward : ∀ (ds : List (V → Prop)) (qs : List W),
      Selects (ds.map (fun D q => ∃ x, D x ∧ pi x = q)) qs →
      ∃ xs : List V, Selects ds xs ∧ xs.map pi = qs := by
    intro ds qs h
    induction ds generalizing qs with
    | nil =>
      cases qs with
      | nil => exact ⟨[], trivial, rfl⟩
      | cons q qs => exact False.elim h
    | cons D ds ih =>
      cases qs with
      | nil => exact False.elim h
      | cons q qs =>
        obtain ⟨x, hx, hp⟩ := h.1
        obtain ⟨xs, hxs, hqs⟩ := ih qs h.2
        exact ⟨x :: xs, ⟨hx, hxs⟩, by simp only [List.map_cons, hp, hqs]⟩
  constructor
  · intro h
    obtain ⟨xs, hx, he⟩ := h
    exact ⟨xs.map pi, forward ds xs hx, by rw [← mapTotal, he]⟩
  · intro h
    obtain ⟨qs, hq, he⟩ := h
    obtain ⟨xs, hx, hxs⟩ := backward ds qs hq
    have hp : pi (total op z xs) = pi r := by rw [mapTotal, hxs, he]
    obtain ⟨ys, hy, hr⟩ := kernel _ _ hp
    have hl : xs.length = ys.length :=
      (selects_length ds xs hx).symm.trans ((stable_length op ds hs stable).trans (selects_length hs ys hy))
    exact ⟨List.zipWith op xs ys, shift_selects op ds hs xs ys stable hx hy,
      (zip_total op z assoc comm ident xs ys hl).trans hr⟩

-- A Boolean occurrence is encoded by a one-hot pair. The clause's side
-- uses the complement. Covering both slots exactly once means equal values.
def varSlot (b : Bool) : Nat × Nat := if b then (1,0) else (0,1)
def clauseSlot (b : Bool) : Nat × Nat := if b then (0,1) else (1,0)
theorem occurrence_exact (a b : Bool) :
    ((varSlot a).1 + (clauseSlot b).1 = 1 ∧
     (varSlot a).2 + (clauseSlot b).2 = 1) ↔ a = b := by
  cases a <;> cases b <;> decide

-- A 3-clause domain consists of the seven satisfying Boolean triples.
-- An odd-cardinality nonempty finite F2-domain cannot have a nonzero
-- translation symmetry: every orbit of such a translation has two elements.
-- The general cardinality argument is documented separately.

#print axioms parity_exact
#print axioms lift_target
#print axioms quotient_exact
#print axioms occurrence_exact
end Discovery
