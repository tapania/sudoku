prelude
import Init.Core
import Init.Data.Int.Basic

namespace OracleGeometry
universe u v w
variable {A : Type u} {V : Type v}

def pick (b : Bool) (x y : A) : A := if b then y else x

def flip (b : Bool) : Bool := if b then false else true

def PairOK (R : A → A → Prop) (x y z w : A) : Prop := R x z ∧ R y w

def CrossOK (R : A → A → Prop) (x y z w : A) : Prop := R x w ∧ R y z

-- The exact local recombination criterion. The two original pairs are valid.
theorem edge_exchange (R : A → A → Prop) (x y z w : A)
    (h : PairOK R x y z w) (b c : Bool) :
    PairOK R (pick b x y) (pick (flip b) x y)
      (pick c z w) (pick (flip c) z w) ↔
    (b = c ∨ CrossOK R x y z w) :=
  match b,c with
  | false,false => ⟨fun _ => Or.inl rfl, fun _ => h⟩
  | true,true => ⟨fun _ => Or.inl rfl, fun _ => ⟨h.2,h.1⟩⟩
  | false,true => ⟨fun t => Or.inr t,
      fun t => Or.elim t (fun e => Bool.noConfusion e) (fun q => q)⟩
  | true,false => ⟨fun t => Or.inr ⟨t.2,t.1⟩,
      fun t => Or.elim t (fun e => Bool.noConfusion e) (fun q => ⟨q.2,q.1⟩)⟩

-- If cross exchange fails, the two vertices must have identical flip bits.
theorem rigid_equal (R : A → A → Prop) (x y z w : A)
    (h : PairOK R x y z w) (b c : Bool)
    (rigid : ¬ CrossOK R x y z w)
    (hnew : PairOK R (pick b x y) (pick (flip b) x y)
      (pick c z w) (pick (flip c) z w)) : b = c :=
  Or.elim ((edge_exchange R x y z w h b c).mp hnew) (fun e => e)
    (fun hc => False.elim (rigid hc))

-- Work with an arbitrary graph of binary constraints.
def Global (E : V → V → Prop) (R : V → V → A → A → Prop) (x : V → A) : Prop :=
  ∀ i j, E i j → R i j (x i) (x j)
def Mixed (b : V → Bool) (x y : V → A) : V → A := fun i => pick (b i) (x i) (y i)
def Opp (b : V → Bool) : V → Bool := fun i => flip (b i)
def Rigid (E : V → V → Prop) (R : V → V → A → A → Prop) (x y : V → A) (i j : V) : Prop :=
  E i j ∧ ¬ CrossOK (R i j) (x i) (y i) (x j) (y j)

-- An exchange that preserves both solutions is exactly an assignment of
-- equal flip bits or an admissible cross exchange.
theorem exchange_global (E : V → V → Prop) (R : V → V → A → A → Prop)
    (x y : V → A) (hx : Global E R x) (hy : Global E R y)
    (b : V → Bool) :
    (Global E R (Mixed b x y) ∧ Global E R (Mixed (Opp b) x y)) ↔
    (∀ i j, E i j → b i = b j ∨ CrossOK (R i j) (x i) (y i) (x j) (y j)) :=
  ⟨fun h i j he => (edge_exchange (R i j) (x i) (y i) (x j) (y j)
      ⟨hx i j he,hy i j he⟩ (b i) (b j)).mp ⟨h.1 i j he,h.2 i j he⟩,
    fun h => ⟨fun i j he => ((edge_exchange (R i j) (x i) (y i) (x j) (y j)
      ⟨hx i j he,hy i j he⟩ (b i) (b j)).mpr (h i j he)).1,
      fun i j he => ((edge_exchange (R i j) (x i) (y i) (x j) (y j)
      ⟨hx i j he,hy i j he⟩ (b i) (b j)).mpr (h i j he)).2⟩⟩

inductive Reach (G : V → V → Prop) : V → V → Prop where
  | refl (i : V) : Reach G i i
  | forward {i j : V} : G i j → Reach G i j
  | backward {i j : V} : G j i → Reach G i j
  | trans {i j k : V} : Reach G i j → Reach G j k → Reach G i k

-- Constancy along the symmetric transitive closure (disagreement components).
theorem component_const (G : V → V → Prop) (b : V → Bool)
    (edge : ∀ i j, G i j → b i = b j) {i j : V} (r : Reach G i j) : b i = b j :=
  Reach.rec (motive := fun i j _ => b i = b j)
    (fun _ => rfl) (fun h => edge _ _ h) (fun h => Eq.symm (edge _ _ h))
    (fun _ _ h k => Eq.trans h k) r

theorem global_components (E : V → V → Prop) (R : V → V → A → A → Prop)
    (x y : V → A) (hx : Global E R x) (hy : Global E R y)
    (b : V → Bool)
    (dec : ∀ i j, Decidable (CrossOK (R i j) (x i) (y i) (x j) (y j))) :
    (Global E R (Mixed b x y) ∧ Global E R (Mixed (Opp b) x y)) ↔
    (∀ i j, Reach (Rigid E R x y) i j → b i = b j) :=
  ⟨fun h _i _j r => component_const (Rigid E R x y) b
      (fun a c edge => rigid_equal (R a c) (x a) (y a) (x c) (y c)
        ⟨hx a c edge.1,hy a c edge.1⟩ (b a) (b c) edge.2
        ⟨h.1 a c edge.1,h.2 a c edge.1⟩) r,
    fun h => (exchange_global E R x y hx hy b).mpr (fun i j e =>
      match dec i j with
      | isTrue hc => Or.inr hc
      | isFalse hc => Or.inl (h i j (Reach.forward ⟨e,hc⟩)))⟩

-- An observed differing label fixes its flip bit. The proof does not need
-- decidable equality on labels, only the stated inequality.
theorem observed_pins (x y : A) (b : Bool) (different : x ≠ y)
    (same : pick b x y = x) : b = false :=
  match b with
  | false => rfl
  | true => False.elim (different (Eq.symm same))

-- All true solutions are contained in a piecewise tree envelope, even when
-- each root label selects a different relaxed constraint system.
theorem envelope_sound {X : Type w} (valid : X → Prop) (root : X → A)
    (relax : A → X → Prop) (sound : ∀ a x, valid x → root x = a → relax a x)
    (x : X) (h : valid x) : Exists (fun a => root x = a ∧ relax a x) :=
  ⟨root x,rfl,sound (root x) x h rfl⟩

theorem envelope_disjoint {X : Type w} (root : X → A)
    (x : X) (a b : A) (h : root x = a) (k : root x = b) : a = b :=
  Eq.trans (Eq.symm h) k

-- Count the positive and negative contributions of a binary character
-- on independent free exchange components. A negative coefficient pairs
-- each assignment with one of opposite sign.
def signCounts : List Bool → Nat × Nat
  | List.nil => (1,0)
  | List.cons b bs =>
    let p := signCounts bs
    if b then (p.1+p.2,p.1+p.2) else (p.1+p.1,p.2+p.2)

inductive HasOdd : List Bool → Prop where
  | head (bs : List Bool) : HasOdd (List.cons true bs)
  | tail (b : Bool) (bs : List Bool) : HasOdd bs → HasOdd (List.cons b bs)

theorem sign_cancel (bs : List Bool) (h : HasOdd bs) :
    (signCounts bs).1 = (signCounts bs).2 :=
  HasOdd.rec (motive := fun bs _ => (signCounts bs).1 = (signCounts bs).2)
    (fun _ => rfl)
    (fun b _bs _ ih => match b with
      | true => rfl
      | false => congrArg (fun x : Nat => x+x) ih) h

-- All-false coefficients yield a power of two, with no negative terms.
def doublePow : Nat → Nat
  | 0 => 1
  | n+1 => doublePow n + doublePow n

def zeros : Nat → List Bool
  | 0 => List.nil
  | n+1 => List.cons false (zeros n)

theorem sign_positive (n : Nat) : signCounts (zeros n) = (doublePow n,0) :=
  Nat.rec (motive := fun n => signCounts (zeros n) = (doublePow n,0))
    rfl (fun _n ih => congrArg (fun p : Nat × Nat => (p.1+p.1,p.2+p.2)) ih) n

-- A nonzero finite natural-weight sum cannot come from an empty list.
def sum (xs : List A) (w : A → Nat) : Nat :=
  match xs with
  | List.nil => 0
  | List.cons a as => w a + sum as w

theorem nonzero_support (xs : List A) (w : A → Nat)
    (h : sum xs w ≠ 0) : Exists (fun a => Exists (fun rest : List A => xs = List.cons a rest)) :=
  match xs with
  | List.nil => False.elim (h rfl)
  | List.cons a rest => ⟨a,rest,rfl⟩

-- Local quaternary Gaussian elimination, exact arithmetic on integer pairs.
def zadd (a b : Int × Int) : Int × Int := (Int.add a.1 b.1, Int.add a.2 b.2)
def zneg (a : Int × Int) : Int × Int := (Int.neg a.1, Int.neg a.2)
def oddPhase (neg : Bool) : Int × Int := if neg then (0,-1) else (0,1)
def invRotate (neg : Bool) (z : Int × Int) : Int × Int :=
  if neg then (Int.neg z.2,z.1) else (z.2,Int.neg z.1)

theorem odd_integral (neg a : Bool) :
    zadd (1,0) (if a then zneg (oddPhase neg) else oddPhase neg) =
    (if a then invRotate neg (zadd (1,0) (oddPhase neg))
      else zadd (1,0) (oddPhase neg)) :=
  match neg,a with
  | false,false => rfl
  | false,true => rfl
  | true,false => rfl
  | true,true => rfl

#print axioms odd_integral
#print axioms edge_exchange
#print axioms rigid_equal
#print axioms exchange_global
#print axioms component_const
#print axioms global_components
#print axioms observed_pins
#print axioms envelope_sound
#print axioms envelope_disjoint
#print axioms sign_cancel
#print axioms sign_positive
#print axioms nonzero_support
end OracleGeometry
