import Lean

namespace Gaussian
universe u v
variable {R : Type u}

-- Noncommutative block algebra, characteristic two. The hypotheses are
-- ordinary algebra laws, not axioms added to the kernel. Matrix blocks
-- can be rectangular in the mathematical identity; this abstract block
-- record checks the algebraic multiplication steps with compatible types.
structure Laws (add mul : R → R → R) (z o : R) : Prop where
  addZero : ∀ a, add a z = a
  zeroAdd : ∀ a, add z a = a
  addSelf : ∀ a, add a a = z
  mulZero : ∀ a, mul a z = z
  zeroMul : ∀ a, mul z a = z
  mulOne : ∀ a, mul a o = a
  oneMul : ∀ a, mul o a = a
  assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)

structure Block (R : Type u) where
  a : R
  b : R
  c : R
  d : R

def bmul (add mul : R → R → R) (x y : Block R) : Block R :=
  ⟨add (mul x.a y.a) (mul x.b y.c),
   add (mul x.a y.b) (mul x.b y.d),
   add (mul x.c y.a) (mul x.d y.c),
   add (mul x.c y.b) (mul x.d y.d)⟩

variable (add mul : R → R → R) (z o : R) (L : Laws add mul z o)

include L in
theorem left_eliminate (a b c d inv : R) (li : mul inv a = o) :
    bmul add mul ⟨o,z,mul c inv,o⟩ ⟨a,b,c,d⟩ =
      ⟨a,b,z,add (mul (mul c inv) b) d⟩ := by
  have h : mul (mul c inv) a = c := by rw [L.assoc,li,L.mulOne]
  simp [bmul,L.oneMul,L.zeroMul,L.addZero,L.addSelf,h]

include L in
theorem right_eliminate (a b d inv : R) (ri : mul a inv = o) :
    bmul add mul ⟨a,b,z,d⟩ ⟨o,mul inv b,z,o⟩ = ⟨a,z,z,d⟩ := by
  have h : mul a (mul inv b) = b := by rw [← L.assoc,ri,L.oneMul]
  simp [bmul,L.mulOne,L.mulZero,L.zeroMul,L.addZero,L.zeroAdd,L.addSelf,h]

include L in
theorem schur_factorization (a b c d inv : R)
    (li : mul inv a = o) (ri : mul a inv = o) :
    bmul add mul (bmul add mul ⟨o,z,mul c inv,o⟩ ⟨a,b,c,d⟩)
      ⟨o,mul inv b,z,o⟩ = ⟨a,z,z,add (mul (mul c inv) b) d⟩ := by
  rw [left_eliminate add mul z o L a b c d inv li]
  exact right_eliminate add mul z o L a b _ inv ri

-- The determinant conclusion follows from standard determinant laws.
-- This is an abstract interface theorem: determinant multiplicativity and
-- unit triangular determinants are explicit premises, not a fully built
-- finite matrix determinant library or a proof of the C/Python code.
include L in
theorem schur_det {K : Type v} (det : Block R → K) (kmul : K → K → K) (one : K)
    (detMul : ∀ x y, det (bmul add mul x y) = kmul (det x) (det y))
    (dLeft : ∀ x, det ⟨o,z,x,o⟩ = one)
    (dRight : ∀ x, det ⟨o,x,z,o⟩ = one)
    (kLeft : ∀ x, kmul one x = x) (kRight : ∀ x, kmul x one = x)
    (a b c d inv : R) (li : mul inv a = o) (ri : mul a inv = o) :
    det ⟨a,b,c,d⟩ = det ⟨a,z,z,add (mul (mul c inv) b) d⟩ := by
  have h := congrArg det (schur_factorization add mul z o L a b c d inv li ri)
  rw [detMul, detMul, dLeft, dRight, kLeft, kRight] at h
  exact h

-- If the principal clean block has delta null directions, a nonzero
-- residual determinant needs at least delta defect coordinates. The
-- arithmetic size bound is independent of the original ambient dimension.
-- The linear-algebra injection/rank argument supplying the premise is
-- stated separately in the research note.
theorem defect_dimension (t delta : Nat) (h : delta ≤ t) : t+delta ≤ 2*t := by omega

theorem remove_rank_obstruction (t delta removed : Nat)
    (h : t-removed < delta) : ¬ delta ≤ t-removed := by omega

-- In characteristic two square-zero generators with arbitrary coefficients
-- combine additively: (1+aY)(1+bY)=1+(a+b)Y. We use explicit local expansion
-- laws; the nilpotent term vanishes. This is the weighted log generator law.
theorem weighted_generator (plus times : R → R → R) (zero one : R)
    (assoc : ∀ a b c, times (times a b) c = times a (times b c))
    (comm : ∀ a b, times a b = times b a)
    (mulZero : ∀ a, times a zero = zero)
    (addZero : ∀ a, plus a zero = a)
    (expand : ∀ a b, times (plus one a) (plus one b) = plus (plus one (plus a b)) (times a b))
    (lin : ∀ a b y, plus (times a y) (times b y) = times (plus a b) y)
    (a b y : R) (hy : times y y = zero) :
    times (plus one (times a y)) (plus one (times b y)) = plus one (times (plus a b) y) := by
  have h : times (times a y) (times b y) = zero := by
    calc
      times (times a y) (times b y) = times a (times y (times b y)) := assoc _ _ _
      _ = times a (times (times y b) y) := congrArg (times a) (assoc y b y).symm
      _ = times a (times (times b y) y) := congrArg (fun z => times a (times z y)) (comm y b)
      _ = times a (times b (times y y)) := congrArg (times a) (assoc b y y)
      _ = zero := by rw [hy,mulZero,mulZero]
  rw [expand,h,addZero,lin]

#print axioms left_eliminate
#print axioms right_eliminate
#print axioms schur_factorization
#print axioms schur_det
#print axioms defect_dimension
#print axioms weighted_generator
end Gaussian
