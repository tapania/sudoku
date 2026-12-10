prelude
import Init.Core

namespace FiberLift

universe u v

def One {V : Type u} (sel : V → Prop) : Prop :=
  Exists (fun i => And (sel i) (∀ j, sel j → j = i))

def Bucket {V : Type u} {S : Type v} (sel : V → Prop) (sig : V → S) (s : S) : Prop :=
  Exists (fun i => And (sel i) (sig i = s))

theorem bucket_iff {V : Type u} {S : Type v} {sel : V → Prop} {sig : V → S}
    {i : V} (hi : sel i) (unique : ∀ j, sel j → j = i) (s : S) :
    Bucket sel sig s ↔ sig i = s :=
  Iff.intro (fun h => Exists.elim h (fun j hj => Eq.trans (congrArg sig (Eq.symm (unique j hj.1))) hj.2))
    (fun h => ⟨i, hi, h⟩)

theorem same_bucket {A : Type u} {B : Type v} {S : Type}
    {sa : A → Prop} {sb : B → Prop} {fa : A → S} {fb : B → S}
    {i : A} {j : B} (hi : sa i) (hj : sb j)
    (ua : ∀ k, sa k → k = i) (ub : ∀ k, sb k → k = j)
    (same : fa i = fb j) (s : S) : Bucket sa fa s ↔ Bucket sb fb s :=
  Iff.intro
    (fun h => (bucket_iff hj ub s).2 (Eq.trans (Eq.symm same) ((bucket_iff hi ua s).1 h)))
    (fun h => (bucket_iff hi ua s).2 (Eq.trans same ((bucket_iff hj ub s).1 h)))

theorem unsupported {A : Type u} {B : Type v} {S : Type}
    {sa : A → Prop} {fa : A → S} {fb : B → S}
    {i : A} {j : B}
    (same : sa i → fa i = fb j) (missing : ∀ k, fb k ≠ fa i) : ¬ sa i :=
  fun h => missing j (Eq.symm (same h))

theorem plane_product {a b c d : Bool} (h1 : a = c) (h2 : b = d) :
    Bool.and a b = Bool.and c d :=
  Eq.trans (congrArg (fun x => Bool.and x b) h1) (congrArg (Bool.and c) h2)

#print axioms bucket_iff
#print axioms same_bucket
#print axioms unsupported
#print axioms plane_product

end FiberLift
