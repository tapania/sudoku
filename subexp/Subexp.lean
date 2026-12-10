prelude
import Init.Core
import Init.Data.Nat.Basic
import Init.Data.List.Basic

namespace Subexp
universe u
abbrev Set (A : Type u) := A → Prop
def union {A : Type u} (S T : Set A) : Set A := fun a => Or (S a) (T a)
def disjoint {A : Type u} (S T : Set A) : Prop := ∀ a, S a → T a → False

def covered {A : Type u} (r : Nat → A → Prop) (S : Set Nat) : Set A :=
  fun x => Exists (fun a : Nat => S a ∧ r a x)

def Pack {A : Type u} (r : Nat → A → Prop) (S : Set Nat) (X : Set A) : Prop :=
  (∀ x, X x ↔ covered r S x) ∧
  (∀ a b x, S a → S b → r a x → r b x → a = b)

-- Exact cover of two disjoint requirement sets composes without collisions.
theorem pack_union {A : Type u} (r : Nat → A → Prop) (S T : Set Nat) (X Y : Set A)
    (hs : Pack r S X) (ht : Pack r T Y) (hd : disjoint X Y) :
    Pack r (union S T) (union X Y) :=
  ⟨fun x => Iff.intro
    (fun h => Or.elim h
      (fun hx => Exists.elim ((hs.1 x).mp hx) (fun a ha => ⟨a,Or.inl ha.1,ha.2⟩))
      (fun hy => Exists.elim ((ht.1 x).mp hy) (fun a ha => ⟨a,Or.inr ha.1,ha.2⟩)))
    (fun h => Exists.elim h (fun a ha => Or.elim ha.1
      (fun hsa => Or.inl ((hs.1 x).mpr ⟨a,hsa,ha.2⟩))
      (fun hta => Or.inr ((ht.1 x).mpr ⟨a,hta,ha.2⟩)))),
   fun a b x ha hb hax hbx => Or.elim ha
      (fun hsa => Or.elim hb
        (fun hsb => hs.2 a b x hsa hsb hax hbx)
        (fun htb => False.elim (hd x ((hs.1 x).mpr ⟨a,hsa,hax⟩) ((ht.1 x).mpr ⟨b,htb,hbx⟩))))
      (fun hta => Or.elim hb
        (fun hsb => False.elim (hd x ((hs.1 x).mpr ⟨b,hsb,hbx⟩) ((ht.1 x).mpr ⟨a,hta,hax⟩)))
        (fun htb => ht.2 a b x hta htb hax hbx))⟩

-- Lex order on distinct equal-cardinality row sets (first differing index).
def LexLt (S T : Set Nat) : Prop :=
  Exists (fun i : Nat => S i ∧ (Not (T i)) ∧ (∀ j, j < i → (S j ↔ T j)))

theorem lex_union (S T C : Set Nat) (h : LexLt S T) (d : disjoint S C) :
    LexLt (union S C) (union T C) :=
  Exists.elim h (fun i hi =>
    ⟨i,Or.inl hi.1,
      (fun h => Or.elim h hi.2.1 (fun hc => d i hi.1 hc)),
      (fun j hj => Iff.intro
        (fun h => Or.elim h (fun hs => Or.inl ((hi.2.2 j hj).mp hs)) Or.inr)
        (fun h => Or.elim h (fun ht => Or.inl ((hi.2.2 j hj).mpr ht)) Or.inr))⟩)

-- Adding a common disjoint complement cannot merge distinct witnesses.
theorem union_cancel (S T C : Set Nat) (ds : disjoint S C) (dt : disjoint T C)
    (h : union S C = union T C) : S = T :=
  funext (fun i => propext (Iff.intro
    (fun hs => Or.elim (Eq.mp (congrArg (fun Z : Set Nat => Z i) h) (Or.inl hs : union S C i))
      (fun ht => ht) (fun hc => False.elim (ds i hs hc)))
    (fun ht => Or.elim (Eq.mpr (congrArg (fun Z : Set Nat => Z i) h) (Or.inl ht : union T C i))
      (fun hs => hs) (fun hc => False.elim (dt i ht hc)))))

-- Packings on disjoint requirements cannot share a nonempty row.
theorem rows_disjoint {A : Type u} (r : Nat → A → Prop) (S T : Set Nat) (X Y : Set A)
    (hs : Pack r S X) (ht : Pack r T Y) (hd : disjoint X Y)
    (ne : ∀ a, Exists (fun x => r a x)) : disjoint S T :=
  fun a ha hb => Exists.elim (ne a) (fun x hx =>
    hd x ((hs.1 x).mpr ⟨a,ha,hx⟩) ((ht.1 x).mpr ⟨a,hb,hx⟩))

-- 'Top K' means that no K distinct strictly earlier feasible witnesses exist.
def Top {B : Type u} (ok : B → Prop) (lt : B → B → Prop) (K : Nat) (x : B) : Prop :=
  Not (Exists (fun f : Fin K → B => (∀ i, ok (f i) ∧ lt (f i) x) ∧ (∀ i j, f i = f j → i = j)))

-- Abstract top-K transport: a K-way counterexample remains K distinct.
theorem top_transport {B : Type u} (ok1 ok2 : B → Prop) (lt : B → B → Prop)
    (K : Nat) (x : B) (F : B → B)
    (pres : ∀ y, ok1 y → lt y x → ok2 (F y) ∧ lt (F y) (F x))
    (inj : ∀ a b, ok1 a → ok1 b → F a = F b → a = b)
    (h : Top ok2 lt K (F x)) : Top ok1 lt K x :=
  fun bad => Exists.elim bad (fun f hf => h
    ⟨fun i => F (f i), fun i => pres _ (hf.1 i).1 (hf.1 i).2,
      fun i j eq => hf.2 i j (inj _ _ (hf.1 i).1 (hf.1 j).1 eq)⟩)

-- The central hereditary top-K packing lemma for a disjoint split.
theorem top_pack_part {A : Type u} (r : Nat → A → Prop) (S C : Set Nat) (X Y : Set A)
    (hc : Pack r C Y) (hd : disjoint X Y) (ne : ∀ a, Exists (fun x => r a x)) (K : Nat)
    (h : Top (fun T => Pack r T (union X Y)) LexLt K (union S C)) :
    Top (fun T => Pack r T X) LexLt K S :=
  top_transport (fun T => Pack r T X) (fun T => Pack r T (union X Y)) LexLt K S
    (fun T => union T C)
    (fun T ht hl => ⟨pack_union r T C X Y ht hc hd,
      lex_union T S C hl (rows_disjoint r T C X Y ht hc hd ne)⟩)
    (fun a b ha hb eq => union_cancel a b C (rows_disjoint r a C X Y ha hc hd ne)
      (rows_disjoint r b C X Y hb hc hd ne) eq) h

-- Decompose a full packing into an arbitrary subset and its complement.
theorem subpack {A : Type u} (r : Nat → A → Prop) (S T : Set Nat) (X : Set A)
    (h : Pack r S X) (sub : ∀ a, T a → S a) : Pack r T (covered r T) :=
  ⟨fun _ => Iff.rfl, fun a b x ha hb hx hy => h.2 a b x (sub a ha) (sub b hb) hx hy⟩

theorem split_disjoint {A : Type u} (r : Nat → A → Prop) (S T : Set Nat) (X : Set A)
    (h : Pack r S X) (sub : ∀ a, T a → S a) :
    disjoint (covered r T) (covered r (fun a => S a ∧ Not (T a))) :=
  fun x h1 h2 => Exists.elim h1 (fun a ha => Exists.elim h2 (fun b hb =>
    hb.1.2 (Eq.subst (motive := fun j => T j) (h.2 a b x (sub a ha.1) hb.1.1 ha.2 hb.2) ha.1)))

-- An explicitly supplied split is enough; no decidability oracle needed.
theorem hereditary {A : Type u} (r : Nat → A → Prop) (S T C : Set Nat) (X : Set A)
    (hs : Pack r S X) (sub : ∀ a, T a → S a)
    (hc : ∀ a, C a ↔ (S a ∧ Not (T a)))
    (split : ∀ a, S a → Or (T a) (C a))
    (ne : ∀ a, Exists (fun x => r a x)) (K : Nat)
    (h : Top (fun U => Pack r U X) LexLt K S) :
    Top (fun U => Pack r U (covered r T)) LexLt K T :=
  let hu : union T C = S := funext (fun a => propext (Iff.intro
    (fun z => Or.elim z (sub a) (fun c => ((hc a).mp c).1)) (split a)))
  let hx : union (covered r T) (covered r C) = X := funext (fun x => propext (Iff.intro
    (fun z => Or.elim z
      (fun t => Exists.elim t (fun a ha => (hs.1 x).mpr ⟨a,sub a ha.1,ha.2⟩))
      (fun c => Exists.elim c (fun a ha => (hs.1 x).mpr ⟨a,((hc a).mp ha.1).1,ha.2⟩)))
    (fun z => Exists.elim ((hs.1 x).mp z) (fun a ha => Or.elim (split a ha.1)
      (fun t => Or.inl ⟨a,t,ha.2⟩) (fun c => Or.inr ⟨a,c,ha.2⟩)))))
  let hd : disjoint (covered r T) (covered r C) := fun x z w =>
    Exists.elim z (fun a ha => Exists.elim w (fun b hb =>
      ((hc b).mp hb.1).2 (Eq.subst (motive := fun j => T j)
        (hs.2 a b x (sub a ha.1) ((hc b).mp hb.1).1 ha.2 hb.2) ha.1)))
  top_pack_part r T C (covered r T) (covered r C)
    (subpack r S C X hs (fun a c => ((hc a).mp c).1)) hd ne K
    (Eq.mpr (congrArg (fun Z => Top (fun U => Pack r U Z) LexLt K (union T C)) hx)
      (Eq.mpr (congrArg (fun U => Top (fun V => Pack r V X) LexLt K U) hu) h))

#print axioms pack_union
#print axioms lex_union
#print axioms union_cancel
#print axioms rows_disjoint
#print axioms top_transport
#print axioms top_pack_part
#print axioms subpack
#print axioms split_disjoint
#print axioms hereditary
end Subexp
