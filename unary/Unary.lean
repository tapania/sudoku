prelude
import Init.Core

namespace ShtukaUnary

universe u v w

def One {V : Type u} (g : V → Prop) (x : V → Bool) : Prop :=
  Exists (fun i => And (g i) (And (x i = true) (∀ j, g j → x j = true → j = i)))

theorem bool_cases (x : Bool) : Or (x = false) (x = true) :=
  Bool.rec (motive := fun b => Or (b = false) (b = true)) (Or.inl rfl) (Or.inr rfl) x

theorem chosen_fixes {V : Type u} {g : V → Prop} {x : V → Bool} {i : V}
    (h : One g x) (hi : g i) (xi : x i = true) :
    ∀ j, g j → j ≠ i → x j = false :=
  Exists.elim h (fun _k hk => fun j hj ne =>
    Or.elim (bool_cases (x j)) (fun e => e) (fun e =>
      False.elim (ne (Eq.trans (hk.2.2 j hj e) (Eq.symm (hk.2.2 i hi xi))))))

theorem same_polarity_branch {V : Type u} {g h : V → Prop} {x : V → Bool} {i j : V}
    (hg : One g x) (hh : One h x) (hi : g i) (hj : h j) (eq : x i = x j) :
    Or (And (x i = false) (x j = false))
      (And (x i = true) (And (x j = true)
        (And (∀ k, g k → k ≠ i → x k = false)
             (∀ k, h k → k ≠ j → x k = false)))) :=
  Or.elim (bool_cases (x i))
    (fun e => Or.inl ⟨e, Eq.trans (Eq.symm eq) e⟩)
    (fun e => let ej := Eq.trans (Eq.symm eq) e
      Or.inr ⟨e, ej, chosen_fixes hg hi e, chosen_fixes hh hj ej⟩)

theorem opposite_polarity_branch {V : Type u} {g h : V → Prop} {x : V → Bool} {i j : V}
    (hg : One g x) (hh : One h x) (hi : g i) (hj : h j) (ne : x i ≠ x j) :
    Or (And (x i = false) (And (x j = true) (∀ k, h k → k ≠ j → x k = false)))
       (And (x i = true) (And (x j = false) (∀ k, g k → k ≠ i → x k = false))) :=
  Or.elim (bool_cases (x i))
    (fun ei => Or.elim (bool_cases (x j))
      (fun ej => False.elim (ne (Eq.trans ei (Eq.symm ej))))
      (fun ej => Or.inl ⟨ei, ej, chosen_fixes hh hj ej⟩))
    (fun ei => Or.elim (bool_cases (x j))
      (fun ej => Or.inr ⟨ei, ej, chosen_fixes hg hi ei⟩)
      (fun ej => False.elim (ne (Eq.trans ei (Eq.symm ej)))))

-- Given a class-to-owner map, every group receives its own loc valuation.
-- The disjoint-class test constructs this map; free classes use `none`.
noncomputable def glue {G : Type u} {C : Type v} (owner : C → Option G)
    (loc : G → C → Bool) (free : C → Bool) (c : C) : Bool :=
  Option.rec (free c) (fun g => loc g c) (owner c)

theorem glue_agrees {G : Type u} {C : Type v} {owner : C → Option G}
    {loc : G → C → Bool} {free : C → Bool} {g : G} {c : C}
    (hc : owner c = some g) : glue owner loc free c = loc g c :=
  Eq.subst (motive := fun o => Option.rec (free c) (fun a => loc a c) o = loc g c)
    (Eq.symm hc) rfl

theorem glue_free {G : Type u} {C : Type v} {owner : C → Option G}
    {loc : G → C → Bool} {free : C → Bool} {c : C}
    (hc : owner c = none) : glue owner loc free c = free c :=
  Eq.subst (motive := fun o => Option.rec (free c) (fun a => loc a c) o = free c)
    (Eq.symm hc) rfl

inductive Form (C : Type v) where
  | const : Bool → Form C
  | lit : C → Bool → Form C

def flip (a b : Bool) : Bool := match b with
  | false => a
  | true => Bool.not a

def eval {C : Type v} (z : C → Bool) : Form C → Bool
  | .const b => b
  | .lit c b => flip (z c) b

theorem eval_congr_on_group {G : Type u} {C : Type v} {V : Type w}
    {owner : C → Option G} {loc : G → C → Bool} {free : C → Bool}
    {forms : V → Form C} {group : G → V → Prop}
    (covers : ∀ g i c b, group g i → forms i = Form.lit c b → owner c = some g)
    {g : G} {i : V} (hi : group g i) :
    eval (glue owner loc free) (forms i) = eval (loc g) (forms i) :=
  Form.rec (motive := fun f => forms i = f →
      eval (glue owner loc free) f = eval (loc g) f)
    (fun _b _ => rfl)
    (fun c b hf => congrArg (fun z => flip z b) (glue_agrees (loc := loc) (free := free) (covers g i c b hi hf)))
    (forms i) rfl

theorem product_leaf {G : Type u} {C : Type v} {V : Type w}
    {owner : C → Option G} {loc : G → C → Bool} {free : C → Bool}
    {forms : V → Form C} {group : G → V → Prop}
    (covers : ∀ g i c b, group g i → forms i = Form.lit c b → owner c = some g)
    (good : ∀ g, One (group g) (fun i => eval (loc g) (forms i))) :
    ∀ g, One (group g) (fun i => eval (glue owner loc free) (forms i)) :=
  fun g => Exists.elim (good g) (fun i hi =>
    ⟨i, hi.1, Eq.trans (eval_congr_on_group (loc := loc) (free := free) covers hi.1) hi.2.1,
      fun j hj vj => hi.2.2 j hj (Eq.trans (Eq.symm (eval_congr_on_group (loc := loc) (free := free) covers hj)) vj)⟩)

#print axioms chosen_fixes
#print axioms same_polarity_branch
#print axioms opposite_polarity_branch
#print axioms glue_agrees
#print axioms glue_free
#print axioms eval_congr_on_group
#print axioms product_leaf

end ShtukaUnary
