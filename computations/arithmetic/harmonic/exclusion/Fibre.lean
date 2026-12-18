prelude
import Init.Core
import Init.Data.Int.Basic
import Init.Tactics
import Init.Omega
import Init.Data.Nat.Lemmas
namespace Fibre

theorem weights :
    4*15 = 2*5*6 ∧ 6*15 = 2*3*15 ∧
    18*15 = 30*6+6*15 ∧ 46*22+270+1=1283 := by decide

theorem roundBound (B e₁ e₂ e₃ e₄ e₅ e₆ last : Nat)
    (pos : 1 ≤ B)
    (a : e₁ ≤ B) (b : e₂ ≤ B) (c : e₃ ≤ B)
    (d : e₄ ≤ B) (e : e₅ ≤ B) (f : e₆ ≤ B)
    (r : last ≤ 2*(1+e₁+e₂+e₃+e₄+e₅+e₆)) :
    last ≤ 14*B := by omega

theorem squareBound {a b : Nat} (h : a ≤ b) : a*a ≤ b*b :=
  Nat.mul_le_mul h h

theorem noShortRelation (B s₁ s₂ s₃ s₄ s₅ s₆ last : Nat)
    (pos : 1 ≤ B)
    (a : s₁ ≤ B*B) (b : s₂ ≤ B*B) (c : s₃ ≤ B*B)
    (d : s₄ ≤ B*B) (e : s₅ ≤ B*B) (f : s₆ ≤ B*B)
    (r : last ≤ 196*(B*B))
    (long : 256*(B*B) < s₁+s₂+s₃+s₄+s₅+s₆+1+last) : False := by
  have u : 1 ≤ B*B := Nat.mul_le_mul pos pos
  omega

theorem pairs {X : Type} (rep : X → X) (rational : X → Prop)
    (test : X → Prop)
    (covered : ∀ i, test (rep i))
    (transport : ∀ i, rational i → rational (rep i))
    (reject : ∀ i, test i → ¬ rational i) :
    ∀ i, ¬ rational i := by
  intro i h
  exact reject (rep i) (covered i) (transport i h)

end Fibre
