-- (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
-- Provided as is, without warranty of any kind; the authors accept no liability for any use.
namespace M23.Perm

abbrev P := List Nat

def ofCycles (cs : List (List Nat)) : P :=
  (List.range 23).map fun i =>
    cs.foldl (fun acc c =>
      match c.idxOf? (i + 1) with
      | some k => c.getD ((k + 1) % c.length) 0 - 1
      | none => acc) i

def rmul (a b : P) : P := a.map fun i => b.getD i 0
def lmul (a b : P) : P := b.map fun i => a.getD i 0
def one : P := List.range 23

def orbitLen (a : P) (i : Nat) : Nat :=
  let rec go (j : Nat) (fuel : Nat) (n : Nat) : Nat :=
    match fuel with
    | 0 => n
    | fuel + 1 => if a.getD j 0 = i then n else go (a.getD j 0) fuel (n + 1)
  go i 23 1

def cycleType (a : P) : List Nat :=
  let lens := (List.range 23).map (orbitLen a)
  (List.range 24).map fun L => lens.count L

def pointsIn (pairs : List (Nat × Nat)) : List Nat :=
  (List.range 24).map fun L => (pairs.filter (·.1 = L)).foldl (fun s q => s + q.1 * q.2) 0

def g1 := ofCycles [[1,7],[2,20],[4,11],[5,10],[6,18],[9,21],[16,23],[17,22]]
def g2 := ofCycles [[1,20],[2,7],[5,10],[6,9],[8,14],[13,19],[17,22],[18,21]]
def g3 := ofCycles [[1,21,2],[3,23,14],[4,16,18],[5,8,9],[6,12,22],[13,15,20]]
def g4 := ofCycles [[2,6,22,12,21],[3,8,5,18,23],[4,9,14,16,11],[7,20,15,19,13]]

def ct2A : List Nat := pointsIn [(2, 8), (1, 7)]
def ct3A : List Nat := pointsIn [(3, 6), (1, 5)]
def ct5A : List Nat := pointsIn [(5, 4), (1, 3)]
def ct23 : List Nat := pointsIn [(23, 1)]

theorem four_branch_product_one : rmul (rmul (rmul g1 g2) g3) g4 = one := by decide
theorem four_branch_types :
    cycleType g1 = ct2A ∧ cycleType g2 = ct2A ∧ cycleType g3 = ct3A ∧ cycleType g4 = ct5A := by decide

def hg1 := ofCycles [[1,11],[2,23],[3,8],[4,16],[5,21],[7,20],[15,19],[18,22]]
def hg2 := ofCycles [[1,2,3,4,10,11,12,7,19,18,8,6,9,16,17,21,22,5,14,20,13,15,23]]
def hg3 := ofCycles [[1,2,11,10,16,9,6,3,23,19,20,14,21,17,4,8,22,5,18,15,13,7,12]]
def a2 := ofCycles [[1,2,15],[3,12,7],[4,8,18],[6,23,14],[9,10,16],[11,21,17]]
def b2 := ofCycles [[2,17,18],[3,6,7],[5,8,22],[9,14,11],[12,15,13],[19,20,23]]
def a3 := ofCycles [[1,9,16],[2,18,8],[3,7,22],[4,10,11],[5,13,19],[15,17,21]]
def b3 := ofCycles [[1,8,6],[2,22,19],[3,11,12],[5,14,20],[7,13,21],[15,23,16]]
def h := ofCycles [[1,5],[2,22],[3,8],[7,20],[10,17],[11,21],[12,14],[18,23]]

theorem published_triple_product_one_right : rmul (rmul hg1 hg2) hg3 = one := by decide
theorem refinement_left : lmul a2 b2 = hg3 ∧ lmul a3 b3 = hg2 := by decide
theorem refinement_right : rmul b2 a2 = hg3 ∧ rmul b3 a3 = hg2 := by decide
theorem refinement_types :
    cycleType a2 = ct3A ∧ cycleType b2 = ct3A ∧ cycleType a3 = ct3A ∧ cycleType b3 = ct3A ∧
    cycleType hg2 = ct23 ∧ cycleType hg3 = ct23 := by decide
theorem h_relations : lmul h hg1 = lmul hg1 h ∧ cycleType h = ct2A := by decide

def inv (a : P) : P := (List.range 23).map fun i => a.idxOf i

theorem h_exchanges : lmul (lmul h (inv hg3)) h = hg2 ∧ lmul (lmul h (inv hg2)) h = hg3 := by decide

end M23.Perm
