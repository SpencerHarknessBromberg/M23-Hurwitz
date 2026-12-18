-- (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
-- Provided as is, without warranty of any kind; the authors accept no liability for any use.
namespace M23.Cell

abbrev S := Fin 5 × Fin 2

def q1 (x : S) : S := (x.1 + 1, x.2)
def q1inv (x : S) : S := (x.1 + 4, x.2)
def kpair (x : S) : S := (x.1, x.2 + 1)
def kret (x : S) : S := (1 - x.1, x.2 + 1)
def mX (x : S) : S := (2 * x.1, x.2)
def mXinv (x : S) : S := (3 * x.1, x.2)

def allS : List S := (List.finRange 5).flatMap fun n => (List.finRange 2).map fun p => (n, p)
def holds (f : S → Bool) : Bool := allS.all f

theorem kpair_free_involution : holds (fun x => decide (kpair (kpair x) = x ∧ kpair x ≠ x)) = true := by decide
theorem kpair_commutes_q1 : holds (fun x => decide (kpair (q1 x) = q1 (kpair x))) = true := by decide
theorem kret_free_involution : holds (fun x => decide (kret (kret x) = x ∧ kret x ≠ x)) = true := by decide
theorem kret_inverts_q1 : holds (fun x => decide (kret (q1 (kret x)) = q1inv x)) = true := by decide
theorem kpair_kret_commute : holds (fun x => decide (kpair (kret x) = kret (kpair x))) = true := by decide
theorem multiplier : holds (fun x => decide (mX (q1 (mXinv x)) = q1 (q1 x) ∧ mX (mXinv x) = x ∧ kpair (mX x) = mX (kpair x))) = true := by decide
theorem multiplier_order_four : holds (fun x => decide (mX (mX (mX (mX x))) = x)) = true ∧ mX (mX ((1 : Fin 5), (0 : Fin 2))) ≠ ((1 : Fin 5), (0 : Fin 2)) := by decide
theorem q1_order_five : holds (fun x => decide (q1 (q1 (q1 (q1 (q1 x)))) = x)) = true := by decide
theorem cell_size_ten : allS.length = 10 := by decide

theorem rooted_cycles :
    let d0 : List Nat := [21190, 11406, 17032, 15797, 20064]
    let d1 : List Nat := [5707, 10252, 13499, 18695, 5619]
    let st : S → Nat := fun x => if x.2 = 0 then d0.getD x.1.val 0 else d1.getD x.1.val 0
    allS.map (fun x => (st x, st (kret x)))
      = [(21190, 10252), (5707, 11406), (11406, 5707), (10252, 21190), (17032, 5619), (13499, 20064),
         (15797, 18695), (18695, 15797), (20064, 13499), (5619, 17032)] := by decide

end M23.Cell
