-- (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
-- Provided as is, without warranty of any kind; the authors accept no liability for any use.
namespace M23.Genus

abbrev CT := List (Nat × Nat)

def deg (c : CT) : Nat := c.foldl (fun s p => s + p.1 * p.2) 0
def cyc (c : CT) : Nat := c.foldl (fun s p => s + p.2) 0
def idx (c : CT) : Nat := deg c - cyc c
def genusIs (d g : Nat) (cs : List CT) : Bool :=
  cs.all (fun c => deg c == d) && (cs.foldl (fun s c => s + idx c) 0) + 2 == 2 * d + 2 * g

def tA2 : CT := [(2, 8), (1, 7)]
def tA3 : CT := [(3, 6), (1, 5)]
def tA5 : CT := [(5, 4), (1, 3)]
def t23 : CT := [(23, 1)]

theorem source_genera :
    genusIs 23 0 [tA2, tA2, tA3, tA5] ∧ genusIs 23 0 [tA2, tA2, tA2, tA2, tA3] ∧
    genusIs 23 6 [tA2, tA3, tA3, tA3, tA3] ∧ genusIs 23 8 [tA2, tA2, tA2, tA3, tA3, tA3] ∧
    genusIs 23 18 (List.replicate 10 tA2) ∧ genusIs 23 4 [tA2, t23, t23] := by decide

def c0 : CT := [(1, 24), (2, 136), (3, 178), (5, 30)]
def c1 : CT := [(1, 2), (2, 21), (3, 16), (4, 41), (5, 46), (7, 38), (8, 12), (11, 12)]
theorem ordered_curve_genus_119 : genusIs 980 119 [c0, c1, c1] ∧ idx c0 = 612 ∧ idx c1 = 792 := by decide
theorem index_one : 11 * 2 = 21 + 1 := by decide

def jinf : CT := [(2, 14), (3, 38), (4, 89), (5, 30), (6, 86), (8, 41), (10, 46), (14, 38), (16, 12), (22, 12)]
theorem reduced_jline : genusIs 2940 43 [[(3, 980)], [(2, 1470)], jinf] ∧ cyc jinf = 406 := by decide

def q123 : CT := [(1, 24), (2, 292), (3, 796), (4, 1248), (5, 980), (6, 1428)]
def q4sq : CT := [(1, 18), (2, 468), (3, 582), (4, 984), (5, 900), (7, 840), (8, 192), (11, 264)]
theorem five_branch_histograms : deg q123 = 21456 ∧ deg q4sq = 21456 ∧ 5 * 980 = 4900 := by decide

theorem mixed_boundary : genusIs 18 0 [[(3,6)], [(2,9)], [(2,1),(3,2),(5,2)]] ∧ genusIs 18 1 (List.replicate 3 [(1,2),(3,2),(5,2)]) := by decide
theorem width_eleven : genusIs 66 0 [[(3, 22)], [(2, 33)], [(3, 1), (4, 3), (5, 3), (6, 6)]] ∧ 4 * 66 = 264 ∧ 264 * 11 = 2904 := by decide
theorem pullback :
    genusIs 126 4 [[(3,42)], [(1,6),(2,60)], [(1,1),(5,4),(15,7)]] ∧
    genusIs 1260 59 [[(3,420)], [(2,630)], [(5,20),(10,2),(15,68),(30,4)]] ∧
    genusIs 630 27 [[(3,210)], [(1,6),(2,312)], [(5,12),(15,38)]] ∧
    (2 * 59 - 2) - 2 * (2 * 27 - 2) = 12 := by decide

theorem tails :
    genusIs 6 0 [[(3, 2)], [(2, 2), (1, 2)], [(3, 2)]] ∧ genusIs 4 0 [[(3, 1), (1, 1)], [(2, 2)], [(3, 1), (1, 1)]] ∧
    genusIs 6 0 [[(2, 3)], [(2, 3)], [(3, 2)]] ∧ genusIs 3 0 [[(2, 1), (1, 1)], [(2, 1), (1, 1)], [(3, 1)]] ∧
    genusIs 2 0 [[(2, 1)], [(2, 1)], [(1, 2)]] ∧ genusIs 4 0 [[(2, 2)], [(2, 2)], [(2, 2)]] ∧
    2 * 6 + 2 * 4 + 3 = 23 ∧ 6 + 4 * 3 + 2 + 3 = 23 ∧ 2 * 4 + 6 * 2 + 3 = 23 ∧ 4 * 4 + 7 = 23 := by decide

theorem dual_graphs :
    15 + 1 = (7 + 1) + 8 ∧ 11 + 1 = (9 + 1) + 2 ∧ 6 + 2 = 8 ∧
    (15 - 11) + (15 - 11) + (11 - 9) + (15 - 11) + (15 - 11) = 18 := by decide

theorem beta_covers :
    genusIs 5 0 [[(1, 5)], [(5, 1)], [(5, 1)]] ∧
    genusIs 100 0 [[(4, 1), (2, 8), (1, 80)], [(25, 2), (5, 10)], [(100, 1)]] := by decide

theorem group_orders :
    3795 * 2688 = 10200960 ∧ 56672 * 180 = 10200960 ∧ 3795 * 3795 = 14402025 ∧ 14700 = 980 * 15 ∧
    92897280 = 126 * 737280 ∧ 126 = 9 * 8 * 7 * 6 / 24 ∧ 3840 = 32 * 120 ∧
    2 * 92897280 = 512 * 362880 ∧ 11760 = 12 * 980 ∧ 4 * 2940 = 11760 ∧ 107280 = 5 * 21456 ∧
    1344 + 896 + 224 + 224 = 2688 ∧ 2688 % 1344 = 0 ∧ 2688 % 896 = 0 ∧ 2688 % 224 = 0 ∧
    84 + 14 = 98 ∧ 2688 % 84 = 0 ∧ 2688 % 14 = 0 := by decide

theorem units_mod_30 :
    ((List.range 30).filter (fun u => Nat.gcd u 30 = 1)) =
      [1, 7, 11, 13, 17, 19, 23, 29] ∧
    [1, 7, 11, 13, 17, 19, 23, 29].all (fun u =>
      ((List.range 4).flatMap (fun i => (List.range 2).map (fun j => 7 ^ i * 11 ^ j % 30))).contains u) ∧
    7 % 5 = 2 ∧ 7 % 3 = 1 ∧ 11 % 5 = 1 ∧ 11 % 3 = 2 := by decide

theorem ordered_incidence :
    genusIs 126 46 (List.replicate 3 [(1,1),(5,4),(15,7)]) ∧
    genusIs 1260 481 (List.replicate 3 [(5,24),(15,76)]) ∧
    genusIs 630 241 (List.replicate 3 [(5,12),(15,38)]) ∧
    2 * 481 - 2 = 2 * (2 * 241 - 2) := by decide

theorem descent_counts :
    9 * 8 * 7 * 6 * 5 = 126 * 120 ∧
    8 * 7 * 6 * 5 = 70 * 24 ∧ 70 * 18 = 1260 ∧
    70 * 9 = 630 ∧ 126 * 737280 = 92897280 ∧ 6 + 6 = 12 := by decide

theorem local_counts :
    211 ^ 3 = 9393931 ∧ 211 ^ 2 = 44521 ∧
    3 * 211 ^ 3 - 2 * 211 ^ 2 = 28092751 ∧
    211 ^ 12 * (3 * 211 - 2) * 211 ^ 4 * 211 ^ 4 * 211 ^ 3 =
      181353453858757516510435042884714111978957926716128015661 := by decide

end M23.Genus
