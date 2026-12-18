-- (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
-- Provided as is, without warranty of any kind; the authors accept no liability for any use.
namespace M23.Poly

abbrev Q := List Int

def trim (p : Q) : Q := (p.reverse.dropWhile (· == 0)).reverse
def add (p q : Q) : Q :=
  trim ((List.range (max p.length q.length)).map fun i => p.getD i 0 + q.getD i 0)
def neg (p : Q) : Q := p.map (- ·)
def sub (p q : Q) : Q := add p (neg q)
def mul (p q : Q) : Q :=
  trim ((List.range (p.length + q.length)).map fun k =>
    (List.range (k + 1)).foldl (fun s i => s + p.getD i 0 * q.getD (k - i) 0) 0)
def pow (p : Q) : Nat → Q
  | 0 => [1]
  | n + 1 => mul (pow p n) p
def deriv (p : Q) : Q := trim ((List.range (p.length - 1)).map fun i => (Int.ofNat (i + 1)) * p.getD (i + 1) 0)
def sq (p : Q) : Q := trim ((List.range (2 * p.length)).map fun i => if i % 2 == 0 then p.getD (i / 2) 0 else 0)
def mod5 (p : Q) : Q := trim ((List.range 5).map fun r =>
  (List.range p.length).foldl (fun s i => if i % 5 == r then s + p.getD i 0 else s) 0)

def X : Q := [0, 1]
def C (c : Int) : Q := [c]

theorem alpha6_identity :
    sub (pow [-1, 12, 12] 3) (pow [-1, -12, 12] 3) = mul (C 72) (mul X (pow [1, 0, 12] 2)) := by decide
theorem alpha4_identity :
    sub (mul [0, 4] (pow [-2, 1] 3)) (pow [-1, 10, 2] 2) = neg (pow [1, 4] 3) := by decide
theorem alpha4_corrected_fiber_over_one :
    sub (neg (mul [0, 4] (pow [-2, 1] 3))) (pow [1, 4] 3) = neg (pow [-1, 10, 2] 2) := by decide
theorem beta6_identity : sub (pow [1, 0, 0, 1] 2) [0, 0, 0, 4] = pow [-1, 0, 0, 1] 2 := by decide
theorem beta3_identities :
    [1, -3, 0, 4] = mul [1, 1] (pow [-1, 2] 2) ∧ [-1, -3, 0, 4] = mul [-1, 1] (pow [1, 2] 2) := by decide
theorem nu4_identity : sub (pow [1, 0, 1] 2) [0, 0, 4] = pow [-1, 0, 1] 2 := by decide

def beta5 : Q := sub [1] (pow [1, -1] 5)
def beta10 : Q := sub [1] (pow [1, 0, -1] 5)
theorem beta10_is_beta5_of_square : beta10 = sq beta5 := by decide
theorem beta10_derivative_coefficients : deriv beta10 = [0, 10, 0, -40, 0, 60, 0, -40, 0, 10] := by decide
theorem beta10_derivative_factored : mul (C 10) (mul X (mul (pow [-1, 1] 4) (pow [1, 1] 4))) = [0, 10, 0, -40, 0, 60, 0, -40, 0, 10] := by decide

def phi13 : Q := List.replicate 13 1
def phi26 : Q := (List.range 13).map fun i => if i % 2 == 0 then 1 else -1
theorem b27_factorization :
    mul (mul (mul (mul X [-1, 1]) [1, 1]) phi13) phi26 = sub (List.replicate 27 0 ++ [1]) X := by decide

theorem invariant_cubic :
    mul [-2, 1] [-1, 1, 1] = [2, -3, -1, 1] ∧
    mod5 (add (add (add (pow [1, 0, 1] 3) (neg (mul X (pow [1, 0, 1] 2)))) (mul [0, 0, -3] [1, 0, 1])) [0, 0, 0, 2]) = [] := by decide

end M23.Poly
