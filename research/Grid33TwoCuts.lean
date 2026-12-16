import EthFollowup.Barriers.DecorrelatedGrid33
import Mathlib.Analysis.Convex.SpecificFunctions.Pow
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Partial checks for engine2-grid33-euclidean.md. The Euclidean price theorem,
its application to these tensors and the asymptotic upper bound are on paper. -/
namespace Grid33.TwoCuts
open Lossy

section
variable {K α : Type*} [Field K] [Fintype α] [DecidableEq α]

omit [Fintype α] [DecidableEq α] in
private theorem flat_sum {ι : Type*} (s : Finset ι) (T : ι → Tensor K L α) (S : Finset L) :
    flat S (∑ i ∈ s, T i) = ∑ i ∈ s, flat S (T i) := by
  ext
  simp [flat, Finset.sum_apply, Matrix.sum_apply]

/-- Use the same objective and cuts as Grid33.rankSum_ge. -/
theorem group {ι : Type*} (s : Finset ι) (T : ι → Tensor K L α) (hs : ∑ i ∈ s, T i = G) :
    ∃ R C : Tensor K L α, R + C = G ∧
      (flat Srow R).rank + (flat Scol C).rank ≤
        ∑ i ∈ s, min (flat Srow (T i)).rank (flat Scol (T i)).rank := by
  classical
  let p i := (flat Srow (T i)).rank ≤ (flat Scol (T i)).rank
  refine ⟨∑ i ∈ s with p i, T i, ∑ i ∈ s with ¬p i, T i, ?_, ?_⟩
  · rw [Finset.sum_filter_add_sum_filter_not, hs]
  rw [flat_sum, flat_sum]
  refine (Nat.add_le_add (Decorrelated.rank_sum_le _ _) (Decorrelated.rank_sum_le _ _)).trans ?_
  rw [Finset.sum_filter, Finset.sum_filter, ← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun i _ => ?_
  by_cases h : p i
  · simp [h, min_eq_left (show (flat Srow (T i)).rank ≤ _ from h)]
  · simp [h, min_eq_right (le_of_not_ge (show ¬ (flat Srow (T i)).rank ≤ _ from h))]
end

/-- Signs are ordered as --, -+, +-, ++. A minus marks membership in
the singleton side of the corresponding cut. -/
def block (l : L) : ℕ :=
  (if l ∈ Srow then 0 else 2) + (if l ∈ Scol then 0 else 1)

def ends (i : Fin 18) : ℕ × ℕ :=
  let a := block (i, false)
  let b := block (i, true)
  (min a b, max a b)

theorem bundles :
    let es := List.ofFn ends
    es.count (0,3) = 4 ∧ es.count (1,2) = 4 ∧ es.count (1,3) = 4 ∧
    es.count (2,3) = 4 ∧ es.count (3,3) = 2 := by
  decide +kernel

/-- At the terminals p = 2/W. Charging the two ranks jointly saves one bit
compared with bounding them separately by their maximum. -/
theorem selector {p r c : ℝ} (hp : 0 < p) (hp' : p ≤ 1) (hr : 0 ≤ r) (hc : 0 ≤ c) :
    r ^ p + c ^ p ≤ 2 * ((r+c)/2) ^ p := by
  have h := (Real.concaveOn_rpow hp.le hp').2 (show r ∈ Set.Ici 0 from hr)
    (show c ∈ Set.Ici 0 from hc) (show (0:ℝ) ≤ 1/2 by norm_num)
    (show (0:ℝ) ≤ 1/2 by norm_num) (by norm_num)
  simp only [smul_eq_mul] at h
  rw [show (r+c)/2 = 1/2*r + 1/2*c by ring]
  linarith

-- Coordinates in millionths. Each tick count rounds a length down.
abbrev Point := ℤ × ℤ
def ticks (a b : Point) : ℕ :=
  Nat.sqrt ((a.1-b.1).natAbs ^ 2 + (a.2-b.2).natAbs ^ 2)

def v : Fin 8 → Point := ![
  (-7750000, -7750000), (875000, -5680000), (5320000, -4560000), (2750000, 950000),
  (2000000, 2000000), (950000, 2750000), (-4560000, 5320000), (-5680000, 875000)]

def terminal (l : L) : Point :=
  let r := decide (l ∈ Srow)
  let c := decide (l ∈ Scol)
  let dr := r != decide (other l ∈ Srow)
  let dc := c != decide (other l ∈ Scol)
  if dr && dc then v (if r then (if c then 0 else 6) else (if c then 2 else 4))
  else if dr then v (if r then 7 else 3)
  else v (if c then 1 else 5)

def hub (row : Bool) (l : L) : Point :=
  if row then (if l ∈ Srow then -1000000 else 1000000, 875000)
  else (875000, if l ∈ Scol then -1000000 else 1000000)

def keptEdges := (List.finRange 18).filter fun i => ends i != (3,3)

def travel (row : Bool) : ℕ :=
  (keptEdges.map fun i =>
    ticks (hub row (i,false)) (terminal (i,false)) +
    ticks (hub row (i,true)) (terminal (i,true)) + 2).sum

set_option maxHeartbeats 4000000 in
theorem certificate :
    (keptEdges.map fun i => ticks (terminal (i,false)) (terminal (i,true))).sum = 178486708 ∧
    travel true = 159834388 ∧ travel false = 159834388 ∧
    (List.ofFn fun i : Fin 8 => ticks (v i) (v (i+1)) + 1).sum = 41648178 := by
  decide +kernel

theorem threshold {L s : ℝ} (hL : 28.86 ≤ L)
    (price : 178.486708 * L ≤ 159.834388 * L + 2*s + 41.648178/2 - 2) :
    9 * L < s := by linarith

/-- The last step in the limitation of (1) at N = 2. -/
theorem binary_gap {a b c : ℝ} (h : a^2 + b^2 = 4) (hc : c = (a^2-b^2)/4) :
    3 + c + 2*(a+b) < 9 := by
  nlinarith [sq_nonneg (11*a-20), sq_nonneg (21*b-20)]

#print axioms group
#print axioms bundles
#print axioms selector
#print axioms certificate
#print axioms threshold
#print axioms binary_gap
end Grid33.TwoCuts
