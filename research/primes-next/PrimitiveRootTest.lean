/-
Primitive roots modulo a prime: the classical test, and the least primitive root as a
well-defined natural number.  Mathlib only; no project axioms.

Context (research/primes-next/primitive-roots.md): a primitive root modulo `p` is found
deterministically by (i) factoring `p - 1`, (ii) testing `g = 1, 2, 3, …` with the criterion
below until one passes.  Step (ii) is `poly(log p)` per candidate once the prime factors of
`p - 1` are known, and the number of candidates is the least primitive root `g(p)`.  Shoup
(Math. Comp. 58, 1992, Thm 1.3) gives `g(p) = O(ω(p-1)^4 (log ω(p-1) + 1)^4 log^2 p)` under
the extended Riemann hypothesis.  This file checks only the elementary algebra: the test is
correct and complete, and the least primitive root exists.  Nothing about running time, GRH
or factoring is formalised here.
-/
import Mathlib

open ZMod Subgroup

namespace PrimitiveRootTest

variable {p : ℕ} [hp : Fact p.Prime]

/-- **The primitive-root test.**  A unit `g` of `ZMod p` has order `p - 1` (i.e. is a
primitive root) if and only if `g ^ ((p-1)/q) ≠ 1` for every prime `q ∣ p - 1`.  The
right-hand side is what an algorithm checks, given the prime factors of `p - 1`. -/
theorem orderOf_eq_iff_pow_div_prime_ne_one (g : (ZMod p)ˣ) :
    orderOf g = p - 1 ↔ ∀ q : ℕ, q.Prime → q ∣ p - 1 → g ^ ((p - 1) / q) ≠ 1 := by
  have hpos : 0 < p - 1 := Nat.sub_pos_of_lt hp.out.one_lt
  constructor
  · intro hord q hq hdvd h1
    have hdvd' : orderOf g ∣ (p - 1) / q := orderOf_dvd_of_pow_eq_one h1
    rw [hord] at hdvd'
    have hlt : (p - 1) / q < p - 1 := Nat.div_lt_self hpos hq.one_lt
    have hpos' : 0 < (p - 1) / q := Nat.div_pos (Nat.le_of_dvd hpos hdvd) hq.pos
    exact absurd (Nat.le_of_dvd hpos' hdvd') (not_le.mpr hlt)
  · intro h
    exact orderOf_eq_of_pow_and_pow_div_prime (units_pow_card_sub_one_eq_one p g) h

/-- Order `p - 1` is the same as generating the unit group. -/
theorem orderOf_eq_iff_zpowers_eq_top (g : (ZMod p)ˣ) :
    orderOf g = p - 1 ↔ ∀ x : (ZMod p)ˣ, x ∈ zpowers g := by
  constructor
  · intro hord x
    have hcard : Nat.card (zpowers g) = Nat.card (ZMod p)ˣ := by
      rw [Nat.card_zpowers, hord, Nat.card_eq_fintype_card, card_units]
    have htop : zpowers g = ⊤ := Subgroup.eq_top_of_card_eq _ hcard
    rw [htop]; exact mem_top x
  · intro hx
    rw [orderOf_eq_card_of_forall_mem_zpowers hx, Nat.card_eq_fintype_card, card_units]

/-- The predicate "the natural number `g` is a primitive root modulo `p`": its residue is a
unit of order `p - 1`. -/
def IsPrimRoot (p g : ℕ) : Prop :=
  ∃ u : (ZMod p)ˣ, (u : ZMod p) = (g : ZMod p) ∧ orderOf u = p - 1

/-- A primitive root exists (the unit group of a finite field is cyclic). -/
theorem exists_primRoot : ∃ g : ℕ, IsPrimRoot p g := by
  obtain ⟨u, hu⟩ := IsCyclic.exists_generator (α := (ZMod p)ˣ)
  refine ⟨(u : ZMod p).val, u, ?_, (orderOf_eq_iff_zpowers_eq_top u).2 hu⟩
  exact (ZMod.natCast_zmod_val (u : ZMod p)).symm

/-- `IsPrimRoot p g` is decidable: `ZMod p` is a finite field, so units and orders can be
enumerated.  (This is the classical-logic decidability Mathlib provides; it is not a fast
algorithm.) -/
noncomputable instance : DecidablePred (IsPrimRoot p) := Classical.decPred _

/-- **The least primitive root** modulo `p`, as a natural number. -/
noncomputable def leastPrimRoot (p : ℕ) [Fact p.Prime] : ℕ :=
  Nat.find (exists_primRoot (p := p))

theorem leastPrimRoot_isPrimRoot : IsPrimRoot p (leastPrimRoot p) :=
  Nat.find_spec (exists_primRoot (p := p))

theorem leastPrimRoot_le {g : ℕ} (hg : IsPrimRoot p g) : leastPrimRoot p ≤ g :=
  Nat.find_min' (exists_primRoot (p := p)) hg

/-- Candidates below the least primitive root fail the test; so a search that tests
`g = 0, 1, 2, …` with `orderOf_eq_iff_pow_div_prime_ne_one` and stops at the first success
returns exactly `leastPrimRoot p`, after `leastPrimRoot p + 1` tests. -/
theorem not_isPrimRoot_of_lt {g : ℕ} (hg : g < leastPrimRoot p) : ¬ IsPrimRoot p g :=
  Nat.find_min (exists_primRoot (p := p)) hg

/-- Sanity: the least primitive root is positive and below `p`. -/
theorem leastPrimRoot_pos : 0 < leastPrimRoot p := by
  rcases Nat.eq_zero_or_pos (leastPrimRoot p) with h | h
  · exfalso
    obtain ⟨u, hu, -⟩ := leastPrimRoot_isPrimRoot (p := p)
    rw [h, Nat.cast_zero] at hu
    exact u.ne_zero hu
  · exact h

theorem leastPrimRoot_lt : leastPrimRoot p < p := by
  obtain ⟨u, hu, hord⟩ := leastPrimRoot_isPrimRoot (p := p)
  have : IsPrimRoot p (u : ZMod p).val := ⟨u, (ZMod.natCast_zmod_val (u : ZMod p)).symm, hord⟩
  exact lt_of_le_of_lt (leastPrimRoot_le this) (ZMod.val_lt _)

end PrimitiveRootTest

#print axioms PrimitiveRootTest.orderOf_eq_iff_pow_div_prime_ne_one
#print axioms PrimitiveRootTest.orderOf_eq_iff_zpowers_eq_top
#print axioms PrimitiveRootTest.exists_primRoot
#print axioms PrimitiveRootTest.leastPrimRoot_isPrimRoot
#print axioms PrimitiveRootTest.not_isPrimRoot_of_lt
#print axioms PrimitiveRootTest.leastPrimRoot_lt
