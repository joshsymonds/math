# Lichtman, "A short proof of the twin prime and Goldbach conjectures over F_q[T]" (Hexagon 2612.01398v1) — review

Status (13 Dec 2026): reviewed by two independent AI referees and audited by the session lead where the text
allowed hand-checking. **Start with `summary.md`.** Nothing here is a claim of this project; the paper is
unrefereed (6 pp, 12 Dec 2026).

One-line result: no error found; the paper's stated range q > (600ep)² is weaker than Sawin–Shusterman's
q > 685090p², but the constant is set by Lemma 3 alone, and re-tuning the divisor split J = ⌊θn⌋ gives
Theorem 1 for √q > Φ(p) = min_θ max(2^{1+5/(1−θ)}, 3ep/(θ−½)), which strictly contains the Sawin–Shusterman
range and gains one power of p for p = 5, 11, 13, 101 (lead-checked bookkeeping, numerics recomputed).

- `summary.md` — audited summary with status tags (what the lead checked, what rests on a referee).
- `cohomology-review.md` — Prop 1, Lemmas 1–3 (étale cohomology): two fillable gaps, minor points, proposals.
- `elementary-review.md`, `scripts/`, `*_output.txt`, `retune_output.txt` — §1, §4–5, numerics, re-tuning.
- `feedback-draft.md` — draft message to the author; **not sent**, pending the repository owner's decision.
