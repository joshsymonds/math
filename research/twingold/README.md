# Lichtman, "A short proof of the twin prime and Goldbach conjectures over F_q[T]" (Hexagon 2612.01398v1) — review in progress

Status (13 Dec 2026): **two independent AI referee reports, NOT yet audited by the session lead; nothing here
is a claim of this project.** The paper is unrefereed (6 pp, 12 Dec 2026, "developed over several discussions
with GPT 6.0–6.2 Astra"). Our aim is to check it line by line and, if the proof survives, to see how far its
q-threshold q > (600ep)² can be lowered by re-tuning the divisor split J = ⌊θn⌋.

- `cohomology-review.md` — Prop 1, Lemmas 1–3 (étale cohomology). Verdict as written by the reviewer: no fatal
  error; two fillable gaps (G1, G2); minor points; Prop 1 is not what sets the q-threshold.
- `elementary-review.md`, `scripts/`, `*_output.txt`, `retune_output.txt` — §1, §4–5 (elementary parts,
  Pellet, Lemma 3 arithmetic), numerical sanity checks over small F_q, and the re-tuning computation.
  May be incomplete at the time of this commit (reviewer still running).

Known external context: Sawin–Shusterman (Annals 2022) prove the same for q > 685090 p²; Gou–Wang–Xu
(arXiv 2611.18825) for every odd prime power q > 10^200. An audited summary will replace this file.
