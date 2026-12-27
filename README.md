# Exact Reconstruction From a Few Low-Noise Traces
### Redundancy, Reliability and Deletion Codes

Naoki Yoshida, Kyushu Institute of Technology

[Read the 24-page preprint](low-noise-traces.pdf) | [Single-file LaTeX source](low-noise-traces-single.tex) | [Finite experiments](finite/SUPPLEMENT.md)

**Revision 9, research preprint for scrutiny.** The proof has not received external peer review or final author verification. Priority remains open.

## When does an extra check buy another order of reliability?

Read the same word through a fixed number m of independent deletion channels with deletion probability p. A given symbol disappears from every trace with probability p^m. The difficulty is that a decoder does not know the surviving positions.

Theorem 5.4 on page 16 relates this problem to ordinary deletion correction. Fix the alphabet size q, the number of traces m (both at least two), and a nonnegative integer d.

* At fixed length n, average error smaller than order p^(md) in the little-o sense as p tends to zero forces correction of every pattern of d deletions.
* Conversely, for sufficiently large n, a d-deletion-correcting code of density at least n^(-A) for fixed A admits average error at most K (n p^m)^(d+1) uniformly in p. The average uses uniform codewords. A separate regularity condition in the paper gives a per-word guarantee.

For two traces and d=1 this gives O(n^2 p^4). Constants can be very large. The result concerns error orders and leaves the general optimal redundancy for multiple deletions open. The insertion and mixed-error results have different hypotheses.

## Reproduce

Use CPython 3.12 with assertions enabled. The checks use only the standard library. The first command checks saved tables. The remaining commands regenerate the finite tests and simulation outcomes.

~~~sh
python -B finite/study.py --table trace-tests.tex
python -B checks/verify.py
python -B finite/short_live.py
python -B finite/study.py
~~~

The two datasets contain 14,960 legacy and 24,000 paired trial-method rows. These tests can reveal implementation errors and cannot establish a uniform asymptotic theorem. The finite study uses simulated symbol strings. The separate DNA storage decoder is a different project.

## Assistance

OpenAI Codex assisted with proofs, algorithms, writing and checks. Claude, Carbon, Helium and Neon contributed critiques and revision suggestions. Claude Opus prepared revision 9, including the degradation argument, the equivalence and new verification scripts.
