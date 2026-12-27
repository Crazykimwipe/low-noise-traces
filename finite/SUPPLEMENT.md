# Finite reconstruction checks

## Reproduction and scope

Use CPython 3.12 with the standard library and assertions enabled. From the directory containing the sibling folders `checks` and `finite` run

```sh
python -B checks/verify.py
python -B finite/short_live.py
python -B finite/study.py
```

The first command checks the original nine test logs and regenerates the original simulation in a temporary directory. The second enumerates marked sources and arbitrary inputs for Live and compares intermediate estimates with Vote. The third reconstructs the four CSVs in memory and compares them with the supplied files. With the manuscript source available, `python -B finite/study.py --table trace-tests.tex` checks both trial-file digests, both summary CSVs, all 20 paired and 29 original simulation rows below, and the three printed rows without running the simulation. Only `--write` replaces the four CSVs. No installation, web access, laboratory input or external dataset is needed.

The primary algorithm is **Live**, implemented by `finite/live.py`. The fixed-denominator **Vote** remains available for comparison. `finite/REPLAY.txt` records the local Live checks. All data concern digital strings. The tests exercise finite implementations, including code paths outside the sufficient condition. They establish neither the asymptotic bounds nor the behavior of any physical channel. Python uses arbitrary-precision arithmetic. Timings are excluded.

| File | Unit of observation | Rows |
|---|---|---:|
| `legacy.csv` | Original trial and method, in original order without timing | 14,960 |
| `legacy-summary.csv` | Original setting | 29 |
| `paired.csv` | Trial and input construction at length 150 | 24,000 |
| `summary.csv` | Setting and input construction at length 150 | 60 |

Rows in `legacy.csv` regenerate the original non-timing digest `c2987101a3f6b0bdd4e1cc98ac22d1d07226d27a428bdb9fbdeed21341e019d4`. Hash the comma-separated data, skipping the header, with a single LF after every row. The 8,000 U rows of `paired.csv` reuse length-150 trials from the original experiment. The original and paired tables must not be pooled.

## Sources, marks and scoring

Setting indices and trial indices start at zero. The seed is $810006+10000g+i$ for setting $g$ and trial $i$. All original settings, in order, are below. Within each range of IDs move from left to right through the listed probabilities. D, I and M denote deletion, insertion and mixed noise.

| IDs | $n$ | $q$ | Copies | Channel | $p$ | Trials per rate |
|---|---:|---:|---:|---|---|---:|
| 0–3 | 150 | 4 | 2 | D | .002, .005, .010, .020 | 400 |
| 4–7 | 150 | 4 | 3 | D | .002, .005, .010, .020 | 400 |
| 8–11 | 150 | 4 | 2 | I | .002, .005, .010, .020 | 400 |
| 12–15 | 150 | 4 | 3 | M | .002, .005, .010, .020 | 400 |
| 16–19 | 150 | 4 | 5 | M | .002, .005, .010, .020 | 400 |
| 20–22 | 1024 | 2 | 2 | D | .0005, .001, .002 | 120 |
| 23–25 | 1024 | 2 | 3 | D | .001, .002, .005 | 120 |
| 26–28 | 1024 | 2 | 3 | M | .0005, .001, .002 | 120 |

`checks/trace_bench.py` draws uniform digits with `Random(seed).choices`. It visits copies first and positions second. Every slot is marked independently with probability $p$. A deletion emits nothing. An insertion emits an independent uniform letter before the original. A mixed mark chooses equiprobably among a deletion, such an insertion and substitution by a uniform different letter. Thus the mixed simulation includes substitutions, whereas one of the threshold examples considers an equal mixture of just deletions and insertions. All simulations take $b=1$.

In the extension each original length-150 trial supplies three inputs.

- **U** uses all 150 uniform digits.
- **P** keeps the first 149 digits and appends zero. This is the unshaped comparison at the same message count as S.
- **S** applies `Shaper.encode` to those same 149 digits, with one full block and no free suffix. Every output is inverted and checked, and its actual run score is checked against the threshold.

The joint experiment first draws U and then a single list of edit events for each copy. It replays this list on all three inputs, including the same insertion letters. For a substitution it keeps the same rank among the three alternatives in increasing order after excluding the current source letter. This preserves uniformity for each input. The U source, observed strings and mark positions must agree exactly with `trace_bench.channel`. No trial is filtered by the premise.

The score is **exact recovery of the transmitted 150-digit word**, with no side information about the source construction, payload or flags. In particular P does not benefit from correcting a known last digit. Both P and S carry 149 digits. Comparisons with U also change the rate. No decoder uses a codebook membership check. A different word with the correct length is called `substitute` in the CSV even when the physical operation was a deletion. No answer is `erasure` and a returned word of another length is `wronglength`.

### Finite choice of threshold

Each full tile has length $2L$, with $L=2H+1$. Its last $L$ digits must have no nonempty proper border for a good tile. For the one-block carry construction, $k=1$ and all $4^{149}$ message values are used as ranks beginning with zero. The threshold is the smallest integer $z$ for which $A(s,0,z)\ge 4^{149}$. Counts refer to all **admissible** words. The actual S image is the first $4^{149}$ ranks, with fraction exactly $1/4$ of ambient words. Sampling uniformly from the whole admissible set would be a different experiment.

| Channel and copies | $H$ | $s$ | Good suffixes | Score power | $z$ | Fraction at $z-1$ | Fraction at $z$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| D2, I2, M3 | 1 | 25 | 48/64 | 2 | 6 | .22655274 | .30948737 |
| D3, M5 | 2 | 15 | 720/1024 | 3 | 4 | .22882535 | .30867218 |

For $L=3$ a suffix is good precisely when its first and last digits differ. The exact threshold-6 fraction is $348451799113935/4^{25}$. The finite encoder uses the counting rule in the paper. Its threshold is determined by the number of available ranks before any channel trials. It does not use the conservative asymptotic block scale or the interval encoder.

### Decoders

In this supplement **Vote** uses `checks/trace.py:recover`. Every missing estimate and every rejected proposal still counts toward the fixed denominator $W$. A literal-prefix implementation in `direct_vote` must match this trie implementation, including on failure. `inspect` independently checks the sufficient condition on minimal intervals spanning $H+1$ consecutive marks in source order. Equal source positions in different copies count separately.

**Live** in the manuscript uses the same cuts, search, segment choices and tie rules. Only the outer vote changes. A nonempty list of proposals must agree by a strict majority of the proposals actually cast. No proposal means no estimate. A mixed segment still requires a strict majority of all copies. Every genuine target under the premise already receives more than $W/2$ identical correct proposals, so the same induction applies. Outside the premise fewer votes can give an answer, including an erroneous answer. This comparison measures sensitivity to the outer vote. It does not optimize a threshold on the test data.

The comparison methods reported below use the same reads and do not receive $n$.

- D2 uses a shortest common supersequence (SCS) of the pair. The full suffix longest-common-subsequence table lets us extend an optimal supersequence by the smaller next letter on a tie, yielding the lexicographically first SCS.
- I2 uses a longest common subsequence (LCS) of the pair. At unequal heads with equal remaining lengths, skip the first read's current character. In both pair controls, take matching heads together.
- D3, M3 and M5 use the most frequent current head, including an end marker. Ties favor the head first encountered in copy order. Advance every matching read, and halt when the end marker wins. This simple plurality rule can lose synchronization.

The pair controls use a quadratic table. Their exact recovery scores are compared without a time restriction. They do not estimate maximum likelihood. `check_pair_control` independently enumerates common subsequences on all 961 ordered pairs of binary words of lengths zero through four and checks both lengths. All D2 answers at length 150 are checked for equality with the previous banded SCS implementation.

The **original** controls are retained only in the legacy files. For deletion channels the previous head-alignment rule BMA uses the same tie rule but requests exactly $n$ digits, rejecting if the end marker wins early. The two-read deletion control `two_scs` uses known $n$ to restrict the DP diagonals. Its original short check in `checks/verify.py` enumerates all 3,969 pairs of binary words of length at most five and searches the dictionary of supersequences of length at most five. The original controls were run on the same reads as the vote.

### How to read the counts

The CSV preserves the original names `loose` for Live and `strict` for Vote. In `summary.csv`, `loose` and `loose_wrong` count exact and wrong same-length Live answers. The columns `correct`, `interior`, `terminal`, `length` and `wrong` describe Vote. The stage `interior` means all estimates at some group disappeared. The stage `terminal` means the final vote supplied no answer after all interior groups had at least one surviving estimate. The remaining stages have an answer and separate wrong-length from same-length errors. Thus `correct + interior + terminal + length + wrong = 400`. The premise column overlaps the correct column. `good` counts complete good source tiles, while `windows` counts greedy selected windows on the first *observed* trace, including an ignored final group. Only the former determines the run score. Prefix `total_` indicates a sum over all 400 trials.

Paired gain and loss fields record discordant exact-recovery outcomes. For example `gain_P` on an S row counts trials won by S and lost by P under the fixed-denominator rule. `loose_gain` counts trials won by Live and lost by Vote on the same input. If $a$ and $b$ are gains and losses among $N$ pairs, the estimated difference is $(a-b)/N$ and its paired sample standard error is
$\sqrt{(a+b-(a-b)^2/N)/(N(N-1))}$.
These summaries are descriptive. The original seeds have already been examined. This is a reanalysis with matched noise.


## Main table and implementation

The manuscript aggregates settings 0–19 by channel, with U, P and S included once each. The 24,000 inputs are 8,000 matched triples. In deletion trials, 4,313 of 9,600 inputs satisfied the premise. Live returned 7,386 exact words overall, 1,246 answers of another length and 968 rejections. For insertion 2,213 of 4,800 inputs satisfied it, with 3,575 exact words, 617 wrong lengths and 608 rejections. For mixed noise 2,892 of 9,600 inputs satisfied it, with 6,590 exact words, 21 wrong lengths, 2,980 rejections and nine same-length errors. All nine occurred outside the premise. They involve only three seeds, each in all three arms, at M3 with .010 (950048 and 950308) and .020 (960267). There were no same-length errors in either one-sided model.

For D2 at .010, Live reconstructed 274 of 400 inputs in each of U, P and S. Against P, S gained eight and lost eight exact reconstructions. The quadratic SCS control recovered 375, 375 and 374 respectively. Shaping gives no consistent improvement across these short examples. The final column below records the separate comparison for Vote.

In `finite/live.py` the dictionary of each trie node has at most $q$ entries. It maps each next character to a child index. Prefix identity is checked by exact node index together with the trace cuts. The mixed inner vote compares substrings and requires more than $m/2$ equal ones. For every proposed segment, including the final segment, both the ordering and the length-difference tests precede substring extraction. No known source length is passed to the decoder. Optional `history` for the small tests materializes complete prefixes and can use quadratic resources. It is disabled during ordinary decoding.

## Exhaustive and adversarial checks of Live

`finite/short_live.py` uses binary inputs. The primary trie result must match the literal-prefix search in `finite/study.py`. The fixed-denominator replay in the new implementation must produce the same final output as `checks/trace.py` and the literal Vote. At every recorded target the code compares the entire prefix and cut tuple for each surviving Vote estimate with Live. Multiplicity of marked-slot explanations is retained.

- **Short sources.** All source words and all patterns with at most $H$ marked slots are checked, including every permitted emission on those slots. The bounds $(H,b,n_{\max})$ are $(1,1,5),(2,1,2),(1,2,3)$, with length starting at zero. Use $m=H+1$ for one-sided noise and $m=2H+1$ for mixed. Also include two-copy mixed inputs without marks through length five. This covers 22,896 cases.
- **First complete group.** At $H=b=1$ the first possible group fits in 11 letters. For all 256 binary length-11 source words admitting three greedy anchors, test every zero- or one-mark assignment and all permitted emissions for D2, I2 and M3. This gives 93,696 tests. An edit can destroy the group on the observed first trace.
- **Separated marks.** On `001001` repeated eleven times, choose one source position in $\{0,5\}$ and another in $\{60,65\}$. Enumerate copies and permitted emissions for D2, I2 and M3 at $b=1$. At least nine complete good tiles lie between the marks, so these 2,084 cases meet the premise.
- **Arbitrary read tuples.** The first trace is `0010` repeated twice followed by `001`. Try every second trace of lengths 0 through 12. Also take a first trace of `0010` repeated five times followed by `001` and replace its middle eleven letters in the second trace by every binary string of that length. Use D2, I2 and M3, duplicating the first trace as the third for M3. These 30,717 cases test output preservation without requiring a source explanation.

All 118,676 annotated cases were recovered correctly. Across the four sweeps, all 422,528 recorded nonmissing Vote estimates and all 123,459 non-rejected outputs were preserved. Live also returned answers in 11,716 arbitrary cases rejected by Vote. There is no designated ground truth for those answers. All counts in this subsection are separate from the simulation tables.

## Paired results at length 150

Entries with three counts are in U/P/S order. Each count uses the same 400 underlying seeds within the setting. “Wrong” counts only same-length errors, separately for the two vote rules. All other failures are rejections or incorrect lengths. The final pair of counts records gains/losses of S against P under Vote. See `summary.csv` for all stage and length counts, totals and comparisons.

| ID | Case | $p$ | Premise | Vote | Wrong | Live | Live wrong | Control | S vs P |
|---:|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| 0 | D2 | .002 | 372/372/372 | 391/391/394 | 0/0/0 | 395/395/396 | 0/0/0 | 400/400/400 | 3/0 |
| 1 | D2 | .005 | 264/264/267 | 352/352/357 | 0/0/0 | 364/364/368 | 0/0/0 | 394/394/394 | 9/4 |
| 2 | D2 | .010 | 90/90/95 | 252/252/250 | 0/0/0 | 274/274/274 | 0/0/0 | 375/375/374 | 9/11 |
| 3 | D2 | .020 | 11/11/11 | 85/85/87 | 0/0/0 | 126/126/121 | 0/0/0 | 335/335/331 | 14/12 |
| 4 | D3 | .002 | 376/376/376 | 399/399/399 | 0/0/0 | 399/399/399 | 0/0/0 | 400/400/400 | 0/0 |
| 5 | D3 | .005 | 250/250/250 | 383/383/383 | 0/0/0 | 391/391/391 | 0/0/0 | 390/390/388 | 4/4 |
| 6 | D3 | .010 | 69/69/69 | 298/298/295 | 0/0/0 | 344/344/346 | 0/0/0 | 367/367/371 | 12/15 |
| 7 | D3 | .020 | 3/3/3 | 104/104/101 | 0/0/0 | 168/168/169 | 0/0/0 | 300/299/300 | 15/18 |
| 8 | I2 | .002 | 357/357/360 | 391/391/392 | 0/0/0 | 395/395/398 | 0/0/0 | 400/400/400 | 1/0 |
| 9 | I2 | .005 | 267/267/270 | 364/364/361 | 0/0/0 | 376/376/373 | 0/0/0 | 398/398/398 | 2/5 |
| 10 | I2 | .010 | 100/100/107 | 260/260/261 | 0/0/0 | 299/299/295 | 0/0/0 | 392/392/391 | 14/13 |
| 11 | I2 | .020 | 9/9/10 | 83/83/88 | 0/0/0 | 125/125/119 | 0/0/0 | 384/384/383 | 14/9 |
| 12 | M3 | .002 | 324/324/327 | 380/380/374 | 0/0/0 | 388/388/388 | 0/0/0 | 353/353/354 | 2/8 |
| 13 | M3 | .005 | 175/175/179 | 317/317/314 | 0/0/0 | 361/361/360 | 0/0/0 | 255/256/255 | 8/11 |
| 14 | M3 | .010 | 31/31/33 | 185/185/196 | 2/2/1 | 274/274/269 | 2/2/2 | 103/103/94 | 22/11 |
| 15 | M3 | .020 | 1/1/1 | 37/37/43 | 0/0/0 | 95/95/101 | 1/1/1 | 11/11/13 | 7/1 |
| 16 | M5 | .002 | 318/318/318 | 394/394/395 | 0/0/0 | 400/400/399 | 0/0/0 | 386/387/386 | 2/1 |
| 17 | M5 | .005 | 102/102/102 | 311/311/316 | 0/0/0 | 368/368/366 | 0/0/0 | 259/258/262 | 13/8 |
| 18 | M5 | .010 | 10/10/10 | 133/133/133 | 0/0/0 | 266/267/268 | 0/0/0 | 90/88/97 | 14/14 |
| 19 | M5 | .020 | 0/0/0 | 5/5/4 | 0/0/0 | 43/43/48 | 0/0/0 | 14/12/9 | 1/2 |

Under Vote at D2 and .010, S gained nine and lost eleven exact reconstructions against P. The difference is −0.50 percentage points with a paired standard error of 1.12 points. The same result holds against U on these seeds. A smaller run score can coexist with nearly the same observed window count. Specifically, sums of $S(x)$ changed from 4,260 for U to 1,743 for S, while greedy windows changed from 13,637 to 13,722. Source tiles and greedy trace windows are different objects.

The 24,000 arm observations contain 9,418 premise-true cases. Both vote rules recovered every one. Across arms and rates, the fixed rule returned 15,391 correct words, rejected 6,777 times before the end and 886 times at the terminal vote, and returned 941 wrong-length and five wrong same-length answers. Live preserved **every non-rejected output word**, including wrong ones. It produced 2,160 additional correct answers and four additional wrong same-length answers. These totals check the partition and do not represent a common channel error rate.

The preservation holds on arbitrary input, without assuming the premise. At the initial boundary the estimates agree. Whenever the original winner exists, all of its more than $W/2$ supporting predecessor estimates are retained by induction and make unchanged proposals. Filling missing estimates cannot defeat this majority, even with the full denominator. Thus only originally missing answers can change. Each new output may still be wrong outside the premise.

### The two original same-length errors

Both occurred on M3 at .010, tracking U in `paired.csv` and the original anchor method in `legacy.csv`. Indices below are zero-based. In each case two copies change one source position to the same wrong letter. The one-position interval has two marks, beyond $H=1$. All other output positions agree with the transmitted word.

| Trial | Seed | Mark count | Read lengths | Copies with matching substitutions | Position | Original → decoded |
|---:|---:|---:|---|---|---:|---|
| 42 | 950048 | 9 | 150, 150, 148 | 0, 1 | 140 | 0 → 2 |
| 302 | 950308 | 4 | 150, 150, 149 | 0, 2 | 20 | 3 → 2 |

For seed 950308 the second copy is completely untouched. The other two copies agree on a false letter. With S the original vote rejects seed 950048 and on seed 950308 changes 1 to 3 at position 20. The following example replays the U failures from the directory containing `finite`.

```python
from finite.study import noise, transmit, recover
for seed in (950048, 950308):
    x, tape = noise(seed, 3, .01, "mixed")
    reads = transmit(x, tape)
    y = recover(reads, "mixed")
    assert y is not None and len(y) == len(x)
    print(seed, tape, list(map(len, reads)))
    print([(j, a, b) for j, (a, b) in enumerate(zip(x, y)) if a != b])
```

## Original simulation, complete table

Here the source is always uniform. IDs 0–19 have length 150, alphabet size four and 400 trials. IDs 20–28 have length 1,024, alphabet size two and 120 trials. “Reject” includes all stages. “Length” and “Wrong” are respectively wrong-length and wrong same-length answers. The original study left out controls marked by a dash. New controls for all five length-150 cases appear above. The binary longer runs simultaneously change alphabet and rates, so comparisons to the shorter quaternary runs cannot isolate a length effect.

| ID | Case | $p$ | Premise | Vote | Reject | Length | Wrong | BMA | SCS |
|---:|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| 0 | D2 | 0.002 | 372 | 391 | 7 | 2 | 0 | 299 | 400 |
| 1 | D2 | 0.005 | 264 | 352 | 28 | 20 | 0 | 190 | 394 |
| 2 | D2 | 0.01 | 90 | 252 | 105 | 43 | 0 | 79 | 375 |
| 3 | D2 | 0.02 | 11 | 85 | 250 | 65 | 0 | 27 | 335 |
| 4 | D3 | 0.002 | 376 | 399 | 0 | 1 | 0 | 400 | — |
| 5 | D3 | 0.005 | 250 | 383 | 14 | 3 | 0 | 390 | — |
| 6 | D3 | 0.01 | 69 | 298 | 88 | 14 | 0 | 367 | — |
| 7 | D3 | 0.02 | 3 | 104 | 252 | 44 | 0 | 300 | — |
| 8 | I2 | 0.002 | 357 | 391 | 6 | 3 | 0 | — | — |
| 9 | I2 | 0.005 | 267 | 364 | 26 | 10 | 0 | — | — |
| 10 | I2 | 0.01 | 100 | 260 | 99 | 41 | 0 | — | — |
| 11 | I2 | 0.02 | 9 | 83 | 256 | 61 | 0 | — | — |
| 12 | M3 | 0.002 | 324 | 380 | 20 | 0 | 0 | — | — |
| 13 | M3 | 0.005 | 175 | 317 | 82 | 1 | 0 | — | — |
| 14 | M3 | 0.01 | 31 | 185 | 212 | 1 | 2 | — | — |
| 15 | M3 | 0.02 | 1 | 37 | 362 | 1 | 0 | — | — |
| 16 | M5 | 0.002 | 318 | 394 | 6 | 0 | 0 | — | — |
| 17 | M5 | 0.005 | 102 | 311 | 88 | 1 | 0 | — | — |
| 18 | M5 | 0.01 | 10 | 133 | 267 | 0 | 0 | — | — |
| 19 | M5 | 0.02 | 0 | 5 | 395 | 0 | 0 | — | — |
| 20 | D2 | 0.0005 | 116 | 120 | 0 | 0 | 0 | 80 | 120 |
| 21 | D2 | 0.001 | 94 | 117 | 1 | 2 | 0 | 49 | 119 |
| 22 | D2 | 0.002 | 44 | 106 | 9 | 5 | 0 | 22 | 117 |
| 23 | D3 | 0.001 | 71 | 120 | 0 | 0 | 0 | 120 | — |
| 24 | D3 | 0.002 | 19 | 113 | 6 | 1 | 0 | 118 | — |
| 25 | D3 | 0.005 | 0 | 81 | 24 | 15 | 0 | 96 | — |
| 26 | M3 | 0.0005 | 101 | 119 | 1 | 0 | 0 | — | — |
| 27 | M3 | 0.001 | 58 | 108 | 12 | 0 | 0 | — | — |
| 28 | M3 | 0.002 | 10 | 92 | 27 | 1 | 0 | — | — |


## Domains and evidence for the nine original checks

The script names below refer to `checks/`. Each has a corresponding `.log` file verified by `checks/verify.py`. Counts use the stated unit within each test. They must not be added across suites. In particular, the two short-observation sweeps cover the *same* 85,644 tuples, the two voting tests have intersecting short inputs, and different encoding tests share word domains.

### Voting

**test_trace.py.** This test and the next one exercise Vote. The exhaustive part visits every binary word of lengths 1 through 7 and every marked slot. There are two copies for deletions and insertions and three for mixed noise. Replacements at the marked slot are the empty word for deletions, a single extra binary digit on either side of the original for insertions, and every binary word of lengths 0 through 2 for mixed noise. Duplicate replacements at one slot are removed. All 44,602 cases meet the premise and reconstruct correctly.

With seed 817 the same script cycles through the three channels on 1,000 longer trials, using two, three or four copies for one-sided noise and three, five or six for mixed. It chooses $b$ from the list $(1,1,2,3)$, and binary or quaternary sources. For $V=2L+b$ and $J=6(2W+H+7)V$ it uses length $2J+4V+1$ with three clusters of $H$ slots, sampled without replacement in windows of $3V$ positions at offsets $0,J,2J$. It verifies the premise before checking reconstruction. All 1,000 cases exercised more than one complete group. A separate deliberately invalid case, two copies of `110` from `0110` with the first position deleted twice, shows that agreement alone need not imply recovery.

**trace_checker.py.** The second implementation works with explicit prefixes. It enumerates 179,758 marked-source cases for $b=1$, lengths 0 through 8 at $H=1$ and 0 through 3 at $H=2$, with zero to $H$ marks. It uses $m=H+1$ for one-sided and $m=2H+1$ for mixed noise, and all permitted binary emissions at these slots, including unchanged ones. The 20,255 boundary cases use four strings in `seams` (lengths 24, 24, 38 and 69) for a one-slot sweep and `000011` repeated ten times for a two-slot sweep. Those tests include simultaneous marks in different copies. Another 600 clustered cases with seed 3141592 cover both alphabets, $b$ in $\{1,2,4\}$, two through eight copies excluding $H=0$, and five instances per combination per channel. They alternate random words with words having a good tile at every position of the tile grid. The second implementation checks 200,613 cases in total. Its logs count intermediate votes as well as outcomes. A missing intermediate estimate need not prevent final success.

### Counting and arithmetic

**shaping.py.** For binary D2, $n=12$, the script ranks and unranks all 3,072 allowed words, and encodes and recovers all 2,048 messages. Seed 721 supplies 300 messages in each row below, with a single deletion on the first copy as an additional check after encoding. The finite rank construction checks capacity using the largest possible carry, starting at $Q/q-1$ and updating by $\lfloor((u+1)Q-1)/G\rfloor$. Each row includes an inverse test.

| $n$ | $q$ | Case | Tiles/block | Blocks | Budget |
|---:|---:|:---|---:|---:|---:|
| 150 | 4 | D2 | 25 | 1 | 6 |
| 150 | 4 | D3 | 15 | 1 | 4 |
| 150 | 4 | M3 | 25 | 1 | 6 |
| 150 | 4 | M5 | 15 | 1 | 4 |
| 240 | 2 | M3 | 10 | 4 | 21 |
| 549 | 4 | D3 | 9 | 6 | 10 |

**interval.py.** With D2 and triples $(n,q,s)=(6,2,1),(6,3,1),(6,4,1),(12,2,2),(13,2,1)$ the script checks injectivity and compares every inverse to the image dictionary. The totals are 7,443 messages and 17,177 candidate received words. For the six configurations above plus $(1033,3,\mathrm{M3},7)$ and $(2101,2,\mathrm{I2},14)$, with tuples giving length, alphabet, channel and block size in tiles, seed 534971 supplies 100 cases per setting including constant words. All 800 paths have independent large-integer endpoint checks. The finite interval threshold is chosen using the sufficient inequality on product size, so its budgets can differ from the rank encoder. For example, the length-240 budget becomes 26.

For the denser D2 variant, the quadruples $(n,q,L_*,s)$ are $(6,2,1,1),(6,3,2,1),(6,4,1,1),(12,2,3,2),(12,2,12,1)$ for exhaustive sweeps. They give 11,431 messages. Every output is also checked, with 1,650 words outside the image. The three longer settings $(150,4,2,25),(240,2,4,10),(2161,3,7,30)$ use both extreme inputs and 100 random messages each. Across 11,737 paths there are 4,264 refills spanning the padding boundary.

**independent_interval.py.** This implementation counts completions by subtracting intervals of excluded ranks. It uses $(q,n)=(2,2),(2,5),(2,8),(2,10),(3,6),(4,5),(7,4),(2,65),(3,71),(7,70)$. For $N=q^n$, $c=\lfloor N/n^2\rfloor$ and $t$ the largest power of $q$ at most $c$, it tries no exclusions or one half-open interval $[1,t)$, $[N-t,N-1)$ or $[\lfloor N/3\rfloor,\lfloor N/3\rfloor+c)$. The 40 configurations include repeated languages when an excluded interval is empty. The short sweeps check 6,000 messages and 21,880 candidate outputs. Seed 913265 supplies longer tests with 192 round trips. Counters include zero-digit refills and positive-mass branches rounded down to zero.

### Transfer, witness search and differential checks

**test_transfer.py.** All binary words of each indicated length are considered. Every slot may be unchanged, or may undergo the specified unit operation. For insertion the extra bit can be on either side of the source bit. All slots lie within a single short neighborhood, so the total number of changes must be less than $m(d+1)$. Tuples of reads are ordered. For every feasible tuple the automaton language is compared with direct enumeration, and the returned common word is checked against every compatible source.

| $n$ | $m$ | $d$ | Deletion tuples | Insertion tuples |
|---:|---:|---:|---:|---:|
| 4 | 2 | 1 | 350 | 5,022 |
| 3 | 2 | 2 | 130 | 6,468 |
| 3 | 3 | 1 | 888 | 72,786 |

These six settings contain 85,644 tuples, 13,932 of them admitting more than one source. With seed 52818441, two repetitions for each direction and $(m,d)=(2,0),(2,1),(3,1)$ add twelve separated examples over four letters. Each has five clusters separated by $B+4$ tiles in the transfer parameters, with $m-1$ marks per cluster except $m$ in the center when $d=1$. The largest length is 6,380 and the largest observed layer width is 457. The same seed stream supplies 200 examples at length 150 with two copies, $q=4$, and zero to three total deletions for the differential single-deletion interface. These examples omit worst-message shaping.

**helly.py.** A second witness implementation repeats the six observation domains and reports up to seven compatible sources per tuple. Separately, it checks 17,928 families at $(n,q)=(2,3),(3,2),(4,2)$, both directions and $d=1,2$. It enumerates all nonempty families at $n\le3$ and sizes up to four at $n=4$. Other sizes use 100 samples each, seed 41508. Exact target-set intersections confirm 4,838 answers and 13,090 failure certificates. A score check compares greedy and optimal disjoint ordered slot groups with the interval score for tile length two, $(m,n)=(2,6),(3,4)$, every mark multiplicity and good-tile mask, and $B=0,1,2$. Greedy and optimal slot counts agree on 20,568 tests and exceed the interval count in 188.

**check_vt_helly.py.** For $2\le q\le7$, $2\le n\le6$ and every length-$(n-1)$ word, it tries all $q$ letters and $n$ insertion positions. The 1,275,276 placements check the differential syndrome increment and uniqueness of the resulting word for a fixed increment. Equal resulting words from multiple placements are allowed. A separate search compares all nonempty binary families with direct feasibility for $n=1,2,3$, $0\le d\le n$ and both directions, totaling 2,142 instances.

**boundary.py.** At $n=m=q=2$ and $d=0$ this check includes infeasible tuples. Deletion reads have lengths 0 through 2 and insertion reads have lengths 2 through 4. Among 49 deletion pairs and 784 insertion pairs it accepts exactly 16 and 36 respectively, returning the unique source each time. All 781 remaining pairs are rejected. Another sweep tries all suffix differences and right boundary values for $(q,L)=(2,3),(3,3),(4,3),(2,7),(3,7)$. Across 7,170 assignments, varying the boundary leaves the anchor decision unchanged.
