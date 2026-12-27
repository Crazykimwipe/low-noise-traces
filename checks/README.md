# Verification for the finite checks

The main reconstruction algorithm is **Live** in `../finite/live.py`. The earlier fixed-denominator algorithm **Vote** in `trace.py` remains a comparison method. The legacy simulations in this folder and their saved digest describe Vote. The manuscript's three-row table is computed from the matched trials in `../finite/paired.csv`.

From this directory use CPython 3.12 with assertions enabled. Only the standard library is needed.

```sh
python -B verify.py
python -B ../finite/short_live.py
python -B ../finite/study.py
```

With the manuscript source in the parent folder, `python -B ../finite/study.py --table ../trace-tests.tex` checks both original CSVs, both summary CSVs, the two complete simulation tables in `../finite/SUPPLEMENT.md` and all three manuscript rows. This shorter check uses saved data. Running the three commands above regenerates the test outcomes.

- `verify.py` compares nine text logs and the SHA-256 digest of all 14,960 original trial-method records, excluding the header and the final timing field. Join each remaining row with commas and terminate it with LF. This driver uses a temporary directory. To keep an independent copy of the 29-setting run, execute `python -B trace_bench.py my-results`.
- `test_trace.py` and `trace_checker.py` test Vote and the sufficient condition. `../finite/short_live.py` separately checks Live on short inputs and compares intermediate estimates and complete answers against Vote. `../finite/study.py` regenerates both the legacy records and the 24,000 matched observations with Live and Vote.
- `shaping.py` and `interval.py` check ranking, carries, endpoints, padding and inversion. `independent_interval.py` uses a separate representation of the language.
- `test_transfer.py` compares the automaton with direct enumeration and exercises a single-deletion syndrome interface without worst-message shaping. `helly.py` and `check_vt_helly.py` test family search and syndrome arithmetic. `boundary.py` includes infeasible read pairs and checks invariance of the tile suffix.

See `../finite/SUPPLEMENT.md` for the experimental domains, seeds, overlap and counts. `../finite/REPLAY.txt` records a local run of the Live checks. Python uses arbitrary-precision integers. The asymptotic time bounds in the manuscript refer to a word RAM.
