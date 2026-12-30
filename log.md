# Work log: PC-15763 (fraction of Coulomb minima on S^2 that flow to the log-energy ground state)

All times local (host clock), 2026-12-29.

- 02:25 Read the contribution guide (join.txt) and the problem bank. Chose PC-15763: no accepted or
  pending submission (gh issue search for "PC-15763" returned nothing), no experiment needed, purely computational.
- 02:33 Read arXiv:2512.12416 (HTML v1). Their Fig. 10 fraction uses an unspecified minimizer and a catalogue
  that is a lower bound. Data (log minima only) on Zenodo 10.5281/zenodo.17923310, CC BY 4.0.
- 02:36 Wrote src/sphmin.c (L-BFGS enumeration of E_s minima; Dormand-Prince gradient flow of E_0).
  Check: lowest E_1 found for N=12, 32, 72, 132 = 49.165253057629, 412.261274650529, 2255.001190974960,
  7875.045342797040 (agree with the standard Thomson tables).
- 02:38 Flow test, N=132, 64 minima: mean flow time 76.7, mean 1542 accepted steps; in 1 of 64 cases the
  gradient flow and plain L-BFGS end in different E_0 minima -> the descent map matters.
- 02:40 Incremental enumeration (offset + prior table) reproduces a single run: same minima, same hit counts.
- 02:41 Launched src/run_all.sh 10 150 160000 160000 (seed 20261229, 40 threads, nice 19).
- 02:47 Zenodo catalogue: energy convention E_0 = -sum log r confirmed; src/zenodo_e0.py computes the
  lowest catalogued log energy per N.
- 02:49 Launched src/run_e0.sh 10 150 (independent s=0 search, seed 777; 20000 starts for N<=100, 6000 above).
- 02:40-08:28 Random-start catalogues and flow, N = 10..150.
- 10:06 Catalogues at large N far below the paper's counts (N=149: 2,793 vs 11,766). Added perturbation search (`hop` mode).
  Test at N=140: moving one point, favouring recent parents, finds new minima much faster than moving 4-20 points.
- 10:24-19:34 Completion + flow, N = 100..150 (N=140 first skipped because a strategy-test file had the output name; rerun).
- 19:35-19:44 Same completion for N = 60..99. Flow tolerance check at N=150 (500 minima): no endpoint changed.
- 19:50 N = 29: f = 0 traced to a genuine second-lowest log minimum (src/saddle29.py); 1e6 starts give one Coulomb minimum.
- 19:55 A submission on the same problem (physics-commons #13888, 15:53 UTC, under review) claims exponential decay.
  This work was done independently of it; it was read only after all computations above except the final statistics.
- 20:00 Found that flow_140 still belonged to the 2,565-minimum test catalogue; reflowed all 3,231 minima and re-checked every N.
- 2026-12-30 Tightened wording before posting; contributor affiliation: Independent researcher.
