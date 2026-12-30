# PC-15763: fraction of Coulomb local minima that flow to the logarithmic-energy ground state, N = 10..150

Physics Commons problem PC-15763. Numerical study, partial result. It does **not** settle the large-N law.

## Definitions
* E1 = sum 1/r_ij, E0 = -sum ln r_ij on the unit sphere, minima identified up to O(3) x S_N (by energy, tol 1e-8, and sum of pair distances, tol 2e-6).
* Descent map Phi0: Riemannian gradient flow of E0 (Dormand-Prince 5(4), rtol 1e-8, until max gradient < 1e-6, then L-BFGS polish). Plain L-BFGS from the same start is reported for comparison.
* f(N) = equal-weight fraction of the catalogued E1 minima whose endpoint has the lowest E0 found (flow, independent random search, and the Zenodo catalogue 10.5281/zenodo.17923310).

## Catalogues
* N = 10..150: random starts (seed 20261229), doubled until singletons <= 1% of minima or 160,000 starts.
* N = 60..150: completed by perturbation search (move one point, descend; half of the parents from the newest eighth) until a round adds <= 1% new minima, at most 30 rounds (only N = 145 hit the limit, at 1.3%).
* **Still incomplete at large N**: 7,509 minima at N = 149 against 11,766 quoted by Amore, Figueroa and Ramos (arXiv:2512.12416).

## Results (tables: results/fraction.csv, results/extra.txt, results/fits.txt; figure: results/fraction.png)
1. For N = 10..150, f < 1% under the flow only at N = 29 (0 of 1), 120 (2/306) and 122 (4/426).
2. **N = 29:** 1,000,000 random starts find a single Coulomb minimum; its E0 flow ends at a true local minimum (no negative Hessian eigenvalue; perturbations return) 1.11e-4 above the log ground state. So f(29) = 0 for this catalogue.
3. The lowest Coulomb minimum does not flow to the lowest log minimum at N = 29, 56, 66, 74, 78, 86, 116, 148.
4. The descent map matters configuration by configuration (N = 100..150: 15.4% of minima end elsewhere under L-BFGS) but little in aggregate (L-BFGS reaches the ground state 5.4% more often: 5,749 vs 5,455).
5. Completing the catalogue (38,456 -> 73,373 minima for N = 100..150) raised f at 40 values of N and lowered it at 9, so enlarging the catalogues this far did not push the large-N level below what random starts gave. The catalogues remain incomplete, so this says nothing about the minima still missing.
6. N <= 150 does not decide between exponential and power-law decay: f is non-monotone, the power law is ahead in AIC by 4.0 and 4.8 for N >= 30, 50 and by 3.1 and 1.0 for N >= 70, 90, and for N >= 110 the fitted trend is upward. Number of minima and number reaching the ground state both grow roughly exponentially (slopes depend on the fit window).

## Limitations
Numerical, not certified. Catalogues are lower bounds at large N. The "ground state" is the lowest found. Fits use unweighted least squares on ln f with correlated, strongly fluctuating data; their error bars are not meaningful confidence intervals.

## Reproduce
    gcc -O3 -march=native -fopenmp -o sphmin src/sphmin.c -lm && cp sphmin sphmin_hop
    src/run_all.sh 10 150 160000 160000     # random-start catalogues + flow
    src/run_e0.sh 10 150                    # independent E0 search
    python3 -I src/zenodo_e0.py             # needs zenodo/LocalMinima.zip (CC BY 4.0)
    src/run_hop.sh 60 150                   # completion + flow
    python3 -I src/final.py && python3 -I src/extra.py
Python needs numpy, scipy, matplotlib. Roughly a day on 40 busy cores. Checks: check_output.txt, src/verify.py, src/saddle29.py.
