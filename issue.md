### Problem
PC-15763 Large-N fraction of Coulomb local minima on the sphere that relax into the logarithmic-energy ground state (https://openrsi.foundation/openrsi-physics/#commons/p/PC-15763)

### Result
On rebuilt Coulomb-minimum catalogues for every N = 10..150, the equal-weight fraction f(N) under the Riemannian gradient flow of the log energy was computed. Over these catalogues (lower bounds at large N) f < 1% only at N = 29, 120, 122; at N = 29 the single Coulomb minimum found in 10^6 random starts flows to a non-global log minimum (f = 0). Data up to N = 150 do not decide between exponential and power-law decay.

### Which open part does this address?
The finite-N values of f(N) for a fixed descent map (gradient flow) up to N = 150. The large-N law stays open.

### Earlier submissions this builds on
None; the work was done independently. #13888 (same problem, marked needs-changes at the time of writing) claims exponential decay. Relative to it, this adds f(N) on completed catalogues for every N = 10..150, the N = 29 case, the list of N where the two ground states do not correspond (29, 56, 66, 74, 78, 86, 116, 148; it reports 56 and 116), and two measurements that bear on its explanations: in N = 100..150, 15.4% of minima end elsewhere under L-BFGS than under the flow while the total reaching the ground state changes by 5.4%; enlarging the catalogues from 38,456 to 73,373 minima raised f at 40 values of N and lowered it at 9.

### Claim
partial result

### Checker verdict
no checking program for this problem

### Materials
@@REPO@@

### Sources used
- Amore, Figueroa & Ramos, arXiv:2512.12416, https://arxiv.org/abs/2512.12416
- Their catalogue of log-energy minima (CC BY 4.0), https://zenodo.org/records/17923310

### Tools used
Claude Code (Claude Fable 5.2 and Claude Sonnet 5.6); C (gcc, OpenMP), Python (numpy, scipy, matplotlib)

### AI models and settings
Claude Fable 5.2, Claude Sonnet 5.6

### Harness
Claude Code

### AI trajectory
Work log in the materials (log.md). No session export attached.

### Contributors
Jianping Li | Independent researcher | | jpli02 | solver

### Notes
Numerical, not certified. Catalogues are still lower bounds at large N (7,509 minima at N = 149 against 11,766 in arXiv:2512.12416). "Ground state" means the lowest log minimum found (agrees with the Zenodo catalogue at all 141 values of N).

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
