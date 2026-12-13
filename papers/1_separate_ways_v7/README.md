# Dark matter in a CPT-symmetric universe, version 7

This is version 7 of paper 1, under the title "Dark matter in a CPT-symmetric universe: a mass ceiling for
every invariant state, and corrected graviton-exchange rates". Version 6 stays in `papers/1_separate_ways_v6/`,
unchanged.

The paper proves that in a CPT-symmetric universe without inflation, right-handed-neutrino dark matter $N_1$
that crosses the bang freely, with no entropy released later, weighs at most 491.6 PeV: every CPT-invariant
state, mixed, non-Gaussian or entangled, makes at least as many particles as Boyle, Finn and Turok's
least-excited state. For every field of spin 0, 1/2 or 1 that crosses freely, the same inequality limits stable
particles to 703.2 PeV. Graviton exchange in the plasma makes $N_1$ at $1.20\times10^{-2}\,T^8/M_P^4$, a factor
1.41 below rates that count the Standard Model's Weyl fermions as Dirac ones. Section 5 and Appendix B set out
four treatments of quadratic gravity's spin-2 ghost.

## Files

- `Separate_Ways_v7.pdf`: the paper, 52 pages, in Elsevier's LaTeX class, built from `SEPARATE_WAYS_v7.md` by a
  script that is not in this repository.
- `SEPARATE_WAYS_v7_src.md`: the source as written, citing by key.
- `SEPARATE_WAYS_v7.md`: the same with the citations numbered and the reference list written, made from the
  `_src` file by `v7_refs.py`. Edit the `_src` file and rebuild this one.
- `fig_v6_occupations`, `fig_v6_rates`, `fig_v7_mass_cap` and `fig_v7_plasma_spectrum`, each as `.pdf` and
  `.png`: the four figures, drawn by `v6_figures.py` and `v7_figures.py` in the shared style of `v6_style.py`.
  `fig_v6_occupations_vac.npz` holds the occupation numbers of the massless vacuum, so that figure can be
  redrawn without solving the modes again.
- `v7_numbers_check.py`: the check described below.

The scripts behind the numbers are the `v6_*.py` and `v7_*.py` files in `checks/calc/`.

## Checking the numbers

From the repository root, with Python 3.12, numpy, scipy, sympy, mpmath and matplotlib, and for
`v7_floor_transfer.py` the Boltzmann code CLASS through its Python wrapper:

    python3 papers/1_separate_ways_v7/v7_numbers_check.py              # every claim
    python3 papers/1_separate_ways_v7/v7_numbers_check.py --selftest   # planted errors must fail
    python3 papers/1_separate_ways_v7/v7_refs.py --selftest            # so must planted citations

The check takes each number the paper quotes, runs the script that prints it, and fails if the number is not
in that script's output. It keeps each script's output in `v7_numbers_cache` in the system's temporary
directory, so a second run takes seconds.

Ten of the scripts take from minutes to hours, so the check reads their saved output from `checks/calc/logs/`
instead of running them: `v7_floor_transfer.py`, `v6_mass_smooth.py`, `v6_reheating_smooth.py`, `v6_hinf.py`,
`v6_mass_with_bath.py`, `v6_state_at_bang.py`, `v6_instant.py`, `v6_reheating_production.py`,
`v6_start_check.py` and `v6_quartic_decay.py`. It refuses a log if the script, or any `v6_` or `v7_` module the
script imports, changed after the log was made. A checkout gives every file the same time, so
`checks/calc/logs/SOURCES.sha256` records each script's hash as released, and a script that still has that
hash counts as unchanged. `v7_figures.py` draws Fig. B.1 from the histogram that `v7_plasma_spectrum.py` saves
in `checks/calc/logs/v7_plasma_spectrum_hist.npz`.
