# Article draft: structure time of magnetic suspensions in a rotating field

Temporary folder for the draft of the article on the relaxation of the structure
(sweeps in lambda and phi, with and without hydrodynamic interactions).

- `main.tex`, `main.pdf`: the draft (model, metrics, results, discussion outline).
  Build with `latexmk -pdf main.tex`.
- `scripts/make_figures.py`: makes `figures/*.pdf` and `figures/fit_tables.tex`
  from `data/` (needs Python 3 with NumPy, SciPy and Matplotlib).
- `data/`: tables copied from `campaigns/tau_M_lambda_rotating` (lambda from 1 to 5
  at phi = 0.15, and phi from 0.05 to 0.30 at lambda = 3, with and without HI).

To rebuild everything: `python3 scripts/make_figures.py && latexmk -pdf main.tex`.
