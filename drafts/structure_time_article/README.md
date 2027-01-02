# Article draft: structure time of magnetic suspensions in a rotating field

Temporary folder for the draft of the article on the relaxation of the structure
(sweeps in lambda and phi, with and without hydrodynamic interactions).

- `v6/main.tex`, `v6/main.pdf`: sixth version, from the authors' review of the fifth:
  physical meaning of the constant of the spectrum (`scripts/long_delays.py`), the
  structure time against lambda in Table 2 instead of a figure, reading of the
  chi-square in the text, and ranges of all the data figures adjusted to the data.
  Its data figures and tables are in `v6/figures/`. Build with
  `cd v6 && latexmk -pdf main.tex`.
- `v5/main.tex`, `v5/main.pdf`: fifth version, from the authors' review of the fourth:
  results in the order of the figures, new figure of the order and lag, new fits
  against phi, chi-square defined, compact tables without errors of the fits, and
  the test of the contact reduced to a paragraph of the numerical method. Its data
  figures and tables are in `v5/figures/` (`fit_numbers.txt` has the errors of the
  fits). Build with `cd v5 && latexmk -pdf main.tex`.
- `v4/main.tex`, `v4/main.pdf`: fourth version: parameters of the
  four sweeps (lambda, phi, alpha, and lambda at phi = 0.30) stated sweep by
  sweep, the authors' review of the third version (sections 2.3 to 2.6), the
  magnetization time (definition, isolated dipole, comparison with the structure
  time in the three sweeps), the sweep in alpha, the table of the times at
  phi = 0.15 and 0.30 against lambda with HI, and the test of the stiffness of the
  contact (section 6.8).
- `v4/appendix_A_derivation.tex`, `.pdf`: detailed derivation of Appendix A (isolated
  dipole: Fokker-Planck equation, expansion in spherical harmonics, correlation
  function and time). Its numbers and figures come from
  `scripts/isolated_dipole_derivation.py` (`--figure` for the figures).
- `v3/main.tex`, `v3/main.pdf`: third version: the second with the
  authors, the abstract, the periodic images in the schematic of the system, and
  filled symbols in all data figures (arrows mark the times that are lower
  bounds). Build with `cd v3 && latexmk -pdf main.tex`.
- `v2/main.tex`, `v2/main.pdf`: second version, in the Elsevier `cas-dc` class
  (formulation, metrics, numerical method, validation, results and discussion;
  abstract, introduction and conclusions left to the authors). Build with
  `cd v2 && latexmk -pdf main.tex`. The class files `cas-dc.cls` and
  `cas-common.sty` (els-cas-templates 2.4, LPPL) are in `v2/` and `v3/`. The class also
  needs the packages `balance`, `footmisc`, `makecell`, `moreverb`, `multirow`,
  `stfloats`, `wrapfig`, `xstring` and `comment`; without the Charis font the
  text falls back to Latin Modern.
- `main.tex`, `main.pdf`: first version (article class).
- `scripts/make_figures.py`: makes the data figures and tables of the current version,
  in `v6/figures/`, from `data/` (`--contact` adds those of the test of the contact).
  The files of the previous versions stay in `v5/figures/` and `figures/` (needs Python 3 with NumPy,
  SciPy and Matplotlib).
- `scripts/long_delays.py`: autocorrelation at delays up to 25 for lambda >= 4.56,
  written to `data/long_delays.dat` (reads the outputs of the campaign, which are only
  on the machine where it ran).
- `scripts/schematics.py`: makes the schematic figures `figures/schematic_*.pdf`.
- `scripts/isolated_dipole_table.py`: writes `data/isolated_dipole_alpha.dat`, the
  times, order and lags of an isolated dipole against alpha (uses the analysis
  scripts of `campaigns/tau_M_lambda_rotating`).
- `data/`: tables copied from `campaigns/tau_M_lambda_rotating` (lambda from 1 to 5
  at phi = 0.15, phi from 0.05 to 0.30 at lambda = 3, and alpha from 1 to 15 at
  lambda = 3, phi = 0.15, with and without HI, and lambda from 1 to 5 at phi = 0.30
  with HI, `*_lambda_B17_hi_phi030`, and the test of the contact without HI,
  `*_contact_soft_B17_nohi` and `*_contact_stiff_B17_nohi`, with the overlaps of
  each case in `contact_overlaps.dat`; `relaxation_*`, `components_*` and
  `magnetization_*` from `analysis/` of each sweep),
  pair distribution functions (`data/pair/`) and the results of the validation
  cases of the magnetization and of the complex susceptibility (`data/validation/`).

To rebuild everything:
`python3 scripts/isolated_dipole_table.py && python3 scripts/make_figures.py && python3 scripts/schematics.py && (cd v6 && latexmk -pdf main.tex)`.
