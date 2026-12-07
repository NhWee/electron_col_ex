# Results deck

The informal results talk (overview, theory, results, summary, backup) is a
Claude Slides artifact. This folder holds what regenerates its figures and
equation images, so the deck can follow the analysis when numbers change.

```bash
python src/compute_cross_section.py
python src/simulate_mumu.py
python src/pull_study.py            # 500 toys, ~5 min
python talk/make_figures.py         # writes talk/figures/ (gitignored)
```

or `make talk`, which runs only what changed. A single figure:
`python talk/make_figures.py lineshape`.

Style: talk palette (coral `#D63F34`, plum `#8E3B66`, orange `#D9822B`, warm
grey `#8A7F78`, navy `#14213D`, background `#F7F6F2`), Computer Modern for
all figure text and equations. Figures are drawn at 9-10 inches wide, 220
dpi, so tick labels come out at about 24 px on a slide at 900 px.

| Figure | Slide | Source |
|---|---|---|
| `eq_*` | theory | typeset here |
| `fig_isr_theory`, `fig_afb_theory` | theory | `compute_cross_section`, `simulate_mumu` models |
| `fig_channels` | cross sections | `data/processed/channel_consistency_check.csv` |
| `fig_lineshape` | lineshape fit | fitted here, as in README section 1 |
| `fig_budget` | error budget | README section 1 error-budget table (typed in) |
| `fig_closure` | closure tests | README sections 2 and 3 pulls (typed in) |
| `fig_pulls`, `fig_afb_pull` | pull study, backup | `data/processed/pull_study_toys.csv` |
| `fig_afb_result` | A_FB on simulation | fitted here from the seeded toy scan |
| `fig_afb_real` | A_FB on OPAL data | `src/afb_real_data.py` fit |
| `fig_summary` | joint fit | README results rows 5 and 10 (typed in) |

The "typed in" figures carry numbers from MadGraph5 runs, the error budget
and the joint fit; update them in `make_figures.py` together with the README.
