# Expected limits for a talk: the ABCD in the isolation vs |dphi| plane

Simple tools to plot the expected 95% CL limits of both channels, 2mu2e and 4mu, with the four-region ABCD in the
isolation vs |dphi| plane, at the LPC or on coffea.casa. Two files do the work:
- `talk_plots.py`: one function per plot.
- `make_talk_plots.ipynb`: a notebook that calls them.

A one-page table of the corrections and systematic uncertainties comes with them, as `systematics_table.tex` and its
compiled `systematics_table.pdf`.

## What the limits are

- **Source:** the data-driven limits of the systematics study (`sidm/studies/systematics`, `03_limits.ipynb`) on its
  latest inputs. These are the signal of `systematics_v4`, with the default corrections (including the DSA-muon scale
  factor) and the ten systematics of `systematics.yaml`. They live on EOS in
  `/store/user/scampbel/sidm_coffea_outputs/systematics_v4_limits_data/` (readable by everyone).
- **Background:** from data, $A_i = B_i \times \Sigma C / \Sigma D$, with signal-plane B, C and D at m_LJLJ >= 150 GeV.
- **Blinding:** signal-plane region A is never read. Every limit is expected only (Combine `--run blind`), and the tools
  check this for every set they read.
- **Two versions of the fit** (`method=`):
  - `"binned"`: the 8 m_LJLJ bins of the limits (edges 150, 200, 300, 400, 600, 800, 1000, 1500 and 2500 GeV). In
    2mu2e it carries the 20% per-bin shape uncertainty on region A. This is the default and the stronger version.
  - `"integrated"`: one m_LJLJ bin, the likelihood of AN Sec. 8.
- **Comparison set, "without":** the same limits from the uncorrected signal (generator weight only) with no signal
  systematics.
- **The limit grid:** 48 points per channel.
  - m_B: 200, 500, 800 and 1000 GeV (the masses with a model cross section).
  - m_Zd: 0.25, 1.2 and 5 GeV.
  - L_xy: 3, 30, 150 and 300 cm.

  The shortest lifetime (L_xy = 0.3 cm) is left out, as the group decided. m_B = 100 and 150 GeV have no model cross
  section; only the `every_mass=True` grids show them.
- **Note:** for 4mu, the method the group adopted on 2026-11-25 is the ABCD in the isolation-displacement plane
  (`sidm/studies/vr_abcd_4mu`). These tools show the isolation vs |dphi| ABCD in both channels.

| channel | version | excluded (of 48) | m_B 200 / 500 / 800 / 1000 GeV | best limit |
|---|---|---|---|---|
| 2mu2e | binned | 14 | 0 / 2 / 12 / 0 | 0.654 fb |
| 2mu2e | integrated | 3 | 0 / 0 / 3 / 0 | 3.77 fb |
| 4mu | binned | 17 | 0 / 5 / 12 / 0 | 0.276 fb |
| 4mu | integrated | 1 | 0 / 0 / 1 / 0 | 4.51 fb |

## How to make the plots

On coffea.casa or at the LPC (cmsenv CMSSW_17_0_0_pre4 with `PYTHONUSERBASE=.python_userbase`), open
`make_talk_plots.ipynb` in this folder and run it. Alternatively, from this folder, `python talk_plots.py` makes
everything.

The inputs are read over xrootd, so there is no processing and no grid proxy is needed:
- on coffea.casa, through `root://xcache/`, found automatically (the EOS door needs a grid proxy, which a coffea.casa
  session does not have);
- elsewhere, through `root://cmseos.fnal.gov/`.

`tp.use_inputs(path)` reads them from another place, for example a local copy of the folder. Only `plot_tools.py`
(in `sidm/studies/limit_plotting`) and the usual Python stack are needed, not the analysis code.

The functions, after `import talk_plots as tp` (each saves a PDF and a PNG under `plots/` and returns the PDF's path;
`tp.show(path)` displays it in a notebook):

| function | plot |
|---|---|
| `tp.brazil(fs, against="mass", mzd=1.2, lxy=30)` or `against="lxy", mzd=1.2, m_b=500` | One Brazil plot of one channel (`"2Mu2E"` or `"4Mu"`), against m_B or against L_xy. |
| `tp.channels(against="mass", mzd=1.2, lxy=30)` | 2mu2e and 4mu on one axis, each median with its ±1σ band. |
| `tp.predicted_mljlj(fs, mzd=1.2, lxy=30)` | The predicted region-A background per m_LJLJ bin ($B_i \times \Sigma C/\Sigma D$, its uncertainty hatched) with the signal of the four masses at their model cross sections, the figure of `sidm/studies/sr_mljlj`. |
| `tp.grid(fs, against="lxy")` or `"mass"` (`every_mass=True` for 100 and 150 GeV) | Brazil bands in every panel of the grid. |
| `tp.limits_vs_mass(fs)` | Every median against m_B on one axis. |
| `tp.exclusion_map(fs)` | sigma_limit/sigma_theory over the grid, the cells below 1 outlined. |
| `tp.kinetic_mixing(fs)` | The limits in the epsilon^2 vs m_Zd plane. |
| `tp.compare(fs, "binned_vs_integrated" or "with_vs_without", against="mass")` | Two sets on the Brazil grid, the second overlaid. |
| `tp.ratios(against="mass")` | Binned over integrated, and with over without the corrections and systematics, both channels. |
| `tp.excluded_per_mass()` | The points expected to be excluded, per channel, version and m_B. |
| `tp.make_all()` | Everything below: about 200 plots, the tables and the systematics table. |

Every plot function takes `method="binned"` (default) or `"integrated"`.

## What `make_all` writes

| folder | plots | what |
|---|---|---|
| `plots/overview/` | 20 | Per channel and version: the grids against L_xy and against m_B, every median on one axis, the exclusion map, the kinetic-mixing plane. |
| `plots/single/<channel>_<version>/` | 4 x 24 | One Brazil plot per panel, at slide size: `vs_mass_mzd*_lxy*` (12) and `vs_lxy_mzd*_mB*` (12). |
| `plots/channels/<version>/` | 2 x 24 | 2mu2e and 4mu on one axis, the same 24 panels. |
| `plots/predicted_mljlj/` | 24 | The predicted background with the signal, per channel and (m_Zd, L_xy). |
| `plots/comparisons/` | 13 | Binned vs integrated and with vs without the corrections and systematics (overlaid grids and ratios), and the excluded points per mass. |
| `plots/extra_all_masses/` | 4 | The grids against L_xy with every m_B. |
| `tables/` | | `expected_limits.csv` (every point, channel, version and set: median, ±1 and ±2σ, sigma_theory, their ratio, excluded or not) and `excluded_points.csv`. |
| `systematics_table.tex` / `.pdf` | | The corrections applied to the simulation, the ten systematic uncertainties with their sizes on the limit grid (median and largest, per channel, from the inputs of the limits), the signal simulation statistics, and the background (B, C, D in data, the prediction, the 2mu2e shape uncertainty). |

`plots/` and `tables/` are not in git: the tools make them. `systematics_table.tex` is in git. The repository keeps no
PDFs, so `tp.systematics_table()` compiles it where `pdflatex` exists; elsewhere, compile the `.tex` anywhere (it
needs only booktabs and array).
