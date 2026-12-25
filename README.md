# chemistry

aCSF calcium-fluoride equilibrium simulator, published at https://qv4rk.github.io/chemistry/.

The page is the Google Stitch lab-instrument screen, wired to a browser calculation that follows USGS PHREEQC v3 and the `phreeqc.dat` database. Visitors set calcium, fluoride, pH, and temperature. The page reports ionic strength, log IAP, log K(T), and the saturation index for fluorite (CaF2) and hydroxyapatite (Ca5(PO4)3OH).

## Included repositories

Both are git submodules:

| Path | Source | What it is |
| --- | --- | --- |
| `repos/phreeqc3` | https://github.com/phreeqc-dev/phreeqc3 | USGS PHREEQC version 3 source and databases, including `database/phreeqc.dat` |
| `repos/BrainSand` | https://github.com/gvazram/BrainSand | Cross-species RNA-seq analysis of the pineal gland calcification ("brain sand") program |

GitHub Pages does not check out submodules, so the files the page needs are copied into `data/`:

- `data/phreeqc.dat` and `data/phreeqc-phases.txt`: the database and the Fluorite and Hydroxyapatite phase definitions
- `data/brainsand/`: the BrainSand README and Figures 1-5

The page links to both submodules on GitHub.

## Fixed aCSF background

Na+ 145, K+ 3.0, Mg2+ 0.8, Cl- 125, HCO3- 24, total P 0.5 mmol/kgw. The visitor sets Ca2+ (mmol/L), F- (mg/L), pH, and temperature (C). Concentrations are entered on the PHREEQC mol/kgw basis.

Defaults: Ca 1.20 mmol/L, F 0.05 mg/L, pH 7.32, 37.0 C.

Status badges: UNDERSATURATED if SI < -0.1, EQUILIBRIUM if -0.1 <= SI <= 0.1, SUPERSATURATED if SI > 0.1.

At the default inputs, PHREEQC v3 gives fluorite SI -4.31 (undersaturated) and hydroxyapatite SI +4.72 (supersaturated). The browser solver matches those values to about 0.02 SI units across the slider ranges.

## Use the page

Open `index.html` through a local web server so the reference files can load:

```bash
git clone --recurse-submodules https://github.com/qv4rk/chemistry.git
cd chemistry
python3 -m http.server 8000
```

Then open http://localhost:8000/.

Identical inputs are cached in memory and in `localStorage`. The cache badge reads Computed Live or Served from Cache. Export CSV downloads the current result. Reset returns to the physiological defaults.

## GitHub Actions

`.github/workflows/phreeqc-acsf.yml` is a manual `workflow_dispatch` workflow with inputs `ca_mmol`, `f_mgl`, `ph`, and `temp_c`. It hashes the normalized inputs, returns the entry in `cache/results.json` when that set was already run, and otherwise builds PHREEQC from `repos/phreeqc3`, writes an aCSF `.pqi` file, runs it, and stores the saturation indices in `cache/results.json`.

The public page does not call this workflow. A static page cannot start `workflow_dispatch` without a GitHub token, and a token must not be placed in the page. The browser calculation is the visitor-facing solver.

## Check the calculation

```bash
node --check js/acsf-engine.js
node -e "const A=require('./js/acsf-engine.js'); console.log(A.solve(1.20, 0.05, 7.32, 37.0))"
```
