# NMME ENSO

ENSO forecast skill and index diagnostics from the North American Multi-Model
Ensemble (NMME), 1991–present: Niño-3.4 anomaly-correlation and MSESS skill by
model and lead, latest-forecast plumes, and — the part you are least likely to
find written down elsewhere — a worked-out procedure for computing the
**relative Niño-3.4 index** in forecast models. Verification reference is
ERSSTv5.

## Computing relative Niño-3.4 in models

The relative Niño-3.4 index ([L'Heureux et al.
2024](https://doi.org/10.1175/JCLI-D-23-0406.1)) subtracts the tropical-mean
(20°S–20°N) SST anomaly from the Niño-3.4 anomaly — removing the common
warming signal — and rescales so familiar amplitude thresholds keep their
meaning. The paper defines the scaling factor in observations; applying the
index to model forecasts requires extending it. The recipe used here:

1. Compute Niño-3.4 and tropical-mean anomalies against the **model's own**
   hindcast climatology (per model and start month, 1991–2020); difference
   them.
2. Scale by `f(model, start month, lead) = σ_obs(Niño-3.4) / σ_model(relative
   index)` over 1991–2020 starts — matching each model's relative-index
   variance to the observed Niño-3.4 variance, which also corrects model
   ENSO-amplitude biases (computed factors range ~0.5–2.3).
3. Estimate `σ_model` by pooling ensemble members and starts together
   (grand-mean pooling). **Do not** use the standard deviation of the
   ensemble mean: that shrinks with member disagreement, silently mixing
   forecast skill into a variance correction (worth −0.07 MSESS on average
   in our comparison).

The full derivation, the member-pooling evidence, and a worked example are in
**[docs/relative_nino34.md](docs/relative_nino34.md)**.

## Example output

Niño-3.4 anomaly-correlation skill, seven NMME models plus the multi-model
mean, by start month and lead (`scripts/skill.py`):

![Niño-3.4 anomaly correlation by start month](plots/skill/n34_ac_start.png)

Latest-forecast plume of the scaled relative Niño-3.4 index — members thin,
ensemble mean thick (`scripts/latest_forecast.py`; regenerated as new
initializations arrive):

![Relative Niño-3.4 seasonal forecast plume](plots/latest_forecast/n34r/seasonal/spread.png)

> **Known data issue:** IRI served two corrupt COLA-RSMAS-CESM1 ensemble
> members (2026-03 start, member 5; 2026-07 start, member 1) — flat or
> inverted trajectories inconsistent with the rest of the ensemble — reported
> upstream 2026-07-07 and still present in the archived data as of 2026-08-06.
> Neither start is part of the plume above (now at the 2026-12 init, whose
> members are clean); the defect resurfaces only if one of those two starts is
> replotted directly, e.g. via `--init-date 2026-07`.

## Quickstart

```bash
# 1. NMME SST zarr store — built by https://github.com/mktippett/nmme-zarr
export NMME_STORE_DIR=/path/to/nmme-zarr/data

# 2. ERSSTv5 monthly means from NOAA PSL — the same command bootstraps and
#    refreshes (-z: only re-download if PSL has a newer file; -R: keep its
#    timestamp). ERSSTv5 updates monthly; re-run before analyzing new forecasts.
dest=observations/ERSSTv5.sst.mnmean.nc
url=https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc
if [ -f "$dest" ]; then
    curl -L -R -z "$dest" -o "$dest" --fail "$url"
else
    curl -L -R -o "$dest" --fail "$url"
fi
export ERSSTV5_NC=$PWD/$dest

# 3. Run any script
mamba run -n pangeo-local python scripts/skill.py
```

### Updating for a new initialization

Once [nmme-zarr](https://github.com/mktippett/nmme-zarr) has appended the
new start to the store:

```bash
# 1. Refresh ERSSTv5 (the Quickstart step 2 command)
# 2. Regenerate the latest-forecast figures and latest_forecast_summary.md;
#    with no arguments the script uses the newest initialization in the store
mamba run -n pangeo-local python scripts/latest_forecast.py
```

No manual cache clearing is needed. The `cache/` loader is keyed on each
store group's S length, last start, and `last_updated` stamp, so a newly
appended (or re-fetched trailing) start triggers a recompute automatically.

## Scripts

| Script | Description | Notable args |
|--------|-------------|--------------|
| `latest_forecast.py` | Niño-3.4 (`n34/`) and relative Niño-3.4 (`n34r/`) plume figures (grid, compare, spread, spread-synthetic, mean; monthly/ + seasonal/ subfolders) from the local NMME zarr store, written to `plots/latest_forecast/<n34\|n34r>/<monthly\|seasonal>/`. Spread-synthetic draws 100 Gaussian scenarios from the historical MMM forecast-error covariance across leads (Barnston et al. 2015, *JAMC*, Fig. 9 — see Citation), a calibrated alternative to the raw (model-bias-dominated) ensemble-member spread. Also writes `latest_forecast_summary.md`: monthly/seasonal MMM anomaly tables for both indices, with each value's rank (1 = highest) among all MMM forecasts issued in the same calendar start month, 1991-present. A ninth n34r/seasonal-only figure, `n34r/seasonal/strength_probabilities.png`, is a grouped/stacked-bar ENSO strength-category probability chart by target season (La Niña / Neutral / El Niño bars, format after NOAA CPC's ENSO Strength Probabilities chart), computing each category's probability analytically (normal CDF over the same MMM + error-covariance basis, since each lead's forecast error is Gaussian by construction) rather than by sampling; includes a project-specific Super El Niño category (index ≥ 3.0°C) beyond CPC's Very Strong. Every figure (and the `forecast_flashlight*` GIF/MP4 frames) carries a small gray provenance mark in the bottom-right margin — the repo URL and generation date — and the PNGs embed the same in `Source`/`Comment` metadata. | `--init-date YYYY-MM[-DD]` — plot a specific past initialization (matched by calendar month) instead of the latest; output filenames get a `_<YYYY-MM>` suffix. See `specs/latest_forecast.md`. |
| `skill.py` | Niño-3.4 forecast-skill heatmaps (anomaly correlation, MSESS) vs. ERSSTv5, by model + multi-model mean, start-month and target-month framings, 1991-2020, written to `plots/skill/` | none. See `specs/skill.md`. |
| `forecast_flashlight.py` | Exploratory/monitoring animation: relative Niño-3.4 seasonal forecasts, one GIF frame per initialization, on fixed calendar/value axes — the observed (ERSSTv5, scaled relative index) path stays fixed while each month's multi-model-mean forecast and its 50/70/90% bands (Gaussian, from 1991-2020 hindcast error, as in `latest_forecast.py`'s spread-synthetic) sweep forward like a flashlight beam. Written to `plots/forecast_flashlight/` | `--first-init`, `--last-init YYYY-MM` (default 2025-11, 2026-12); `--trail` keeps earlier forecasts as faded gray, separate `_trail.gif`. Every run also writes a LaTeX/PDF table of the same forecasts (each model's ensemble mean and the MMM, one row block per initialization, one column per target season, observed row on top) as `_table.tex`/`.pdf`; `--table-only` skips the GIF. See `specs/forecast_flashlight.md`. |
| `forecast_flashlight_video.py` | Prototype "night walk" video (MP4) companion to `forecast_flashlight.py`: a flashlight carried along the observed relative Niño-3.4 path casts each month's forecast as a beam whose brightness is proportional to forecast probability density; the observed path ahead is hidden in the dark and appears only where the light reaches it, so forecast misses show up as the path leaving the beam. Earlier beams leave a dim afterglow; motion between monthly issues is interpolated. Requires `ffmpeg` on PATH. Written to `plots/forecast_flashlight/` | `--first-init`, `--last-init YYYY-MM` (default 2025-05, 2026-12); `--stills T1,T2,... --stills-dir DIR` writes single PNG frames instead. See `specs/forecast_flashlight_video.md`. |
| `rel_scaling_compare.py` | Exploratory/diagnostic (no production figures): evidence for the relative Niño-3.4 scaling factor's member-pooling choice — all 3 pairwise comparisons among per-member, ensemble-mean (flawed), and grand-mean (chosen since 2026-07-07) variance — via MSESS/AC, 1991-2020, written to `plots/rel_scaling_compare/` | none. See `specs/rel_scaling_compare.md`. |
| `roni_factor_backout.py` | Exploratory/diagnostic (no production figures): backs out NOAA CPC's Relative ONI (RONI) per-calendar-month scaling factor from ERSSTv6 + CPC's published `Rnino34.ascii.txt` (monthly) and `RONI.ascii.txt` (seasonal), fit directly per calendar month by OLS, and identifies CPC's publication convention (values floored to 2 decimals, not rounded) — unrelated to this project's own n34r index; reproduces an external CPC product for comparison. Written to `plots/roni_factor_backout/`; see `docs/CPC_RONI_scaling.md` for the write-up | none. See `specs/roni_factor_backout.md`. |

## Data Sources

| Dataset | Location | Notes |
|---------|----------|-------|
| NMME SST hindcasts/forecasts | zarr store built by [mktippett/nmme-zarr](https://github.com/mktippett/nmme-zarr) | 7 models, monthly starts 1991–present; point `NMME_STORE_DIR` at its `data/` directory |
| ERSSTv5 monthly SST | [NOAA PSL](https://psl.noaa.gov/data/gridded/data.noaa.ersst.v5.html) ([direct file](https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc)) | Niño-3.4 verification reference; updated monthly at PSL — the Quickstart `curl -z` re-fetches only when a newer file exists. Point `ERSSTV5_NC` at the local copy. |
| ERSSTv6 monthly SST | [NOAA PSL](https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v6/sst.mnmean.nc) | Used only by `roni_factor_backout.py`, since CPC's RONI is explicitly ERSSTv6-based. No refresh command yet — manual re-download. |
| CPC Relative ONI (RONI) table, seasonal | [NOAA CPC](https://www.cpc.ncep.noaa.gov/data/indices/RONI.ascii.txt) | Used only by `roni_factor_backout.py`. No refresh command yet — manual re-download. |
| CPC relative Niño-3.4 table, monthly | [NOAA CPC](https://www.cpc.ncep.noaa.gov/data/indices/Rnino34.ascii.txt) | Used only by `roni_factor_backout.py`. No refresh command yet — manual re-download. |

### ERSSTv5 vs. ERSSTv6 for the n34r forecasts

The verification pipeline stays on ERSSTv5 for now, although CPC's RONI is
defined on ERSSTv6. A one-off test (2026-11-19) swapped in v6 by pointing
`ERSSTV5_NC` at the v6 file; no code changes were needed. For n34r, the
observations enter in two places: the scaling factor's target variance
(observed 1991-2020 Niño-3.4) and the hindcast-error sd behind the
synthetic-spread bands. The forecast anomalies come from the models alone.

For the 2026-10 initialization's seasonal multi-model mean:

| Season | OND | NDJ | DJF | JFM | FMA | MAM |
|---|---|---|---|---|---|---|
| ERSSTv5 (°C) | 2.99 | 2.94 | 2.69 | 2.19 | 1.57 | 1.04 |
| ERSSTv6 (°C) | 2.87 | 2.85 | 2.63 | 2.14 | 1.55 | 1.04 |

- Observed 1991-2020 variance is slightly lower in v6, so the scaling
  factors shrink (seasonal maximum 2.36 → 2.20). Individual model forecasts
  drop by roughly 3-5% near the peak.
- The largest difference is 0.12 °C, at the strongest anomalies (OND). It
  falls to about 0.05 °C by DJF and is near zero by spring. The peak timing
  and forecast shape are unchanged.
- The hindcast-error sd changes by at most 0.02 °C.

The practical effect is on threshold reading. Under v5 the peak
(+2.99 °C) sits at the project's 3.0 °C Super El Niño line; under v6 it is
clearly below it. Keep this in mind when comparing these n34r numbers with
CPC's published RONI.

## Directory Structure

```
project/
├── scripts/          # analysis scripts
│   └── config.py     # shared constants + data loaders (edit here, not in individual scripts)
├── specs/            # behavioral specifications (one per script) — see below
├── docs/             # methodology notes (relative Niño-3.4 in models; reproducing NOAA CPC's RONI; NMME land masking)
├── plots/            # canonical output figures (one subdirectory per script)
├── tex/              # Beamer slides
├── papers/           # manuscript references (not committed)
├── notebooks/        # exploratory Jupyter notebooks
└── observations/     # observational/reference datasets (gitignored)
```

Each script has a behavioral specification in `specs/` documenting its
constants, algorithm, edge cases, and scientific rationale, plus a
synchronization log of every change — if you want to understand *why* a
formula is what it is (e.g., the split-climatology treatment of three models'
1999 hindcast discontinuity, or the member-pooling choice), start there.

## Dependencies

- Python: `mamba run -n pangeo-local python`
- Key packages: xarray, zarr (v3), numpy, scipy, matplotlib, pandas, cftime

## Citation

If this repository's methodology is useful in your work, please cite the
relevant paper(s):

The relative Niño-3.4 index:

> L'Heureux, M. L., M. K. Tippett, M. C. Wheeler, H. Nguyen, S. Narsey,
> N. Johnson, Z.-Z. Hu, A. B. Watkins, C. Lucas, C. Ganter, E. Becker,
> W. Wang, and T. Di Liberto, 2024: A Relative Sea Surface Temperature Index
> for Classifying ENSO Events in a Changing Climate. *J. Climate*, **37**,
> 1197–1211, https://doi.org/10.1175/JCLI-D-23-0406.1

The synthetic error-covariance forecast plume (`*_spread_synthetic.png`,
`scripts/latest_forecast.py`):

> Barnston, A. G., M. K. Tippett, H. M. van den Dool, and D. A. Unger, 2015:
> Toward an Improved Multimodel ENSO Prediction. *J. Appl. Meteor. Climatol.*,
> **54**, 1579–1595, https://doi.org/10.1175/JAMC-D-14-0188.1
