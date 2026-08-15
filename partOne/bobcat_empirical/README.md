# Bobcat empirical movement pipeline

This directory is an isolated, rerunnable empirical-input workflow. It does
not import or modify `animalSim.py`.

It starts from snapshots of the raw Movebank GPS-event, deployment, and study
metadata RDS files used by `Lynx_rufMove`; it does not use that project's final
movement CSVs or fitted iSSA coefficients.

## Lineage

The structure and calculations were adapted from these read-only analyses:

- `Lynx_rufMove/02_download.R`: raw Movebank data layout
- `Lynx_rufMove/03_cleanTracks.R`: event standardization
- `Lynx_rufMove/05_trackSummary.R`: step, speed, bearing, and turn metrics
- `Lynx_rufMove/06_behavior.R`: diel-summary objective, replaced here with
  local-clock and longitude-derived solar-hour summaries
- `Lynx_rufMove/07_movement.R`: distribution objective, replaced here with
  cadence-controlled empirical summaries

No source-project files are changed. Source and raw-input hashes are recorded.

## Workflow

1. Join events to deployments and retain only records verified as `Lynx rufus`.
2. Reject invalid coordinates, invisible/source-marked outliers, poor reported
   accuracy, excessive HDOP, and duplicate timestamps.
3. Characterize each animal's sampling intervals and duty-cycle pattern.
4. Apply configurable gap, speed, and isolated-relocation-spike screening.
5. Calculate distributions only from steps at each animal's dominant interval.
6. Write individual-weighted step, turn, daily movement, and diel summaries.
7. Document every output in `outputs/provenance/output_provenance.csv`.

Daily path distance is `observed_distance_m`: a lower bound when a collar has
gaps or burst duty cycling. Missing movement is never interpolated.

## Run

From this directory:

```powershell
& "C:\Program Files\R\R-4.5.3\bin\Rscript.exe" run_all.R
```

Optional: `Rscript run_all.R --input-root=C:/path/to/raw_snapshot --seed=20260814`

Required packages are `sf`, `bit64`, and `digest`. Outputs are recreated in
`data/processed` and `outputs`; raw snapshots are never modified.

## Interpretation

- `species_audit.csv` documents verified bobcat deployments.
- Review sampling outputs before using movement distributions.
- `bobcat_steps.rds` retains valid/invalid flags and reasons.
- Distribution tables use only `valid_distribution_step == TRUE`.
- Diel summaries contain local civil and longitude-derived solar hours.
- Daily outputs contain coverage and `full_day_eligible` fields.
- Study summaries use animal-level estimates, preventing heavily sampled
  animals from automatically dominating population estimates.

QC thresholds are assumed screening rules, not bobcat locomotion parameters.
No result is converted to a 50 Hz parameter here.

