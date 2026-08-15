# Bobcat parameter estimation

Run `run_estimation.R` only after `run_all.R` has produced cleaned steps.

The estimation workflow preserves study and GPS cadence. Approximate interval
labels combine only timestamp jitter within the same collar schedule (for
example, 51, 52, and 60 second dominant intervals are labeled `1_min`). It does
not pool one-minute, five-minute, hourly, three-hour, or four-hour tracks.

## Movement distributions

Step, speed, turn, directional-persistence, gamma, lognormal, and von Mises
parameters are first estimated for each animal. Study/cadence tables summarize
those animal estimates and use a reproducible animal-level bootstrap for 95%
intervals. This prevents animals with hundreds of thousands of fixes from
automatically dominating animals with shorter records.

## Diel activity and daily distance

Diel activity is expressed relative to each animal's own cadence-specific mean
speed, then summarized by longitude-derived solar hour. Daily distance uses
only days meeting the existing 18-hour/70%-coverage rule. Consequently, burst
duty-cycle studies can inform step and diel patterns but do not provide a
claimed complete daily-distance estimate.

## Coarse states

The included HMM is a reproducible Gaussian-emission model using log GPS speed
and cosine of turn angle. It fits three states at intervals up to five minutes
and two states at longer intervals. Labels are deliberately neutral:
`low_activity`, `intermediate_movement`, and `high_movement`. These are
telemetry-scale latent states, not direct REST/WALK/SEARCH/RUN or 50 Hz states.

## Cleaned iSSA

Available steps are regenerated from each bobcat's cleaned empirical gamma step
kernel and von Mises turn kernel. Each animal contributes at most the configured
number of used steps. Models are fitted separately by study/cadence and use
animal-clustered uncertainty. Individual models are also retained.

The terrain model uses endpoint elevation, slope, ruggedness, northness, and
eastness. Aspect is not treated as a linear 0-360 variable. Elevation is scaled
per 100 m, slope per 10 degrees, and ruggedness per 10 m. The one-second stratum
is excluded because 90 m terrain cannot support selection inference at that
movement scale. There is still no habitat model because no habitat raster is
available in the source project.

The configured terrain rasters remain read-only in `Lynx_rufMove`; their paths,
sizes, and SHA-256 hashes are written to provenance. No old pooled iSSA output
is reused.

## Limits

Study and cadence are largely confounded: the studies generally used different
GPS schedules. The workflow therefore reports study/cadence profiles and does
not claim a clean causal population effect independent of cadence. All evidence
catalog entries are marked as unsuitable for direct 50 Hz use.

