"""Animal profile catalog for the general animalSim engine.

The current catalog provides a telemetry-informed bobcat profile and is the place
to add future deer, coyote, or other species profiles. It returns AnimalProfile
objects and contains no simulation engine.
It contains no simulation loop, locomotion controller, or route-choice engine.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path

import pandas as pd

from animalSim import (
    AnimalProfile,
    BehavioralState,
    DielActivityParameters,
    EnvironmentalBehaviorConfig,
    ParameterProvenance,
    PositiveDistribution,
    SimulationConfig,
    StateParameters,
    TerrainSelectionParameters,
    placeholder_environment_responses,
    placeholder_habitat_preferences,
    placeholder_locomotion_parameters,
    placeholder_terrain_route_parameters,
)


CALIFORNIA_STUDY_ID = "5175345606"
REFERENCE_CADENCE = "5_min"
PROFILE_NAME = "bobcat_california_5min_v1"
DEFAULT_EMPIRICAL_DIRECTORY = (
    Path(__file__).resolve().parent / "bobcat_empirical" / "outputs" / "estimation"
)


@dataclass(frozen=True)
class BobcatEvidence:
    study_id: str
    cadence: str
    step_median_m: float
    step_median_low_m: float
    step_median_high_m: float
    mean_cos_turn: float
    mean_cos_turn_low: float
    mean_cos_turn_high: float
    von_mises_kappa: float
    median_abs_turn_deg: float
    hourly_relative_activity: tuple[float, ...]
    elevation_coefficient_100m: float
    slope_coefficient_10deg: float
    ruggedness_coefficient_10m: float


def _one_row(frame: pd.DataFrame, **criteria: object) -> pd.Series:
    selected = frame
    for column, value in criteria.items():
        selected = selected.loc[selected[column].astype(str).eq(str(value))]
    if len(selected) != 1:
        raise ValueError(f"Expected one empirical row for {criteria}; found {len(selected)}.")
    return selected.iloc[0]


def load_bobcat_evidence(
    empirical_directory: str | Path = DEFAULT_EMPIRICAL_DIRECTORY,
) -> BobcatEvidence:
    """Load supported California five-minute results from pipeline outputs."""

    root = Path(empirical_directory)
    movement = pd.read_csv(root / "movement_parameters_by_study_cadence.csv")
    diel = pd.read_csv(root / "diel_activity_by_study_cadence.csv")
    issa = pd.read_csv(root / "issa_coefficients_by_study_cadence.csv")

    def movement_result(parameter: str) -> pd.Series:
        return _one_row(
            movement, study_id=CALIFORNIA_STUDY_ID,
            cadence=REFERENCE_CADENCE, parameter=parameter,
        )

    def issa_result(term: str) -> pd.Series:
        return _one_row(
            issa, study_id=CALIFORNIA_STUDY_ID,
            cadence=REFERENCE_CADENCE, term=term,
        )

    diel_rows = diel.loc[
        diel["study_id"].astype(str).eq(CALIFORNIA_STUDY_ID)
        & diel["cadence"].eq(REFERENCE_CADENCE)
    ].sort_values("solar_hour")
    if diel_rows["solar_hour"].astype(int).tolist() != list(range(24)):
        raise ValueError("California five-minute diel output must contain hours 0..23.")

    step = movement_result("step_median_m")
    cosine = movement_result("mean_cos_turn")
    kappa = movement_result("von_mises_kappa")
    absolute_turn = movement_result("median_abs_turn_deg")
    elevation = issa_result("elevation_100m")
    slope = issa_result("slope_10deg")
    ruggedness = issa_result("ruggedness_10m")
    return BobcatEvidence(
        study_id=CALIFORNIA_STUDY_ID,
        cadence=REFERENCE_CADENCE,
        step_median_m=float(step["median"]),
        step_median_low_m=float(step["bootstrap_median_lcl"]),
        step_median_high_m=float(step["bootstrap_median_ucl"]),
        mean_cos_turn=float(cosine["median"]),
        mean_cos_turn_low=float(cosine["bootstrap_median_lcl"]),
        mean_cos_turn_high=float(cosine["bootstrap_median_ucl"]),
        von_mises_kappa=float(kappa["median"]),
        median_abs_turn_deg=float(absolute_turn["median"]),
        hourly_relative_activity=tuple(
            diel_rows["relative_activity_median"].astype(float).tolist()
        ),
        elevation_coefficient_100m=float(elevation["estimate"]),
        slope_coefficient_10deg=float(slope["estimate"]),
        ruggedness_coefficient_10m=float(ruggedness["estimate"]),
    )


def bobcat_state_parameters() -> dict[BehavioralState, StateParameters]:
    """First-pass telemetry-informed decision parameters for existing modes."""

    return {
        BehavioralState.REST: StateParameters(
            PositiveDistribution("gamma", 0.006, 0.70, 0.0, 0.025),
            PositiveDistribution("lognormal", 600.0, 0.70, 120.0, 2_400.0),
            PositiveDistribution("gamma", 1.5, 0.25, 0.7, 2.0), 0.0,
        ),
        BehavioralState.WALK: StateParameters(
            PositiveDistribution("gamma", 0.19, 0.32, 0.05, 0.55),
            PositiveDistribution("lognormal", 360.0, 0.65, 90.0, 1_800.0),
            PositiveDistribution("gamma", 1.25, 0.22, 0.6, 2.0), 7.0,
            waypoint_distance=PositiveDistribution("gamma", 90.0, 0.55, 25.0, 260.0),
        ),
        BehavioralState.SEARCH: StateParameters(
            PositiveDistribution("gamma", 0.18, 0.38, 0.04, 0.55),
            PositiveDistribution("lognormal", 360.0, 0.65, 90.0, 1_800.0),
            PositiveDistribution("gamma", 0.75, 0.25, 0.5, 1.4), 0.85,
            search_radius=45.0, arrival_tolerance=1.0,
        ),
        BehavioralState.RUN: StateParameters(
            PositiveDistribution("gamma", 4.80, 0.15, 2.80, 7.00),
            PositiveDistribution("lognormal", 16.0, 0.45, 4.0, 50.0),
            PositiveDistribution("gamma", 1.0, 0.22, 0.5, 1.8), 35.0,
            waypoint_distance=PositiveDistribution("gamma", 240.0, 0.40, 100.0, 600.0),
            arrival_tolerance=3.0,
        ),
    }


def bobcat_transition_matrix() -> dict[BehavioralState, dict[BehavioralState, float]]:
    """Synthetic simulator-mode transitions; diel odds are profile-derived."""

    return {
        BehavioralState.REST: {
            BehavioralState.REST: .10, BehavioralState.WALK: .54,
            BehavioralState.SEARCH: .35, BehavioralState.RUN: .01,
        },
        BehavioralState.WALK: {
            BehavioralState.REST: .30, BehavioralState.WALK: .10,
            BehavioralState.SEARCH: .58, BehavioralState.RUN: .02,
        },
        BehavioralState.SEARCH: {
            BehavioralState.REST: .30, BehavioralState.WALK: .55,
            BehavioralState.SEARCH: .13, BehavioralState.RUN: .02,
        },
        BehavioralState.RUN: {
            BehavioralState.REST: .40, BehavioralState.WALK: .40,
            BehavioralState.SEARCH: .20, BehavioralState.RUN: .00,
        },
    }


def _weather_only_environment_config() -> EnvironmentalBehaviorConfig:
    """Retain synthetic weather effects while replacing generic diel effects."""

    responses = {
        state: replace(
            response, transition_twilight=0.0,
            transition_midday=0.0, transition_night=0.0,
        )
        for state, response in placeholder_environment_responses().items()
    }
    return EnvironmentalBehaviorConfig(state_responses=responses)


def _provenance(evidence: BobcatEvidence) -> tuple[ParameterProvenance, ...]:
    movement = "bobcat_empirical/outputs/estimation/movement_parameters_by_study_cadence.csv"
    diel = "bobcat_empirical/outputs/estimation/diel_activity_by_study_cadence.csv"
    issa = "bobcat_empirical/outputs/estimation/issa_coefficients_by_study_cadence.csv"
    return (
        ParameterProvenance("five_minute_displacement_median_m", evidence.step_median_m,
                            "empirical", movement, "Resampling target, not a 50 Hz command."),
        ParameterProvenance("five_minute_mean_cos_turn", evidence.mean_cos_turn,
                            "empirical", movement, "California five-minute target."),
        ParameterProvenance("five_minute_von_mises_kappa", evidence.von_mises_kappa,
                            "empirical", movement, "California five-minute target."),
        ParameterProvenance("five_minute_median_abs_turn_deg", evidence.median_abs_turn_deg,
                            "empirical", movement, "California five-minute target."),
        ParameterProvenance("hourly_relative_activity", evidence.hourly_relative_activity,
                            "empirical", diel, "Continuous circular diel curve."),
        ParameterProvenance("elevation_selection_per_100m", evidence.elevation_coefficient_100m,
                            "empirical", issa, "Supported probabilistic route-choice term."),
        ParameterProvenance("slope_selection_per_10deg", evidence.slope_coefficient_10deg,
                            "empirical", issa, "Supported endpoint-slope term."),
        ParameterProvenance("ruggedness_selection_per_10m", evidence.ruggedness_coefficient_10m,
                            "empirical", issa, "Supported terrain-selection term."),
        ParameterProvenance("northness_selection", 0.0, "derived", issa,
                            "Omitted because the fitted effect was unsupported."),
        ParameterProvenance("eastness_selection", 0.0, "derived", issa,
                            "Omitted because the fitted effect was unsupported."),
        ParameterProvenance("walk_target_speed_m_s", .19, "derived", movement,
                            "Decision-scale mapping from high-movement telemetry."),
        ParameterProvenance("search_target_speed_m_s", .18, "derived", movement,
                            "Not a telemetry-identified SEARCH state."),
        ParameterProvenance("walk_waypoint_mean_m", 90.0, "derived", movement,
                            "Evaluated by resampling against five-minute displacement."),
        ParameterProvenance("search_radius_m", 45.0, "derived", movement,
                            "Area-restricted target scale."),
        ParameterProvenance("walk_decision_kappa", 7.0, "derived", movement,
                            "Fine-decision value targeting aggregate turning."),
        ParameterProvenance("search_decision_kappa", .85, "derived", movement,
                            "Fine-decision value targeting aggregate tortuosity."),
        ParameterProvenance("diel_transition_odds_strength", 2.0, "derived", diel,
                            "Maps relative activity to REST-versus-active odds."),
        ParameterProvenance("diel_duration_strength", 1.25, "derived", diel,
                            "Maps activity to state-duration multipliers."),
        ParameterProvenance("ruggedness_proxy_radius_m", 90.0, "derived", issa,
                            "Local relief proxy because the synthetic DEM lacks empirical TRI."),
        ParameterProvenance("simulator_states", "REST|WALK|SEARCH|RUN", "synthetic",
                            "animalSim.py", "Modes were not identified from telemetry."),
        ParameterProvenance("state_transition_matrix", "bobcat_transition_matrix", "synthetic",
                            "animalProfile.py", "Four-state structure is assumed."),
        ParameterProvenance("state_bout_durations", "profile distributions", "synthetic",
                            "animalProfile.py", "Simulator-mode durations are not directly fitted."),
        ParameterProvenance("locomotion_physics", "unchanged generic V0.2", "synthetic",
                            "animalSim.py", "Acceleration, braking, turn limits, smooth curves."),
        ParameterProvenance("run_behavior", "unchanged generic", "synthetic",
                            "animalSim.py", "Second-scale RUN is unsupported by GPS telemetry."),
        ParameterProvenance("weather_response", "generic placeholders", "synthetic",
                            "animalSim.py", "No bobcat-specific weather fit."),
        ParameterProvenance("habitat_response", "generic placeholders", "synthetic",
                            "animalSim.py", "No supported California habitat coefficient supplied."),
    )


def available_profiles() -> tuple[str, ...]:
    """Return species profiles currently exposed to animalSim.py."""

    return ("bobcat",)

def make_bobcat_profile(
    empirical_directory: str | Path = DEFAULT_EMPIRICAL_DIRECTORY,
) -> AnimalProfile:
    """Build the data-only bobcat profile consumed by animalSim.py."""

    evidence = load_bobcat_evidence(empirical_directory)
    return AnimalProfile(
        name=PROFILE_NAME,
        initial_state=BehavioralState.REST,
        state_parameters=bobcat_state_parameters(),
        transition_matrix=bobcat_transition_matrix(),
        terrain_route_parameters=placeholder_terrain_route_parameters(),
        habitat_preferences=placeholder_habitat_preferences(),
        locomotion_parameters=placeholder_locomotion_parameters(),
        environmental_behavior=_weather_only_environment_config(),
        diel_activity=DielActivityParameters(
            hourly_relative_activity=evidence.hourly_relative_activity,
            transition_odds_strength=2.0,
            duration_strength=1.25,
        ),
        terrain_selection=TerrainSelectionParameters(
            elevation_per_100m=evidence.elevation_coefficient_100m,
            slope_per_10deg=evidence.slope_coefficient_10deg,
            ruggedness_per_10m=evidence.ruggedness_coefficient_10m,
            ruggedness_radius_m=90.0,
        ),
        provenance=_provenance(evidence),
    )


def make_bobcat_config(**overrides: object) -> SimulationConfig:
    """Compatibility helper; animalSim.py is still the simulation driver."""

    empirical_directory = overrides.pop("empirical_directory", DEFAULT_EMPIRICAL_DIRECTORY)
    return make_bobcat_profile(empirical_directory).build_config(**overrides)


def provenance_table(evidence: BobcatEvidence | None = None) -> pd.DataFrame:
    entries = _provenance(evidence or load_bobcat_evidence())
    return pd.DataFrame([entry.__dict__ for entry in entries])

def main() -> int:
    """Validate the regenerated inputs and print the profile supplied to animalSim."""

    try:
        evidence = load_bobcat_evidence()
        profile = make_bobcat_profile()
    except FileNotFoundError as exc:
        raise FileNotFoundError(
            f"Required empirical output is missing: {exc.filename}. "
            "Run bobcat_empirical/run_all.R and run_estimation.R first."
        ) from exc
    print(f"Animal profile: {profile.name}")
    print(f"Empirical study/cadence: {evidence.study_id} / {evidence.cadence}")
    print(f"Five-minute median displacement: {evidence.step_median_m:.3f} m")
    print(f"Five-minute mean cosine turn: {evidence.mean_cos_turn:.3f}")
    print(f"Five-minute von Mises kappa: {evidence.von_mises_kappa:.3f}")
    print(f"Terrain coefficients: elevation={evidence.elevation_coefficient_100m:.3f}, "
          f"slope={evidence.slope_coefficient_10deg:.3f}, "
          f"ruggedness={evidence.ruggedness_coefficient_10m:.3f}")
    print(f"Provenance entries: {len(profile.provenance)}")
    print("Profile validation successful; use animalSim.py --profile bobcat to simulate.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

