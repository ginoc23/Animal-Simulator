"""Profile-driven wildlife true-trajectory simulator.

This is the single general simulation engine. Interchangeable animal profiles
supply biological parameters, while interchangeable World implementations supply
flat, synthetic-DEM, or real projected-DEM landscapes. The engine generates the
continuous true trajectory and contains no sensors or location estimation.

Dependencies: numpy, pandas, matplotlib; Pillow is needed to save the GIF.

Examples
--------
Run a generic animal in the default flat world::

    python animalSim.py --profile generic

Run the empirical bobcat profile on a projected DEM::

    python animalSim.py --profile bobcat --dem synthetic_dem.tif

Run the embedded automated tests::

    python animalSim.py --self-test
"""

from __future__ import annotations

import argparse
import math
import subprocess
import sys
import unittest
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Literal, Mapping, Protocol

import numpy as np
import pandas as pd


# Profiles import the public animalSim types. When this file is executed as a
# script, alias the active __main__ module to prevent a second enum/class copy.
if __name__ == "__main__":
    sys.modules.setdefault("animalSim", sys.modules[__name__])


TAU = 2.0 * math.pi


def wrap_angle(angle: float | np.ndarray) -> float | np.ndarray:
    """Wrap angle(s) to the half-open interval [-pi, pi)."""

    return (angle + math.pi) % TAU - math.pi


class BehavioralState(str, Enum):
    """Known ground-truth behavioral states."""

    REST = "REST"
    WALK = "WALK"
    SEARCH = "SEARCH"
    RUN = "RUN"


HABITAT_CLASSES = ("FOREST", "SHRUB", "GRASS_OPEN", "WETLAND", "BARREN")


def placeholder_habitat_preferences() -> dict[BehavioralState, dict[str, float]]:
    """Generic, unvalidated habitat suitability scores in [-1, 1]."""

    return {
        BehavioralState.REST: {
            "FOREST": 1.0, "SHRUB": 0.8, "GRASS_OPEN": -0.2,
            "WETLAND": 0.1, "BARREN": -1.0,
        },
        BehavioralState.WALK: {
            "FOREST": 0.1, "SHRUB": 0.2, "GRASS_OPEN": 0.5,
            "WETLAND": -0.6, "BARREN": -0.8,
        },
        BehavioralState.SEARCH: {
            "FOREST": 0.9, "SHRUB": 0.8, "GRASS_OPEN": 0.2,
            "WETLAND": 0.6, "BARREN": -1.0,
        },
        BehavioralState.RUN: {
            "FOREST": 0.0, "SHRUB": 0.0, "GRASS_OPEN": 0.3,
            "WETLAND": -0.7, "BARREN": -0.6,
        },
    }


@dataclass(frozen=True)
class PositiveDistribution:
    """A configurable positive scalar distribution.

    ``mean`` and ``cv`` (coefficient of variation) make the placeholder
    parameters easy to inspect. Bounds are safety limits, not biological
    claims. Samples are clipped after drawing.
    """

    family: Literal["gamma", "lognormal", "fixed"]
    mean: float
    cv: float = 0.0
    minimum: float = 0.0
    maximum: float | None = None

    def __post_init__(self) -> None:
        if self.mean < 0.0 or self.cv < 0.0 or self.minimum < 0.0:
            raise ValueError("Positive-distribution parameters cannot be negative.")
        if self.maximum is not None and self.maximum < self.minimum:
            raise ValueError("maximum must be at least minimum.")
        if self.family != "fixed" and (self.mean <= 0.0 or self.cv <= 0.0):
            raise ValueError("Gamma and lognormal distributions need mean and cv > 0.")

    @classmethod
    def fixed(cls, value: float) -> "PositiveDistribution":
        """Construct a deterministic positive-valued distribution."""

        return cls("fixed", value, minimum=value, maximum=value)

    def sample(self, rng: np.random.Generator) -> float:
        """Draw one value with the supplied reproducible generator."""

        if self.family == "fixed":
            value = self.mean
        elif self.family == "gamma":
            shape = 1.0 / (self.cv * self.cv)
            scale = self.mean / shape
            value = float(rng.gamma(shape, scale))
        elif self.family == "lognormal":
            sigma2 = math.log1p(self.cv * self.cv)
            mu = math.log(self.mean) - 0.5 * sigma2
            value = float(rng.lognormal(mu, math.sqrt(sigma2)))
        else:  # pragma: no cover - Literal plus validation make this defensive.
            raise ValueError(f"Unsupported distribution family: {self.family}")

        upper = math.inf if self.maximum is None else self.maximum
        return float(np.clip(value, self.minimum, upper))


@dataclass(frozen=True)
class WorldClockConfig:
    """Generic astronomical-clock approximation for environmental timing."""

    solar_noon_hour: float = 12.0
    mean_day_length_hours: float = 12.0
    seasonal_day_length_amplitude_hours: float = 2.0
    spring_equinox_day: int = 79
    dawn_dusk_window_hours: float = 1.5


@dataclass(frozen=True)
class ClockSample:
    """Calendar and daylight truth at one timestamp."""

    datetime: pd.Timestamp
    date: str
    time_of_day: str
    hour: float
    is_daylight: bool
    daylight_status: str
    sunrise: pd.Timestamp
    sunset: pd.Timestamp
    dawn_dusk_intensity: float
    midday_intensity: float


class WorldClock:
    """Continuous clock with a smooth generic seasonal day-length cycle."""

    def __init__(self, config: WorldClockConfig | None = None) -> None:
        self.config = config or WorldClockConfig()

    def sample(self, timestamp: pd.Timestamp) -> ClockSample:
        timestamp = pd.Timestamp(timestamp)
        day_of_year = timestamp.dayofyear
        seasonal_phase = TAU * (
            day_of_year - self.config.spring_equinox_day
        ) / 365.2425
        day_length = (
            self.config.mean_day_length_hours
            + self.config.seasonal_day_length_amplitude_hours * math.sin(seasonal_phase)
        )
        sunrise_hour = self.config.solar_noon_hour - 0.5 * day_length
        sunset_hour = self.config.solar_noon_hour + 0.5 * day_length
        day_start = timestamp.normalize()
        sunrise = day_start + pd.to_timedelta(sunrise_hour, unit="h")
        sunset = day_start + pd.to_timedelta(sunset_hour, unit="h")
        is_daylight = bool(sunrise <= timestamp < sunset)
        hour = (
            timestamp.hour
            + timestamp.minute / 60.0
            + timestamp.second / 3600.0
            + timestamp.microsecond / 3.6e9
        )
        distance_to_transition = min(
            abs((timestamp - sunrise).total_seconds()),
            abs((timestamp - sunset).total_seconds()),
        ) / 3600.0
        dawn_dusk_intensity = max(
            0.0,
            1.0 - distance_to_transition / self.config.dawn_dusk_window_hours,
        )
        if is_daylight:
            daylight_fraction = (timestamp - sunrise).total_seconds() / (
                sunset - sunrise
            ).total_seconds()
            midday_intensity = math.sin(math.pi * daylight_fraction)
        else:
            midday_intensity = 0.0
        return ClockSample(
            datetime=timestamp,
            date=timestamp.date().isoformat(),
            time_of_day=timestamp.strftime("%H:%M:%S.%f")[:-3],
            hour=hour,
            is_daylight=is_daylight,
            daylight_status="DAY" if is_daylight else "NIGHT",
            sunrise=sunrise,
            sunset=sunset,
            dawn_dusk_intensity=dawn_dusk_intensity,
            midday_intensity=midday_intensity,
        )


@dataclass(frozen=True)
class WeatherConfig:
    """Unvalidated generic parameters for smooth continuous weather."""

    update_interval_seconds: float = 30.0
    mean_temperature_c: float = 17.0
    daily_temperature_amplitude_c: float = 7.0
    temperature_peak_hour: float = 15.0
    temperature_anomaly_sd_c: float = 1.8
    temperature_correlation_hours: float = 6.0
    mean_wind_speed_m_s: float = 3.0
    wind_anomaly_sd_m_s: float = 1.3
    wind_correlation_hours: float = 2.0
    rain_events_per_day: float = 4.0
    rain_duration_seconds: PositiveDistribution = field(
        default_factory=lambda: PositiveDistribution(
            "lognormal", 1_800.0, 0.60, 300.0, 7_200.0
        )
    )
    rain_peak_intensity_mm_h: PositiveDistribution = field(
        default_factory=lambda: PositiveDistribution(
            "gamma", 3.0, 0.70, 0.2, 15.0
        )
    )
    rain_cooling_c_per_mm_h: float = 0.35

    def __post_init__(self) -> None:
        if min(
            self.update_interval_seconds,
            self.temperature_correlation_hours,
            self.wind_correlation_hours,
        ) <= 0.0:
            raise ValueError("Weather update and correlation times must be positive.")
        if self.rain_events_per_day < 0.0:
            raise ValueError("rain_events_per_day cannot be negative.")


@dataclass(frozen=True)
class RainEvent:
    event_id: int
    start_seconds: float
    duration_seconds: float
    peak_intensity_mm_h: float


@dataclass(frozen=True)
class WeatherSample:
    temperature_c: float
    precipitation_mm_h: float
    wind_speed_m_s: float
    rain_event_id: int


class WeatherModel:
    """Seeded diurnal temperature, correlated wind, and finite rain events."""

    def __init__(
        self,
        start_timestamp: pd.Timestamp,
        duration_seconds: float,
        rng: np.random.Generator,
        config: WeatherConfig | None = None,
    ) -> None:
        self.start_timestamp = pd.Timestamp(start_timestamp)
        self.duration_seconds = duration_seconds
        self.rng = rng
        self.config = config or WeatherConfig()
        interval = self.config.update_interval_seconds
        self.node_times = np.arange(
            0.0,
            duration_seconds + interval + 1e-9,
            interval,
        )
        self.temperature_anomaly = self._ou_process(
            self.config.temperature_anomaly_sd_c,
            self.config.temperature_correlation_hours * 3_600.0,
        )
        self.wind_anomaly = self._ou_process(
            self.config.wind_anomaly_sd_m_s,
            self.config.wind_correlation_hours * 3_600.0,
        )
        self.rain_events = self._generate_rain_events()

    def _ou_process(self, stationary_sd: float, correlation_seconds: float) -> np.ndarray:
        values = np.empty(len(self.node_times), dtype=float)
        values[0] = float(self.rng.normal(0.0, stationary_sd))
        step = self.config.update_interval_seconds
        retention = math.exp(-step / correlation_seconds)
        innovation_sd = stationary_sd * math.sqrt(1.0 - retention * retention)
        for index in range(1, len(values)):
            values[index] = (
                retention * values[index - 1]
                + float(self.rng.normal(0.0, innovation_sd))
            )
        return values

    def _generate_rain_events(self) -> list[RainEvent]:
        if self.config.rain_events_per_day == 0.0:
            return []
        mean_dry_seconds = 86_400.0 / self.config.rain_events_per_day
        start = float(self.rng.exponential(mean_dry_seconds))
        events: list[RainEvent] = []
        event_id = 1
        while start < self.duration_seconds:
            duration = self.config.rain_duration_seconds.sample(self.rng)
            intensity = self.config.rain_peak_intensity_mm_h.sample(self.rng)
            events.append(RainEvent(event_id, start, duration, intensity))
            start += duration + float(self.rng.exponential(mean_dry_seconds))
            event_id += 1
        return events

    def sample(self, time_seconds: float, timestamp: pd.Timestamp) -> WeatherSample:
        anomaly = float(
            np.interp(time_seconds, self.node_times, self.temperature_anomaly)
        )
        wind_anomaly = float(np.interp(time_seconds, self.node_times, self.wind_anomaly))
        timestamp = pd.Timestamp(timestamp)
        hour = (
            timestamp.hour
            + timestamp.minute / 60.0
            + timestamp.second / 3_600.0
            + timestamp.microsecond / 3.6e9
        )
        daily_temperature = (
            self.config.mean_temperature_c
            + self.config.daily_temperature_amplitude_c
            * math.cos(TAU * (hour - self.config.temperature_peak_hour) / 24.0)
        )
        precipitation = 0.0
        rain_event_id = 0
        for event in self.rain_events:
            event_time = time_seconds - event.start_seconds
            if 0.0 <= event_time <= event.duration_seconds:
                phase = event_time / event.duration_seconds
                precipitation = event.peak_intensity_mm_h * math.sin(math.pi * phase) ** 1.5
                rain_event_id = event.event_id
                break
        temperature = (
            daily_temperature
            + anomaly
            - self.config.rain_cooling_c_per_mm_h * precipitation
        )
        wind_speed = max(
            0.0,
            self.config.mean_wind_speed_m_s + wind_anomaly + 0.15 * precipitation,
        )
        return WeatherSample(
            temperature_c=temperature,
            precipitation_mm_h=precipitation,
            wind_speed_m_s=wind_speed,
            rain_event_id=rain_event_id,
        )


@dataclass(frozen=True)
class EnvironmentalSample:
    """Combined clock and weather truth supplied to behavior decisions."""

    clock: ClockSample
    weather: WeatherSample


@dataclass(frozen=True)
class StateEnvironmentResponse:
    """Generic, unvalidated state response coefficients."""

    transition_twilight: float = 0.0
    transition_midday: float = 0.0
    transition_night: float = 0.0
    transition_heat: float = 0.0
    transition_rain: float = 0.0
    transition_wind: float = 0.0
    duration_heat: float = 0.0
    duration_rain: float = 0.0
    duration_wind: float = 0.0
    speed_heat: float = 0.0
    speed_rain: float = 0.0
    speed_wind: float = 0.0


def placeholder_environment_responses() -> dict[BehavioralState, StateEnvironmentResponse]:
    """Return generic time/weather relationships, not biological estimates."""

    return {
        BehavioralState.REST: StateEnvironmentResponse(
            -0.25, 0.35, 0.70, 0.80, 0.90, 0.35,
            0.45, 0.40, 0.15, 0.0, 0.0, 0.0,
        ),
        BehavioralState.WALK: StateEnvironmentResponse(
            0.50, 0.05, -0.30, -0.45, -0.50, -0.20,
            -0.20, -0.25, -0.10, -0.18, -0.22, -0.08,
        ),
        BehavioralState.SEARCH: StateEnvironmentResponse(
            0.80, -0.15, -0.25, -0.35, -0.55, -0.25,
            -0.15, -0.30, -0.12, -0.15, -0.25, -0.10,
        ),
        BehavioralState.RUN: StateEnvironmentResponse(
            0.15, -0.20, -0.35, -0.75, -0.85, -0.45,
            -0.30, -0.35, -0.20, -0.30, -0.40, -0.18,
        ),
    }


@dataclass(frozen=True)
class EnvironmentalBehaviorConfig:
    """Driver scaling and bounds for generic environmental effects."""

    heat_threshold_c: float = 27.0
    heat_scale_c: float = 10.0
    rain_scale_mm_h: float = 5.0
    wind_threshold_m_s: float = 5.0
    wind_scale_m_s: float = 8.0
    minimum_duration_multiplier: float = 0.50
    maximum_duration_multiplier: float = 2.00
    minimum_speed_multiplier: float = 0.55
    maximum_speed_multiplier: float = 1.15
    state_responses: Mapping[BehavioralState, StateEnvironmentResponse] = field(
        default_factory=placeholder_environment_responses
    )


@dataclass(frozen=True)
class StateParameters:
    """Stochastic movement parameters for one behavioral state."""

    speed: PositiveDistribution
    duration: PositiveDistribution
    decision_interval: PositiveDistribution
    directional_kappa: float
    waypoint_distance: PositiveDistribution | None = None
    search_radius: float | None = None
    arrival_tolerance: float = 1.5

    def __post_init__(self) -> None:
        if self.directional_kappa < 0.0:
            raise ValueError("directional_kappa cannot be negative.")
        if self.search_radius is not None and self.search_radius <= 0.0:
            raise ValueError("search_radius must be positive.")


@dataclass(frozen=True)
class LocomotionParameters:
    """State-specific physical limits for the V0.2 movement controller."""

    maximum_acceleration: float
    maximum_deceleration: float
    maximum_turn_rate: float

    def __post_init__(self) -> None:
        if min(
            self.maximum_acceleration,
            self.maximum_deceleration,
            self.maximum_turn_rate,
        ) <= 0.0:
            raise ValueError("All locomotion limits must be positive.")


@dataclass(frozen=True)
class TerrainRouteParameters:
    """State-specific utility weights for local terrain-aware route choice."""

    candidate_count: int
    half_angle: float
    lookahead_distance: float
    progress_weight: float
    slope_weight: float
    uphill_weight: float
    downhill_weight: float
    persistence_weight: float
    extreme_slope_threshold: float
    extreme_slope_weight: float
    utility_noise_sd: float
    choice_temperature: float
    habitat_weight: float

    def __post_init__(self) -> None:
        if self.candidate_count < 1 or self.candidate_count % 2 == 0:
            raise ValueError("candidate_count must be a positive odd number.")
        if not 0.0 <= self.half_angle <= math.pi:
            raise ValueError("half_angle must be in [0, pi].")
        if self.lookahead_distance <= 0.0 or self.choice_temperature <= 0.0:
            raise ValueError("lookahead_distance and choice_temperature must be positive.")
        weights = (
            self.progress_weight, self.slope_weight, self.uphill_weight,
            self.downhill_weight, self.persistence_weight,
            self.extreme_slope_threshold, self.extreme_slope_weight,
            self.utility_noise_sd,
            self.habitat_weight,
        )
        if min(weights) < 0.0:
            raise ValueError("Terrain-route weights and thresholds cannot be negative.")


def placeholder_terrain_route_parameters() -> dict[BehavioralState, TerrainRouteParameters]:
    """Return generic terrain-response parameters, not species estimates."""

    degrees = math.pi / 180.0
    return {
        BehavioralState.REST: TerrainRouteParameters(
            1, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            math.tan(30.0 * degrees), 0.0, 0.0, 1.0, 1.2,
        ),
        BehavioralState.WALK: TerrainRouteParameters(
            9, 60.0 * degrees, 30.0, 2.8, 7.0, 8.0, 2.0, 1.2,
            math.tan(12.0 * degrees), 25.0, 0.08, 0.38, 0.55,
        ),
        BehavioralState.SEARCH: TerrainRouteParameters(
            11, 90.0 * degrees, 18.0, 1.0, 5.0, 4.0, 1.5, 0.45,
            math.tan(18.0 * degrees), 15.0, 0.12, 0.70, 1.55,
        ),
        BehavioralState.RUN: TerrainRouteParameters(
            9, 50.0 * degrees, 55.0, 4.0, 8.0, 10.0, 3.0, 2.0,
            math.tan(15.0 * degrees), 35.0, 0.05, 0.25, 0.30,
        ),
    }


def placeholder_locomotion_parameters() -> dict[BehavioralState, LocomotionParameters]:
    """Return generic V0.2 physical limits, not species-validated values."""

    degrees = math.pi / 180.0
    return {
        BehavioralState.REST: LocomotionParameters(0.35, 2.00, 100.0 * degrees),
        BehavioralState.WALK: LocomotionParameters(0.70, 1.10, 65.0 * degrees),
        BehavioralState.SEARCH: LocomotionParameters(0.55, 0.90, 120.0 * degrees),
        BehavioralState.RUN: LocomotionParameters(2.50, 3.00, 38.0 * degrees),
    }


def placeholder_state_parameters() -> dict[BehavioralState, StateParameters]:
    """Return generic, explicitly non-validated behavioral parameters."""

    return {
        BehavioralState.REST: StateParameters(
            speed=PositiveDistribution("gamma", 0.006, 0.70, 0.0, 0.025),
            duration=PositiveDistribution("lognormal", 55.0, 0.65, 8.0, 200.0),
            decision_interval=PositiveDistribution("gamma", 1.5, 0.25, 0.7, 2.0),
            directional_kappa=0.0,
        ),
        BehavioralState.WALK: StateParameters(
            speed=PositiveDistribution("gamma", 0.90, 0.18, 0.35, 1.60),
            duration=PositiveDistribution("lognormal", 70.0, 0.65, 12.0, 240.0),
            decision_interval=PositiveDistribution("gamma", 1.25, 0.22, 0.6, 2.0),
            directional_kappa=18.0,
            waypoint_distance=PositiveDistribution("gamma", 45.0, 0.50, 12.0, 120.0),
        ),
        BehavioralState.SEARCH: StateParameters(
            speed=PositiveDistribution("gamma", 0.42, 0.30, 0.12, 0.90),
            duration=PositiveDistribution("lognormal", 95.0, 0.60, 15.0, 300.0),
            decision_interval=PositiveDistribution("gamma", 0.75, 0.25, 0.5, 1.4),
            directional_kappa=1.8,
            search_radius=22.0,
            arrival_tolerance=1.0,
        ),
        BehavioralState.RUN: StateParameters(
            speed=PositiveDistribution("gamma", 4.80, 0.15, 2.80, 7.00),
            duration=PositiveDistribution("lognormal", 16.0, 0.45, 4.0, 50.0),
            decision_interval=PositiveDistribution("gamma", 1.0, 0.22, 0.5, 1.8),
            directional_kappa=35.0,
            waypoint_distance=PositiveDistribution("gamma", 240.0, 0.40, 100.0, 600.0),
            arrival_tolerance=3.0,
        ),
    }


def placeholder_transition_matrix() -> dict[BehavioralState, dict[BehavioralState, float]]:
    """Return a configurable transition matrix.

    Rows are the current state and columns are the next state. These values
    are generic placeholders, not estimates for a particular species.
    """

    return {
        BehavioralState.REST: {
            BehavioralState.REST: 0.10,
            BehavioralState.WALK: 0.55,
            BehavioralState.SEARCH: 0.30,
            BehavioralState.RUN: 0.05,
        },
        BehavioralState.WALK: {
            BehavioralState.REST: 0.20,
            BehavioralState.WALK: 0.15,
            BehavioralState.SEARCH: 0.45,
            BehavioralState.RUN: 0.20,
        },
        BehavioralState.SEARCH: {
            BehavioralState.REST: 0.20,
            BehavioralState.WALK: 0.40,
            BehavioralState.SEARCH: 0.25,
            BehavioralState.RUN: 0.15,
        },
        BehavioralState.RUN: {
            BehavioralState.REST: 0.50,
            BehavioralState.WALK: 0.30,
            BehavioralState.SEARCH: 0.15,
            BehavioralState.RUN: 0.05,
        },
    }


@dataclass(frozen=True)
class ParameterProvenance:
    """Trace one profile parameter to empirical, derived, or synthetic support."""

    parameter: str
    value: object
    classification: Literal["empirical", "derived", "synthetic"]
    source: str
    use_and_limitation: str


@dataclass(frozen=True)
class DielActivityParameters:
    """Optional circular hourly activity curve supplied by an animal profile."""

    hourly_relative_activity: tuple[float, ...] = ()
    transition_odds_strength: float = 0.0
    duration_strength: float = 0.0
    minimum_duration_multiplier: float = 0.35
    maximum_duration_multiplier: float = 2.75

    def __post_init__(self) -> None:
        if self.hourly_relative_activity:
            values = np.asarray(self.hourly_relative_activity, dtype=float)
            if len(values) != 24 or np.any(~np.isfinite(values)) or np.any(values <= 0.0):
                raise ValueError("A diel activity profile must contain 24 finite positive values.")
        if self.transition_odds_strength < 0.0 or self.duration_strength < 0.0:
            raise ValueError("Diel strengths cannot be negative.")
        if not 0.0 < self.minimum_duration_multiplier <= self.maximum_duration_multiplier:
            raise ValueError("Invalid diel duration-multiplier bounds.")

    @property
    def enabled(self) -> bool:
        return bool(self.hourly_relative_activity)


@dataclass(frozen=True)
class TerrainSelectionParameters:
    """Profile-level endpoint-selection coefficients on conditional-logit scales."""

    elevation_per_100m: float = 0.0
    slope_per_10deg: float = 0.0
    ruggedness_per_10m: float = 0.0
    ruggedness_radius_m: float = 90.0

    def __post_init__(self) -> None:
        values = (
            self.elevation_per_100m, self.slope_per_10deg,
            self.ruggedness_per_10m, self.ruggedness_radius_m,
        )
        if any(not math.isfinite(value) for value in values):
            raise ValueError("Terrain-selection parameters must be finite.")
        if self.ruggedness_radius_m <= 0.0:
            raise ValueError("ruggedness_radius_m must be positive.")

    @property
    def enabled(self) -> bool:
        return any(abs(value) > 0.0 for value in (
            self.elevation_per_100m, self.slope_per_10deg, self.ruggedness_per_10m,
        ))


@dataclass(frozen=True)
class AnimalProfile:
    """Biological and simulator-scale inputs consumed by the general engine."""

    name: str
    state_parameters: Mapping[BehavioralState, StateParameters]
    transition_matrix: Mapping[BehavioralState, Mapping[BehavioralState, float]]
    initial_state: BehavioralState = BehavioralState.WALK
    terrain_route_parameters: Mapping[BehavioralState, TerrainRouteParameters] = field(
        default_factory=placeholder_terrain_route_parameters
    )
    habitat_preferences: Mapping[BehavioralState, Mapping[str, float]] = field(
        default_factory=placeholder_habitat_preferences
    )
    locomotion_parameters: Mapping[BehavioralState, LocomotionParameters] = field(
        default_factory=placeholder_locomotion_parameters
    )
    environmental_behavior: EnvironmentalBehaviorConfig = field(
        default_factory=EnvironmentalBehaviorConfig
    )
    diel_activity: DielActivityParameters = field(default_factory=DielActivityParameters)
    terrain_selection: TerrainSelectionParameters = field(
        default_factory=TerrainSelectionParameters
    )
    provenance: tuple[ParameterProvenance, ...] = ()

    def __post_init__(self) -> None:
        if not self.name.strip():
            raise ValueError("Animal profile name cannot be empty.")
        states = set(BehavioralState)
        mappings = (
            self.state_parameters, self.transition_matrix,
            self.terrain_route_parameters, self.habitat_preferences,
            self.locomotion_parameters, self.environmental_behavior.state_responses,
        )
        if any(set(mapping) != states for mapping in mappings):
            raise ValueError("Animal profiles must define every simulator state.")

    def build_config(self, **overrides: object) -> "SimulationConfig":
        """Create the engine configuration represented by this profile."""

        values: dict[str, object] = {
            "profile_name": self.name,
            "initial_state": self.initial_state,
            "state_parameters": self.state_parameters,
            "transition_matrix": self.transition_matrix,
            "terrain_route_parameters": self.terrain_route_parameters,
            "habitat_preferences": self.habitat_preferences,
            "locomotion_parameters": self.locomotion_parameters,
            "environmental_behavior": self.environmental_behavior,
            "diel_activity": self.diel_activity,
            "terrain_selection": self.terrain_selection,
        }
        values.update(overrides)
        return SimulationConfig(**values)


def generic_animal_profile() -> AnimalProfile:
    """Return the unchanged generic quadruped profile."""

    return AnimalProfile(
        name="generic",
        state_parameters=placeholder_state_parameters(),
        transition_matrix=placeholder_transition_matrix(),
        provenance=(
            ParameterProvenance(
                "generic_behavior", "placeholder distributions", "synthetic",
                "animalSim.py", "Unvalidated generic REST/WALK/SEARCH/RUN behavior.",
            ),
            ParameterProvenance(
                "locomotion_physics", "V0.2 limits", "synthetic",
                "animalSim.py", "Acceleration, braking, turn-rate limits, and smooth curves.",
            ),
        ),
    )


def load_animal_profile(name: str) -> AnimalProfile:
    """Load a named species profile from the simulator-facing profile catalog."""

    import animalProfile

    normalized = name.strip().lower().replace("-", "_")
    if normalized in {"generic", "animal"}:
        return generic_animal_profile()
    if not normalized.isidentifier():
        raise ValueError(f"Invalid animal profile name: {name!r}.")
    factory_name = f"make_{normalized}_profile"
    factory = getattr(animalProfile, factory_name, None)
    if not callable(factory):
        available = ", ".join(animalProfile.available_profiles())
        raise ValueError(
            f"Unknown animal profile {name!r}. Available profiles: generic, {available}."
        )
    profile = factory()
    if not isinstance(profile, AnimalProfile):
        raise TypeError(f"animalProfile.{factory_name}() did not return AnimalProfile.")
    return profile

def save_profile_provenance(profile: AnimalProfile, path: str | Path) -> Path:
    """Save the profile's empirical/derived/synthetic parameter ledger."""

    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        [entry.__dict__ for entry in profile.provenance],
        columns=["parameter", "value", "classification", "source", "use_and_limitation"],
    ).to_csv(destination, index=False)
    return destination


@dataclass
class SimulationConfig:
    """Top-level inputs for the species-neutral simulation engine."""

    duration_seconds: float = 15.0 * 60.0
    dt: float = 0.02
    random_seed: int = 20260814
    start_timestamp: str = "2026-03-20T05:55:00-04:00"
    profile_name: str = "generic"
    initial_state: BehavioralState = BehavioralState.WALK
    initial_x: float = 0.0
    initial_y: float = 0.0
    initial_heading: float = 0.0
    state_parameters: Mapping[BehavioralState, StateParameters] = field(
        default_factory=placeholder_state_parameters
    )
    locomotion_parameters: Mapping[BehavioralState, LocomotionParameters] = field(
        default_factory=placeholder_locomotion_parameters
    )
    terrain_route_parameters: Mapping[BehavioralState, TerrainRouteParameters] = field(
        default_factory=placeholder_terrain_route_parameters
    )
    terrain_selection: TerrainSelectionParameters = field(
        default_factory=TerrainSelectionParameters
    )
    terrain_response_enabled: bool = True
    habitat_preferences: Mapping[BehavioralState, Mapping[str, float]] = field(
        default_factory=placeholder_habitat_preferences
    )
    clock_config: WorldClockConfig = field(default_factory=WorldClockConfig)
    weather_config: WeatherConfig = field(default_factory=WeatherConfig)
    environmental_behavior: EnvironmentalBehaviorConfig = field(
        default_factory=EnvironmentalBehaviorConfig
    )
    diel_activity: DielActivityParameters = field(default_factory=DielActivityParameters)
    environmental_response_enabled: bool = True
    transition_matrix: Mapping[BehavioralState, Mapping[BehavioralState, float]] = field(
        default_factory=placeholder_transition_matrix
    )

    def __post_init__(self) -> None:
        if self.duration_seconds <= 0.0 or self.dt <= 0.0:
            raise ValueError("duration_seconds and dt must be positive.")
        if not self.profile_name.strip():
            raise ValueError("profile_name cannot be empty.")
        states = set(BehavioralState)
        if (
            set(self.state_parameters) != states
            or set(self.locomotion_parameters) != states
            or set(self.terrain_route_parameters) != states
            or set(self.habitat_preferences) != states
            or set(self.environmental_behavior.state_responses) != states
            or set(self.transition_matrix) != states
        ):
            raise ValueError("Configuration must include every behavioral state.")
        for state, preferences in self.habitat_preferences.items():
            if set(preferences) != set(HABITAT_CLASSES):
                raise ValueError(f"Habitat preferences for {state.value} must contain every habitat class.")
            if any(not -1.0 <= float(value) <= 1.0 for value in preferences.values()):
                raise ValueError("Habitat suitability values must be in [-1, 1].")
        for source, row in self.transition_matrix.items():
            if set(row) != states:
                raise ValueError(f"Transition row {source.value} must contain every state.")
            probabilities = np.asarray(list(row.values()), dtype=float)
            if np.any(probabilities < 0.0) or not np.isclose(probabilities.sum(), 1.0):
                raise ValueError(f"Transition row {source.value} must be nonnegative and sum to 1.")
        pd.Timestamp(self.start_timestamp)


class World(Protocol):
    """Terrain-query interface used by the simulator."""

    def elevation(self, x: float, y: float) -> float: ...

    def slope(self, x: float, y: float) -> float: ...

    def aspect(self, x: float, y: float) -> float: ...

    def gradient(self, x: float, y: float) -> tuple[float, float]: ...

    def habitat(self, x: float, y: float) -> str: ...


@dataclass(frozen=True)
class FlatWorld:
    """An effectively unlimited, flat 2D world."""

    def elevation(self, x: float, y: float) -> float:
        return 0.0

    def slope(self, x: float, y: float) -> float:
        return 0.0

    def aspect(self, x: float, y: float) -> float:
        return 0.0

    def gradient(self, x: float, y: float) -> tuple[float, float]:
        return 0.0, 0.0

    def habitat(self, x: float, y: float) -> str:
        return "GRASS_OPEN"


@dataclass
class MotionState:
    """The animal's true planar kinematic state and current control targets."""

    x: float
    y: float
    heading: float
    speed: float = 0.0
    target_heading: float = 0.0
    target_speed: float = 0.0


class MovementController(Protocol):
    """Replaceable low-level motion interface."""

    def propagate(
        self,
        motion: MotionState,
        dt: float,
        world: World,
        behavioral_state: BehavioralState,
    ) -> "PropagationResult": ...


@dataclass(frozen=True)
class PropagationResult:
    """Ground-truth motion over one physics interval."""

    vx: float
    vy: float
    step_distance: float
    acceleration: float
    turn_rate: float


@dataclass(frozen=True)
class LimitedLocomotionController:
    """V0.2 controller with bounded acceleration, braking, and turning."""

    parameters: Mapping[BehavioralState, LocomotionParameters]
    continuity_tolerance: float = 1e-10

    def propagate(
        self,
        motion: MotionState,
        dt: float,
        world: World,
        behavioral_state: BehavioralState,
    ) -> PropagationResult:
        limits = self.parameters[behavioral_state]
        old_speed = motion.speed
        old_heading = motion.heading

        speed_error = max(0.0, motion.target_speed) - old_speed
        if speed_error >= 0.0:
            speed_change = min(speed_error, limits.maximum_acceleration * dt)
        else:
            speed_change = max(speed_error, -limits.maximum_deceleration * dt)
        new_speed = max(0.0, old_speed + speed_change)

        heading_error = float(wrap_angle(motion.target_heading - old_heading))
        maximum_heading_change = limits.maximum_turn_rate * dt
        heading_change = float(
            np.clip(heading_error, -maximum_heading_change, maximum_heading_change)
        )
        new_heading = float(wrap_angle(old_heading + heading_change))

        acceleration = (new_speed - old_speed) / dt
        turn_rate = heading_change / dt
        self._check_continuity(acceleration, turn_rate, limits)

        # Midpoint integration follows a short arc instead of teleporting the
        # velocity vector to its end-of-step value.
        midpoint_speed = 0.5 * (old_speed + new_speed)
        midpoint_heading = float(wrap_angle(old_heading + 0.5 * heading_change))
        vx_midpoint = midpoint_speed * math.cos(midpoint_heading)
        vy_midpoint = midpoint_speed * math.sin(midpoint_heading)
        motion.x += vx_midpoint * dt
        motion.y += vy_midpoint * dt
        motion.speed = new_speed
        motion.heading = new_heading
        # The query documents the intended extension point without adding terrain behavior.
        world.elevation(motion.x, motion.y)
        return PropagationResult(
            vx=motion.speed * math.cos(motion.heading),
            vy=motion.speed * math.sin(motion.heading),
            step_distance=midpoint_speed * dt,
            acceleration=acceleration,
            turn_rate=turn_rate,
        )

    def _check_continuity(
        self,
        acceleration: float,
        turn_rate: float,
        limits: LocomotionParameters,
    ) -> None:
        tolerance = self.continuity_tolerance
        if acceleration > limits.maximum_acceleration + tolerance:
            raise RuntimeError("Actual speed exceeded the maximum acceleration limit.")
        if acceleration < -limits.maximum_deceleration - tolerance:
            raise RuntimeError("Actual speed exceeded the maximum deceleration limit.")
        if abs(turn_rate) > limits.maximum_turn_rate + tolerance:
            raise RuntimeError("Actual heading exceeded the maximum turning-rate limit.")


@dataclass
class BehaviorRuntime:
    """Mutable truth for the current behavioral bout and movement intention."""

    state: BehavioralState
    state_duration: float = 0.0
    state_elapsed: float = 0.0
    decision_time_remaining: float = 0.0
    movement_decision_id: int = 0
    state_transition_count: int = 0
    bout_count: int = 0
    waypoint: tuple[float, float] | None = None
    search_center: tuple[float, float] | None = None
    route_goal_heading: float = 0.0
    route_chosen_heading: float = 0.0
    route_candidate_count: int = 0
    route_choice_utility: float = 0.0
    route_progress: float = 0.0
    route_grade: float = 0.0
    route_slope: float = 0.0
    route_elevation_change: float = 0.0
    route_endpoint_slope: float = 0.0
    route_ruggedness: float = 0.0
    route_profile_terrain_utility: float = 0.0
    route_habitat_class: str = "GRASS_OPEN"
    route_habitat_suitability: float = 0.0
    route_habitat_utility: float = 0.0
    environment_transition_probability: float = 1.0
    environment_duration_multiplier: float = 1.0
    environment_speed_multiplier: float = 1.0


class BehaviorModel:
    """Maps behavioral state to temporary movement intentions."""

    def __init__(
        self,
        config: SimulationConfig,
        rng: np.random.Generator,
        route_rng: np.random.Generator,
        world: World,
    ) -> None:
        self.config = config
        self.rng = rng
        self.route_rng = route_rng
        self.world = world
        self.runtime = BehaviorRuntime(config.initial_state)

    def initialize(self, motion: MotionState, environment: EnvironmentalSample) -> None:
        """Start the first stochastic behavioral bout."""

        self._enter_state(
            self.config.initial_state,
            motion,
            environment,
            count_transition=False,
        )

    def advance_clocks(self, dt: float) -> None:
        """Advance the slower behavioral and movement-decision clocks."""

        self.runtime.state_elapsed += dt
        self.runtime.decision_time_remaining -= dt

    def prepare_intention(
        self,
        motion: MotionState,
        environment: EnvironmentalSample,
    ) -> None:
        """Process due state transitions and movement decisions."""

        # Durations are bounded well above dt in the defaults, but a loop keeps
        # custom configurations correct if more than one bout expires.
        while self.runtime.state_elapsed + 1e-12 >= self.runtime.state_duration:
            overrun = self.runtime.state_elapsed - self.runtime.state_duration
            next_state = self._sample_next_state(environment)
            self._enter_state(next_state, motion, environment, count_transition=True)
            self.runtime.state_elapsed = max(0.0, overrun)

        if self.runtime.decision_time_remaining <= 1e-12:
            overdue = min(0.0, self.runtime.decision_time_remaining)
            self._make_movement_decision(motion, environment)
            interval = self._parameters.decision_interval.sample(self.rng)
            self.runtime.decision_time_remaining = max(self.config.dt, interval + overdue)

    @property
    def _parameters(self) -> StateParameters:
        return self.config.state_parameters[self.runtime.state]

    def transition_probabilities(
        self,
        environment: EnvironmentalSample,
    ) -> dict[BehavioralState, float]:
        """Return weather-, time-, and profile-modified next-state probabilities."""

        states = list(BehavioralState)
        row = self.config.transition_matrix[self.runtime.state]
        probabilities = np.asarray([row[state] for state in states], dtype=float)
        if self.config.environmental_response_enabled:
            heat, rain, wind = self._weather_drivers(environment)
            clock = environment.clock
            log_multipliers = []
            for state in states:
                response = self.config.environmental_behavior.state_responses[state]
                log_multipliers.append(
                    response.transition_twilight * clock.dawn_dusk_intensity
                    + response.transition_midday * clock.midday_intensity
                    + response.transition_night * (0.0 if clock.is_daylight else 1.0)
                    + response.transition_heat * heat
                    + response.transition_rain * rain
                    + response.transition_wind * wind
                )
            probabilities *= np.exp(np.asarray(log_multipliers))
        if self.config.diel_activity.enabled:
            activity = max(0.05, self._diel_activity_multiplier(environment))
            strength = self.config.diel_activity.transition_odds_strength
            for index, state in enumerate(states):
                probabilities[index] *= (
                    activity ** (-strength)
                    if state is BehavioralState.REST
                    else activity ** strength
                )
        probabilities /= probabilities.sum()
        return {state: float(probability) for state, probability in zip(states, probabilities)}

    def _diel_activity_multiplier(self, environment: EnvironmentalSample) -> float:
        values = np.asarray(self.config.diel_activity.hourly_relative_activity, dtype=float)
        if not len(values):
            return 1.0
        hour = float(environment.clock.hour) % 24.0
        lower = int(math.floor(hour))
        fraction = hour - lower
        return float((1.0 - fraction) * values[lower] + fraction * values[(lower + 1) % 24])

    def _sample_next_state(self, environment: EnvironmentalSample) -> BehavioralState:
        probabilities_by_state = self.transition_probabilities(environment)
        states = list(BehavioralState)
        probabilities = [probabilities_by_state[state] for state in states]
        chosen = states[int(self.rng.choice(len(states), p=probabilities))]
        self.runtime.environment_transition_probability = probabilities_by_state[chosen]
        return chosen

    def _enter_state(
        self,
        state: BehavioralState,
        motion: MotionState,
        environment: EnvironmentalSample,
        *,
        count_transition: bool,
    ) -> None:
        previous = self.runtime.state
        self.runtime.state = state
        duration_multiplier = self._duration_multiplier(state, environment)
        self.runtime.state_duration = (
            self.config.state_parameters[state].duration.sample(self.rng)
            * duration_multiplier
        )
        self.runtime.environment_duration_multiplier = duration_multiplier
        self.runtime.state_elapsed = 0.0
        self.runtime.decision_time_remaining = 0.0
        self.runtime.waypoint = None
        self.runtime.search_center = (motion.x, motion.y) if state is BehavioralState.SEARCH else None
        self.runtime.bout_count += 1
        if count_transition and state is not previous:
            self.runtime.state_transition_count += 1

    def _make_movement_decision(
        self,
        motion: MotionState,
        environment: EnvironmentalSample,
    ) -> None:
        params = self._parameters
        state = self.runtime.state
        self.runtime.movement_decision_id += 1
        speed_multiplier = self._speed_multiplier(state, environment)
        self.runtime.environment_speed_multiplier = speed_multiplier

        if state is BehavioralState.REST:
            motion.target_speed = params.speed.sample(self.rng) * speed_multiplier
            motion.target_heading = float(self.rng.uniform(-math.pi, math.pi))
            self._reset_route_diagnostics(motion.target_heading)
            return

        if state is BehavioralState.SEARCH:
            self._make_search_decision(motion, params, speed_multiplier)
            return

        # WALK and RUN retain a distant temporary waypoint. A new waypoint's
        # direction is drawn around the current heading with a von Mises law.
        if self.runtime.waypoint is None or self._waypoint_reached(motion, params):
            assert params.waypoint_distance is not None
            bearing = motion.heading + float(self.rng.vonmises(0.0, params.directional_kappa))
            distance = params.waypoint_distance.sample(self.rng)
            self.runtime.waypoint = (
                motion.x + distance * math.cos(bearing),
                motion.y + distance * math.sin(bearing),
            )

        target_bearing = self._bearing_to(motion, self.runtime.waypoint)
        tracking_kappa = max(1.0, params.directional_kappa * 3.0)
        desired_heading = float(
            wrap_angle(target_bearing + self.rng.vonmises(0.0, tracking_kappa))
        )
        motion.target_heading = self._select_route_heading(
            motion,
            self.runtime.waypoint,
            desired_heading,
        )
        motion.target_speed = params.speed.sample(self.rng) * speed_multiplier

    def _make_search_decision(
        self,
        motion: MotionState,
        params: StateParameters,
        speed_multiplier: float,
    ) -> None:
        assert self.runtime.search_center is not None
        assert params.search_radius is not None
        center_x, center_y = self.runtime.search_center
        distance_from_center = math.hypot(motion.x - center_x, motion.y - center_y)

        # Near the edge, inward attraction dominates. Inside the region, a new
        # random local destination produces area-restricted, tortuous movement.
        if distance_from_center >= 0.85 * params.search_radius:
            waypoint = (center_x, center_y)
            kappa = max(4.0, params.directional_kappa)
        else:
            radius = params.search_radius * math.sqrt(float(self.rng.uniform()))
            angle = float(self.rng.uniform(-math.pi, math.pi))
            waypoint = (center_x + radius * math.cos(angle), center_y + radius * math.sin(angle))
            kappa = params.directional_kappa

        self.runtime.waypoint = waypoint
        bearing = self._bearing_to(motion, waypoint)
        desired_heading = float(wrap_angle(bearing + self.rng.vonmises(0.0, kappa)))
        motion.target_heading = self._select_route_heading(motion, waypoint, desired_heading)
        motion.target_speed = params.speed.sample(self.rng) * speed_multiplier

    def _weather_drivers(
        self,
        environment: EnvironmentalSample,
    ) -> tuple[float, float, float]:
        config = self.config.environmental_behavior
        weather = environment.weather
        heat = np.clip(
            (weather.temperature_c - config.heat_threshold_c) / config.heat_scale_c,
            0.0,
            2.0,
        )
        rain = np.clip(weather.precipitation_mm_h / config.rain_scale_mm_h, 0.0, 2.0)
        wind = np.clip(
            (weather.wind_speed_m_s - config.wind_threshold_m_s) / config.wind_scale_m_s,
            0.0,
            2.0,
        )
        return float(heat), float(rain), float(wind)

    def _duration_multiplier(
        self,
        state: BehavioralState,
        environment: EnvironmentalSample,
    ) -> float:
        multiplier = 1.0
        if self.config.environmental_response_enabled:
            heat, rain, wind = self._weather_drivers(environment)
            response = self.config.environmental_behavior.state_responses[state]
            multiplier *= math.exp(
                response.duration_heat * heat
                + response.duration_rain * rain
                + response.duration_wind * wind
            )
            environment_config = self.config.environmental_behavior
            multiplier = float(np.clip(
                multiplier,
                environment_config.minimum_duration_multiplier,
                environment_config.maximum_duration_multiplier,
            ))
        if self.config.diel_activity.enabled:
            activity = max(0.05, self._diel_activity_multiplier(environment))
            strength = self.config.diel_activity.duration_strength
            multiplier *= (
                activity ** (-strength)
                if state is BehavioralState.REST
                else activity ** strength
            )
            diel = self.config.diel_activity
            multiplier = float(np.clip(
                multiplier,
                diel.minimum_duration_multiplier,
                diel.maximum_duration_multiplier,
            ))
        return multiplier

    def _speed_multiplier(
        self,
        state: BehavioralState,
        environment: EnvironmentalSample,
    ) -> float:
        if not self.config.environmental_response_enabled:
            return 1.0
        heat, rain, wind = self._weather_drivers(environment)
        response = self.config.environmental_behavior.state_responses[state]
        multiplier = math.exp(
            response.speed_heat * heat
            + response.speed_rain * rain
            + response.speed_wind * wind
        )
        config = self.config.environmental_behavior
        return float(np.clip(
            multiplier,
            config.minimum_speed_multiplier,
            config.maximum_speed_multiplier,
        ))

    def _select_route_heading(
        self,
        motion: MotionState,
        destination: tuple[float, float],
        desired_heading: float,
    ) -> float:
        """Score and sample candidates using generic and profile terrain terms."""

        route = self.config.terrain_route_parameters[self.runtime.state]
        if not self.config.terrain_response_enabled or route.candidate_count == 1:
            self._reset_route_diagnostics(desired_heading)
            return desired_heading

        headings = wrap_angle(
            desired_heading
            + np.linspace(-route.half_angle, route.half_angle, route.candidate_count)
        )
        current_elevation = float(self.world.elevation(motion.x, motion.y))
        current_goal_distance = math.hypot(
            destination[0] - motion.x, destination[1] - motion.y,
        )
        utilities = np.full(route.candidate_count, -math.inf, dtype=float)
        progresses = np.zeros(route.candidate_count, dtype=float)
        grades = np.zeros(route.candidate_count, dtype=float)
        elevation_changes = np.zeros(route.candidate_count, dtype=float)
        endpoint_slopes = np.zeros(route.candidate_count, dtype=float)
        ruggedness_values = np.zeros(route.candidate_count, dtype=float)
        profile_terrain_utilities = np.zeros(route.candidate_count, dtype=float)
        habitat_classes = np.full(route.candidate_count, "GRASS_OPEN", dtype=object)
        habitat_suitabilities = np.zeros(route.candidate_count, dtype=float)
        selection = self.config.terrain_selection

        for index, candidate_heading in enumerate(headings):
            candidate_x = motion.x + route.lookahead_distance * math.cos(float(candidate_heading))
            candidate_y = motion.y + route.lookahead_distance * math.sin(float(candidate_heading))
            try:
                candidate_elevation = float(self.world.elevation(candidate_x, candidate_y))
                candidate_slope = float(self.world.slope(candidate_x, candidate_y))
                candidate_ruggedness = (
                    self._local_ruggedness(candidate_x, candidate_y)
                    if selection.ruggedness_per_10m != 0.0 else 0.0
                )
                habitat_method = getattr(self.world, "habitat", None)
                candidate_habitat = (
                    str(habitat_method(candidate_x, candidate_y))
                    if habitat_method is not None else "GRASS_OPEN"
                )
            except ValueError:
                continue
            if candidate_habitat not in HABITAT_CLASSES:
                raise ValueError(f"Unknown habitat class returned by world: {candidate_habitat}")
            habitat_suitability = float(
                self.config.habitat_preferences[self.runtime.state][candidate_habitat]
            )
            candidate_goal_distance = math.hypot(
                destination[0] - candidate_x, destination[1] - candidate_y,
            )
            progress = (current_goal_distance - candidate_goal_distance) / route.lookahead_distance
            elevation_change = candidate_elevation - current_elevation
            grade = elevation_change / route.lookahead_distance
            absolute_grade = abs(grade)
            persistence = math.cos(float(wrap_angle(candidate_heading - motion.heading)))
            extreme_excess = max(0.0, absolute_grade - route.extreme_slope_threshold)
            profile_log_utility = (
                selection.elevation_per_100m * candidate_elevation / 100.0
                + selection.slope_per_10deg * math.degrees(candidate_slope) / 10.0
                + selection.ruggedness_per_10m * candidate_ruggedness / 10.0
            )
            utility = (
                route.progress_weight * progress
                + route.persistence_weight * persistence
                - route.slope_weight * absolute_grade
                - route.uphill_weight * max(0.0, grade)
                - route.downhill_weight * max(0.0, -grade)
                - route.extreme_slope_weight * extreme_excess * extreme_excess
                + route.habitat_weight * habitat_suitability
                + route.choice_temperature * profile_log_utility
                + float(self.route_rng.normal(0.0, route.utility_noise_sd))
            )
            progresses[index] = progress
            grades[index] = grade
            elevation_changes[index] = elevation_change
            endpoint_slopes[index] = candidate_slope
            ruggedness_values[index] = candidate_ruggedness
            profile_terrain_utilities[index] = profile_log_utility
            habitat_classes[index] = candidate_habitat
            habitat_suitabilities[index] = habitat_suitability
            utilities[index] = utility

        valid = np.isfinite(utilities)
        if not np.any(valid):
            self._reset_route_diagnostics(desired_heading)
            return desired_heading
        valid_indices = np.flatnonzero(valid)
        valid_utilities = utilities[valid]
        logits = (valid_utilities - valid_utilities.max()) / route.choice_temperature
        probabilities = np.exp(logits)
        probabilities /= probabilities.sum()
        chosen_index = int(self.route_rng.choice(valid_indices, p=probabilities))
        chosen_heading = float(headings[chosen_index])

        self.runtime.route_goal_heading = float(wrap_angle(desired_heading))
        self.runtime.route_chosen_heading = chosen_heading
        self.runtime.route_candidate_count = int(valid.sum())
        self.runtime.route_choice_utility = float(utilities[chosen_index])
        self.runtime.route_progress = float(progresses[chosen_index])
        self.runtime.route_grade = float(grades[chosen_index])
        self.runtime.route_slope = math.atan(abs(float(grades[chosen_index])))
        self.runtime.route_elevation_change = float(elevation_changes[chosen_index])
        self.runtime.route_endpoint_slope = float(endpoint_slopes[chosen_index])
        self.runtime.route_ruggedness = float(ruggedness_values[chosen_index])
        self.runtime.route_profile_terrain_utility = float(profile_terrain_utilities[chosen_index])
        self.runtime.route_habitat_class = str(habitat_classes[chosen_index])
        self.runtime.route_habitat_suitability = float(habitat_suitabilities[chosen_index])
        self.runtime.route_habitat_utility = route.habitat_weight * self.runtime.route_habitat_suitability
        return chosen_heading

    def _local_ruggedness(self, x: float, y: float) -> float:
        """Return a profile-configured local-relief proxy through the World interface."""

        radius = self.config.terrain_selection.ruggedness_radius_m
        center = float(self.world.elevation(x, y))
        differences: list[float] = []
        for angle in np.linspace(0.0, TAU, 8, endpoint=False):
            try:
                neighbor = float(self.world.elevation(
                    x + radius * math.cos(float(angle)),
                    y + radius * math.sin(float(angle)),
                ))
            except ValueError:
                continue
            differences.append(abs(neighbor - center))
        return float(np.mean(differences)) if differences else 0.0

    def _reset_route_diagnostics(self, heading: float) -> None:
        self.runtime.route_goal_heading = float(wrap_angle(heading))
        self.runtime.route_chosen_heading = float(wrap_angle(heading))
        self.runtime.route_candidate_count = 0
        self.runtime.route_choice_utility = 0.0
        self.runtime.route_progress = 0.0
        self.runtime.route_grade = 0.0
        self.runtime.route_slope = 0.0
        self.runtime.route_elevation_change = 0.0
        self.runtime.route_endpoint_slope = 0.0
        self.runtime.route_ruggedness = 0.0
        self.runtime.route_profile_terrain_utility = 0.0
        self.runtime.route_habitat_class = "GRASS_OPEN"
        self.runtime.route_habitat_suitability = 0.0
        self.runtime.route_habitat_utility = 0.0

    def _waypoint_reached(self, motion: MotionState, params: StateParameters) -> bool:
        assert self.runtime.waypoint is not None
        wx, wy = self.runtime.waypoint
        return math.hypot(wx - motion.x, wy - motion.y) <= params.arrival_tolerance

    @staticmethod
    def _bearing_to(motion: MotionState, destination: tuple[float, float]) -> float:
        return math.atan2(destination[1] - motion.y, destination[0] - motion.x)


class AnimalSimulator:
    """Coordinates behavior, movement, world queries, and truth recording."""

    def __init__(
        self,
        config: SimulationConfig | None = None,
        world: World | None = None,
        controller: MovementController | None = None,
    ) -> None:
        self.config = config or SimulationConfig()
        self.world = world or FlatWorld()
        self.controller = controller or LimitedLocomotionController(
            self.config.locomotion_parameters
        )
        self.last_state_transition_count = 0
        self.last_bout_count = 0

    def run(self) -> pd.DataFrame:
        """Run one exactly reproducible simulation and return ground truth.

        Samples include both t=0 and the configured ending time when duration
        is an exact multiple of dt. Thus a 10-second, 50-Hz run has 501 rows
        representing 500 propagated intervals.
        """

        cfg = self.config
        rng = np.random.default_rng(cfg.random_seed)
        route_rng = np.random.default_rng(
            np.random.SeedSequence([cfg.random_seed, 0x54455252])
        )
        weather_rng = np.random.default_rng(
            np.random.SeedSequence([cfg.random_seed, 0x57454154])
        )
        behavior = BehaviorModel(cfg, rng, route_rng, self.world)
        start_time = pd.Timestamp(cfg.start_timestamp)
        clock = WorldClock(cfg.clock_config)
        weather_model = WeatherModel(
            start_time,
            cfg.duration_seconds,
            weather_rng,
            cfg.weather_config,
        )
        motion = MotionState(
            x=cfg.initial_x,
            y=cfg.initial_y,
            heading=float(wrap_angle(cfg.initial_heading)),
            target_heading=float(wrap_angle(cfg.initial_heading)),
        )
        initial_environment = EnvironmentalSample(
            clock.sample(start_time),
            weather_model.sample(0.0, start_time),
        )
        behavior.initialize(motion, initial_environment)

        n_intervals = int(math.floor(cfg.duration_seconds / cfg.dt + 1e-12))
        times = np.arange(n_intervals + 1, dtype=float) * cfg.dt
        records: list[dict[str, object]] = []
        previous_step_distance = 0.0
        previous_acceleration = 0.0
        previous_turn_rate = 0.0
        previous_locomotion_state = behavior.runtime.state
        previous_locomotion_limits = cfg.locomotion_parameters[previous_locomotion_state]
        cumulative_distance = 0.0

        for index, time_seconds in enumerate(times):
            timestamp = start_time + pd.to_timedelta(time_seconds, unit="s")
            environment = EnvironmentalSample(
                clock.sample(timestamp),
                weather_model.sample(time_seconds, timestamp),
            )
            behavior.prepare_intention(motion, environment)
            vx = motion.speed * math.cos(motion.heading)
            vy = motion.speed * math.sin(motion.heading)
            elevation_true = float(self.world.elevation(motion.x, motion.y))
            slope_true = float(self.world.slope(motion.x, motion.y))
            aspect_true = float(self.world.aspect(motion.x, motion.y))
            gradient_x, gradient_y = self.world.gradient(motion.x, motion.y)
            habitat_method = getattr(self.world, "habitat", None)
            habitat_true = str(habitat_method(motion.x, motion.y)) if habitat_method else "GRASS_OPEN"
            runtime = behavior.runtime
            locomotion_limits = cfg.locomotion_parameters[runtime.state]
            records.append(
                {
                    "timestamp": timestamp,
                    "datetime": environment.clock.datetime,
                    "date": environment.clock.date,
                    "time_of_day": environment.clock.time_of_day,
                    "hour": environment.clock.hour,
                    "is_daylight": environment.clock.is_daylight,
                    "daylight_status": environment.clock.daylight_status,
                    "sunrise": environment.clock.sunrise,
                    "sunset": environment.clock.sunset,
                    "temperature_c": environment.weather.temperature_c,
                    "precipitation_mm_h": environment.weather.precipitation_mm_h,
                    "wind_speed_m_s": environment.weather.wind_speed_m_s,
                    "rain_event_id": environment.weather.rain_event_id,
                    "time_seconds": time_seconds,
                    "x_true": motion.x,
                    "y_true": motion.y,
                    "vx_true": vx,
                    "vy_true": vy,
                    "elevation_true": elevation_true,
                    "slope_true": slope_true,
                    "aspect_true": aspect_true,
                    "terrain_gradient_x": float(gradient_x),
                    "terrain_gradient_y": float(gradient_y),
                    "habitat_true": habitat_true,
                    "speed_true": motion.speed,
                    "heading_true": motion.heading,
                    "target_speed": motion.target_speed,
                    "target_heading": motion.target_heading,
                    "route_goal_heading": runtime.route_goal_heading,
                    "route_chosen_heading": runtime.route_chosen_heading,
                    "route_candidate_count": runtime.route_candidate_count,
                    "route_choice_utility": runtime.route_choice_utility,
                    "route_progress": runtime.route_progress,
                    "route_grade": runtime.route_grade,
                    "route_slope": runtime.route_slope,
                    "route_elevation_change": runtime.route_elevation_change,
                    "route_endpoint_slope": runtime.route_endpoint_slope,
                    "route_ruggedness": runtime.route_ruggedness,
                    "route_profile_terrain_utility": runtime.route_profile_terrain_utility,
                    "route_habitat_class": runtime.route_habitat_class,
                    "route_habitat_suitability": runtime.route_habitat_suitability,
                    "route_habitat_utility": runtime.route_habitat_utility,
                    "environment_transition_probability": (
                        runtime.environment_transition_probability
                    ),
                    "environment_duration_multiplier": (
                        runtime.environment_duration_multiplier
                    ),
                    "environment_speed_multiplier": runtime.environment_speed_multiplier,
                    "acceleration_true": previous_acceleration,
                    "turn_rate_true": previous_turn_rate,
                    # Rates describe the interval ending at this timestamp, so
                    # these identify the state and exact limits that produced them.
                    "locomotion_state_true": previous_locomotion_state.value,
                    "maximum_acceleration": previous_locomotion_limits.maximum_acceleration,
                    "maximum_deceleration": previous_locomotion_limits.maximum_deceleration,
                    "maximum_turn_rate": previous_locomotion_limits.maximum_turn_rate,
                    "state_true": runtime.state.value,
                    "state_elapsed_time": runtime.state_elapsed,
                    "state_remaining_time": max(0.0, runtime.state_duration - runtime.state_elapsed),
                    "movement_decision_id": runtime.movement_decision_id,
                    "step_distance": previous_step_distance,
                    "cumulative_distance": cumulative_distance,
                    "random_seed": cfg.random_seed,
                    "profile_name": cfg.profile_name,
                }
            )

            if index < n_intervals:
                result = self.controller.propagate(
                    motion,
                    cfg.dt,
                    self.world,
                    runtime.state,
                )
                previous_step_distance = result.step_distance
                previous_acceleration = result.acceleration
                previous_turn_rate = result.turn_rate
                previous_locomotion_state = runtime.state
                previous_locomotion_limits = locomotion_limits
                cumulative_distance += previous_step_distance
                behavior.advance_clocks(cfg.dt)

        self.last_state_transition_count = behavior.runtime.state_transition_count
        self.last_bout_count = behavior.runtime.bout_count
        return pd.DataFrame.from_records(records)


def save_trajectory(trajectory: pd.DataFrame, path: str | Path) -> Path:
    """Save truth data as CSV or Parquet, inferred from the suffix."""

    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    suffix = destination.suffix.lower()
    if suffix == ".csv":
        trajectory.to_csv(destination, index=False)
    elif suffix in {".parquet", ".pq"}:
        try:
            trajectory.to_parquet(destination, index=False)
        except ImportError as exc:
            raise ImportError("Parquet output requires pyarrow or fastparquet.") from exc
    else:
        raise ValueError("Output path must end in .csv, .parquet, or .pq.")
    return destination


STATE_COLORS = {
    BehavioralState.REST.value: "#7570b3",
    BehavioralState.WALK.value: "#1b9e77",
    BehavioralState.SEARCH.value: "#e6ab02",
    BehavioralState.RUN.value: "#d95f02",
}
HABITAT_COLORS = {
    "FOREST": "#225e32", "SHRUB": "#798f3c", "GRASS_OPEN": "#deca70",
    "WETLAND": "#4393b1", "BARREN": "#99897c",
}


def create_diagnostic_plots(
    trajectory: pd.DataFrame,
    output_directory: str | Path,
    *,
    show: bool = False,
) -> list[Path]:
    """Create and save the five requested visual-validation plots."""

    import matplotlib

    if not show:
        # Keep script execution reliable on servers and bundled GIS Python
        # installations that do not have a usable GUI event loop.
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    output = Path(output_directory)
    output.mkdir(parents=True, exist_ok=True)
    saved: list[Path] = []

    def finish(fig: object, filename: str) -> None:
        path = output / filename
        fig.tight_layout()  # type: ignore[attr-defined]
        fig.savefig(path, dpi=160, bbox_inches="tight")  # type: ignore[attr-defined]
        saved.append(path)
        if not show:
            plt.close(fig)

    profile_label = str(trajectory["profile_name"].iloc[0]) if "profile_name" in trajectory else "generic"
    fig, ax = plt.subplots(figsize=(8, 7))
    ax.plot(trajectory["x_true"], trajectory["y_true"], color="#303030", linewidth=0.8)
    ax.scatter(trajectory["x_true"].iloc[0], trajectory["y_true"].iloc[0], c="green", s=35, label="start")
    ax.scatter(trajectory["x_true"].iloc[-1], trajectory["y_true"].iloc[-1], c="red", s=35, label="end")
    ax.set(title=f"{profile_label}: true XY trajectory", xlabel="x (m)", ylabel="y (m)", aspect="equal")
    ax.legend()
    finish(fig, "01_xy_trajectory.png")

    fig, ax = plt.subplots(figsize=(8, 7))
    for state in BehavioralState:
        mask = trajectory["state_true"].eq(state.value)
        ax.scatter(
            trajectory.loc[mask, "x_true"],
            trajectory.loc[mask, "y_true"],
            s=2,
            alpha=0.75,
            color=STATE_COLORS[state.value],
            label=state.value,
        )
    ax.set(title=f"{profile_label}: true trajectory by behavioral state", xlabel="x (m)", ylabel="y (m)", aspect="equal")
    ax.legend(markerscale=4)
    finish(fig, "02_xy_by_state.png")

    fig, ax = plt.subplots(figsize=(10, 3.5))
    ax.plot(
        trajectory["time_seconds"], trajectory["target_speed"],
        linewidth=0.65, alpha=0.65, label="target",
    )
    ax.plot(
        trajectory["time_seconds"], trajectory["speed_true"],
        linewidth=0.9, label="actual",
    )
    ax.set(title="Target versus actual speed", xlabel="time (s)", ylabel="speed (m/s)")
    ax.legend()
    finish(fig, "03_speed_vs_time.png")

    state_codes = {state.value: index for index, state in enumerate(BehavioralState)}
    fig, ax = plt.subplots(figsize=(10, 3.5))
    values = trajectory["state_true"].map(state_codes)
    ax.step(trajectory["time_seconds"], values, where="post", linewidth=1.0)
    ax.set_yticks(list(state_codes.values()), labels=list(state_codes.keys()))
    ax.set(title="Ground-truth behavioral state", xlabel="time (s)", ylabel="state")
    finish(fig, "04_state_vs_time.png")

    fig, ax = plt.subplots(figsize=(10, 3.5))
    actual_heading = trajectory["heading_true"].to_numpy()
    target_heading = trajectory["target_heading"].to_numpy()
    actual_unwrapped = np.unwrap(actual_heading)
    target_near_actual = actual_unwrapped + wrap_angle(target_heading - actual_heading)
    ax.plot(
        trajectory["time_seconds"], target_near_actual,
        linewidth=0.55, alpha=0.55, label="target",
    )
    ax.plot(
        trajectory["time_seconds"], actual_unwrapped,
        linewidth=0.8, label="actual",
    )
    ax.set(
        title="Target versus actual heading (unwrapped for continuity)",
        xlabel="time (s)", ylabel="unwrapped heading (rad)",
    )
    ax.legend()
    finish(fig, "05_heading_vs_time.png")

    if "elevation_true" in trajectory and (
        float(np.ptp(trajectory["elevation_true"])) > 1e-9
        or float(trajectory["slope_true"].max()) > 1e-9
    ):
        fig, elevation_axis = plt.subplots(figsize=(10, 3.5))
        slope_axis = elevation_axis.twinx()
        elevation_line = elevation_axis.plot(
            trajectory["time_seconds"], trajectory["elevation_true"],
            color="#1f77b4", linewidth=0.9, label="elevation",
        )
        slope_line = slope_axis.plot(
            trajectory["time_seconds"], np.degrees(trajectory["slope_true"]),
            color="#d95f02", linewidth=0.75, alpha=0.8, label="slope",
        )
        elevation_axis.set(
            title="Terrain beneath the true trajectory",
            xlabel="time (s)", ylabel="elevation (m)",
        )
        slope_axis.set_ylabel("slope (degrees)")
        lines = elevation_line + slope_line
        elevation_axis.legend(lines, [line.get_label() for line in lines], loc="best")
        finish(fig, "06_terrain_vs_time.png")

    route_decisions = trajectory.loc[
        trajectory["route_candidate_count"].gt(0)
    ].drop_duplicates("movement_decision_id")
    if not route_decisions.empty:
        fig, grade_axis = plt.subplots(figsize=(10, 3.5))
        deviation_axis = grade_axis.twinx()
        signed_slope_degrees = np.degrees(np.arctan(route_decisions["route_grade"]))
        route_deviation = np.degrees(
            np.abs(
                wrap_angle(
                    route_decisions["route_chosen_heading"].to_numpy()
                    - route_decisions["route_goal_heading"].to_numpy()
                )
            )
        )
        grade_points = grade_axis.scatter(
            route_decisions["time_seconds"], signed_slope_degrees,
            s=9, alpha=0.7, color="#1b9e77", label="chosen signed slope",
        )
        deviation_line = deviation_axis.plot(
            route_decisions["time_seconds"], route_deviation,
            linewidth=0.65, alpha=0.65, color="#7570b3", label="goal deviation",
        )
        grade_axis.axhline(0.0, color="#555555", linewidth=0.5)
        grade_axis.set(
            title="Terrain-aware route decisions",
            xlabel="time (s)", ylabel="chosen candidate slope (degrees)",
        )
        deviation_axis.set_ylabel("absolute deviation from goal (degrees)")
        handles = [grade_points, deviation_line[0]]
        grade_axis.legend(handles, [handle.get_label() for handle in handles], loc="best")
        finish(fig, "07_route_choice_vs_time.png")

    datetimes = pd.to_datetime(trajectory["datetime"])
    daylight = trajectory["is_daylight"].to_numpy(dtype=bool)
    fig, axes = plt.subplots(3, 1, figsize=(11, 7), sharex=True)
    axes[0].plot(datetimes, trajectory["temperature_c"], color="#d95f02", linewidth=0.9)
    axes[0].set_ylabel("temperature (C)")
    axes[1].fill_between(
        datetimes,
        0.0,
        trajectory["precipitation_mm_h"],
        color="#1f78b4",
        alpha=0.75,
    )
    axes[1].set_ylabel("rain (mm/h)")
    axes[2].plot(datetimes, trajectory["wind_speed_m_s"], color="#666666", linewidth=0.8)
    axes[2].set_ylabel("wind (m/s)")
    axes[2].set_xlabel("datetime")
    for axis in axes:
        axis.fill_between(
            datetimes,
            0.0,
            1.0,
            where=daylight,
            transform=axis.get_xaxis_transform(),
            color="#fff2a8",
            alpha=0.20,
            label="daylight",
        )
    axes[0].set_title("Environmental truth through time")
    axes[0].legend(loc="best")
    finish(fig, "08_environment_vs_time.png")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for state in BehavioralState:
        mask = trajectory["state_true"].eq(state.value)
        axes[0].scatter(
            trajectory.loc[mask, "temperature_c"],
            trajectory.loc[mask, "speed_true"],
            s=3,
            alpha=0.35,
            color=STATE_COLORS[state.value],
            label=state.value,
        )
        axes[1].scatter(
            trajectory.loc[mask, "precipitation_mm_h"],
            trajectory.loc[mask, "speed_true"],
            s=3,
            alpha=0.35,
            color=STATE_COLORS[state.value],
            label=state.value,
        )
    axes[0].set(
        title="State and speed versus temperature",
        xlabel="temperature (C)",
        ylabel="speed (m/s)",
    )
    axes[1].set(
        title="State and speed versus precipitation",
        xlabel="precipitation (mm/h)",
        ylabel="speed (m/s)",
    )
    axes[0].legend(markerscale=3)
    finish(fig, "09_behavior_vs_weather.png")

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for habitat in HABITAT_CLASSES:
        mask = trajectory["habitat_true"].eq(habitat)
        axes[0].scatter(
            trajectory.loc[mask, "x_true"], trajectory.loc[mask, "y_true"],
            s=4, alpha=0.7, color=HABITAT_COLORS[habitat], label=habitat,
        )
    axes[0].set(title="True track by habitat encountered", xlabel="x (m)", ylabel="y (m)", aspect="equal")
    axes[0].legend(markerscale=3, fontsize=8)
    habitat_decisions = trajectory.loc[
        trajectory["route_candidate_count"].gt(0)
    ].drop_duplicates("movement_decision_id")
    for state in BehavioralState:
        mask = habitat_decisions["state_true"].eq(state.value)
        axes[1].scatter(
            habitat_decisions.loc[mask, "time_seconds"],
            habitat_decisions.loc[mask, "route_habitat_suitability"],
            s=11, alpha=0.7, color=STATE_COLORS[state.value], label=state.value,
        )
    axes[1].axhline(0.0, color="#555555", linewidth=0.6)
    axes[1].set(
        title="Suitability of chosen route candidates",
        xlabel="time (s)", ylabel="generic habitat suitability", ylim=(-1.05, 1.05),
    )
    axes[1].legend(fontsize=8)
    finish(fig, "10_habitat_route_choice.png")

    if show:
        plt.show()
    return saved


def create_animation(
    trajectory: pd.DataFrame,
    output_path: str | Path,
    *,
    fps: int = 20,
    maximum_frames: int = 900,
) -> Path:
    """Save a compact GIF with a point, heading indicator, and state label."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter

    destination = Path(output_path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    frame_indices = np.unique(
        np.linspace(0, len(trajectory) - 1, min(maximum_frames, len(trajectory)), dtype=int)
    )
    x = trajectory["x_true"].to_numpy()
    y = trajectory["y_true"].to_numpy()
    heading = trajectory["heading_true"].to_numpy()
    state = trajectory["state_true"].to_numpy()

    x_span = max(float(np.ptp(x)), 10.0)
    y_span = max(float(np.ptp(y)), 10.0)
    margin = 0.08 * max(x_span, y_span)
    indicator_length = 0.035 * max(x_span, y_span)

    fig, ax = plt.subplots(figsize=(7, 7))
    ax.set(
        xlim=(float(x.min()) - margin, float(x.max()) + margin),
        ylim=(float(y.min()) - margin, float(y.max()) + margin),
        xlabel="x (m)",
        ylabel="y (m)",
        title=f"{str(trajectory['profile_name'].iloc[0]) if 'profile_name' in trajectory else 'generic'} true trajectory (time-compressed)",
        aspect="equal",
    )
    trail, = ax.plot([], [], color="#555555", linewidth=0.8, alpha=0.65)
    point, = ax.plot([], [], "o", markersize=7)
    direction, = ax.plot([], [], color="black", linewidth=1.5)
    label = ax.text(0.02, 0.98, "", transform=ax.transAxes, va="top")

    def update(frame_number: int) -> tuple[object, ...]:
        index = int(frame_indices[frame_number])
        trail.set_data(x[: index + 1], y[: index + 1])
        point.set_data([x[index]], [y[index]])
        point.set_color(STATE_COLORS[str(state[index])])
        hx = x[index] + indicator_length * math.cos(heading[index])
        hy = y[index] + indicator_length * math.sin(heading[index])
        direction.set_data([x[index], hx], [y[index], hy])
        label.set_text(
            f"t = {trajectory['time_seconds'].iloc[index]:.1f} s\nstate = {state[index]}"
        )
        return trail, point, direction, label

    animation = FuncAnimation(fig, update, frames=len(frame_indices), interval=1000 / fps, blit=True)
    animation.save(destination, writer=PillowWriter(fps=fps))
    plt.close(fig)
    return destination


def summarize_trajectory(trajectory: pd.DataFrame, transition_count: int) -> str:
    """Build the requested readable demonstration summary."""

    dt = float(trajectory["time_seconds"].iloc[1] - trajectory["time_seconds"].iloc[0])
    # Rows describe samples at both interval boundaries. Only rows preceding a
    # propagated interval contribute time, so the summary totals exactly the
    # configured duration instead of duration + dt.
    interval_states = trajectory["state_true"].iloc[:-1]
    state_seconds = interval_states.groupby(interval_states, observed=True).size().mul(dt)
    mean_speeds = trajectory.groupby("state_true", observed=True)["speed_true"].mean()
    lines = [
        f"Animal simulator summary: {str(trajectory['profile_name'].iloc[0]) if 'profile_name' in trajectory else 'generic'} profile",
        f"Simulation duration: {trajectory['time_seconds'].iloc[-1]:.2f} s",
        f"Number of samples: {len(trajectory):,}",
        f"Total distance: {trajectory['cumulative_distance'].iloc[-1]:.2f} m",
        f"Number of state transitions: {transition_count}",
        "Time by state:",
    ]
    for state in BehavioralState:
        lines.append(f"  {state.value:6s}: {state_seconds.get(state.value, 0.0):8.2f} s")
    lines.append("Mean speed by state:")
    for state in BehavioralState:
        value = mean_speeds.get(state.value, float("nan"))
        lines.append(f"  {state.value:6s}: {value:8.3f} m/s")
    lines.extend(
        [
            "Terrain encountered:",
            f"  elevation range: {trajectory['elevation_true'].min():.2f} to "
            f"{trajectory['elevation_true'].max():.2f} m",
            f"  maximum slope: {np.degrees(trajectory['slope_true']).max():.2f} degrees",
        ]
    )
    rain_depth_mm = float(
        trajectory["precipitation_mm_h"].iloc[:-1].sum() * dt / 3_600.0
    )
    daylight_seconds = float(trajectory["is_daylight"].iloc[:-1].sum() * dt)
    lines.extend(
        [
            "Clock and weather:",
            f"  start: {trajectory['datetime'].iloc[0]}",
            f"  end: {trajectory['datetime'].iloc[-1]}",
            f"  sunrise / sunset: {trajectory['sunrise'].iloc[0]} / "
            f"{trajectory['sunset'].iloc[0]}",
            f"  daylight during run: {daylight_seconds:.2f} s",
            f"  temperature range: {trajectory['temperature_c'].min():.2f} to "
            f"{trajectory['temperature_c'].max():.2f} C",
            f"  mean wind speed: {trajectory['wind_speed_m_s'].mean():.2f} m/s",
            f"  accumulated precipitation: {rain_depth_mm:.3f} mm",
        ]
    )
    return "\n".join(lines)


def _single_state_config(state: BehavioralState, duration: float, seed: int) -> SimulationConfig:
    """Build a long, forced-state configuration for robust behavioral tests."""

    parameters = placeholder_state_parameters()
    original = parameters[state]
    parameters[state] = StateParameters(
        speed=original.speed,
        duration=PositiveDistribution.fixed(duration + 10.0),
        decision_interval=original.decision_interval,
        directional_kappa=original.directional_kappa,
        waypoint_distance=original.waypoint_distance,
        search_radius=original.search_radius,
        arrival_tolerance=original.arrival_tolerance,
    )
    return SimulationConfig(
        duration_seconds=duration,
        random_seed=seed,
        initial_state=state,
        state_parameters=parameters,
    )


class SimulatorTests(unittest.TestCase):
    """Automated behavioral and V0.2 locomotion-physics checks."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.mixed = AnimalSimulator(SimulationConfig(duration_seconds=180.0, random_seed=771)).run()

    def test_identical_seed_is_identical(self) -> None:
        config = SimulationConfig(duration_seconds=30.0, random_seed=42)
        pd.testing.assert_frame_equal(AnimalSimulator(config).run(), AnimalSimulator(config).run())

    def test_route_rng_does_not_shift_behavior_random_draws(self) -> None:
        enabled = SimulationConfig(duration_seconds=10.0, random_seed=4242)
        disabled = SimulationConfig(
            duration_seconds=10.0,
            random_seed=4242,
            terrain_response_enabled=False,
        )
        enabled_track = AnimalSimulator(enabled, world=FlatWorld()).run()
        disabled_track = AnimalSimulator(disabled, world=FlatWorld()).run()
        pd.testing.assert_series_equal(
            enabled_track["state_true"], disabled_track["state_true"]
        )
        pd.testing.assert_series_equal(
            enabled_track["target_speed"], disabled_track["target_speed"]
        )

    def test_expected_number_of_timesteps(self) -> None:
        trajectory = AnimalSimulator(SimulationConfig(duration_seconds=10.0, dt=0.02)).run()
        self.assertEqual(len(trajectory), 501)

    def test_no_nans_in_core_values(self) -> None:
        core = [
            "x_true", "y_true", "vx_true", "vy_true", "speed_true",
            "heading_true", "target_speed", "target_heading", "state_true",
            "acceleration_true", "turn_rate_true", "locomotion_state_true",
            "elevation_true", "slope_true", "aspect_true",
            "terrain_gradient_x", "terrain_gradient_y",
            "route_goal_heading", "route_chosen_heading",
            "route_choice_utility", "route_progress", "route_grade",
            "route_slope", "route_elevation_change",
            "route_habitat_suitability", "route_habitat_utility",
            "hour", "temperature_c", "precipitation_mm_h", "wind_speed_m_s",
            "environment_transition_probability",
            "environment_duration_multiplier", "environment_speed_multiplier",
        ]
        self.assertFalse(self.mixed[core].isna().any().any())
        self.assertTrue(set(self.mixed["habitat_true"]).issubset(HABITAT_CLASSES))
        self.assertTrue(set(self.mixed["route_habitat_class"]).issubset(HABITAT_CLASSES))

    def test_world_clock_reports_sunrise_sunset_and_daylight(self) -> None:
        clock = WorldClock(WorldClockConfig())
        before = clock.sample(pd.Timestamp("2026-03-20T05:30:00-04:00"))
        after = clock.sample(pd.Timestamp("2026-03-20T06:30:00-04:00"))
        evening = clock.sample(pd.Timestamp("2026-03-20T18:30:00-04:00"))
        self.assertFalse(before.is_daylight)
        self.assertTrue(after.is_daylight)
        self.assertFalse(evening.is_daylight)
        self.assertLess(before.sunrise, before.sunset)
        self.assertGreater(clock.sample(before.sunrise).dawn_dusk_intensity, 0.99)

    def test_temperature_has_smooth_daily_cycle(self) -> None:
        weather_config = WeatherConfig(
            temperature_anomaly_sd_c=0.0,
            wind_anomaly_sd_m_s=0.0,
            rain_events_per_day=0.0,
        )
        start = pd.Timestamp("2026-03-20T00:00:00-04:00")
        model = WeatherModel(
            start,
            86_400.0,
            np.random.default_rng(77),
            weather_config,
        )
        cold = model.sample(3.0 * 3_600.0, start + pd.Timedelta(hours=3))
        warm = model.sample(15.0 * 3_600.0, start + pd.Timedelta(hours=15))
        self.assertGreater(warm.temperature_c, cold.temperature_c + 10.0)
        short_times = np.arange(0.0, 60.0, 0.02)
        temperatures = np.asarray([
            model.sample(seconds, start + pd.to_timedelta(seconds, unit="s")).temperature_c
            for seconds in short_times
        ])
        self.assertLess(float(np.abs(np.diff(temperatures)).max()), 0.01)

    def test_rain_is_a_smooth_multistep_event(self) -> None:
        weather_config = WeatherConfig(
            temperature_anomaly_sd_c=0.0,
            wind_anomaly_sd_m_s=0.0,
            rain_events_per_day=100.0,
            rain_duration_seconds=PositiveDistribution.fixed(600.0),
            rain_peak_intensity_mm_h=PositiveDistribution.fixed(5.0),
        )
        start = pd.Timestamp("2026-03-20T00:00:00-04:00")
        model = WeatherModel(
            start,
            6.0 * 3_600.0,
            np.random.default_rng(88),
            weather_config,
        )
        sample_times = np.arange(0.0, 6.0 * 3_600.0, 30.0)
        rain = np.asarray([
            model.sample(seconds, start + pd.to_timedelta(seconds, unit="s")).precipitation_mm_h
            for seconds in sample_times
        ])
        wet = rain > 0.0
        self.assertGreater(int(wet.sum()), 10)
        self.assertGreater(float(rain.max()), 4.0)
        self.assertLess(float(np.abs(np.diff(rain)).max()), 1.5)

    def test_environment_modifies_transition_duration_and_speed(self) -> None:
        config = SimulationConfig(duration_seconds=10.0, random_seed=303)
        model = BehaviorModel(
            config,
            np.random.default_rng(303),
            np.random.default_rng(304),
            FlatWorld(),
        )
        clock = WorldClock(config.clock_config)
        midday_clock = clock.sample(pd.Timestamp("2026-03-20T12:00:00-04:00"))
        twilight_clock = clock.sample(pd.Timestamp("2026-03-20T06:00:00-04:00"))
        mild = EnvironmentalSample(midday_clock, WeatherSample(18.0, 0.0, 2.0, 0))
        harsh = EnvironmentalSample(midday_clock, WeatherSample(36.0, 8.0, 12.0, 1))
        twilight = EnvironmentalSample(twilight_clock, WeatherSample(18.0, 0.0, 2.0, 0))
        mild_probabilities = model.transition_probabilities(mild)
        harsh_probabilities = model.transition_probabilities(harsh)
        twilight_probabilities = model.transition_probabilities(twilight)
        self.assertGreater(
            harsh_probabilities[BehavioralState.REST],
            mild_probabilities[BehavioralState.REST],
        )
        self.assertGreater(
            twilight_probabilities[BehavioralState.SEARCH],
            mild_probabilities[BehavioralState.SEARCH],
        )
        self.assertGreater(model._duration_multiplier(BehavioralState.REST, harsh), 1.0)
        self.assertLess(model._speed_multiplier(BehavioralState.WALK, harsh), 1.0)

    def test_flat_world_records_zero_terrain(self) -> None:
        terrain_columns = [
            "elevation_true", "slope_true", "aspect_true",
            "terrain_gradient_x", "terrain_gradient_y",
        ]
        self.assertTrue((self.mixed[terrain_columns] == 0.0).all().all())

    def test_geotiff_world_records_terrain_and_changes_route_choice(self) -> None:
        import tempfile

        from syntheticTerrain import GeoTIFFTerrainWorld, SyntheticTerrainWorld, TerrainConfig

        config = SimulationConfig(
            duration_seconds=10.0,
            random_seed=919,
            initial_x=1_500.0,
            initial_y=-1_450.0,
        )
        flat_track = AnimalSimulator(config, world=FlatWorld()).run()
        with tempfile.TemporaryDirectory() as temporary_directory:
            dem_path = Path(temporary_directory) / "integration_dem.tif"
            SyntheticTerrainWorld(
                TerrainConfig(resolution_m=20.0, random_seed=818)
            ).save_geotiff(dem_path)
            terrain_world = GeoTIFFTerrainWorld(dem_path)
            terrain_track = AnimalSimulator(config, world=terrain_world).run()

            self.assertFalse(
                np.array_equal(
                    flat_track["target_heading"].to_numpy(),
                    terrain_track["target_heading"].to_numpy(),
                )
            )
            for index in (0, 137, len(terrain_track) - 1):
                row = terrain_track.iloc[index]
                x, y = float(row["x_true"]), float(row["y_true"])
                gradient_x, gradient_y = terrain_world.gradient(x, y)
                self.assertAlmostEqual(row["elevation_true"], terrain_world.elevation(x, y))
                self.assertAlmostEqual(row["slope_true"], terrain_world.slope(x, y))
                self.assertAlmostEqual(row["aspect_true"], terrain_world.aspect(x, y))
                self.assertAlmostEqual(row["terrain_gradient_x"], gradient_x)
                self.assertAlmostEqual(row["terrain_gradient_y"], gradient_y)

    def test_walk_route_choice_reduces_grade_on_a_steep_ramp(self) -> None:
        class SteepRampWorld:
            def elevation(self, x: float, y: float) -> float:
                return 0.50 * x

            def gradient(self, x: float, y: float) -> tuple[float, float]:
                return 0.50, 0.0

            def slope(self, x: float, y: float) -> float:
                return math.atan(0.50)

            def aspect(self, x: float, y: float) -> float:
                return 1.5 * math.pi

        track = AnimalSimulator(
            _single_state_config(BehavioralState.WALK, 90.0, 515),
            world=SteepRampWorld(),
        ).run()
        decisions = track.loc[track["route_candidate_count"].gt(0)].drop_duplicates(
            "movement_decision_id"
        )
        goal_grade = np.abs(0.50 * np.cos(decisions["route_goal_heading"]))
        chosen_grade = np.abs(decisions["route_grade"])
        self.assertGreater(len(decisions), 20)
        self.assertLess(float(chosen_grade.mean()), 0.80 * float(goal_grade.mean()))

    def test_search_route_choice_prefers_suitable_habitat(self) -> None:
        class HabitatChoiceWorld(FlatWorld):
            def habitat(self, x: float, y: float) -> str:
                if y > 2.0:
                    return "FOREST"
                if y < -2.0:
                    return "BARREN"
                return "GRASS_OPEN"

        config = _single_state_config(BehavioralState.SEARCH, 30.0, 616)
        model = BehaviorModel(
            config, np.random.default_rng(616), np.random.default_rng(617),
            HabitatChoiceWorld(),
        )
        model.runtime.state = BehavioralState.SEARCH
        motion = MotionState(0.0, 0.0, 0.0, 0.0, 1.0, 0.0)
        suitability = []
        for _ in range(400):
            model._select_route_heading(motion, (100.0, 0.0), 0.0)
            suitability.append(model.runtime.route_habitat_suitability)
        self.assertGreater(float(np.mean(suitability)), 0.35)

    def test_rest_speed_is_near_zero(self) -> None:
        rest = AnimalSimulator(_single_state_config(BehavioralState.REST, 45.0, 11)).run()
        self.assertLess(float(rest["speed_true"].mean()), 0.02)

    def test_run_is_faster_than_walk(self) -> None:
        walk = AnimalSimulator(_single_state_config(BehavioralState.WALK, 90.0, 12)).run()
        run = AnimalSimulator(_single_state_config(BehavioralState.RUN, 90.0, 13)).run()
        self.assertGreater(float(run["speed_true"].mean()), 3.0 * float(walk["speed_true"].mean()))

    def test_search_is_more_tortuous_than_walk(self) -> None:
        walk = AnimalSimulator(_single_state_config(BehavioralState.WALK, 180.0, 14)).run()
        search = AnimalSimulator(_single_state_config(BehavioralState.SEARCH, 180.0, 15)).run()

        def turn_per_decision(frame: pd.DataFrame) -> float:
            decisions = frame.drop_duplicates("movement_decision_id")
            heading_change = np.abs(wrap_angle(np.diff(decisions["heading_true"].to_numpy())))
            return float(heading_change.mean())

        self.assertGreater(turn_per_decision(search), 2.0 * turn_per_decision(walk))

    def test_cumulative_distance_never_decreases(self) -> None:
        self.assertTrue((self.mixed["cumulative_distance"].diff().fillna(0.0) >= -1e-12).all())

    def test_states_are_valid(self) -> None:
        self.assertTrue(set(self.mixed["state_true"]).issubset({state.value for state in BehavioralState}))

    def test_heading_is_wrapped(self) -> None:
        heading = self.mixed["heading_true"]
        target = self.mixed["target_heading"]
        self.assertTrue(((heading >= -math.pi) & (heading < math.pi)).all())
        self.assertTrue(((target >= -math.pi) & (target < math.pi)).all())

    def test_actual_motion_does_not_instantly_adopt_target(self) -> None:
        speed_error = np.abs(self.mixed["target_speed"] - self.mixed["speed_true"])
        heading_error = np.abs(
            wrap_angle(self.mixed["target_heading"].to_numpy() - self.mixed["heading_true"].to_numpy())
        )
        self.assertGreater(float(speed_error.max()), 0.25)
        self.assertGreater(float(heading_error.max()), 0.25)

    def test_speed_changes_obey_state_limits(self) -> None:
        dt = 0.02
        states = self.mixed["state_true"].to_numpy()[:-1]
        speed_change = np.diff(self.mixed["speed_true"].to_numpy())
        acceleration_limits = np.asarray([
            placeholder_locomotion_parameters()[BehavioralState(state)].maximum_acceleration
            for state in states
        ]) * dt
        deceleration_limits = np.asarray([
            placeholder_locomotion_parameters()[BehavioralState(state)].maximum_deceleration
            for state in states
        ]) * dt
        self.assertTrue((speed_change <= acceleration_limits + 1e-10).all())
        self.assertTrue((speed_change >= -deceleration_limits - 1e-10).all())

    def test_heading_changes_obey_circular_turn_limits(self) -> None:
        dt = 0.02
        states = self.mixed["state_true"].to_numpy()[:-1]
        heading_change = np.abs(
            wrap_angle(np.diff(self.mixed["heading_true"].to_numpy()))
        )
        turn_limits = np.asarray([
            placeholder_locomotion_parameters()[BehavioralState(state)].maximum_turn_rate
            for state in states
        ]) * dt
        self.assertTrue((heading_change <= turn_limits + 1e-10).all())

    def test_recorded_rates_match_actual_continuous_changes(self) -> None:
        dt = 0.02
        expected_acceleration = np.diff(self.mixed["speed_true"].to_numpy()) / dt
        expected_turn_rate = wrap_angle(
            np.diff(self.mixed["heading_true"].to_numpy())
        ) / dt
        np.testing.assert_allclose(
            self.mixed["acceleration_true"].to_numpy()[1:],
            expected_acceleration,
            atol=1e-10,
        )
        np.testing.assert_allclose(
            self.mixed["turn_rate_true"].to_numpy()[1:],
            expected_turn_rate,
            atol=1e-10,
        )
        acceleration = self.mixed["acceleration_true"]
        self.assertTrue(
            (acceleration <= self.mixed["maximum_acceleration"] + 1e-10).all()
        )
        self.assertTrue(
            (acceleration >= -self.mixed["maximum_deceleration"] - 1e-10).all()
        )
        self.assertTrue(
            (
                self.mixed["turn_rate_true"].abs()
                <= self.mixed["maximum_turn_rate"] + 1e-10
            ).all()
        )


def run_self_tests() -> unittest.result.TestResult:
    """Run embedded tests and return their result object."""

    suite = unittest.defaultTestLoader.loadTestsFromTestCase(SimulatorTests)
    return unittest.TextTestRunner(verbosity=2).run(suite)


def _rerun_with_project_gdal_python(argv: list[str] | None = None) -> int | None:
    """Hand CLI execution to the project interpreter when this Python lacks GDAL."""

    try:
        from osgeo import gdal  # noqa: F401
        return None
    except ModuleNotFoundError:
        project_python = Path(__file__).resolve().parent / ".conda" / "python.exe"
        if not project_python.exists():
            raise ImportError(
                "GDAL is unavailable and the project interpreter was not found at "
                f"{project_python}. Recreate it from environment-gdal.yml."
            )
        if Path(sys.executable).resolve() == project_python.resolve():
            raise
        arguments = list(sys.argv[1:] if argv is None else argv)
        return subprocess.call([str(project_python), str(Path(__file__).resolve()), *arguments])

def load_dem_world(path: str | Path, habitat_path: str | Path | None = None) -> World:
    """Load aligned projected-metric DEM and optional habitat GeoTIFFs."""

    try:
        from syntheticTerrain import GeoTIFFTerrainWorld
    except ImportError as exc:
        raise ImportError(
            "GeoTIFF terrain requires syntheticTerrain.py beside animalSim.py."
        ) from exc
    return GeoTIFFTerrainWorld(path, habitat_path=habitat_path)


def run_demonstration(
    *,
    profile: AnimalProfile | None = None,
    duration_seconds: float = 15.0 * 60.0,
    seed: int = 20260814,
    output_directory: str | Path | None = None,
    make_animation: bool = True,
    show_plots: bool = False,
    world: World | None = None,
    initial_x: float = 0.0,
    initial_y: float = 0.0,
    start_timestamp: str = "2026-03-20T05:55:00-04:00",
) -> pd.DataFrame:
    """Combine one animal profile and one landscape to generate true trajectory."""

    selected_profile = profile or generic_animal_profile()
    output = (
        Path(output_directory)
        if output_directory
        else Path(__file__).with_name(f"animalSim_{selected_profile.name}_output")
    )
    output.mkdir(parents=True, exist_ok=True)
    config = selected_profile.build_config(
        duration_seconds=duration_seconds,
        random_seed=seed,
        initial_x=initial_x,
        initial_y=initial_y,
        start_timestamp=start_timestamp,
    )
    simulator = AnimalSimulator(config, world=world)
    trajectory = simulator.run()
    save_trajectory(trajectory, output / "true_trajectory.csv")
    save_profile_provenance(selected_profile, output / "parameter_provenance.csv")
    plot_paths = create_diagnostic_plots(trajectory, output, show=show_plots)
    if make_animation:
        create_animation(trajectory, output / f"{selected_profile.name}_true_trajectory.gif")
    print(summarize_trajectory(trajectory, simulator.last_state_transition_count))
    print(f"Animal profile: {selected_profile.name}")
    print(f"Landscape: {type(simulator.world).__name__}")
    print(f"Artifacts written to: {output.resolve()}")
    print(f"Diagnostic plots created: {len(plot_paths)}")
    return trajectory


def parse_arguments(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", default="generic", help="animal profile name (generic or bobcat)")
    parser.add_argument("--duration", type=float, default=900.0, help="simulation duration in seconds")
    parser.add_argument("--seed", type=int, default=20260814, help="reproducible random seed")
    parser.add_argument("--output-dir", type=Path, default=None, help="artifact directory")
    parser.add_argument(
        "--dem", type=Path, default=None,
        help="north-up projected-metric GeoTIFF DEM; omit for a flat world",
    )
    parser.add_argument(
        "--habitat", type=Path, default=None,
        help="categorical GeoTIFF aligned exactly with --dem; codes 1..5",
    )
    parser.add_argument("--initial-x", type=float, default=0.0, help="starting projected x coordinate")
    parser.add_argument("--initial-y", type=float, default=0.0, help="starting projected y coordinate")
    parser.add_argument(
        "--start-datetime", type=str,
        default="2026-03-20T05:55:00-04:00",
        help="simulation start in ISO-8601 form, preferably with UTC offset",
    )
    parser.add_argument("--no-animation", action="store_true", help="skip the optional GIF")
    parser.add_argument("--show", action="store_true", help="display plots interactively")
    parser.add_argument("--self-test", action="store_true", help="run automated tests and exit")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_arguments(argv)
    if args.self_test or args.dem is not None:
        delegated = _rerun_with_project_gdal_python(argv)
        if delegated is not None:
            return delegated
    if args.self_test:
        return 0 if run_self_tests().wasSuccessful() else 1
    if args.habitat is not None and args.dem is None:
        raise ValueError("--habitat requires --dem.")
    profile = load_animal_profile(args.profile)
    world = load_dem_world(args.dem, args.habitat) if args.dem is not None else FlatWorld()
    run_demonstration(
        profile=profile,
        duration_seconds=args.duration,
        seed=args.seed,
        output_directory=args.output_dir,
        make_animation=not args.no_animation,
        show_plots=args.show,
        world=world,
        initial_x=args.initial_x,
        initial_y=args.initial_y,
        start_timestamp=args.start_datetime,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())





