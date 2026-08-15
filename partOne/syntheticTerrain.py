"""Seeded synthetic terrain world for the wildlife simulator.

The module creates a smooth 5 km by 5 km regular grid with intentional test
features: a mostly flat region, rolling terrain, hills, a ridge, a valley, a
saddle/pass through the ridge, and locally steeper slopes. It has no animal
behavior or terrain-response logic. Synthetic elevation is exported as the
same north-up, projected-metric GeoTIFF accepted by ``GeoTIFFTerrainWorld``.

Examples

--------
Generate the default terrain, raster archive, and diagnostic figures::

    python syntheticTerrain.py

Run the embedded terrain tests::

    python syntheticTerrain.py --self-test
"""

from __future__ import annotations

import argparse
import math
import subprocess
import sys
import tempfile
import unittest
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import numpy as np


TAU = 2.0 * math.pi
ArrayResult = float | np.ndarray

HABITAT_CODES = {"FOREST": 1, "SHRUB": 2, "GRASS_OPEN": 3, "WETLAND": 4, "BARREN": 5}
HABITAT_NAMES = {code: name for name, code in HABITAT_CODES.items()}
HABITAT_NODATA = 255
HABITAT_COLORS = {
    "FOREST": (34, 94, 50), "SHRUB": (121, 143, 60),
    "GRASS_OPEN": (222, 202, 112), "WETLAND": (67, 147, 177),
    "BARREN": (153, 137, 124),
}


@dataclass(frozen=True)
class TerrainConfig:
    """Configuration for a square, regular synthetic elevation grid."""

    size_m: float = 5_000.0
    resolution_m: float = 10.0
    random_seed: int = 20260814
    target_relief_m: float = 140.0
    out_of_bounds: Literal["raise", "clip"] = "raise"

    def __post_init__(self) -> None:
        if self.size_m <= 0.0 or self.resolution_m <= 0.0:
            raise ValueError("size_m and resolution_m must be positive.")
        cell_count = self.size_m / self.resolution_m
        if not math.isclose(cell_count, round(cell_count), abs_tol=1e-10):
            raise ValueError("size_m must be an exact multiple of resolution_m.")
        if not 0.0 < self.target_relief_m <= 150.0:
            raise ValueError("target_relief_m must be in (0, 150] for this test world.")
        if self.out_of_bounds not in {"raise", "clip"}:
            raise ValueError("out_of_bounds must be 'raise' or 'clip'.")

    @property
    def minimum_coordinate(self) -> float:
        return -0.5 * self.size_m

    @property
    def maximum_coordinate(self) -> float:
        return 0.5 * self.size_m

    @property
    def grid_size(self) -> int:
        """Number of raster cells along one axis."""

        return int(round(self.size_m / self.resolution_m))


class SyntheticTerrainWorld:
    """Smooth synthetic terrain with continuous interpolated queries.

    Slope is returned in radians. Aspect uses the common GIS convention:
    clockwise from north in ``[0, 2*pi)` and pointing downhill. Aspect is set
    to zero only where the local gradient is numerically flat.
    """

    def __init__(self, config: TerrainConfig | None = None) -> None:
        self.config = config or TerrainConfig()
        self.x_coordinates = np.linspace(
            self.config.minimum_coordinate + 0.5 * self.config.resolution_m,
            self.config.maximum_coordinate - 0.5 * self.config.resolution_m,
            self.config.grid_size,
        )
        self.y_coordinates = np.linspace(
            self.config.minimum_coordinate + 0.5 * self.config.resolution_m,
            self.config.maximum_coordinate - 0.5 * self.config.resolution_m,
            self.config.grid_size,
        )
        self.x_resolution_m = self.config.resolution_m
        self.y_resolution_m = self.config.resolution_m
        self.out_of_bounds = self.config.out_of_bounds
        self.x_grid, self.y_grid = np.meshgrid(
            self.x_coordinates,
            self.y_coordinates,
            indexing="xy",
        )
        self.elevation_grid = self._generate_elevation()
        self._calculate_derived_layers()
        self.habitat_grid = self._generate_habitat()

    def _calculate_derived_layers(self) -> None:
        """Calculate gradient, slope, and aspect rasters from elevation."""

        self.gradient_y_grid, self.gradient_x_grid = np.gradient(
            self.elevation_grid,
            self.y_coordinates,
            self.x_coordinates,
            edge_order=2,
        )
        gradient_magnitude = np.hypot(self.gradient_x_grid, self.gradient_y_grid)
        self.slope_grid = np.arctan(gradient_magnitude)
        self.aspect_grid = np.mod(
            np.arctan2(-self.gradient_x_grid, -self.gradient_y_grid),
            TAU,
        )
        self.aspect_grid[gradient_magnitude < 1e-12] = 0.0

    @staticmethod
    def _gaussian(
        x: np.ndarray,
        y: np.ndarray,
        center_x: float,
        center_y: float,
        sigma_x: float,
        sigma_y: float,
        angle_radians: float = 0.0,
    ) -> np.ndarray:
        """Return a potentially rotated, anisotropic Gaussian surface."""

        dx = x - center_x
        dy = y - center_y
        cosine = math.cos(angle_radians)
        sine = math.sin(angle_radians)
        rotated_x = cosine * dx + sine * dy
        rotated_y = -sine * dx + cosine * dy
        return np.exp(
            -0.5 * ((rotated_x / sigma_x) ** 2 + (rotated_y / sigma_y) ** 2)
        )

    def _generate_elevation(self) -> np.ndarray:
        """Combine smooth, intentional features into a bounded-relief surface."""

        rng = np.random.default_rng(self.config.random_seed)
        x = self.x_grid
        y = self.y_grid
        phases = rng.uniform(0.0, TAU, size=3)
        amplitude_scale = rng.uniform(0.94, 1.06, size=5)

        rolling = (
            4.5 * np.sin(x / 420.0 + phases[0])
            + 3.5 * np.cos(y / 600.0 + phases[1])
            + 2.0 * np.sin((x + 0.55 * y) / 800.0 + phases[2])
        )

        # Attenuating the rolling surface makes a recognizable low-relief test
        # region without introducing a hard-edged artificial plateau.
        flat_region = self._gaussian(x, y, -1_700.0, -1_600.0, 720.0, 720.0)
        rolling *= 1.0 - 0.92 * flat_region

        broad_hill = 40.0 * amplitude_scale[0] * self._gaussian(
            x, y, -1_250.0, 1_300.0, 520.0, 580.0
        )
        eastern_hill = 27.0 * amplitude_scale[1] * self._gaussian(
            x, y, 1_450.0, 1_550.0, 620.0, 440.0, math.radians(20.0)
        )

        # A long, narrow ridge runs approximately north-south.
        ridge = 56.0 * amplitude_scale[2] * self._gaussian(
            x, y, 650.0, 100.0, 205.0, 1_650.0, math.radians(-7.0)
        )
        # A compact negative Gaussian cuts an obvious saddle through its center.
        saddle = -43.0 * amplitude_scale[2] * self._gaussian(
            x, y, 650.0, 100.0, 260.0, 245.0, math.radians(-7.0)
        )

        # This elongated depression represents a broad valley rather than a pit.
        valley = -31.0 * amplitude_scale[3] * self._gaussian(
            x, y, -500.0, -950.0, 1_050.0, 250.0, math.radians(-14.0)
        )

        # A tighter hill supplies locally steeper, but still smooth, slopes.
        steep_hill = 46.0 * amplitude_scale[4] * self._gaussian(
            x, y, 1_750.0, -1_450.0, 225.0, 340.0, math.radians(12.0)
        )

        raw_elevation = (
            rolling
            + broad_hill
            + eastern_hill
            + ridge
            + saddle
            + valley
            + steep_hill
        )
        raw_elevation -= float(raw_elevation.min())
        raw_relief = float(np.ptp(raw_elevation))
        if raw_relief <= 0.0:  # pragma: no cover - defensive against future edits.
            raise RuntimeError("Synthetic terrain generation produced no relief.")
        raw_elevation *= self.config.target_relief_m / raw_relief
        return raw_elevation

    def _generate_habitat(self) -> np.ndarray:
        """Create intentional smooth habitat patches aligned with the DEM.

        These generic classes are demonstration inputs, not a species-validated
        land-cover model. Seed variation affects broad fields, never cell noise.
        """

        rng = np.random.default_rng(self.config.random_seed + 17_003)
        x, y = self.x_grid, self.y_grid
        phase_x, phase_y = rng.uniform(0.0, TAU, size=2)
        smooth = (0.35 * np.sin(x / 720.0 + phase_x)
                  + 0.28 * np.cos(y / 880.0 + phase_y)
                  + 0.18 * np.sin((x - 0.6 * y) / 1_050.0 + phase_x - phase_y))
        elevation_scaled = (self.elevation_grid - np.median(self.elevation_grid)) / 35.0
        slope_scaled = np.degrees(self.slope_grid) / 12.0
        forest = (1.25 * self._gaussian(x, y, -1_250.0, 1_250.0, 1_050.0, 900.0)
                  + 0.85 * self._gaussian(x, y, 1_350.0, 1_500.0, 850.0, 680.0)
                  + 1.00 * self._gaussian(x, y, 250.0, 75.0, 140.0, 180.0)
                  + 0.25 * elevation_scaled + smooth)
        wetland = (1.65 * self._gaussian(x, y, -450.0, -950.0, 1_450.0, 330.0, math.radians(-14.0))
                   - 0.55 * elevation_scaled - 0.25 * slope_scaled - 0.15 * smooth)
        barren = (1.10 * slope_scaled
                  + 0.90 * self._gaussian(x, y, 650.0, 200.0, 330.0, 1_600.0, math.radians(-7.0))
                  + 0.55 * self._gaussian(x, y, 1_750.0, -1_450.0, 430.0, 500.0) - 0.65)
        shrub = (0.60 + 0.32 * slope_scaled + 0.28 * smooth
                 + 0.55 * self._gaussian(x, y, -250.0, 500.0, 1_500.0, 1_100.0))
        grass = (0.82 + 0.75 * self._gaussian(x, y, -1_700.0, -1_600.0, 900.0, 850.0)
                 - 0.20 * slope_scaled - 0.18 * smooth)
        return (np.argmax(np.stack((forest, shrub, grass, wetland, barren)), axis=0) + 1).astype(np.uint8)

    def _interpolate(
        self,
        raster: np.ndarray,
        x: float | np.ndarray,
        y: float | np.ndarray,
    ) -> ArrayResult:
        """Bilinearly interpolate a raster at scalar or broadcastable coordinates."""

        x_values, y_values = np.broadcast_arrays(
            np.asarray(x, dtype=float),
            np.asarray(y, dtype=float),
        )
        scalar_result = x_values.ndim == 0
        minimum_x = float(self.x_coordinates[0])
        maximum_x = float(self.x_coordinates[-1])
        minimum_y = float(self.y_coordinates[0])
        maximum_y = float(self.y_coordinates[-1])
        outside = (
            (x_values < minimum_x)
            | (x_values > maximum_x)
            | (y_values < minimum_y)
            | (y_values > maximum_y)
        )
        if np.any(outside):
            if self.out_of_bounds == "raise":
                raise ValueError(
                    "Coordinates must remain within DEM pixel-center bounds: "
                    f"x=[{minimum_x}, {maximum_x}], y=[{minimum_y}, {maximum_y}] metres."
                )
            x_values = np.clip(x_values, minimum_x, maximum_x)
            y_values = np.clip(y_values, minimum_y, maximum_y)

        column = (x_values - minimum_x) / self.x_resolution_m
        row = (y_values - minimum_y) / self.y_resolution_m
        column_index = np.clip(np.floor(column).astype(int), 0, raster.shape[1] - 2)
        row_index = np.clip(np.floor(row).astype(int), 0, raster.shape[0] - 2)
        column_fraction = column - column_index
        row_fraction = row - row_index

        lower_left = raster[row_index, column_index]
        lower_right = raster[row_index, column_index + 1]
        upper_left = raster[row_index + 1, column_index]
        upper_right = raster[row_index + 1, column_index + 1]
        interpolated = (
            lower_left * (1.0 - column_fraction) * (1.0 - row_fraction)
            + lower_right * column_fraction * (1.0 - row_fraction)
            + upper_left * (1.0 - column_fraction) * row_fraction
            + upper_right * column_fraction * row_fraction
        )
        return float(interpolated) if scalar_result else interpolated

    def _nearest(self, raster: np.ndarray, x: float | np.ndarray, y: float | np.ndarray) -> np.ndarray | int:
        """Nearest-neighbor sampling for categorical rasters."""

        x_values, y_values = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(y, dtype=float))
        scalar_result = x_values.ndim == 0
        minimum_x, maximum_x = float(self.x_coordinates[0]), float(self.x_coordinates[-1])
        minimum_y, maximum_y = float(self.y_coordinates[0]), float(self.y_coordinates[-1])
        outside = ((x_values < minimum_x) | (x_values > maximum_x) |
                   (y_values < minimum_y) | (y_values > maximum_y))
        if np.any(outside):
            if self.out_of_bounds == "raise":
                raise ValueError("Coordinates must remain within raster pixel-center bounds.")
            x_values = np.clip(x_values, minimum_x, maximum_x)
            y_values = np.clip(y_values, minimum_y, maximum_y)
        columns = np.clip(np.rint((x_values - minimum_x) / self.x_resolution_m).astype(int), 0, raster.shape[1] - 1)
        rows = np.clip(np.rint((y_values - minimum_y) / self.y_resolution_m).astype(int), 0, raster.shape[0] - 1)
        result = raster[rows, columns]
        return int(result) if scalar_result else result

    def elevation(self, x: float | np.ndarray, y: float | np.ndarray) -> ArrayResult:
        """Return interpolated elevation in metres."""

        return self._interpolate(self.elevation_grid, x, y)

    def gradient(
        self,
        x: float | np.ndarray,
        y: float | np.ndarray,
    ) -> tuple[ArrayResult, ArrayResult]:
        """Return interpolated ``(dz/dx, dz/dy)`` in m/m."""

        return (
            self._interpolate(self.gradient_x_grid, x, y),
            self._interpolate(self.gradient_y_grid, x, y),
        )

    def slope(self, x: float | np.ndarray, y: float | np.ndarray) -> ArrayResult:
        """Return slope angle in radians, derived from the interpolated gradient."""

        gradient_x, gradient_y = self.gradient(x, y)
        result = np.arctan(np.hypot(gradient_x, gradient_y))
        return float(result) if np.ndim(result) == 0 else result

    def aspect(self, x: float | np.ndarray, y: float | np.ndarray) -> ArrayResult:
        """Return downhill aspect clockwise from north in ``[0, 2*pi)``."""

        gradient_x, gradient_y = self.gradient(x, y)
        magnitude = np.hypot(gradient_x, gradient_y)
        result = np.mod(np.arctan2(-np.asarray(gradient_x), -np.asarray(gradient_y)), TAU)
        result = np.where(magnitude < 1e-12, 0.0, result)
        return float(result) if np.ndim(result) == 0 else result

    def habitat(self, x: float | np.ndarray, y: float | np.ndarray) -> str | np.ndarray:
        """Return canonical habitat names using nearest-neighbor sampling."""

        codes = self._nearest(self.habitat_grid, x, y)
        if np.ndim(codes) == 0:
            return HABITAT_NAMES[int(codes)]
        return np.vectorize(HABITAT_NAMES.__getitem__, otypes=[object])(codes)

    def save_rasters(self, path: str | Path) -> Path:
        """Save coordinates and full terrain raster layers to compressed NPZ."""

        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            destination,
            x_coordinates=self.x_coordinates,
            y_coordinates=self.y_coordinates,
            elevation_m=self.elevation_grid,
            slope_radians=self.slope_grid,
            aspect_radians=self.aspect_grid,
            gradient_x=self.gradient_x_grid,
            gradient_y=self.gradient_y_grid,
            habitat_code=self.habitat_grid,
            size_m=self.config.size_m,
            resolution_m=self.config.resolution_m,
            random_seed=self.config.random_seed,
        )
        return destination

    def save_habitat_geotiff(self, path: str | Path) -> Path:
        """Save the categorical habitat grid aligned exactly with the DEM."""

        from osgeo import gdal, osr
        gdal.UseExceptions()
        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)
        dataset = gdal.GetDriverByName("GTiff").Create(
            str(destination), self.habitat_grid.shape[1], self.habitat_grid.shape[0],
            1, gdal.GDT_Byte, options=["TILED=YES", "COMPRESS=DEFLATE"],
        )
        dataset.SetGeoTransform((self.config.minimum_coordinate, self.config.resolution_m, 0.0,
                                 self.config.maximum_coordinate, 0.0, -self.config.resolution_m))
        spatial_reference = osr.SpatialReference()
        spatial_reference.SetLocalCS("Synthetic animal-simulator metric grid")
        spatial_reference.SetLinearUnits("metre", 1.0)
        dataset.SetProjection(spatial_reference.ExportToWkt())
        dataset.SetMetadata({"AREA_OR_POINT": "Area", "CLASS_NAMES": ",".join(HABITAT_CODES),
                             "PURPOSE": "Synthetic animal-simulator habitat", "RANDOM_SEED": str(self.config.random_seed)})
        band = dataset.GetRasterBand(1)
        band.SetDescription("habitat_class")
        band.SetNoDataValue(HABITAT_NODATA)
        color_table = gdal.ColorTable()
        for name, code in HABITAT_CODES.items():
            color_table.SetColorEntry(code, (*HABITAT_COLORS[name], 255))
        band.SetCategoryNames([HABITAT_NAMES[index] for index in sorted(HABITAT_NAMES)])
        band.SetRasterColorTable(color_table)
        band.SetRasterColorInterpretation(gdal.GCI_PaletteIndex)
        band.WriteArray(np.flipud(self.habitat_grid))
        band.FlushCache()
        dataset.FlushCache()
        dataset = None
        return destination

    def save_geotiff(self, path: str | Path) -> Path:
        """Save elevation as a standard north-up, metric, single-band GeoTIFF.

        The internal array is south-to-north for convenient Cartesian plotting;
        it is flipped on write because conventional raster row zero is the
        northern edge. Elevation is Float32 metres with explicit NoData metadata.
        """

        from osgeo import gdal, osr

        gdal.UseExceptions()
        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)
        driver = gdal.GetDriverByName("GTiff")
        dataset = driver.Create(
            str(destination),
            self.elevation_grid.shape[1],
            self.elevation_grid.shape[0],
            1,
            gdal.GDT_Float32,
            options=[
                "TILED=YES",
                "COMPRESS=DEFLATE",
                "PREDICTOR=3",
                "BIGTIFF=IF_SAFER",
            ],
        )
        if dataset is None:  # pragma: no cover - GDAL normally raises first.
            raise RuntimeError(f"Could not create GeoTIFF: {destination}")

        dataset.SetGeoTransform(
            (
                self.config.minimum_coordinate,
                self.config.resolution_m,
                0.0,
                self.config.maximum_coordinate,
                0.0,
                -self.config.resolution_m,
            )
        )
        spatial_reference = osr.SpatialReference()
        spatial_reference.SetLocalCS("Synthetic animal-simulator metric grid")
        spatial_reference.SetLinearUnits("metre", 1.0)
        dataset.SetProjection(spatial_reference.ExportToWkt())
        dataset.SetMetadata(
            {
                "AREA_OR_POINT": "Area",
                "ELEVATION_UNITS": "metre",
                "PURPOSE": "Synthetic animal-simulator test DEM",
                "RANDOM_SEED": str(self.config.random_seed),
            }
        )
        band = dataset.GetRasterBand(1)
        band.SetDescription("elevation")
        band.SetUnitType("metre")
        band.SetNoDataValue(-9999.0)
        band.WriteArray(np.flipud(self.elevation_grid).astype(np.float32))
        band.FlushCache()
        dataset.FlushCache()
        dataset = None
        return destination


class GeoTIFFTerrainWorld(SyntheticTerrainWorld):
    """Terrain-query adapter for a synthetic or real projected-metric DEM.

    A replacement DEM must be north-up, have square pixels measured in metres,
    and contain one finite elevation band without NoData holes. Reprojecting,
    filling, or cropping a raw DEM is intentionally a preprocessing concern;
    the animal simulation receives a clean, unambiguous metric surface.
    """

    def __init__(
        self,
        path: str | Path,
        *,
        habitat_path: str | Path | None = None,
        out_of_bounds: Literal["raise", "clip"] = "raise",
    ) -> None:
        from osgeo import gdal, osr

        if out_of_bounds not in {"raise", "clip"}:
            raise ValueError("out_of_bounds must be 'raise' or 'clip'.")
        gdal.UseExceptions()
        source = Path(path)
        dataset = gdal.Open(str(source), gdal.GA_ReadOnly)
        if dataset is None:  # pragma: no cover - GDAL normally raises first.
            raise FileNotFoundError(f"Could not open DEM: {source}")
        if dataset.RasterCount < 1:
            raise ValueError("DEM must contain at least one elevation band.")

        transform = dataset.GetGeoTransform()
        if abs(transform[2]) > 1e-12 or abs(transform[4]) > 1e-12:
            raise ValueError("Rotated or skewed DEMs must be warped to a north-up grid.")
        pixel_width = float(transform[1])
        pixel_height = float(transform[5])
        if pixel_width <= 0.0 or pixel_height >= 0.0:
            raise ValueError("DEM must use a conventional north-up affine transform.")
        if not math.isclose(pixel_width, abs(pixel_height), rel_tol=1e-8, abs_tol=1e-8):
            raise ValueError("DEM pixels must be square for terrain-gradient calculations.")

        projection = dataset.GetProjection()
        if not projection:
            raise ValueError("DEM must define a projected or local metric coordinate system.")
        spatial_reference = osr.SpatialReference()
        spatial_reference.ImportFromWkt(projection)
        if bool(spatial_reference.IsGeographic()):
            raise ValueError("Geographic degree-based DEMs must be reprojected to metres.")
        if not math.isclose(float(spatial_reference.GetLinearUnits()), 1.0, rel_tol=1e-8):
            raise ValueError("DEM horizontal coordinates must use metre units.")

        band = dataset.GetRasterBand(1)
        north_to_south = np.asarray(band.ReadAsArray(), dtype=float)
        nodata = band.GetNoDataValue()
        if not np.isfinite(north_to_south).all():
            raise ValueError("DEM elevation contains non-finite cells.")
        if nodata is not None and np.any(np.isclose(north_to_south, nodata)):
            raise ValueError("DEM contains NoData cells; fill or crop them before simulation.")
        vertical_units = band.GetUnitType().strip().lower()
        if vertical_units and vertical_units not in {"m", "meter", "meters", "metre", "metres"}:
            raise ValueError("DEM elevation values must use metre units.")

        width = dataset.RasterXSize
        height = dataset.RasterYSize
        self.source_path = source
        self.crs_wkt = projection
        self.geotransform = tuple(float(value) for value in transform)
        self.out_of_bounds = out_of_bounds
        self.x_resolution_m = pixel_width
        self.y_resolution_m = abs(pixel_height)
        self.x_coordinates = transform[0] + (np.arange(width) + 0.5) * pixel_width
        north_y = transform[3] + (np.arange(height) + 0.5) * pixel_height
        self.y_coordinates = north_y[::-1]
        self.x_grid, self.y_grid = np.meshgrid(
            self.x_coordinates,
            self.y_coordinates,
            indexing="xy",
        )
        self.elevation_grid = np.flipud(north_to_south)
        dataset = None
        self._calculate_derived_layers()
        if habitat_path is None:
            self.habitat_grid = np.full(self.elevation_grid.shape, HABITAT_CODES["GRASS_OPEN"], dtype=np.uint8)
        else:
            habitat_source = Path(habitat_path)
            habitat_dataset = gdal.Open(str(habitat_source), gdal.GA_ReadOnly)
            if habitat_dataset is None:
                raise FileNotFoundError(f"Could not open habitat raster: {habitat_source}")
            habitat_transform = tuple(float(value) for value in habitat_dataset.GetGeoTransform())
            if (habitat_dataset.RasterXSize != width or habitat_dataset.RasterYSize != height
                    or not np.allclose(habitat_transform, self.geotransform, rtol=0.0, atol=1e-9)):
                raise ValueError("Habitat raster must match the DEM shape and geotransform exactly.")
            habitat_reference = osr.SpatialReference()
            habitat_projection = habitat_dataset.GetProjection()
            if not habitat_projection:
                raise ValueError("Habitat raster must define the same CRS as the DEM.")
            habitat_reference.ImportFromWkt(habitat_projection)
            if not bool(spatial_reference.IsSame(habitat_reference)):
                raise ValueError("Habitat raster CRS must match the DEM CRS.")
            habitat_band = habitat_dataset.GetRasterBand(1)
            habitat_north_to_south = np.asarray(habitat_band.ReadAsArray())
            habitat_nodata = habitat_band.GetNoDataValue()
            if habitat_nodata is not None and np.any(habitat_north_to_south == habitat_nodata):
                raise ValueError("Habitat raster contains NoData cells; fill or crop it before simulation.")
            habitat_codes = habitat_north_to_south.astype(np.uint8)
            if not set(np.unique(habitat_codes)).issubset(HABITAT_NAMES):
                raise ValueError(f"Habitat codes must be one of {sorted(HABITAT_NAMES)}.")
            self.habitat_grid = np.flipud(habitat_codes)
            self.habitat_source_path = habitat_source
            habitat_dataset = None


def create_terrain_diagnostics(
    world: SyntheticTerrainWorld,
    output_directory: str | Path,
    *,
    show: bool = False,
) -> list[Path]:
    """Create elevation, relief, slope, contour, and 3D terrain figures."""

    import matplotlib

    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, LightSource, ListedColormap
    from matplotlib.patches import Patch

    output = Path(output_directory)
    output.mkdir(parents=True, exist_ok=True)
    extent = (
        world.config.minimum_coordinate,
        world.config.maximum_coordinate,
        world.config.minimum_coordinate,
        world.config.maximum_coordinate,
    )
    saved: list[Path] = []

    def finish(fig: object, filename: str) -> None:
        destination = output / filename
        fig.tight_layout()  # type: ignore[attr-defined]
        fig.savefig(destination, dpi=170, bbox_inches="tight")  # type: ignore[attr-defined]
        saved.append(destination)
        if not show:
            plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 7))
    image = ax.imshow(
        world.elevation_grid,
        origin="lower",
        extent=extent,
        cmap="terrain",
    )
    fig.colorbar(image, ax=ax, label="elevation (m)")
    ax.set(title="Synthetic elevation", xlabel="x (m)", ylabel="y (m)", aspect="equal")
    finish(fig, "01_elevation_map.png")

    light = LightSource(azdeg=315.0, altdeg=42.0)
    shaded = light.shade(
        world.elevation_grid,
        cmap=plt.get_cmap("terrain"),
        vert_exag=1.4,
        dx=world.config.resolution_m,
        dy=world.config.resolution_m,
        blend_mode="soft",
    )
    fig, ax = plt.subplots(figsize=(8, 7))
    ax.imshow(shaded, origin="lower", extent=extent)
    ax.set(title="Synthetic shaded relief", xlabel="x (m)", ylabel="y (m)", aspect="equal")
    finish(fig, "02_shaded_relief.png")

    fig, ax = plt.subplots(figsize=(8, 7))
    slope_degrees = np.degrees(world.slope_grid)
    image = ax.imshow(
        slope_degrees,
        origin="lower",
        extent=extent,
        cmap="magma",
        vmin=0.0,
    )
    fig.colorbar(image, ax=ax, label="slope (degrees)")
    ax.set(title="Synthetic slope", xlabel="x (m)", ylabel="y (m)", aspect="equal")
    finish(fig, "03_slope_map.png")

    fig, ax = plt.subplots(figsize=(8, 7))
    contour_levels = np.linspace(
        float(world.elevation_grid.min()),
        float(world.elevation_grid.max()),
        16,
    )
    contours = ax.contour(
        world.x_grid,
        world.y_grid,
        world.elevation_grid,
        levels=contour_levels,
        cmap="terrain",
        linewidths=0.85,
    )
    ax.clabel(contours, inline=True, fontsize=7, fmt="%.0f")
    ax.set(title="Synthetic elevation contours", xlabel="x (m)", ylabel="y (m)", aspect="equal")
    finish(fig, "04_contour_map.png")

    stride = max(1, world.config.grid_size // 120)
    fig = plt.figure(figsize=(10, 7))
    ax = fig.add_subplot(111, projection="3d")
    surface = ax.plot_surface(
        world.x_grid[::stride, ::stride],
        world.y_grid[::stride, ::stride],
        world.elevation_grid[::stride, ::stride],
        cmap="terrain",
        linewidth=0.0,
        antialiased=True,
    )
    fig.colorbar(surface, ax=ax, shrink=0.65, pad=0.08, label="elevation (m)")
    ax.set(title="Synthetic terrain surface", xlabel="x (m)", ylabel="y (m)", zlabel="z (m)")
    ax.view_init(elev=34.0, azim=-125.0)
    finish(fig, "05_terrain_3d.png")

    fig, ax = plt.subplots(figsize=(8, 7))
    names = list(HABITAT_CODES)
    colors = [np.asarray(HABITAT_COLORS[name]) / 255.0 for name in names]
    cmap = ListedColormap(colors)
    norm = BoundaryNorm(np.arange(0.5, len(names) + 1.5), cmap.N)
    ax.imshow(world.habitat_grid, origin="lower", extent=extent, cmap=cmap, norm=norm, interpolation="nearest")
    ax.legend(handles=[Patch(facecolor=colors[index], label=name) for index, name in enumerate(names)],
              loc="upper right", framealpha=0.9)
    ax.set(title="Synthetic habitat classes", xlabel="x (m)", ylabel="y (m)", aspect="equal")
    finish(fig, "06_habitat_map.png")

    if show:
        plt.show()
    return saved


def summarize_terrain(world: SyntheticTerrainWorld) -> str:
    """Return an inspectable summary of terrain dimensions and relief."""

    elevations = world.elevation_grid
    slope_degrees = np.degrees(world.slope_grid)
    flat_slope = math.degrees(float(world.slope(-1_700.0, -1_600.0)))
    saddle_elevation = float(world.elevation(650.0, 100.0))
    ridge_north = float(world.elevation(650.0, 750.0))
    ridge_south = float(world.elevation(650.0, -550.0))
    habitat_counts = {HABITAT_NAMES[int(code)]: int(count)
                      for code, count in zip(*np.unique(world.habitat_grid, return_counts=True))}
    return "\n".join(
        [
            "Synthetic terrain summary",
            f"Seed: {world.config.random_seed}",
            f"Extent: {world.config.size_m / 1000.0:.1f} km x {world.config.size_m / 1000.0:.1f} km",
            f"Resolution: {world.config.resolution_m:.1f} m",
            f"Grid shape: {elevations.shape[0]} x {elevations.shape[1]}",
            f"Elevation range: {elevations.min():.2f} to {elevations.max():.2f} m",
            f"Total relief: {np.ptp(elevations):.2f} m",
            f"Slope median / 95th / maximum: {np.percentile(slope_degrees, 50):.2f} / "
            f"{np.percentile(slope_degrees, 95):.2f} / {slope_degrees.max():.2f} degrees",
            f"Flat-region center slope: {flat_slope:.2f} degrees",
            f"Saddle elevation: {saddle_elevation:.2f} m",
            f"Adjacent ridge elevations: {ridge_south:.2f}, {ridge_north:.2f} m",
            "Habitat coverage: " + ", ".join(
                f"{name}={100.0 * habitat_counts.get(name, 0) / world.habitat_grid.size:.1f}%"
                for name in HABITAT_CODES
            ),
        ]
    )


class SyntheticTerrainTests(unittest.TestCase):
    """Automated reproducibility, raster, interpolation, and feature tests."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.world = SyntheticTerrainWorld(
            TerrainConfig(resolution_m=20.0, random_seed=12345)
        )

    def test_grid_dimensions_and_layers(self) -> None:
        expected_shape = (250, 250)
        self.assertEqual(self.world.elevation_grid.shape, expected_shape)
        self.assertEqual(self.world.slope_grid.shape, expected_shape)
        self.assertEqual(self.world.aspect_grid.shape, expected_shape)
        self.assertEqual(self.world.habitat_grid.shape, expected_shape)
        self.assertTrue(np.isfinite(self.world.elevation_grid).all())
        self.assertTrue(np.isfinite(self.world.slope_grid).all())
        self.assertTrue(np.isfinite(self.world.aspect_grid).all())
        self.assertEqual(set(np.unique(self.world.habitat_grid)), set(HABITAT_NAMES))

    def test_seed_is_exactly_reproducible(self) -> None:
        duplicate = SyntheticTerrainWorld(
            TerrainConfig(resolution_m=20.0, random_seed=12345)
        )
        np.testing.assert_array_equal(self.world.elevation_grid, duplicate.elevation_grid)
        np.testing.assert_array_equal(self.world.habitat_grid, duplicate.habitat_grid)

    def test_different_seed_changes_smooth_surface(self) -> None:
        alternate = SyntheticTerrainWorld(
            TerrainConfig(resolution_m=20.0, random_seed=54321)
        )
        self.assertGreater(
            float(np.mean(np.abs(self.world.elevation_grid - alternate.elevation_grid))),
            0.1,
        )

    def test_interpolation_matches_grid_nodes(self) -> None:
        row, column = 87, 163
        interpolated = self.world.elevation(
            self.world.x_coordinates[column],
            self.world.y_coordinates[row],
        )
        self.assertAlmostEqual(interpolated, self.world.elevation_grid[row, column], places=12)
        self.assertEqual(
            self.world.habitat(self.world.x_coordinates[column], self.world.y_coordinates[row]),
            HABITAT_NAMES[int(self.world.habitat_grid[row, column])],
        )

    def test_vector_queries_and_ranges(self) -> None:
        x = np.asarray([-1_700.0, 0.0, 650.0, 1_750.0])
        y = np.asarray([-1_600.0, 0.0, 100.0, -1_450.0])
        elevation = self.world.elevation(x, y)
        slope = self.world.slope(x, y)
        aspect = self.world.aspect(x, y)
        gradient_x, gradient_y = self.world.gradient(x, y)
        for result in (elevation, slope, aspect, gradient_x, gradient_y):
            self.assertEqual(np.asarray(result).shape, x.shape)
            self.assertTrue(np.isfinite(result).all())
        self.assertTrue(((slope >= 0.0) & (slope < math.pi / 2.0)).all())
        self.assertTrue(((aspect >= 0.0) & (aspect < TAU)).all())

    def test_relief_is_intentionally_moderate(self) -> None:
        relief = float(np.ptp(self.world.elevation_grid))
        self.assertGreaterEqual(relief, 100.0)
        self.assertLessEqual(relief, 150.0)

    def test_flat_region_and_steeper_slopes_are_distinct(self) -> None:
        flat_slope = math.degrees(float(self.world.slope(-1_700.0, -1_600.0)))
        local_steepest = math.degrees(
            float(
                max(
                    self.world.slope(1_500.0, -1_450.0),
                    self.world.slope(2_000.0, -1_450.0),
                )
            )
        )
        self.assertLess(flat_slope, 1.5)
        self.assertGreater(local_steepest, 5.0)

    def test_saddle_is_lower_than_adjacent_ridge(self) -> None:
        saddle = float(self.world.elevation(650.0, 100.0))
        shoulders = [
            float(self.world.elevation(650.0, -550.0)),
            float(self.world.elevation(650.0, 750.0)),
        ]
        self.assertLess(saddle + 8.0, min(shoulders))

    def test_out_of_bounds_queries_raise(self) -> None:
        with self.assertRaises(ValueError):
            self.world.elevation(2_501.0, 0.0)

    def test_grid_is_an_exact_five_kilometre_pixel_footprint(self) -> None:
        self.assertEqual(self.world.elevation_grid.shape, (250, 250))
        self.assertAlmostEqual(self.world.x_coordinates[0], -2_490.0)
        self.assertAlmostEqual(self.world.x_coordinates[-1], 2_490.0)
        self.assertAlmostEqual(self.world.y_coordinates[0], -2_490.0)
        self.assertAlmostEqual(self.world.y_coordinates[-1], 2_490.0)

    def test_geotiff_round_trip_preserves_world_queries(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "round_trip_dem.tif"
            habitat_path = Path(temporary_directory) / "round_trip_habitat.tif"
            self.world.save_geotiff(path)
            self.world.save_habitat_geotiff(habitat_path)
            loaded = GeoTIFFTerrainWorld(path, habitat_path=habitat_path)
            self.assertEqual(loaded.geotransform, (-2500.0, 20.0, 0.0, 2500.0, 0.0, -20.0))
            self.assertEqual(loaded.elevation_grid.shape, self.world.elevation_grid.shape)
            np.testing.assert_allclose(
                loaded.elevation_grid,
                self.world.elevation_grid,
                atol=1e-5,
                rtol=1e-7,
            )
            np.testing.assert_array_equal(loaded.habitat_grid, self.world.habitat_grid)
            for x, y in ((0.0, 0.0), (-1_700.0, -1_600.0), (650.0, 100.0)):
                self.assertAlmostEqual(
                    float(loaded.elevation(x, y)),
                    float(self.world.elevation(x, y)),
                    places=4,
                )
                loaded_gradient = loaded.gradient(x, y)
                original_gradient = self.world.gradient(x, y)
                np.testing.assert_allclose(loaded_gradient, original_gradient, atol=1e-6)
                self.assertEqual(loaded.habitat(x, y), self.world.habitat(x, y))


def run_self_tests() -> unittest.result.TestResult:
    """Run embedded terrain tests."""

    suite = unittest.defaultTestLoader.loadTestsFromTestCase(SyntheticTerrainTests)
    return unittest.TextTestRunner(verbosity=2).run(suite)


def run_demonstration(
    *,
    seed: int = 20260814,
    resolution_m: float = 10.0,
    output_directory: str | Path | None = None,
    show_plots: bool = False,
) -> SyntheticTerrainWorld:
    """Generate, persist, visualize, and summarize the default terrain."""

    output = (
        Path(output_directory)
        if output_directory is not None
        else Path(__file__).with_name("synthetic_terrain_output")
    )
    output.mkdir(parents=True, exist_ok=True)
    world = SyntheticTerrainWorld(
        TerrainConfig(resolution_m=resolution_m, random_seed=seed)
    )
    raster_path = world.save_rasters(output / "synthetic_terrain_rasters.npz")
    geotiff_path = world.save_geotiff(output / "synthetic_dem.tif")
    habitat_path = world.save_habitat_geotiff(output / "synthetic_habitat.tif")
    plot_paths = create_terrain_diagnostics(world, output, show=show_plots)
    print(summarize_terrain(world))
    print(f"Raster archive: {raster_path.resolve()}")
    print(f"GeoTIFF DEM: {geotiff_path.resolve()}")
    print(f"GeoTIFF habitat: {habitat_path.resolve()}")
    print(f"Diagnostic plots created: {len(plot_paths)}")
    return world


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=20260814, help="reproducible terrain seed")
    parser.add_argument("--resolution", type=float, default=10.0, help="grid spacing in metres")
    parser.add_argument("--output-dir", type=Path, default=None, help="artifact directory")
    parser.add_argument("--show", action="store_true", help="display plots interactively")
    parser.add_argument("--self-test", action="store_true", help="run tests and exit")
    return parser.parse_args()


def _rerun_with_project_gdal_python() -> int | None:
    """Hand script execution to the local GDAL interpreter when necessary."""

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
        return subprocess.call([
            str(project_python), str(Path(__file__).resolve()), *sys.argv[1:]
        ])

def main() -> int:
    delegated = _rerun_with_project_gdal_python()
    if delegated is not None:
        return delegated
    args = parse_arguments()
    if args.self_test:
        return 0 if run_self_tests().wasSuccessful() else 1
    run_demonstration(
        seed=args.seed,
        resolution_m=args.resolution,
        output_directory=args.output_dir,
        show_plots=args.show,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

