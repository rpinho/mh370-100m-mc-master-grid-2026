"""Curvilinear 7th-Arc coordinate system (s_along_nm, d_cross_nm) and 2x2 NM seabed/POD streaming."""
from __future__ import annotations

import gc
import os
import resource
import sys
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import rasterio
from scipy.spatial import cKDTree


def resolve_data_root() -> Path:
    """Resolve sibling MH370 data root via MH370_DATA_ROOT env var or portable relative fallback."""
    env_root = os.environ.get("MH370_DATA_ROOT")
    if env_root:
        return Path(env_root).expanduser().resolve()
    # Portable relative fallbacks: sibling or parent workspace directory
    for rel in (Path(__file__).resolve().parents[3], Path(__file__).resolve().parents[4]):
        if (rel / "mh370_joint_target_pinpoint/data/raw").exists():
            return rel
    raise FileNotFoundError(
        "Could not locate mh370_joint_target_pinpoint/data/raw. Set MH370_DATA_ROOT env var."
    )


PINPOINT_SRC = resolve_data_root() / "mh370_joint_target_pinpoint/src"
if str(PINPOINT_SRC) not in sys.path:
    sys.path.insert(0, str(PINPOINT_SRC))

from mh370_pinpoint.geometry import (  # noqa: E402
    EARTH_RADIUS_KM,
    NM_TO_KM,
    SAT_LAT_DEG,
    SAT_LON_DEG,
    build_armada_kdtree,
    haversine_km,
    latlon_to_ecef_km,
    load_armada_on_station_fixes,
    load_oi2018_polygon,
    parse_kml_coords,
    points_in_polygon,
    query_armada_cleared,
)
from mh370_pinpoint.observables import terrain_pod  # noqa: E402

BANDS: List[Tuple[str, float, float]] = [
    ("S32_33", -33.0, -32.0),
    ("S33_34", -34.0, -33.0),
    ("S34_35", -35.0, -34.0),
    ("S35_36", -36.0, -35.0),
    ("S36_37", -37.0, -36.0),
    ("S37_38", -38.0, -37.0),
    ("S38_39", -39.0, -38.0),
]

# Expanded corridor-aligned 2 x 2 NM master grid (R1 Fix B1: zero Fork A / Fork B truncation!)
CELL_NM = 2.0
S_MIN_NM, S_MAX_NM = -360.0, 500.0   # 860 NM along Arc 7 (~39.6S to ~29.0S; 0 = 35.0S)
D_MIN_NM, D_MAX_NM = -80.0, 140.0    # 220 NM cross-arc (covers full Fork A and Fork B [-67.8, +119.5] NM)
S_EDGES = np.arange(S_MIN_NM, S_MAX_NM + 1e-9, CELL_NM, dtype=np.float64)
D_EDGES = np.arange(D_MIN_NM, D_MAX_NM + 1e-9, CELL_NM, dtype=np.float64)
S_CENTERS = 0.5 * (S_EDGES[:-1] + S_EDGES[1:])
D_CENTERS = 0.5 * (D_EDGES[:-1] + D_EDGES[1:])
NS = len(S_CENTERS)  # 430
ND = len(D_CENTERS)  # 110
BLOCK_CELLS = 5      # 5 x 2 NM = 10 x 10 NM priority squares (100 sq NM = 342.99 km^2)


def current_max_rss_mib() -> float:
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return float(rss) / (1024.0 * 1024.0) if sys.platform == "darwin" else float(rss) / 1024.0


class CurvilinearSeventhArc:
    """Exact arc-length parameterized 7th Arc (00:19:29Z, 20,000 ft) with (lat,lon) <-> (s,d) mapping."""

    def __init__(self, doc_kml_path: Path):
        ns = {"k": "http://www.opengis.net/kml/2.2"}
        root = ET.parse(doc_kml_path).getroot()
        arc_pts = None
        for pm in root.findall(".//k:Placemark", ns):
            if pm.findtext("k:name", "", ns) == "Arc 7 at 20000ft":
                ls = pm.find(".//k:LineString/k:coordinates", ns)
                if ls is not None and ls.text:
                    arc_pts = parse_kml_coords(ls.text)
                    break
        if arc_pts is None or len(arc_pts) < 10:
            raise ValueError(f"Missing Arc 7 at 20000ft in {doc_kml_path}")

        mask = (arc_pts[:, 1] >= -43.0) & (arc_pts[:, 1] <= -15.0) & (arc_pts[:, 0] > 70.0)
        seg = arc_pts[mask]
        order = np.argsort(seg[:, 1])
        self.arc_lat = seg[order, 1]
        self.arc_lon = seg[order, 0]

        self.dense_lat = np.linspace(self.arc_lat[0], self.arc_lat[-1], 14000)
        self.dense_lon = np.interp(self.dense_lat, self.arc_lat, self.arc_lon)

        step_km = haversine_km(
            self.dense_lat[:-1], self.dense_lon[:-1], self.dense_lat[1:], self.dense_lon[1:]
        )
        cum_nm = np.concatenate([[0.0], np.cumsum(step_km) / NM_TO_KM])
        s0 = float(np.interp(-35.0, self.dense_lat, cum_nm))
        self.dense_s_nm = cum_nm - s0
        self.dense_sat_km = haversine_km(SAT_LAT_DEG, SAT_LON_DEG, self.dense_lat, self.dense_lon)
        self._tree = cKDTree(latlon_to_ecef_km(self.dense_lat, self.dense_lon))

        cos_lat = np.cos(np.deg2rad(self.dense_lat))
        d_north = np.gradient(self.dense_lat) * 60.0
        d_east = np.gradient(self.dense_lon) * 60.0 * cos_lat
        norm = np.hypot(d_east, d_north)
        t_east = d_east / norm
        t_north = d_north / norm
        self.dense_ne = t_north
        self.dense_nn = -t_east

    def lat_to_s_nm(self, lat_deg: np.ndarray) -> np.ndarray:
        return np.interp(lat_deg, self.dense_lat, self.dense_s_nm)

    def sd_to_latlon(self, s_nm: np.ndarray, d_nm: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        lat0 = np.interp(s_nm, self.dense_s_nm, self.dense_lat)
        lon0 = np.interp(s_nm, self.dense_s_nm, self.dense_lon)
        ne = np.interp(s_nm, self.dense_s_nm, self.dense_ne)
        nn = np.interp(s_nm, self.dense_s_nm, self.dense_nn)
        lat = lat0 + (d_nm * nn) / 60.0
        lon = lon0 + (d_nm * ne) / (60.0 * np.cos(np.deg2rad(0.5 * (lat0 + lat))))
        return lat, lon

    def latlon_to_sd(self, lat_deg: np.ndarray, lon_deg: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        xyz = latlon_to_ecef_km(lat_deg, lon_deg)
        chord_km, idx = self._tree.query(xyz, k=1)
        gc_km = 2.0 * EARTH_RADIUS_KM * np.arcsin(np.clip(chord_km / (2.0 * EARTH_RADIUS_KM), 0.0, 1.0))
        d_sat = haversine_km(SAT_LAT_DEG, SAT_LON_DEG, lat_deg, lon_deg)
        sign = np.where(d_sat >= self.dense_sat_km[idx], 1.0, -1.0)
        return self.dense_s_nm[idx], (sign * gc_km) / NM_TO_KM


@dataclass
class MasterSeabedGrid:
    """2 x 2 NM master grid (NS=430 x ND=110) with exact pixel-level 5m mosaic + GMRT + OI18 + OI25-26 POD."""
    s_edges: np.ndarray
    d_edges: np.ndarray
    s_centers: np.ndarray
    d_centers: np.ndarray
    lat_grid: np.ndarray           # (NS, ND)
    lon_grid: np.ndarray           # (NS, ND)
    mean_depth_m: np.ndarray       # (NS, ND), NaN where has_bathy == False (R1 Fix B3)
    max_slope_deg: np.ndarray      # (NS, ND), NaN where has_bathy == False (R1 Fix B3)
    mean_slope_deg: np.ndarray     # (NS, ND), NaN where has_bathy == False (R1 Fix B3)
    frac_steep_ge15: np.ndarray    # (NS, ND)
    mosaic_frac: np.ndarray        # (NS, ND) exact 4-layer 5m ATSB imaged fraction
    oi18_frac: np.ndarray          # (NS, ND) OI 2018 Hugin AUV fraction
    oi2526_frac: np.ndarray        # (NS, ND) OI 2025-26 Armada Phases 1-4 fraction (5.5 km)
    pod_atsb: np.ndarray           # (NS, ND) pixel-level terrain-degraded ATSB POD
    pod_oi18: np.ndarray           # (NS, ND) pixel-level terrain-degraded OI 2018 POD
    pod_oi2526: np.ndarray         # (NS, ND) pixel-level terrain-degraded OI 2025-26 POD (5.5 km)
    pod_atsb_oi18: np.ndarray      # (NS, ND) EXACT pixel-level 1 - mean((1-p_atsb)*(1-p_oi18)) (R1 Fix B2)
    pod_total_ind: np.ndarray      # (NS, ND) exact pixel-level 1 - mean((1-p_atsb)*(1-p_oi18)*(1-p_oi25))
    pod_total_corr: np.ndarray     # (NS, ND) exact pixel-level max(p_atsb, p_oi18, p_oi25)
    pod_total_flat: np.ndarray     # (NS, ND) exact pixel-level flat POD (0.90/0.85/0.90)
    pod_total_steep10: np.ndarray  # (NS, ND) conservative theta0=10 deg ATSB
    pod_total_r3: np.ndarray       # (NS, ND) Armada 3.0 km swath (exact even where has_bathy==False, R1 Fix B3)
    pod_total_r8: np.ndarray       # (NS, ND) Armada 8.0 km swath (exact even where has_bathy==False, R1 Fix B3)
    has_bathy: np.ndarray          # (NS, ND) bool mask where GMRT GeoTIFF provided pixels
    peak_rss_mib: float


def build_master_seabed_grid(data_raw_dir: Path, arc: CurvilinearSeventhArc) -> MasterSeabedGrid:
    """Stream all 7 latitude bands of 5m mosaic + GMRT bathy + OI18 + OI25-26 onto the 2x2 NM grid."""
    sonar_dir = data_raw_dir / "sonar"
    armada_dir = data_raw_dir / "armada"
    doc_kml = armada_dir / "doc.kml"

    oi18_poly = load_oi2018_polygon(doc_kml)
    armada_fixes, _ = load_armada_on_station_fixes(armada_dir, max_speed_kts=5.0)
    armada_tree = build_armada_kdtree(armada_fixes)

    SS, DD = np.meshgrid(S_CENTERS, D_CENTERS, indexing="ij")
    lat_grid, lon_grid = arc.sd_to_latlon(SS, DD)

    n_cells = NS * ND
    cnt = np.zeros(n_cells, dtype=np.float64)
    sum_depth = np.zeros(n_cells, dtype=np.float64)
    sum_slope = np.zeros(n_cells, dtype=np.float64)
    max_slope = np.zeros(n_cells, dtype=np.float64)
    sum_steep = np.zeros(n_cells, dtype=np.float64)
    sum_mos = np.zeros(n_cells, dtype=np.float64)
    sum_oi18 = np.zeros(n_cells, dtype=np.float64)
    sum_oi25 = np.zeros(n_cells, dtype=np.float64)
    sum_p_atsb = np.zeros(n_cells, dtype=np.float64)
    sum_p_oi18 = np.zeros(n_cells, dtype=np.float64)
    sum_p_oi25 = np.zeros(n_cells, dtype=np.float64)
    sum_s_atsb_oi18 = np.zeros(n_cells, dtype=np.float64)  # R1 Fix B2: exact pixel-level survival
    sum_s_ind = np.zeros(n_cells, dtype=np.float64)
    sum_s_corr = np.zeros(n_cells, dtype=np.float64)
    sum_s_flat = np.zeros(n_cells, dtype=np.float64)
    sum_s_st10 = np.zeros(n_cells, dtype=np.float64)
    sum_s_r3 = np.zeros(n_cells, dtype=np.float64)
    sum_s_r8 = np.zeros(n_cells, dtype=np.float64)

    for band_name, _, _ in BANDS:
        mos_path = sonar_dir / f"mosaic5m_z10_{band_name}.tif"
        bat_path = sonar_dir / f"bathy_{band_name}.tif"

        with rasterio.open(mos_path) as src_m:
            mos_data = src_m.read(1)
            mos_tf = src_m.transform
            mos_h, mos_w = mos_data.shape
            mos_imaged = (mos_data > 0) & (mos_data < 255)

        with rasterio.open(bat_path) as src_b:
            bathy = src_b.read(1).astype(np.float32)
            btf = src_b.transform
            bh, bw = bathy.shape

        rows = np.arange(bh, dtype=np.float64)
        cols = np.arange(bw, dtype=np.float64)
        lat_1d = btf.f + (rows + 0.5) * btf.e
        lon_1d = btf.c + (cols + 0.5) * btf.a
        dlon_m = abs(btf.a) * 111320.0 * np.cos(np.deg2rad(lat_1d))[:, None]
        dlat_m = abs(btf.e) * 110940.0

        b_clean = np.where(np.isfinite(bathy) & (bathy < 0.0) & (bathy > -10000.0), bathy, np.nan)
        dz_dy = np.gradient(b_clean, dlat_m, axis=0)
        dz_dx = np.gradient(b_clean, axis=1) / dlon_m
        slope_deg = np.rad2deg(np.arctan(np.hypot(dz_dx, dz_dy)))
        slope_deg = np.where(np.isfinite(slope_deg), np.clip(slope_deg, 0.0, 75.0), 0.0).astype(np.float32)

        lon_2d, lat_2d = np.meshgrid(lon_1d, lat_1d)
        s_2d, d_2d = arc.latlon_to_sd(lat_2d.ravel(), lon_2d.ravel())
        in_grid = (
            (s_2d >= S_MIN_NM) & (s_2d < S_MAX_NM) & (d_2d >= D_MIN_NM) & (d_2d < D_MAX_NM)
            & np.isfinite(b_clean.ravel())
        )
        if not np.any(in_grid):
            continue

        lats_c = lat_2d.ravel()[in_grid]
        lons_c = lon_2d.ravel()[in_grid]
        s_c = s_2d[in_grid]
        d_c = d_2d[in_grid]
        depth_c = b_clean.ravel()[in_grid].astype(np.float64)
        slope_c = slope_deg.ravel()[in_grid].astype(np.float64)

        m_col = np.floor((lons_c - mos_tf.c) / mos_tf.a).astype(np.int64)
        m_row = np.floor((lats_c - mos_tf.f) / mos_tf.e).astype(np.int64)
        in_m = (m_col >= 0) & (m_col < mos_w) & (m_row >= 0) & (m_row < mos_h)
        mos_c = np.zeros(len(lats_c), dtype=np.float64)
        mos_c[in_m] = mos_imaged[m_row[in_m], m_col[in_m]].astype(np.float64)

        oi18_c = points_in_polygon(lons_c, lats_c, oi18_poly).astype(np.float64)
        oi25_r5 = query_armada_cleared(lats_c, lons_c, armada_tree, radius_km=5.5).astype(np.float64)
        oi25_r3 = query_armada_cleared(lats_c, lons_c, armada_tree, radius_km=3.0).astype(np.float64)
        oi25_r8 = query_armada_cleared(lats_c, lons_c, armada_tree, radius_km=8.0).astype(np.float64)

        p_atsb = np.where(mos_c > 0, terrain_pod(slope_c, 0.90, 15.0, 3.5), 0.0)
        p_oi18 = np.where(oi18_c > 0, terrain_pod(slope_c, 0.85, 18.0, 4.0), 0.0)
        p_oi25 = np.where(oi25_r5 > 0, terrain_pod(slope_c, 0.90, 18.0, 4.0), 0.0)
        p_oi25_r3 = np.where(oi25_r3 > 0, terrain_pod(slope_c, 0.90, 18.0, 4.0), 0.0)
        p_oi25_r8 = np.where(oi25_r8 > 0, terrain_pod(slope_c, 0.90, 18.0, 4.0), 0.0)
        p_atsb_st10 = np.where(mos_c > 0, terrain_pod(slope_c, 0.90, 10.0, 3.5), 0.0)

        s_atsb_oi18 = (1.0 - p_atsb) * (1.0 - p_oi18)
        s_ind = s_atsb_oi18 * (1.0 - p_oi25)
        s_corr = 1.0 - np.maximum(np.maximum(p_atsb, p_oi18), p_oi25)
        s_flat = (1.0 - 0.90 * mos_c) * (1.0 - 0.85 * oi18_c) * (1.0 - 0.90 * oi25_r5)
        s_st10 = (1.0 - p_atsb_st10) * (1.0 - p_oi18) * (1.0 - p_oi25)
        s_r3 = s_atsb_oi18 * (1.0 - p_oi25_r3)
        s_r8 = s_atsb_oi18 * (1.0 - p_oi25_r8)

        si = np.clip(np.floor((s_c - S_MIN_NM) / CELL_NM).astype(np.int64), 0, NS - 1)
        di = np.clip(np.floor((d_c - D_MIN_NM) / CELL_NM).astype(np.int64), 0, ND - 1)
        flat_idx = si * ND + di

        np.add.at(cnt, flat_idx, 1.0)
        np.add.at(sum_depth, flat_idx, depth_c)
        np.add.at(sum_slope, flat_idx, slope_c)
        np.maximum.at(max_slope, flat_idx, slope_c)
        np.add.at(sum_steep, flat_idx, (slope_c >= 15.0).astype(np.float64))
        np.add.at(sum_mos, flat_idx, mos_c)
        np.add.at(sum_oi18, flat_idx, oi18_c)
        np.add.at(sum_oi25, flat_idx, oi25_r5)
        np.add.at(sum_p_atsb, flat_idx, p_atsb)
        np.add.at(sum_p_oi18, flat_idx, p_oi18)
        np.add.at(sum_p_oi25, flat_idx, p_oi25)
        np.add.at(sum_s_atsb_oi18, flat_idx, s_atsb_oi18)
        np.add.at(sum_s_ind, flat_idx, s_ind)
        np.add.at(sum_s_corr, flat_idx, s_corr)
        np.add.at(sum_s_flat, flat_idx, s_flat)
        np.add.at(sum_s_st10, flat_idx, s_st10)
        np.add.at(sum_s_r3, flat_idx, s_r3)
        np.add.at(sum_s_r8, flat_idx, s_r8)

        del mos_data, mos_imaged, bathy, b_clean, slope_deg, lon_2d, lat_2d
        gc.collect()

    has_b = (cnt > 0).reshape(NS, ND)
    safe_cnt = np.where(cnt > 0, cnt, 1.0)

    def _avg(arr: np.ndarray, default: float = 0.0) -> np.ndarray:
        out = (arr / safe_cnt).reshape(NS, ND)
        return np.where(has_b, out, default)

    # Exact center-cell queries for cells outside the 7 GMRT/AusSeabed GeoTIFF tiles (R1 Fix B3)
    oi18_center = points_in_polygon(lon_grid.ravel(), lat_grid.ravel(), oi18_poly).reshape(NS, ND).astype(np.float64)
    oi25_c_r5 = query_armada_cleared(lat_grid.ravel(), lon_grid.ravel(), armada_tree, radius_km=5.5).reshape(NS, ND).astype(np.float64)
    oi25_c_r3 = query_armada_cleared(lat_grid.ravel(), lon_grid.ravel(), armada_tree, radius_km=3.0).reshape(NS, ND).astype(np.float64)
    oi25_c_r8 = query_armada_cleared(lat_grid.ravel(), lon_grid.ravel(), armada_tree, radius_km=8.0).reshape(NS, ND).astype(np.float64)

    # Honest NaN where has_bathy == False (R1 Fix B3: zero fake -4800 m / 3.0 deg placeholders!)
    mean_depth_m = _avg(sum_depth, default=np.nan)
    mean_slope_deg = _avg(sum_slope, default=np.nan)
    max_slope_deg = np.where(has_b, max_slope.reshape(NS, ND), np.nan)
    frac_steep = _avg(sum_steep, default=0.0)
    mosaic_frac = _avg(sum_mos, default=0.0)
    oi18_frac = np.where(has_b, _avg(sum_oi18, 0.0), oi18_center)
    oi2526_frac = np.where(has_b, _avg(sum_oi25, 0.0), oi25_c_r5)

    pod_atsb = _avg(sum_p_atsb, default=0.0)
    pod_oi18 = np.where(has_b, _avg(sum_p_oi18, 0.0), 0.85 * oi18_center)
    pod_oi2526 = np.where(has_b, _avg(sum_p_oi25, 0.0), 0.90 * oi25_c_r5)

    pod_atsb_oi18 = np.where(has_b, 1.0 - _avg(sum_s_atsb_oi18, 1.0), 0.85 * oi18_center)
    pod_total_ind = np.where(has_b, 1.0 - _avg(sum_s_ind, 1.0), 1.0 - (1.0 - 0.85 * oi18_center) * (1.0 - 0.90 * oi25_c_r5))
    pod_total_corr = np.where(has_b, 1.0 - _avg(sum_s_corr, 1.0), np.maximum(0.85 * oi18_center, 0.90 * oi25_c_r5))
    pod_total_flat = np.where(has_b, 1.0 - _avg(sum_s_flat, 1.0), 1.0 - (1.0 - 0.85 * oi18_center) * (1.0 - 0.90 * oi25_c_r5))
    pod_total_steep10 = np.where(has_b, 1.0 - _avg(sum_s_st10, 1.0), 1.0 - (1.0 - 0.85 * oi18_center) * (1.0 - 0.90 * oi25_c_r5))
    pod_total_r3 = np.where(has_b, 1.0 - _avg(sum_s_r3, 1.0), 1.0 - (1.0 - 0.85 * oi18_center) * (1.0 - 0.90 * oi25_c_r3))
    pod_total_r8 = np.where(has_b, 1.0 - _avg(sum_s_r8, 1.0), 1.0 - (1.0 - 0.85 * oi18_center) * (1.0 - 0.90 * oi25_c_r8))

    return MasterSeabedGrid(
        s_edges=S_EDGES,
        d_edges=D_EDGES,
        s_centers=S_CENTERS,
        d_centers=D_CENTERS,
        lat_grid=lat_grid,
        lon_grid=lon_grid,
        mean_depth_m=mean_depth_m,
        max_slope_deg=max_slope_deg,
        mean_slope_deg=mean_slope_deg,
        frac_steep_ge15=frac_steep,
        mosaic_frac=mosaic_frac,
        oi18_frac=oi18_frac,
        oi2526_frac=oi2526_frac,
        pod_atsb=np.clip(pod_atsb, 0.0, 1.0),
        pod_oi18=np.clip(pod_oi18, 0.0, 1.0),
        pod_oi2526=np.clip(pod_oi2526, 0.0, 1.0),
        pod_atsb_oi18=np.clip(pod_atsb_oi18, 0.0, 1.0),
        pod_total_ind=np.clip(pod_total_ind, 0.0, 1.0),
        pod_total_corr=np.clip(pod_total_corr, 0.0, 1.0),
        pod_total_flat=np.clip(pod_total_flat, 0.0, 1.0),
        pod_total_steep10=np.clip(pod_total_steep10, 0.0, 1.0),
        pod_total_r3=np.clip(pod_total_r3, 0.0, 1.0),
        pod_total_r8=np.clip(pod_total_r8, 0.0, 1.0),
        has_bathy=has_b,
        peak_rss_mib=current_max_rss_mib(),
    )
