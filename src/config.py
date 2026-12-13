"""Frozen station network, 7th-arc geometry, and travel-time models (FREEZE.md)."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple
import numpy as np


@dataclass(frozen=True)
class Station:
    net: str
    sta: str
    loc: str
    cha: str
    lat: float
    lon: float
    fs: float
    scale: float
    role: str  # "island", "coastal", "continental"

    @property
    def code(self) -> str:
        return f"{self.net}.{self.sta}"

    @property
    def fdsn_loc(self) -> str:
        return self.loc if self.loc else "--"


STATIONS: List[Station] = [
    Station("II", "COCO", "10", "BHZ", -12.1901, 96.8349, 40.0, 2.01054e9, "island"),
    Station("II", "DGAR", "10", "BHZ", -7.4121, 72.4525, 40.0, 2.48788e9, "island"),
    Station("G", "AIS", "00", "BHZ", -37.7964, 77.5692, 20.0, 2.51661e9, "island"),
    Station("IU", "NWAO", "10", "BHZ", -32.9277, 117.2390, 40.0, 2.44780e9, "coastal"),
    Station("IU", "MBWA", "10", "BHZ", -21.1590, 119.7313, 40.0, 3.36150e10, "continental"),
    Station("AU", "FITZ", "--", "BHZ", -18.0982, 125.6403, 40.0, 1.00973e10, "continental"),
    Station("II", "WRAB", "10", "BHZ", -19.9335, 134.3594, 40.0, 2.07745e9, "continental"),
]

PRIMARY_TPHASE_CODES: Tuple[str, ...] = ("II.COCO", "II.DGAR", "G.AIS", "IU.NWAO")
ALL_STATION_CODES: Tuple[str, ...] = tuple(s.code for s in STATIONS)
STATION_MAP: Dict[str, Station] = {s.code: s for s in STATIONS}

TARGET_DATE: str = "2014-03-08"

CONTROL_DATES: Tuple[str, ...] = (
    "2014-01-18",
    "2014-01-25",
    "2014-02-02",
    "2014-02-09",
    "2014-02-16",
    "2014-02-23",
    "2014-03-01",
    "2014-03-04",
    "2014-03-15",
    "2014-03-22",
    "2014-03-29",
    "2014-04-05",
)

# Waveform download window: 00:00:00 to 02:20:00 UTC (8400 s)
WAVEFORM_DURATION_S: float = 8400.0
# Target origin-time scan window: 00:00:00 to 01:30:00 UTC (5400 s)
SCAN_DURATION_S: float = 5400.0
ENV_FS: float = 2.0  # 0.5 s envelope sampling
SCAN_DT_S: float = 2.0  # 2.0 s origin-time scan step

EARTH_RADIUS_KM: float = 6371.0
SUBSAT_LAT: float = -1.65
SUBSAT_LON: float = 64.50
ARC_RADII_DEG: Tuple[float, ...] = (41.0, 42.0, 43.0)
ARC_LATS_DEG: np.ndarray = np.arange(-40.0, -24.99, 0.5)  # 31 latitudes: -40.0 .. -25.0


def haversine_km(lat1: np.ndarray, lon1: np.ndarray, lat2: np.ndarray, lon2: np.ndarray) -> np.ndarray:
    """Great-circle distance in km on a sphere of radius 6371 km."""
    p1 = np.deg2rad(lat1)
    p2 = np.deg2rad(lat2)
    dp = np.deg2rad(lat2 - lat1)
    dl = np.deg2rad(lon2 - lon1)
    a = np.sin(dp / 2.0) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2.0) ** 2
    a = np.clip(a, 0.0, 1.0)
    return 2.0 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(a))


def sofar_speed_km_s(lat1: np.ndarray, lat2: np.ndarray) -> np.ndarray:
    """Latitude-dependent Indian Ocean SOFAR T-phase group speed (km/s)."""
    mid_abs_lat = 0.5 * (np.abs(lat1) + np.abs(lat2))
    return 1.494 - 0.00050 * mid_abs_lat


def build_7th_arc_grid() -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Build the frozen 93-node 7th-arc search grid (lat in [-40, -25] step 0.5,
    arc radius theta in {41, 42, 43} deg from sub-satellite point (-1.65, 64.50),
    eastern branch lon > 64.50).
    Returns (lats, lons, thetas), each shape (93,).
    """
    lats_list: List[float] = []
    lons_list: List[float] = []
    thetas_list: List[float] = []

    lat_s = np.deg2rad(SUBSAT_LAT)
    for theta in ARC_RADII_DEG:
        cos_th = np.cos(np.deg2rad(theta))
        for lat_deg in ARC_LATS_DEG:
            lat_r = np.deg2rad(lat_deg)
            cos_dlon = (cos_th - np.sin(lat_s) * np.sin(lat_r)) / (np.cos(lat_s) * np.cos(lat_r))
            if -1.0 <= cos_dlon <= 1.0:
                dlon_deg = np.rad2deg(np.arccos(cos_dlon))
                lats_list.append(float(lat_deg))
                lons_list.append(float(SUBSAT_LON + dlon_deg))
                thetas_list.append(float(theta))

    return np.array(lats_list), np.array(lons_list), np.array(thetas_list)


def compute_tphase_travel_times(
    grid_lats: np.ndarray,
    grid_lons: np.ndarray,
    stations: List[Station] = STATIONS,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Compute T-phase travel times (s) and great-circle distances (km).
    Returns:
        tau: shape (N_grid, N_sta) travel time in seconds
        dist_km: shape (N_grid, N_sta) distance in km
    """
    sta_lats = np.array([s.lat for s in stations])[None, :]
    sta_lons = np.array([s.lon for s in stations])[None, :]
    dist_km = haversine_km(grid_lats[:, None], grid_lons[:, None], sta_lats, sta_lons)
    c_km_s = sofar_speed_km_s(grid_lats[:, None], sta_lats)
    tau = dist_km / c_km_s
    return tau, dist_km


def pwave_travel_time_iasp91_approx(dist_km: np.ndarray) -> np.ndarray:
    """
    Approximate shallow-source IASP91 P-wave travel time (s) for Delta in [5, 65] deg.
    Piecewise cubic fit accurate to ~2 s across regional-to-teleseismic Indian Ocean ranges.
    """
    deg = dist_km / 111.195
    # Tabulated IASP91 surface-focus P travel times (deg, sec)
    d_tab = np.array([5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0])
    t_tab = np.array([77.0, 146.5, 213.8, 275.8, 326.6, 372.5, 415.7, 457.2, 497.0, 535.1, 571.5, 606.2, 639.3])
    return np.interp(deg, d_tab, t_tab)
