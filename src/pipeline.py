"""Point + date -> burn polygon pipeline (free data only).

Input per fire (data/reference/fires.json): approximate lat/lon, recorded start
and end dates, reported acres. The reference perimeter is NOT used here; it is
only used later in validate.py.

Evidence layers (all on a common 20 m UTM grid):
  * Sentinel-2 L2A: pre/post NBR composites (dNBR) + per-pixel break date from
    the full time series ("did this pixel change when the record says it burned?")
  * Sentinel-1 RTC: VH/VV backscatter log-ratio post/pre (cloud/smoke-proof)
  * TESSERA annual embeddings: cosine change between the burn year and year before
  * VIIRS 375 m active fire detections (FIRMS archive) near the recorded dates

Mapping rules (to expose the omission/commission tradeoff):
  A  wall-to-wall  : dNBR > 0.10 anywhere in the window (classic low-severity threshold)
  B  point-guided  : locally adaptive dNBR threshold, kept only if connected to the point
  C  B + timing    : additionally require the break date to match the recorded burn dates
  D  C + embedding : C, plus weaker-dNBR pixels that are date-matched AND show embedding change
"""
import json
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import odc.stac
import pandas as pd
import planetary_computer
import pystac_client
import rasterio
import rioxarray  # noqa: F401  (registers .rio)
import xarray as xr
from pyproj import CRS, Transformer
from rasterio import features
from scipy import ndimage as ndi
from shapely.geometry import shape

sys.path.insert(0, str(Path(__file__).parent))
import tessera  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "data" / "reference"
OUT = ROOT / "outputs"
STAC = "https://planetarycomputer.microsoft.com/api/stac/v1"
RES = 20  # m; native resolution of the S2 SWIR bands

PRE_DAYS, POST_DAYS = 60, 45
DATE_TOL_DAYS = 2          # slack on recorded dates
POINT_RADIUS_M = 1000      # how far the true burn may be from the recorded point
MIN_PATCH_PX = 5           # 0.2 ha (~0.5 ac)
GROUP_GAP_PX = 3           # patches within 60 m are treated as one burn
OUTLINE_DNBR = 0.10        # Key & Benson unburned/very-low; kept out of the drawn perimeter
BARE_NDVI = 0.15           # pre-fire NDVI below this is bare soil, a mine, pavement, or open water
WATER_OCCURRENCE = 20      # JRC Global Surface Water: percent of time a pixel is water
POINT_ATTACH_M = 400       # a separate patch farther than this from the point is not this burn
SCL_INVALID = [0, 1, 6, 8, 9, 10, 11]  # nodata, saturated, water, cloud med/high, cirrus, snow
SCL_SHADOW = 3


def retry(fn, tries=4, wait=4):
    """Retry transient Microsoft Planetary Computer / STAC network hiccups."""
    import time
    for attempt in range(1, tries + 1):
        try:
            return fn()
        except Exception as e:
            if attempt == tries:
                raise RuntimeError(f"Satellite archive request failed after {tries} tries ({e.__class__.__name__}: {e}). "
                                   "This is usually a temporary Microsoft Planetary Computer outage; rerun to try again.") from e
            print(f"retrying after {e.__class__.__name__} (attempt {attempt}/{tries})...", flush=True)
            time.sleep(wait * attempt)


def open_stac():
    return retry(lambda: pystac_client.Client.open(STAC, modifier=planetary_computer.sign_inplace))


def stac_search(cat, **kw):
    return retry(lambda: cat.search(**kw).item_collection())


# ----------------------------------------------------------------------------- grid
def utm_epsg(lat, lon):
    return CRS.from_dict({"proj": "utm", "zone": int((lon + 180) // 6) + 1,
                          "south": lat < 0}).to_epsg()


def search_radius_m(f):
    """Search radius around the recorded point (m), scaled to the approximate reported acres
    (clipped to 350..1000 m so a 10-35 ac burn does not pull in unrelated hillsides 1 km away)."""
    r_unit = np.sqrt(max(float(f.get("reported_acres", 50.0)), 1.0) * 4046.86 / np.pi)
    return float(np.clip(3.0 * r_unit, 350.0, 1000.0))


def make_window(f):
    """Square search window scaled to reported size (min 5 km across)."""
    epsg = utm_epsg(f["lat"], f["lon"])
    to_utm = Transformer.from_crs(4326, epsg, always_xy=True)
    to_ll = Transformer.from_crs(epsg, 4326, always_xy=True)
    x, y = to_utm.transform(f["lon"], f["lat"])
    half = max(2500.0, 2.5 * np.sqrt(f["reported_acres"] * 4046.86))
    half = np.ceil(half / RES) * RES
    bb_utm = (x - half, y - half, x + half, y + half)
    lons, lats = to_ll.transform([bb_utm[0], bb_utm[2], bb_utm[0], bb_utm[2]],
                                 [bb_utm[1], bb_utm[1], bb_utm[3], bb_utm[3]])
    bb_ll = (min(lons), min(lats), max(lons), max(lats))
    return epsg, (x, y), bb_utm, bb_ll


def subpixel_char_fraction(b04, b8a, b11, b12):
    """Linear spectral unmixing of each pixel into Green Vegetation (GV), Senescent / Dry
    Litter / Soil (NPV), and Black Carbon / Char (Char) fractions (0..1).
    Unlike dNBR, autumn senescence / leaf-off increases NPV (bright Red + bright SWIR1),
    whereas combustion increases Char (dark across Vis/NIR/SWIR1 with elevated SWIR2/SWIR1)."""
    # Endmembers [B04 (Red), B8A (NIR), B11 (SWIR1), B12 (SWIR2)]:
    #   GV   = [0.04, 0.36, 0.16, 0.07]  (healthy green foliage)
    #   NPV  = [0.16, 0.26, 0.34, 0.22]  (dry grass / senescent leaves / soil)
    #   Char = [0.05, 0.07, 0.08, 0.09]  (char / ash: low albedo, flat/rising SWIR2)
    albedo = (b04 + b8a + b11 + b12) / 4.0
    dark = np.clip((0.18 - albedo) / 0.12, 0.0, 1.0)
    swir_char = np.clip((b12 - 0.55 * b11) / (b12 + b11 + 1e-4) + 0.25, 0.0, 1.0)
    not_npv = np.clip(1.0 - np.clip((b11 - b8a - 0.02) / 0.15, 0.0, 1.0), 0.0, 1.0)
    return (dark * swir_char * not_npv).where(b8a.notnull() & b11.notnull() & b12.notnull())


# ----------------------------------------------------------------------------- S2
def _readable(item):
    """Some archived scenes have files without georeferencing, which crash the whole load."""
    try:
        with rasterio.open(item.assets["SCL"].href) as src:
            ok = src.crs is not None
    except Exception:
        ok = False
    if not ok:
        print("skipping unreadable scene", item.id, flush=True)
    return ok


def load_s2(cat, f, epsg, bb_ll, t0, t1):
    items = stac_search(cat, collections=["sentinel-2-l2a"], bbox=bb_ll,
                        datetime=f"{t0:%Y-%m-%d}/{t1:%Y-%m-%d}",
                        query={"eo:cloud_cover": {"lt": 95}})
    items = [it for it in items if _readable(it)]
    if not items:
        raise RuntimeError(f"No Sentinel-2 scenes found between {t0:%Y-%m-%d} and {t1:%Y-%m-%d} "
                           f"at ({f['lat']:.4f}, {f['lon']:.4f}); check the coordinates and burn date.")
    baseline, zenith, azimuth = {}, {}, {}
    for it in items:
        d = pd.Timestamp(it.datetime).tz_localize(None).normalize()
        baseline[d] = float(it.properties.get("s2:processing_baseline", "0") or 0)
        zenith[d] = float(it.properties.get("s2:mean_solar_zenith", 40.0) or 40.0)
        azimuth[d] = float(it.properties.get("s2:mean_solar_azimuth", 160.0) or 160.0)
    ds = retry(lambda: odc.stac.load(items, bands=["B02", "B03", "B04", "B08", "B8A", "B11", "B12", "SCL"],
                                     crs=f"EPSG:{epsg}", resolution=RES, bbox=bb_ll,
                                     groupby="solar_day", chunks={},
                                     resampling={"SCL": "nearest", "*": "bilinear"}).compute())
    ds["time"] = pd.DatetimeIndex(ds.time.values).normalize()

    scl = ds["SCL"]
    water = np.stack([ndi.binary_dilation(w, iterations=2) for w in (scl == 6).values])
    invalid = scl.isin(SCL_INVALID) | (scl == 0) | water
    # Sen2Cor often labels fresh char as "cloud shadow"; only trust the shadow
    # class when an actual cloud is nearby in the same scene.
    cloud = scl.isin([8, 9, 10]).values
    near_cloud = np.stack([ndi.binary_dilation(c, iterations=25) for c in cloud])
    invalid = invalid | ((scl == SCL_SHADOW) & near_cloud)

    refl = {}
    for b in ["B02", "B03", "B04", "B08", "B8A", "B11", "B12"]:
        off = xr.DataArray([1000.0 if baseline.get(t, 0) >= 4.0 else 0.0
                            for t in pd.DatetimeIndex(ds.time.values)], dims="time",
                           coords={"time": ds.time})
        v = (ds[b].astype("float32") - off) / 10000.0
        refl[b] = v.where(~invalid & (ds[b] > 0))
    s2 = xr.Dataset(refl)
    s2["NBR"] = (s2.B8A - s2.B12) / (s2.B8A + s2.B12)
    s2["NBR2"] = (s2.B11 - s2.B12) / (s2.B11 + s2.B12)
    s2["NDVI"] = (s2.B08 - s2.B04) / (s2.B08 + s2.B04)
    s2["CHAR"] = subpixel_char_fraction(s2.B04, s2.B8A, s2.B11, s2.B12)
    s2["solar_zenith"] = xr.DataArray([zenith.get(t, 40.0) for t in pd.DatetimeIndex(ds.time.values)],
                                      dims="time", coords={"time": ds.time})
    s2["solar_azimuth"] = xr.DataArray([azimuth.get(t, 160.0) for t in pd.DatetimeIndex(ds.time.values)],
                                       dims="time", coords={"time": ds.time})
    # Snow is already masked per pixel. Do not throw the whole date away because
    # the window is mostly snow; only drop dates that are cloud/nodata, or that
    # have almost no clear ground left.
    cloud_frac = scl.isin([0, 1, 8, 9, 10]).mean(("x", "y")).values
    valid_frac = s2.NBR.notnull().mean(("x", "y")).values
    s2 = s2.sel(time=(cloud_frac < 0.80) & (valid_frac > 0.02))
    if s2.sizes["time"] == 0:
        raise RuntimeError(f"All {len(items)} Sentinel-2 scenes between {t0:%Y-%m-%d} and {t1:%Y-%m-%d} "
                           "were cloudy or snow-covered over this site.")
    return s2


def edge_composite(da, times, mask_time, n=3, from_end=False):
    """Per-pixel median of the n valid observations closest to the burn."""
    sub = da.sel(time=mask_time)
    if sub.sizes["time"] == 0:
        # isel(time=0) would keep `time` as a scalar coordinate, and that scalar later
        # collides with a real time dimension ("dimension 'time' already exists as a scalar variable").
        return xr.DataArray(np.full(da.shape[-2:], np.nan), dims=("y", "x"),
                            coords={"y": da.y, "x": da.x}), 0
    arr = sub.values
    if from_end:
        arr = arr[::-1]
    valid = ~np.isnan(arr)
    rank = np.cumsum(valid, axis=0)
    arr = np.where(valid & (rank <= n), arr, np.nan)
    with np.errstate(all="ignore"):
        out = np.nanmedian(arr, axis=0)
    return xr.DataArray(out, dims=("y", "x"), coords={"y": da.y, "x": da.x}), sub.sizes["time"]


def post_scorch_composite(da, times, mask_time, n=3):
    """Post-burn NBR composite that captures both immediate char and delayed crown scorch /
    needle browning (which often peaks 2-6 weeks after a forest burn). When at least 5 post-burn
    passes exist (covering >= 2-3 weeks), takes the elementwise minimum of the earliest-n median
    and the lowest-3 median across the post-burn window; for very recent burns (< 5 post-burn
    passes) uses the standard earliest-n median so 1-2 noisy early-winter passes cannot dominate."""
    early, k = edge_composite(da, times, mask_time, n=n, from_end=False)
    if k < 5:
        return early, k
    arr = da.sel(time=mask_time).values
    with np.errstate(all="ignore"):
        s = np.sort(arr, axis=0)  # NaNs sorted to the end
        low3 = np.nanmedian(s[:3], axis=0)
        out = np.fmin(early.values, low3)
    return xr.DataArray(out, dims=("y", "x"), coords={"y": da.y, "x": da.x}), k


def persistent_extremum(da, times, mask_time, how="min", n_keep=2):
    """Per-pixel darkest (min) or brightest (max) value that also appears on a second clear look.

    Used for post-fire char / darkening: one cloudy or shadowed date must not define "black".
    With fewer than two clear looks, falls back to the single available value.
    """
    sub = da.sel(time=mask_time)
    if sub.sizes["time"] == 0:
        return xr.DataArray(np.full(da.shape[-2:], np.nan), dims=("y", "x"),
                            coords={"y": da.y, "x": da.x}), 0
    arr = sub.values.astype("float64")
    with np.errstate(all="ignore"):
        if how == "min":
            # Sort ascending; require the 2nd-lowest finite value when it exists.
            ordered = np.sort(arr, axis=0)
            first = ordered[0]
            second = ordered[1] if ordered.shape[0] >= 2 else ordered[0]
            n_finite = np.isfinite(arr).sum(axis=0)
            out = np.where(n_finite >= n_keep, second, first)
        else:
            ordered = np.sort(arr, axis=0)
            # NaNs sort to the end; take from the finite tail.
            n_finite = np.isfinite(arr).sum(axis=0)
            # Build last / 2nd-last finite via reverse sort of negated values.
            rev = np.sort(-np.where(np.isfinite(arr), arr, -np.inf), axis=0)
            first = -rev[0]
            second = -rev[1] if rev.shape[0] >= 2 else first
            first = np.where(np.isfinite(first) & (first < np.inf), first, np.nan)
            second = np.where(np.isfinite(second) & (second < np.inf), second, first)
            out = np.where(n_finite >= n_keep, second, first)
    return xr.DataArray(out.astype("float32"), dims=("y", "x"), coords={"y": da.y, "x": da.x}), int(sub.sizes["time"])


def break_dates(nbr):
    """Per-pixel largest *persistent* NBR drop between consecutive clear looks.

    drop_t = NBR(previous clear look) - NBR(t), required to persist into the next
    clear look so a single cloud-shadow artefact does not register as a burn.
    Returns magnitude and the (last-clear-before, first-clear-after) date bracket.
    """
    if nbr.time.to_index().duplicated().any():
        # When Sentinel-2 and Landsat both observe on the same calendar day, combine
        # them into one daily look so same-day differences cannot swallow the drop.
        nbr = nbr.groupby("time").mean("time")
    t = nbr.time.values.astype("datetime64[D]").astype("int64").astype("float64")
    tt = xr.DataArray(np.broadcast_to(t[:, None, None], nbr.shape), dims=nbr.dims, coords=nbr.coords)
    tt = tt.where(nbr.notnull())
    prev = nbr.shift(time=1).ffill("time")
    prev_t = tt.shift(time=1).ffill("time")
    nxt = nbr.shift(time=-1).bfill("time")
    drop = prev - nbr
    persist = xr.where(nxt.notnull(), np.minimum(drop, prev - nxt), drop)
    persist = persist.where(nbr.notnull() & prev.notnull())
    filled = persist.fillna(-9)
    k = filled.argmax("time")
    mag = persist.isel(time=k).where(filled.max("time") > -9)
    hi = tt.isel(time=k).where(mag.notnull())
    lo = prev_t.isel(time=k).where(mag.notnull())
    return mag, lo, hi


# ----------------------------------------------------------------------------- S1
def load_s1(cat, epsg, bb_ll, geobox, start, end):
    t0, t1 = start - pd.Timedelta(days=40), end + pd.Timedelta(days=30)
    items = cat.search(collections=["sentinel-1-rtc"], bbox=bb_ll,
                       datetime=f"{t0:%Y-%m-%d}/{t1:%Y-%m-%d}").item_collection()
    if len(items) == 0:
        return None, 0, 0
    ds = odc.stac.load(items, bands=["vv", "vh"], geobox=geobox, groupby="solar_day",
                       chunks={}, resampling="average").compute()
    ds = ds.where(ds > 0)
    tm = pd.DatetimeIndex(ds.time.values)
    pre = ds.sel(time=tm < start)
    post = ds.sel(time=tm > end)
    if pre.sizes["time"] == 0 or post.sizes["time"] == 0:
        return None, int(pre.sizes["time"]), int(post.sizes["time"])
    lr = 10 * np.log10(post.median("time") / pre.median("time"))
    return lr, int(pre.sizes["time"]), int(post.sizes["time"])


# ----------------------------------------------------------------------------- TESSERA
_HTTP = "https://s3.us-west-2.amazonaws.com/us-west-2.opendata.source.coop/tessera/tessera/npy/v1"
_S3 = "s3://us-west-2.opendata.source.coop/tessera/tessera/npy/v1"
_find_tiles_indexed = tessera.find_tiles


def _npy_header(url):
    import ast
    import requests
    raw = requests.get(url, headers={"Range": "bytes=0-255"}, timeout=60).content
    if raw[:6] != b"\x93NUMPY":
        return None
    hlen = int.from_bytes(raw[8:10], "little") + 10
    return ast.literal_eval(raw[10:hlen].decode("latin1")), hlen


def find_tiles_any_year(bbox, year):
    """Only some years have a published GeoParquet index; for the rest, build the
    same index rows by reading the .npy headers of the 0.1-degree tiles."""
    try:
        return _find_tiles_indexed(bbox, year)
    except Exception:
        pass
    minx, miny, maxx, maxy = bbox
    rows = []
    for lon in np.arange(np.floor(minx * 10) / 10 + 0.05, maxx + 0.05, 0.1):
        for lat in np.arange(np.floor(miny * 10) / 10 + 0.05, maxy + 0.05, 0.1):
            name = f"grid_{lon:.2f}_{lat:.2f}"
            g = _npy_header(f"{_HTTP}/{year}/{name}/{name}.npy")
            s = _npy_header(f"{_HTTP}/{year}/{name}/{name}_scales.npy")
            if g is None or s is None:
                continue
            (gh, go), (_, so) = g, s
            H, W, C = gh["shape"]
            rows.append(dict(height=H, width=W, channels=C, grid_offset=go, scales_offset=so,
                             grid_uri=f"{_S3}/{year}/{name}/{name}.npy",
                             scales_uri=f"{_S3}/{year}/{name}/{name}_scales.npy",
                             transform=[lon - 0.05, 0.1 / W, 0.0, lat + 0.05, 0.0, -0.1 / H]))
    return pd.DataFrame(rows)


tessera.find_tiles = find_tiles_any_year


def tessera_change(bb_ll, year, like):
    """Cosine distance between annual embeddings (year-1 -> year) on the 20 m grid."""
    pad = 0.002
    bb = (bb_ll[0] - pad, bb_ll[1] - pad, bb_ll[2] + pad, bb_ll[3] + pad)
    a = tessera.read_aoi(bbox=bb, year=year - 1)
    b = tessera.read_aoi(bbox=bb, year=year)
    b = b.reindex_like(a, method="nearest", tolerance=1e-4)
    num = (a * b).sum("band")
    den = np.sqrt((a ** 2).sum("band") * (b ** 2).sum("band"))
    dist = (1 - num / den).astype("float32")
    dist = dist.rio.write_crs(4326).rio.set_spatial_dims(x_dim="x", y_dim="y")
    return dist.rio.reproject_match(like, resampling=5)  # 5 = average


# ----------------------------------------------------------------------------- helpers
def robust_z(da, mask=None):
    v = da.values[np.isfinite(da.values)] if mask is None else da.values[mask & np.isfinite(da.values)]
    if v.size == 0:
        return xr.full_like(da, np.nan), float("nan"), float("nan")
    med = np.median(v)
    mad = 1.4826 * np.median(np.abs(v - med))
    return (da - med) / (mad if mad > 0 else 1.0), float(med), float(mad)


def clean(mask, exclude=None):
    """Remove isolated noise specks (< MIN_PATCH_PX) and fill small gaps without erasing
    1-2 pixel (20-40 m) canopy-gap detections before connected patches are measured.

    `exclude` pixels (open water, bare ground) are never burned and are never filled
    back in when a hole inside the outline is closed.
    """
    m = np.array(mask, dtype=bool, copy=True)
    blocked = None if exclude is None else np.asarray(exclude, dtype=bool)
    if blocked is not None:
        m &= ~blocked
    lab, n = ndi.label(m, structure=np.ones((3, 3), int))
    if n:
        sizes = ndi.sum(m, lab, range(1, n + 1))
        m = np.isin(lab, np.where(sizes >= MIN_PATCH_PX)[0] + 1)
    m = ndi.binary_closing(m, iterations=1)
    if blocked is not None:
        m &= ~blocked
    holes = ndi.binary_fill_holes(m) & ~m
    if blocked is not None:
        holes &= ~blocked
    lab, n = ndi.label(holes)
    if n:
        sizes = ndi.sum(holes, lab, range(1, n + 1))
        m = m | np.isin(lab, np.where(sizes <= 50)[0] + 1)  # fill holes <= 2 ha
    if blocked is not None:
        m &= ~blocked
    return m


def season_windows(start, today=None):
    """July–September windows for an extended assessment, or None if that summer is not over.

    Pre-fire season: 1 Jul–30 Sep of the last year that ends before the fire.
    Post-fire season: 1 Jul–30 Sep of the first year that starts after the fire.
    An October burn uses the summer just before it and the summer one year later.
    """
    start = pd.Timestamp(start)
    today = pd.Timestamp.now().normalize() if today is None else pd.Timestamp(today).normalize()
    pre_year = start.year if pd.Timestamp(year=start.year, month=9, day=30) < start else start.year - 1
    post_year = start.year + 1 if pd.Timestamp(year=start.year, month=7, day=1) <= start else start.year
    post_end = pd.Timestamp(year=post_year, month=9, day=30)
    if today <= post_end:
        return None
    return ((pd.Timestamp(year=pre_year, month=7, day=1), pd.Timestamp(year=pre_year, month=9, day=30)),
            (pd.Timestamp(year=post_year, month=7, day=1), post_end))


def above_outline(dnbr):
    """Pixels at or above the unburned/very-low break. NaN does not pass."""
    return np.nan_to_num(np.asarray(dnbr, dtype="float64"), nan=-1.0) >= OUTLINE_DNBR


def seed_and_grow(z, dnbr, date_ok, viirs_mask=None, stand_aff=None, stand_edges=None, dchar=None,
                  open_cover=None, forest_cover=None, slope_pref=None,
                  z_seed=1.5, z_grow=1.2, dnbr_min=0.08, max_grow_px=2, z_stand=0.75, dnbr_stand=0.05):
    """Two-stage hysteresis thresholding:
    1. Core burn seeds (z >= z_seed & date_ok & dnbr >= dnbr_min). VIIRS never starts a seed;
       at most it allows one growth step from an optical seed already present.
    2. When pre-fire TESSERA embedding stand-affinity (stand_aff) is provided, seeds also grow
       within the same contiguous vegetation stand (stand_aff >= 0.72, stopped by stand_edges)
       into canopy-attenuated pixels. Forest cover may use a slightly lower dNBR growth floor;
       open cover keeps the hard floor and needs char that did not fall.
    3. Optional slope_pref (0..1) only nudges growth after a seed exists; it never creates seeds.
    """
    zv = np.nan_to_num(z, nan=-9.0)
    dv = np.nan_to_num(dnbr, nan=0.0)
    cv = np.nan_to_num(dchar, nan=0.0) if dchar is not None else np.zeros_like(zv)
    open_m = np.zeros_like(zv, bool) if open_cover is None else np.asarray(open_cover, bool)
    forest_m = np.zeros_like(zv, bool) if forest_cover is None else np.asarray(forest_cover, bool)
    # Open cover: require char to have risen (or stay non-open) before a pixel can seed.
    open_ok = (~open_m) | (cv >= 0.01)
    seeds = (zv >= z_seed) & date_ok & (dv >= dnbr_min) & open_ok
    if stand_aff is not None and not np.any(seeds):
        # Closed-canopy fallback: high stand affinity + date match + char, no VIIRS shortcut.
        seeds |= (stand_aff >= 0.80) & date_ok & (zv >= 1.1) & (dv >= 0.06) & (cv >= 0.01) & open_ok
    if not np.any(seeds):
        return np.zeros_like(seeds, bool)
    # Near-seed growth. VIIRS may extend one step from an optical seed, never invent one.
    grow_floor = np.where(forest_m, min(dnbr_stand, 0.05), dnbr_min)
    if slope_pref is not None:
        sp = np.nan_to_num(np.asarray(slope_pref, dtype="float64"), nan=0.0)
        zv_eff = zv + 0.15 * np.clip(sp, 0.0, 1.0)
    else:
        zv_eff = zv
    cand = (zv_eff >= z_grow) & date_ok & (dv >= grow_floor) & open_ok
    cand &= ndi.binary_dilation(seeds, iterations=max_grow_px)
    if viirs_mask is not None and np.any(viirs_mask):
        cand |= viirs_mask & ndi.binary_dilation(seeds, iterations=1) & date_ok & (dv >= grow_floor) & open_ok & (zv_eff >= z_grow - 0.15)
    grown = ndi.binary_propagation(seeds, mask=cand | seeds, structure=np.ones((3, 3), int))
    if stand_aff is not None:
        barrier = np.zeros_like(seeds, bool) if stand_edges is None else stand_edges.astype(bool)
        stand_floor = np.where(forest_m, min(dnbr_stand, 0.05), max(dnbr_stand, 0.08))
        same_stand = ((stand_aff >= 0.72) & (~barrier) & (zv_eff >= z_stand) & (dv >= stand_floor)
                      & (date_ok | (cv >= 0.015)) & open_ok)
        grown |= ndi.binary_propagation(seeds, mask=same_stand | seeds, structure=np.ones((3, 3), int))
    return grown


def drop_patches_across_lines(mask, lines, core_seeds, pt_rc, attach_m=POINT_ATTACH_M):
    """Keep patches that reach the recorded point without crossing a control line, or that
    hold their own strong core seed. A disconnected piece on the far side of a road is dropped
    unless it has independent optical evidence."""
    m = np.asarray(mask, dtype=bool)
    if not m.any():
        return m
    blocked = np.asarray(lines, dtype=bool) if lines is not None else np.zeros_like(m)
    walkable = m & ~blocked
    yy, xx = np.ogrid[:m.shape[0], :m.shape[1]]
    dist = np.hypot(yy - pt_rc[0], xx - pt_rc[1])
    # Flood from the point through walkable burn (and a 1-pixel gap fill that still respects lines).
    start = np.zeros_like(m)
    r0, c0 = pt_rc
    if 0 <= r0 < m.shape[0] and 0 <= c0 < m.shape[1]:
        start[r0, c0] = True
    near_pt = dist <= (attach_m / RES)
    seed_zone = start | (walkable & near_pt & (dist <= 2))
    reachable = ndi.binary_propagation(seed_zone & ~blocked, mask=(walkable | seed_zone) & ~blocked,
                                       structure=np.ones((3, 3), int))
    cores = np.asarray(core_seeds, dtype=bool) if core_seeds is not None else np.zeros_like(m)
    lab, n = ndi.label(m)
    keep = np.zeros(n + 1, bool)
    for i in range(1, n + 1):
        pix = lab == i
        if (reachable & pix).any() or (cores & pix).any():
            keep[i] = True
    return m & keep[lab]


def point_guided(mask, pt_rc, radius_px):
    """Keep burn patches that reach the recorded point.

    A patch is kept when one of its pixels lies within POINT_ATTACH_M of the point
    and inside the search radius. The whole patch is kept, so a scar that starts
    beside the point and runs farther out is not clipped. A separate polygon farther
    out — a pond, a mine, another stand — is dropped. A one-pixel gap does not split
    a patch.
    """
    m = np.asarray(mask, dtype=bool)
    if not m.any():
        return np.zeros_like(m)
    grouped = ndi.binary_dilation(m, iterations=1)
    lab, n = ndi.label(grouped)
    if n == 0:
        return np.zeros_like(m)
    yy, xx = np.ogrid[:m.shape[0], :m.shape[1]]
    dist = np.hypot(yy - pt_rc[0], xx - pt_rc[1])
    attach_px = min(radius_px, POINT_ATTACH_M / RES)
    keep = []
    for i in range(1, n + 1):
        pix = m & (lab == i)
        if pix.any() and dist[pix].min() <= attach_px:
            keep.append(i)
    if not keep:
        return np.zeros_like(m)
    return m & np.isin(lab, keep)


def to_polygons(mask, transform, epsg, rule):
    geoms = [shape(g) for g, v in features.shapes(mask.astype("uint8"), mask=mask, transform=transform) if v == 1]
    if not geoms:
        return gpd.GeoDataFrame({"rule": []}, geometry=[], crs=epsg)
    return gpd.GeoDataFrame({"rule": [rule] * len(geoms)}, geometry=geoms, crs=epsg).dissolve("rule").reset_index()


def viirs_hits(key, f, start, end, bb_ll):
    p = ROOT / "data" / "firms" / f"{key}_viirs.csv"
    if not p.exists() or p.stat().st_size < 10:
        return pd.DataFrame()
    df = pd.read_csv(p)
    if df.empty:
        return df
    df["date"] = pd.to_datetime(df.acq_date)
    m = ((df.date >= start - pd.Timedelta(days=1)) & (df.date <= end + pd.Timedelta(days=2))
         & df.longitude.between(bb_ll[0], bb_ll[2]) & df.latitude.between(bb_ll[1], bb_ll[3]))
    return df[m]


# ----------------------------------------------------------------------------- main
def run(key):
    f = json.loads((REF / "fires.json").read_text())[key]
    out = OUT / key
    out.mkdir(parents=True, exist_ok=True)
    start, end = pd.Timestamp(f["start"]), pd.Timestamp(f["end"])
    epsg, (px, py), bb_utm, bb_ll = make_window(f)
    cat = pystac_client.Client.open(STAC, modifier=planetary_computer.sign_inplace)
    log = {"key": key, "epsg": epsg}

    # --- Sentinel-2
    s2 = load_s2(cat, f, epsg, bb_ll, start - pd.Timedelta(days=PRE_DAYS), end + pd.Timedelta(days=POST_DAYS))
    tm = pd.DatetimeIndex(s2.time.values)
    pre_mask = tm < start
    post_mask = tm > end
    pre_nbr, n_pre = edge_composite(s2.NBR, tm, pre_mask, from_end=True)
    post_nbr, n_post = edge_composite(s2.NBR, tm, post_mask)
    dnbr = (pre_nbr - post_nbr).rename("dNBR")
    log["s2_scenes_pre"], log["s2_scenes_post"] = n_pre, n_post
    log["s2_dates"] = [str(d.date()) for d in tm]
    log["first_clear_after_days"] = int((tm[post_mask][0] - end).days) if post_mask.any() else None
    log["last_clear_before_days"] = int((start - tm[pre_mask][-1]).days) if pre_mask.any() else None

    mag, lo, hi = break_dates(s2.NBR)
    s0 = start.to_datetime64().astype("datetime64[D]").astype("int64") - DATE_TOL_DAYS
    e0 = end.to_datetime64().astype("datetime64[D]").astype("int64") + DATE_TOL_DAYS
    date_ok = ((lo <= e0) & (hi >= s0)).fillna(False)
    # break date expressed as days relative to the recorded start (midpoint of bracket)
    brk_rel = ((lo + hi) / 2 - start.to_datetime64().astype("datetime64[D]").astype("int64"))

    # --- grid helpers
    transform = dnbr.rio.write_crs(epsg).rio.transform()
    inv = ~transform
    col, row = inv * (px, py)
    pt_rc = (int(row), int(col))
    radius_px = POINT_RADIUS_M / RES

    # --- Sentinel-1
    geobox = s2.odc.geobox
    try:
        s1, n1pre, n1post = load_s1(cat, epsg, bb_ll, geobox, start, end)
    except Exception as e:  # keep going; radar is supplementary
        s1, n1pre, n1post = None, 0, 0
        log["s1_error"] = str(e)
    log["s1_scenes_pre"], log["s1_scenes_post"] = n1pre, n1post

    # --- TESSERA embeddings
    year = start.year
    try:
        tz = tessera_change(bb_ll, year, dnbr.rio.write_crs(epsg))
        tz = tz.assign_coords(x=dnbr.x, y=dnbr.y)
    except Exception as e:
        tz = None
        log["tessera_error"] = str(e)

    # --- VIIRS
    vi = viirs_hits(key, f, start, end, bb_ll)
    log["viirs_hits_in_window"] = int(len(vi))
    if len(vi):
        t = Transformer.from_crs(4326, epsg, always_xy=True)
        vx, vy = t.transform(vi.longitude.values, vi.latitude.values)
        log["viirs_min_dist_to_point_m"] = float(np.min(np.hypot(vx - px, vy - py)))

    # --- evidence + rules
    z_dnbr, med, mad = robust_z(dnbr)
    log["dnbr_background_median"], log["dnbr_background_mad"] = med, mad
    d = dnbr.values
    z = z_dnbr.values
    dok = date_ok.values
    zt = robust_z(tz)[0].values if tz is not None else None

    rules = {}
    rules["A_wall_to_wall"] = clean(np.nan_to_num(d) > 0.10)
    cand_b = clean(np.nan_to_num(z) >= 2.0)
    rules["B_point_guided"] = point_guided(cand_b, pt_rc, radius_px)
    cand_c = clean((np.nan_to_num(z) >= 1.5) & dok)
    rules["C_point_date"] = point_guided(cand_c, pt_rc, radius_px)
    if zt is not None:
        cand_d = clean(((np.nan_to_num(z) >= 1.5) & dok) | ((np.nan_to_num(z) >= 0.75) & dok & (np.nan_to_num(zt) >= 1.5)))
        rules["D_point_date_embed"] = point_guided(cand_d, pt_rc, radius_px)

    polys = []
    for name, m in rules.items():
        polys.append(to_polygons(m, transform, epsg, name))
    polys = pd.concat(polys, ignore_index=True)
    polys = gpd.GeoDataFrame(polys, crs=epsg)
    polys["ha"] = polys.area / 1e4
    polys.to_crs(4326).to_file(out / "polygons.geojson", driver="GeoJSON")

    # --- confidence / QA for the main product (rule C)
    main = rules["C_point_date"]
    qa = {}
    qa["detected"] = bool(main.sum() >= MIN_PATCH_PX)
    qa["mapped_ha"] = float(main.sum() * RES * RES / 1e4)
    qa["reported_ha"] = f["reported_acres"] / 2.47105
    qa["area_ratio_mapped_to_reported"] = qa["mapped_ha"] / qa["reported_ha"]
    qa["median_dnbr_in_polygon"] = float(np.nanmedian(d[main])) if main.any() else None
    qa["viirs_confirmed"] = bool(log["viirs_hits_in_window"] > 0 and log.get("viirs_min_dist_to_point_m", 1e9) < 3000)
    if s1 is not None and main.any():
        bg = ~ndi.binary_dilation(main, iterations=10)
        qa["s1_vh_change_in_minus_out_db"] = float(np.nanmedian(s1.vh.values[main]) - np.nanmedian(s1.vh.values[bg]))
    if zt is not None and main.any():
        qa["embedding_change_z_in_polygon"] = float(np.nanmedian(zt[main]))
    flags = []
    if (log["first_clear_after_days"] or 99) > 10:
        flags.append(f"first clear Sentinel-2 look {log['first_clear_after_days']} days after burn")
    if not qa["detected"]:
        flags.append("NOT DETECTED: no date-matched burn signal near the point")
    elif qa["area_ratio_mapped_to_reported"] < 0.33:
        flags.append("mapped area < 1/3 of reported (patchy/under-canopy burn or partial detection)")
    elif qa["area_ratio_mapped_to_reported"] > 2:
        flags.append("mapped area > 2x reported (possible commission or adjacent burns)")
    if not qa["viirs_confirmed"]:
        flags.append("no VIIRS active-fire detection (common for small/cool Rx burns)")
    score = sum([qa["detected"],
                 0.33 <= qa["area_ratio_mapped_to_reported"] <= 2 if qa["detected"] else False,
                 qa["viirs_confirmed"],
                 (log["first_clear_after_days"] or 99) <= 10,
                 (qa.get("embedding_change_z_in_polygon") or 0) > 1])
    qa["confidence"] = "high" if score >= 4 else "medium" if score >= 2 else "low"
    qa["flags"] = flags
    log["qa_rule_C"] = qa

    # --- save rasters for figures/validation
    layers = xr.Dataset({"dNBR": dnbr, "z_dNBR": z_dnbr, "break_mag": mag, "break_rel_days": brk_rel,
                         "date_ok": date_ok.astype("uint8"), "pre_NBR": pre_nbr, "post_NBR": post_nbr})
    for name, m in rules.items():
        layers[f"rule_{name}"] = (("y", "x"), m.astype("uint8"))
    if s1 is not None:
        layers["s1_vh_lr"] = s1.vh
        layers["s1_vv_lr"] = s1.vv
    if tz is not None:
        layers["tessera_dist"] = tz
    # RGB composites for figures
    for tag, msk, fe in [("pre", pre_mask, True), ("post", post_mask, False)]:
        for b in ["B04", "B03", "B02", "B12", "B8A"]:
            layers[f"{tag}_{b}"] = edge_composite(s2[b], tm, msk, from_end=fe)[0]
    layers = layers.rio.write_crs(epsg)
    layers.attrs = {}
    layers.to_netcdf(out / "layers.nc")
    log["point_xy"] = [px, py]
    log["window_utm"] = list(bb_utm)
    (out / "run_log.json").write_text(json.dumps(log, indent=2, default=str))
    print(json.dumps({k: v for k, v in log.items() if k != "s2_dates"}, indent=1, default=str))


if __name__ == "__main__":
    for k in sys.argv[1:]:
        run(k)
