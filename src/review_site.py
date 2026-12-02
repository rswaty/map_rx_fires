"""Build the plain-language review page from the latest map folders.

    python src/review_site.py

A new place is another entry in PLACES, pointing at that place's review
folder (summary.csv and burns.gpkg), then run this again.
"""

import ast
import json
import math
import struct
import urllib.request
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pyproj
import xarray as xr
from PIL import Image
from shapely.geometry import mapping
from sklearn.decomposition import PCA

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "site" / "data"

# Inside the search circle, plus a little, counts as heat on this burn.
# Marks farther than NEAR_M are left off the map (a different fire).
INSIDE_PAD_M = 200
NEAR_M = 2000

PLACES = [
    {
        "id": "sierra",
        "name": "Sierra",
        "summary": ROOT / "sarah/sarah_4/review/summary.csv",
        "gpkg": ROOT / "sarah/sarah_4/review/burns.gpkg",
        "pdf_dir": "sarah/sarah_4/review",
        "list_note": "These burns are listed by date. Unit names were not in the table.",
    },
    {
        "id": "independence_lake_take_2",
        "name": "Independence Lake-take 2",
        "summary": ROOT / "sarah/sarah_5/review/summary.csv",
        "gpkg": ROOT / "sarah/sarah_5/review/burns.gpkg",
        "pdf_dir": "sarah/sarah_5/review",
        "list_note": "Same Independence Lake burns with the take-2 mapping rules (open vs forest rules, darkest-day char, roads that trim not fill, and heat marks as confirmation only).",
    },
    {
        "id": "arkansas",
        "name": "Arkansas",
        "summary": ROOT / "arkansas/ark_2/review/summary.csv",
        "gpkg": ROOT / "arkansas/ark_2/review/burns.gpkg",
        "pdf_dir": "arkansas/ark_2/review",
        "list_note": "",
    },
    {
        "id": "arkansas_take_2",
        "name": "Arkansas-take 2",
        "summary": ROOT / "arkansas/ark_3/review/summary.csv",
        "gpkg": ROOT / "arkansas/ark_3/review/burns.gpkg",
        "pdf_dir": "arkansas/ark_3/review",
        "list_note": "Same Arkansas burns with the take-2 mapping rules.",
    },
]

# Satellite classes, named the way a burn boss would say them. The numbers stay off the page.
SEVERITY = {
    0: ("Very light", "#9ecae1"),
    1: ("Light", "#ffe066"),
    2: ("Moderate", "#fd8d3c"),
    3: ("High", "#e31a1c"),
    4: ("Very high", "#67000d"),
}

BANNED = (
    "viirs", "dnbr", "sentinel", "landsat", "embedding", "firms",
    "pixel", "hectare", "confidence", "tessera", "overture",
)


def clean(value):
    if value is None or pd.isna(value):
        return None
    if isinstance(value, float) and math.isnan(value):
        return None
    return value


def about(acres):
    """Whole acres, the way the page says "about 10"."""
    return str(int(round(float(acres))))


def date_label(value):
    day = pd.Timestamp(value)
    return f"{day.day} {day.strftime('%B %Y')}"


def picture_when(dates, before):
    """The few clearest looks closest to the burn, the same ones the picture uses."""
    days = sorted(pd.Timestamp(d) for d in dates)
    chosen = days[-3:] if before else days[:3]
    if not chosen:
        return ""
    if len(chosen) == 1 or len({d.year for d in chosen}) > 1:
        return ", ".join(f"{d.day} {d.strftime('%b %Y')}" for d in chosen)
    head = [f"{d.day} {d.strftime('%b')}" for d in chosen[:-1]]
    tail = f"{chosen[-1].day} {chosen[-1].strftime('%b %Y')}"
    if len(head) == 1:
        return f"{head[0]} and {tail}"
    return f"{', '.join(head)} and {tail}"


def false_color(ds, prefix, tag):
    names = [f"{prefix}{tag}_B12", f"{prefix}{tag}_B8A", f"{prefix}{tag}_B04"]
    if not all(name in ds for name in names):
        return None
    return np.stack([ds[name].values.astype("float32") for name in names])


def stretch_limits(arrays):
    columns = [arr.reshape(3, -1) for arr in arrays]
    both = np.concatenate(columns, axis=1)
    finite = np.isfinite(both).all(0)
    if int(finite.sum()) < 10:
        return None
    lo = np.percentile(both[:, finite], 2, axis=1)
    hi = np.percentile(both[:, finite], 98, axis=1)
    return lo, hi


def rgba(arr, lo, hi):
    scale = np.where(hi > lo, hi - lo, 1.0)
    img = np.clip((np.moveaxis(arr, 0, -1) - lo) / scale, 0, 1)
    out = np.zeros(arr.shape[1:] + (4,), np.uint8)
    out[..., :3] = np.nan_to_num(img * 255, nan=0).astype(np.uint8)
    out[..., 3] = np.where(np.isfinite(arr).all(0), 255, 0)
    return out


def image_corners(ds):
    x0, dx, _, y0, _, dy = (float(v) for v in str(ds.spatial_ref.attrs["GeoTransform"]).split())
    width, height = int(ds.sizes["x"]), int(ds.sizes["y"])
    corners = [
        (x0, y0),
        (x0 + width * dx, y0),
        (x0 + width * dx, y0 + height * dy),
        (x0, y0 + height * dy),
    ]
    crs = pyproj.CRS.from_wkt(ds.spatial_ref.attrs["crs_wkt"])
    transform = pyproj.Transformer.from_crs(crs, 4326, always_xy=True)
    return [[round(lon, 6), round(lat, 6)] for lon, lat in (transform.transform(x, y) for x, y in corners)]


EMB_ROOT = "https://s3.us-west-2.amazonaws.com/us-west-2.opendata.source.coop/tessera/tessera/npy/v1"
EMB_YEARS = (2024, 2025)


def http_range(url, start, end):
    request = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end}"})
    with urllib.request.urlopen(request, timeout=180) as response:
        return response.read()


def npy_header(buf):
    if buf[:6] != b"\x93NUMPY":
        raise ValueError("not a npy file")
    if buf[6] == 1:
        hlen = struct.unpack("<H", buf[8:10])[0]
        start = 10
    else:
        hlen = struct.unpack("<I", buf[8:12])[0]
        start = 12
    meta = ast.literal_eval(buf[start:start + hlen].decode().strip())
    return meta["shape"], start + hlen


def tile_centers(lo, hi):
    """Centers of the 0.1° tiles that overlap this range. Centers sit on *.05."""
    lo, hi = min(lo, hi), max(lo, hi)
    cursor = round(math.floor((lo - 0.05) / 0.1) * 0.1 + 0.05, 2)
    values = []
    while cursor - 0.05 <= hi + 1e-8:
        if cursor + 0.05 >= lo - 1e-8:
            values.append(cursor)
        cursor = round(cursor + 0.1, 2)
    return values


def embedding_tile(year, lon_c, lat_c, bbox):
    """One yearly embedding tile, cut to the burn window. None if that tile is absent."""
    name = f"grid_{lon_c:.2f}_{lat_c:.2f}"
    base = f"{EMB_ROOT}/{year}/{name}/{name}"
    try:
        head = http_range(base + ".npy", 0, 255)
        scale_head = http_range(base + "_scales.npy", 0, 127)
    except urllib.error.HTTPError:
        return None
    (height, width, channels), data_at = npy_header(head)
    (s_height, s_width), scale_at = npy_header(scale_head)
    minx, miny, maxx, maxy = bbox
    xmin, xmax = lon_c - 0.05, lon_c + 0.05
    ymin, ymax = lat_c - 0.05, lat_c + 0.05
    col_size = 0.1 / width
    row_size = 0.1 / height
    col0 = int(np.clip(np.floor((minx - xmin) / col_size), 0, width - 1))
    col1 = int(np.clip(np.ceil((maxx - xmin) / col_size), col0 + 1, width))
    row0 = int(np.clip(np.floor((ymax - maxy) / row_size), 0, height - 1))
    row1 = int(np.clip(np.ceil((ymax - miny) / row_size), row0 + 1, height))
    row_bytes = width * channels
    raw = http_range(base + ".npy", data_at + row0 * row_bytes, data_at + row1 * row_bytes - 1)
    values = np.frombuffer(raw, dtype=np.int8).reshape((row1 - row0, width, channels))[:, col0:col1]
    scale_bytes = s_width * 4
    raw_scales = http_range(base + "_scales.npy", scale_at + row0 * scale_bytes, scale_at + row1 * scale_bytes - 1)
    scales = np.frombuffer(raw_scales, dtype="<f4").reshape((row1 - row0, s_width))[:, col0:col1]
    cube = values.astype("float32") * scales[..., None]
    cube[scales <= 0] = np.nan
    lons = xmin + (np.arange(col0, col1) + 0.5) * col_size
    lats = ymax - (np.arange(row0, row1) + 0.5) * row_size
    return cube, lons, lats


def fill_gaps(canvas):
    """Copy a neighbor into single empty columns left by the grid step."""
    for _ in range(2):
        good = np.isfinite(canvas[..., 0])
        if good.all():
            break
        for axis, shift in ((1, 1), (1, -1), (0, 1), (0, -1)):
            src = np.roll(canvas, shift, axis=axis)
            src_good = np.roll(good, shift, axis=axis)
            if axis == 1 and shift == 1:
                src_good[:, :1] = False
            elif axis == 1 and shift == -1:
                src_good[:, -1:] = False
            elif axis == 0 and shift == 1:
                src_good[:1, :] = False
            else:
                src_good[-1:, :] = False
            take = ~good & src_good
            canvas[take] = src[take]
            good |= take
    return canvas


def embedding_year(year, bbox):
    """Mosaic the yearly embedding onto one north-up grid for this window."""
    minx, miny, maxx, maxy = bbox
    pieces = []
    for lat_c in tile_centers(miny, maxy):
        for lon_c in tile_centers(minx, maxx):
            piece = embedding_tile(year, lon_c, lat_c, bbox)
            if piece is not None:
                pieces.append(piece)
    if not pieces:
        return None
    res_x = max(float(np.median(np.diff(lons))) for _, lons, _ in pieces if len(lons) > 1)
    res_y = max(float(np.median(np.abs(np.diff(lats)))) for _, _, lats in pieces if len(lats) > 1)
    xs = np.arange(minx + res_x / 2, maxx, res_x)
    ys = np.arange(maxy - res_y / 2, miny, -res_y)
    if len(xs) < 2 or len(ys) < 2:
        return None
    canvas = np.full((len(ys), len(xs), 128), np.nan, np.float32)
    for cube, lons, lats in pieces:
        cols = np.clip(np.rint((lons - xs[0]) / res_x).astype(int), 0, len(xs) - 1)
        rows = np.clip(np.rint((ys[0] - lats) / res_y).astype(int), 0, len(ys) - 1)
        canvas[rows[:, None], cols[None, :]] = cube
    if not np.isfinite(canvas).any():
        return None
    return fill_gaps(canvas)


def embedding_when(year, burn_date):
    burn_year = pd.Timestamp(burn_date).year
    if year < burn_year:
        return f"{year}, before this burn"
    if year == burn_year:
        return f"{year}, the year of this burn"
    return f"{year}, after this burn"


def embedding_pictures(bbox, burn_date, place_id, key, corners):
    """Color the yearly embeddings so the same ground keeps the same colors across years."""
    cubes = {}
    for year in EMB_YEARS:
        print(f"    embedding {year}", flush=True)
        cube = embedding_year(year, bbox)
        if cube is not None:
            cubes[year] = cube
    if not cubes:
        return []
    rng = np.random.default_rng(0)
    samples = []
    for cube in cubes.values():
        flat = cube.reshape(-1, 128)
        ok = np.flatnonzero(np.isfinite(flat).all(1))
        if len(ok) == 0:
            continue
        samples.append(flat[rng.choice(ok, size=min(4000, len(ok)), replace=False)])
    if not samples:
        return []
    model = PCA(3, random_state=0).fit(np.concatenate(samples))
    colors = {}
    for year, cube in cubes.items():
        flat = cube.reshape(-1, 128)
        good = np.isfinite(flat).all(1)
        painted = np.zeros((flat.shape[0], 3), np.float32)
        if good.any():
            painted[good] = model.transform(flat[good])
        rgb = np.moveaxis(painted.reshape(cube.shape[0], cube.shape[1], 3), -1, 0)
        rgb[:, ~good.reshape(cube.shape[:2])] = np.nan
        colors[year] = rgb
    limits = stretch_limits(list(colors.values()))
    if limits is None:
        return []
    out_dir = OUT / "pictures" / place_id / key
    out_dir.mkdir(parents=True, exist_ok=True)
    pictures = []
    for year, rgb in colors.items():
        pic_id = f"embedding-{year}"
        Image.fromarray(rgba(rgb, *limits)).save(out_dir / f"{pic_id}.png")
        pictures.append({
            "id": pic_id,
            "label": f"Embedding {year}",
            "when": embedding_when(year, burn_date),
            "src": f"data/pictures/{place_id}/{key}/{pic_id}.png",
            "coordinates": corners,
        })
    return pictures


def write_pictures(place_id, key, burns_dir, burn_date):
    """Before and after false-color pictures, draped on the map for one burn."""
    folder = Path(burns_dir) / key
    layers_path, methods_path = folder / "layers.nc", folder / "methods.nc"
    if not layers_path.exists() or not methods_path.exists():
        return []
    layers, methods = xr.open_dataset(layers_path), xr.open_dataset(methods_path)
    info = json.loads(methods.attrs.get("info", "{}"))
    pairs = [
        ("landsat-before", "Landsat before", methods, "ls_", "pre", info.get("landsat_dates_before", []), True),
        ("landsat-after", "Landsat after", methods, "ls_", "post", info.get("landsat_dates_after", []), False),
        ("sentinel-before", "Sentinel before", layers, "", "pre", info.get("s2_dates_before", []), True),
        ("sentinel-after", "Sentinel after", layers, "", "post", info.get("s2_dates_after", []), False),
    ]
    by_sensor = {}
    for item in pairs:
        arr = false_color(item[2], item[3], item[4])
        if arr is not None and np.isfinite(arr).any():
            by_sensor.setdefault(item[3], []).append((item, arr))
    pictures = []
    corners = image_corners(layers)
    out_dir = OUT / "pictures" / place_id / key
    for group in by_sensor.values():
        limits = stretch_limits([arr for _, arr in group])
        if limits is None:
            continue
        for (pic_id, label, _, _, _, dates, before), arr in group:
            out_dir.mkdir(parents=True, exist_ok=True)
            Image.fromarray(rgba(arr, *limits)).save(out_dir / f"{pic_id}.png")
            pictures.append({
                "id": pic_id,
                "label": label,
                "when": picture_when(dates, before),
                "src": f"data/pictures/{place_id}/{key}/{pic_id}.png",
                "coordinates": corners,
            })
    lons = [point[0] for point in corners]
    lats = [point[1] for point in corners]
    bbox = (min(lons), min(lats), max(lons), max(lats))
    pictures.extend(embedding_pictures(bbox, burn_date, place_id, key, corners))
    order = ["landsat-before", "landsat-after", "sentinel-before", "sentinel-after", "embedding-2024", "embedding-2025"]
    pictures.sort(key=lambda item: order.index(item["id"]) if item["id"] in order else 99)
    return pictures


def title_of(row):
    area = str(clean(row.get("managed_area")) or "").strip()
    unit = str(clean(row.get("burn_unit")) or "").strip()
    key = str(row["key"])
    if not area or area == key or area.startswith("burn_"):
        return None
    return f"{area}, {unit}" if unit else area


def meters(lat1, lon1, lat2, lon2):
    radius = 6371000.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dphi = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dphi / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * radius * math.asin(min(1.0, math.sqrt(a)))


def search_circle(lon, lat, radius_m):
    coords = []
    for i in range(73):
        ang = 2 * math.pi * i / 72
        dlat = (radius_m * math.cos(ang)) / 111320.0
        dlon = (radius_m * math.sin(ang)) / (111320.0 * math.cos(math.radians(lat)))
        coords.append([round(lon + dlon, 6), round(lat + dlat, 6)])
    return {"type": "Polygon", "coordinates": [coords]}


def circle_bounds(lon, lat, radius_m):
    lat_r = radius_m / 111320.0
    lon_r = radius_m / (111320.0 * math.cos(math.radians(lat)))
    return [round(lon - lon_r, 6), round(lat - lat_r, 6), round(lon + lon_r, 6), round(lat + lat_r, 6)]


def as_geom(geom):
    if geom is None or geom.is_empty:
        return None
    if not geom.is_valid:
        geom = geom.buffer(0)
    geom = geom.simplify(0.00004, preserve_topology=True)
    if geom.is_empty:
        return None
    return mapping(geom)


def feature(geom, **props):
    if isinstance(geom, dict):
        geometry = geom
    else:
        geometry = as_geom(geom)
    if not geometry:
        return None
    return {"type": "Feature", "properties": props, "geometry": geometry}


def read_layer(path, layer):
    try:
        frame = gpd.read_file(path, layer=layer)
    except Exception:
        return gpd.GeoDataFrame()
    if len(frame):
        frame = frame.to_crs(4326)
    return frame


def rows_for(frame, key):
    if frame is None or not len(frame) or "key" not in frame.columns:
        return frame.iloc[0:0] if frame is not None else gpd.GeoDataFrame()
    return frame[frame["key"].astype(str) == str(key)]


def status_of(reported, mapped, heat_in, detected):
    if not detected:
        return "hard", "Hard to see"
    ratio = mapped / reported if reported else 1
    if heat_in and ratio < 0.5:
        return "heat", "Fire confirmed, little change in the trees"
    if ratio > 1.35:
        return "larger", "Larger than reported"
    if ratio >= 0.70:
        return "close", "Close to the acres you reported"
    return "smaller", "Smaller than reported"


def story_of(reported, mapped, when, gap, heat_in, heat_near, recent, tcc, detected):
    lines = [f"You reported about {about(reported)} acres on {when}."]
    if not detected:
        lines.append("The map does not show a clear area where the trees changed.")
    else:
        lines.append(f"The map shows about {about(mapped)} acres where the trees changed.")
    if gap is None:
        lines.append("No clear picture came in the weeks after the burn.")
    else:
        gap = int(gap)
        word = "day" if gap == 1 else "days"
        lines.append(f"A clear picture came {gap} {word} later.")
    if heat_in:
        lines.append(
            "Heat was seen inside the area we searched while it was burning, "
            "so fire was on the ground even where the trees did not change."
        )
    elif heat_near and detected and reported and mapped < 0.5 * reported:
        lines.append(
            "Heat was seen near this burn, outside the circle we searched. "
            "Those marks confirm heat nearby. They are not the edge of the burn."
        )
    if recent:
        lines.append("This burn is still recent. Pictures over the next few weeks can still change the line.")
    ratio = (mapped or 0) / reported if reported else 1
    if detected and ratio > 1.35:
        lines.append("The outline is bigger than the acres you reported. The edges are worth a close look.")
    elif detected and ratio < 0.70 and not heat_in:
        if tcc is not None and tcc >= 55:
            lines.append(
                "The tree cover here is thick. Under trees, this map often shows "
                "only the part that changed the canopy."
            )
        else:
            lines.append("Under trees, this map often shows only the part that changed the canopy.")
    lines.append("This is a satellite estimate. It has not been checked on the ground.")
    return " ".join(lines)


def severity_summary(rows):
    """Acres in each severity class, light to very high, skipping empty classes."""
    if rows is None or not len(rows) or "cls" not in rows.columns:
        return []
    totals = {}
    for _, row in rows.iterrows():
        level = int(row.cls)
        totals[level] = totals.get(level, 0.0) + float(row.acres or 0)
    out = []
    for level in sorted(totals):
        acres = totals[level]
        if acres < 0.5:
            continue
        label, color = SEVERITY.get(level, ("Moderate", "#fd8d3c"))
        out.append({"level": level, "label": label, "acres": about(acres), "color": color})
    return out


def heat_for(points, key, lat, lon, radius_m):
    rows = rows_for(points, key)
    kept = []
    heat_in = heat_near = 0
    if not len(rows):
        return kept, heat_in, heat_near
    for _, row in rows.iterrows():
        plat = clean(row.get("latitude"))
        plon = clean(row.get("longitude"))
        if plat is None or plon is None:
            plat, plon = row.geometry.y, row.geometry.x
        dist = meters(lat, lon, float(plat), float(plon))
        if dist > NEAR_M:
            continue
        inside = dist <= radius_m + INSIDE_PAD_M
        heat_in += int(inside)
        heat_near += int(not inside)
        kept.append(feature(row.geometry, key=str(key), inside=int(inside)))
    return [item for item in kept if item], heat_in, heat_near


def build_place(spec):
    summary = pd.read_csv(spec["summary"])
    gpkg = spec["gpkg"]
    layers = {
        "burn": read_layer(gpkg, "best_effort"),
        "snapped": read_layer(gpkg, "best_effort_snapped"),
        "heat": read_layer(gpkg, "viirs_detections"),
        "severity": read_layer(gpkg, "best_effort_severity"),
    }
    heat_available = len(layers["heat"]) > 0
    burns = []
    collected = {name: [] for name in ("burn", "snapped", "heat", "search", "points", "severity")}

    for _, row in summary.sort_values(["burn_date", "key"]).iterrows():
        key = str(row["key"])
        lat, lon = float(row["lat"]), float(row["lon"])
        reported = float(row["reported_acres"])
        mapped = clean(row.get("ac_best_effort"))
        mapped = float(mapped) if mapped is not None else 0.0
        detected = mapped >= 0.5
        radius = clean(row.get("search_radius_m"))
        radius = float(radius) if radius is not None else 1000.0
        gap = clean(row.get("first_clear_image_days_after"))
        tcc = clean(row.get("mean_tcc_pct"))
        tcc = float(tcc) if tcc is not None else None
        flags = clean(row.get("best_effort_flags")) or ""
        recent = "days old" in str(flags)
        when = date_label(row["burn_date"])
        named = title_of(row)
        heat_feats, heat_in, heat_near = heat_for(layers["heat"], key, lat, lon, radius)
        kind, label = status_of(reported, mapped, heat_in, detected)
        text = story_of(reported, mapped, when, gap, heat_in, heat_near, recent, tcc, detected)
        for banned in BANNED:
            if banned in text.lower() or banned in label.lower():
                raise SystemExit(f"{key} uses technical wording: {banned}")
        burn_type = str(clean(row.get("burn_type")) or "").strip()
        burns.append({
            "key": key,
            "title": named or when,
            "date": str(row["burn_date"])[:10],
            "date_label": when,
            "show_date": bool(named),
            "burn_type": burn_type,
            "reported_label": about(reported),
            "mapped_label": about(mapped) if detected else "",
            "status": label,
            "status_id": kind,
            "story": text,
            "pdf": f"../{spec['pdf_dir']}/{key}.pdf",
            "bounds": circle_bounds(lon, lat, radius),
            "heat_in": heat_in,
            "heat_near": heat_near,
            "severity": severity_summary(rows_for(layers["severity"], key)),
            "pictures": write_pictures(spec["id"], key, spec["summary"].parent.parent, row["burn_date"]),
        })
        for item in rows_for(layers["burn"], key).geometry:
            feat = feature(item, key=key)
            if feat:
                collected["burn"].append(feat)
        for item in rows_for(layers["snapped"], key).geometry:
            feat = feature(item, key=key)
            if feat:
                collected["snapped"].append(feat)
        collected["heat"].extend(heat_feats)
        for _, item in rows_for(layers["severity"], key).iterrows():
            level = int(item.cls) if clean(item.get("cls")) is not None else 1
            sev_label, color = SEVERITY.get(level, ("Moderate", "#fd8d3c"))
            feat = feature(item.geometry, key=key, level=level, label=sev_label, color=color)
            if feat:
                collected["severity"].append(feat)
        collected["search"].append(feature(search_circle(lon, lat, radius), key=key))
        collected["points"].append({
            "type": "Feature",
            "properties": {"key": key, "title": named or when},
            "geometry": {"type": "Point", "coordinates": [round(lon, 6), round(lat, 6)]},
        })
        print(f"  {spec['name']:10} {key:36} {label}")

    def collection(name):
        return {"type": "FeatureCollection", "features": collected[name]}

    return {
        "id": spec["id"],
        "name": spec["name"],
        "list_note": spec["list_note"],
        "heat": heat_available,
        "summary_pdf": f"../{spec['pdf_dir']}/summary.pdf",
        "burns": burns,
        "layers": {name: collection(name) for name in collected},
    }


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    index = []
    for spec in PLACES:
        print(spec["name"])
        place = build_place(spec)
        (OUT / f"{spec['id']}.json").write_text(json.dumps(place))
        index.append({
            "id": spec["id"],
            "name": spec["name"],
            "file": f"data/{spec['id']}.json",
            "summary_pdf": f"../{spec['pdf_dir']}/summary.pdf",
        })
    (OUT / "places.json").write_text(json.dumps(index, indent=2))
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
