#!/usr/bin/env python3
# Copyright (c) 2026, Joe Ross
# SPDX-License-Identifier: BSD-3-Clause
"""Rank earthquakes by modeled ShakeMap MMI at a chosen location.

The USGS FDSN event catalog (https://earthquake.usgs.gov/fdsnws/event/1/)
reports each event's *maximum* MMI anywhere, not the intensity at a particular
place.  This program therefore:

1. queries the catalog for earthquakes above a chosen magnitude (default 5.5)
   near a point,
2. reads each event's preferred ShakeMap MMI grid (modern CoverageJSON,
   falling back to legacy grid.xml), and
3. samples (bilinear interpolation) the MMI at the requested coordinates.

Results are ranked by local MMI, not by magnitude.  MMI values are modeled
ShakeMap values.

"""

from __future__ import annotations

import argparse
import bisect
import csv
import hashlib
import io
import json
import math
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from pathlib import Path

EVENT_QUERY = "https://earthquake.usgs.gov/fdsnws/event/1/query"
EVENT_COUNT = "https://earthquake.usgs.gov/fdsnws/event/1/count"
USER_AGENT = "usgs-local-mmi/1.0 (Python standard library)"
DEFAULT_MIN_MAGNITUDE = 5.5
PAGE_SIZE = 1000
CHUNK_DAYS = 1825  # five years; keeps each catalog query well inside USGS limits

COVJSON_KEYS = (
    "download/coverage_mmi_low_res.covjson",
    "coverage_mmi_low_res.covjson",
    "download/coverage_mmi_medium_res.covjson",
    "coverage_mmi_medium_res.covjson",
    "download/coverage_mmi_high_res.covjson",
    "coverage_mmi_high_res.covjson",
)


class Client:
    """Small cached HTTP JSON client with retries."""

    def __init__(self, cache_dir: Path, use_cache: bool = True,
                 cache_days: float = 7.0, timeout: float = 30.0,
                 retries: int = 3):
        self.cache_dir = cache_dir
        self.use_cache = use_cache
        self.cache_seconds = cache_days * 86400
        self.timeout = timeout
        self.retries = retries

    def bytes(self, url: str) -> bytes:
        cache_file = None
        if self.use_cache:
            digest = hashlib.sha256(url.encode("utf-8")).hexdigest()
            cache_file = self.cache_dir / f"{digest}.json"
            if cache_file.is_file():
                age = time.time() - cache_file.stat().st_mtime
                if age <= self.cache_seconds:
                    return cache_file.read_bytes()

        last_error = None
        for attempt in range(self.retries + 1):
            try:
                request = urllib.request.Request(
                    url,
                    headers={"User-Agent": USER_AGENT, "Accept": "application/json"},
                )
                with urllib.request.urlopen(request, timeout=self.timeout) as response:
                    data = response.read()
                if cache_file is not None:
                    cache_file.parent.mkdir(parents=True, exist_ok=True)
                    cache_file.write_bytes(data)
                return data
            except urllib.error.HTTPError as exc:
                last_error = exc
                retryable = exc.code in (429, 500, 502, 503, 504)
                if not retryable or attempt == self.retries:
                    raise
            except (urllib.error.URLError, TimeoutError, OSError) as exc:
                last_error = exc
                if attempt == self.retries:
                    raise
            time.sleep(min(2 ** attempt, 8))
        raise last_error  # pragma: no cover - defensive

    def json(self, url: str):
        raw = self.bytes(url)
        if not raw.strip():
            return None  # USGS returns 204/no content when nothing matches
        return json.loads(raw)


@dataclass
class Result:
    mmi: float
    magnitude: float
    distance_km: float
    time_utc: str
    place: str
    event_id: str
    event_url: str
    mmi_url: str
    rank: int = 0


def parse_time(value: str) -> datetime:
    text = value.strip()
    if text.endswith(("Z", "z")):
        text = text[:-1] + "+00:00"
    parsed = datetime.fromisoformat(text)
    if parsed.tzinfo is None:
        parsed = parsed.replace(tzinfo=timezone.utc)
    return parsed.astimezone(timezone.utc)


def iso_time(value: datetime) -> str:
    return value.strftime("%Y-%m-%dT%H:%M:%S")


def catalog_params(args: argparse.Namespace, start: datetime, end: datetime) -> dict:
    params = {
        "format": "geojson",
        "starttime": iso_time(start),
        "endtime": iso_time(end),
        "minmagnitude": f"{args.min_magnitude:g}",
        "eventtype": "earthquake",
        "producttype": "shakemap",  # events without a ShakeMap cannot be ranked
        "orderby": "time",
    }
    params["latitude"] = f"{args.lat:g}"
    params["longitude"] = f"{args.lon:g}"
    params["maxradiuskm"] = f"{args.radius_km:g}"
    return params


def query_window(client: Client, params: dict, start: datetime, end: datetime) -> list:
    window = dict(params)
    window["starttime"] = iso_time(start)
    window["endtime"] = iso_time(end)
    events = []
    offset = 1
    while True:
        page_params = dict(window, limit=PAGE_SIZE, offset=offset)
        data = client.json(EVENT_QUERY + "?" + urllib.parse.urlencode(page_params))
        page = data.get("features", []) if data else []
        events.extend(page)
        if len(page) < PAGE_SIZE:
            break
        offset += PAGE_SIZE
        if offset > 40000:  # defensive cap; USGS rejects larger offsets
            print("warning: reached catalog offset cap; results may be incomplete",
                  file=sys.stderr)
            break
    return events


def query_events(client: Client, args: argparse.Namespace,
                 start: datetime, end: datetime) -> list:
    params = catalog_params(args, start, end)
    count_params = dict(params)
    count_params.pop("orderby", None)
    count_data = client.json(EVENT_COUNT + "?" + urllib.parse.urlencode(count_params))
    total = int(count_data.get("count", 0)) if count_data else 0
    if total == 0:
        return []

    if total <= 20000:
        events = query_window(client, params, start, end)
    else:
        # Split very large searches so no single catalog request gets unwieldy.
        events = []
        chunk_start = start
        while chunk_start < end:
            chunk_end = min(chunk_start + timedelta(days=CHUNK_DAYS), end)
            events.extend(query_window(client, params, chunk_start, chunk_end))
            chunk_start = chunk_end
            if len(events) >= total:
                break

    unique = {}
    for event in events:
        if event.get("id"):
            unique[event["id"]] = event
    return list(unique.values())


def pick_mmi_coverage(detail: dict):
    """Return (kind, url) for the preferred ShakeMap MMI grid, or (None, None).

    "covjson" is the modern coverage format; "grid" is the legacy grid.xml
    format used by older ShakeMap products.
    """
    products = (detail.get("properties", {}).get("products", {}) or {}).get("shakemap", [])
    products = [p for p in products if str(p.get("status", "")).lower() != "deleted"] or products
    if not products:
        return None, None
    product = max(
        products,
        key=lambda p: (int(p.get("preferredWeight") or 0), int(p.get("updateTime") or 0)),
    )
    contents = product.get("contents", {}) or {}
    for key in COVJSON_KEYS:
        item = contents.get(key)
        if item and item.get("url"):
            return "covjson", item["url"]
    for key in ("download/grid.xml", "grid.xml"):
        item = contents.get(key)
        if item and item.get("url"):
            return "grid", item["url"]
    return None, None


def axis_values(axis: dict) -> list:
    if "values" in axis:
        return [float(value) for value in axis["values"]]
    start = float(axis["start"])
    stop = float(axis["stop"])
    num = int(axis["num"])
    if num <= 1:
        return [start]
    step = (stop - start) / (num - 1)
    return [start + index * step for index in range(num)]


def flatten_values(values) -> list:
    flat = []
    stack = [values]
    while stack:
        item = stack.pop()
        if isinstance(item, list):
            stack.extend(reversed(item))
        else:
            flat.append(None if item is None else float(item))
    return flat


def interp_index(axis: list, value: float):
    """Return (low index, fraction, reversed flag) or None if out of bounds."""
    if len(axis) < 2:
        return None
    reversed_axis = axis[0] > axis[-1]
    ascending = axis[::-1] if reversed_axis else axis
    if value < ascending[0] or value > ascending[-1]:
        return None
    low = min(bisect.bisect_right(ascending, value) - 1, len(ascending) - 2)
    span = ascending[low + 1] - ascending[low]
    fraction = (value - ascending[low]) / span if span else 0.0
    return low, fraction, reversed_axis


def sample_mmi(coverage: dict, lat: float, lon: float):
    """Bilinearly sample ShakeMap MMI at (lat, lon); None if outside the grid."""
    try:
        ranges = coverage["ranges"]["MMI"]
        axes = coverage["domain"]["axes"]
        names = list(ranges.get("axisNames", ["y", "x"]))
        if len(names) != 2 or set(names) != {"x", "y"}:
            return None
        shape = list(ranges.get("shape", [len(axes[name]) for name in names]))
        values = flatten_values(ranges["values"])
        if len(values) < math.prod(shape):
            return None
        strides = [1] * len(shape)
        for index in range(len(shape) - 2, -1, -1):
            strides[index] = strides[index + 1] * shape[index + 1]

        def value_at(ix: int, iy: int):
            indices = (iy, ix) if names == ["y", "x"] else (ix, iy)
            offset = sum(i * stride for i, stride in zip(indices, strides))
            return values[offset]

        x_axis = axis_values(axes["x"])
        y_axis = axis_values(axes["y"])
        x_info = interp_index(x_axis, lon)
        y_info = interp_index(y_axis, lat)
        if x_info is None or y_info is None:
            return None

        ix, fx, x_reversed = x_info
        iy, fy, y_reversed = y_info
        real_ix = (len(x_axis) - 1 - ix) if x_reversed else ix
        real_iy = (len(y_axis) - 1 - iy) if y_reversed else iy
        next_x = real_ix - 1 if x_reversed else real_ix + 1
        next_y = real_iy - 1 if y_reversed else real_iy + 1

        v00 = value_at(real_ix, real_iy)
        v10 = value_at(next_x, real_iy)
        v01 = value_at(real_ix, next_y)
        v11 = value_at(next_x, next_y)
        corners = (v00, v10, v01, v11)
        if any(value is None or math.isnan(value) for value in corners):
            return None
        low_mmi = v00 * (1 - fx) + v10 * fx
        high_mmi = v01 * (1 - fx) + v11 * fx
        return low_mmi * (1 - fy) + high_mmi * fy
    except (KeyError, TypeError, ValueError, IndexError):
        return None


def xml_attributes(fragment: str) -> dict:
    return dict(re.findall(r'([\w:-]+)="([^"]*)"', fragment))


def sample_legacy_mmi(xml_data: bytes, lat: float, lon: float):
    """Bilinearly sample MMI from a legacy ShakeMap grid.xml document."""
    try:
        text = io.TextIOWrapper(io.BytesIO(xml_data), encoding="utf-8", errors="replace")
        header = []
        found_data = False
        for line in text:
            if "<grid_data" in line:
                found_data = True
                break
            header.append(line)
        if not found_data:
            return None

        spec_match = re.search(r"<grid_specification\b([^>]*)/?>", "".join(header))
        if not spec_match:
            return None
        spec = xml_attributes(spec_match.group(1))
        columns = {}
        for field_match in re.finditer(r"<grid_field\b([^>]*)/?>", "".join(header)):
            attrs = xml_attributes(field_match.group(1))
            index = attrs.get("index", "")
            name = attrs.get("name", "").upper()
            if index.isdigit() and name:
                columns[name] = int(index) - 1
        if "MMI" not in columns:
            return None

        lon_col = columns.get("LON", 0)
        lat_col = columns.get("LAT", 1)
        mmi_col = columns["MMI"]
        nlon, nlat = int(spec["nlon"]), int(spec["nlat"])
        if nlon < 2 or nlat < 2:
            return None

        lon_min, lon_max = float(spec["lon_min"]), float(spec["lon_max"])
        lat_min, lat_max = float(spec["lat_min"]), float(spec["lat_max"])
        step_lon = (lon_max - lon_min) / (nlon - 1)
        step_lat = (lat_max - lat_min) / (nlat - 1)
        fx = (lon - lon_min) / step_lon
        fy = (lat - lat_min) / step_lat
        slack_x = min(abs(step_lon) * 0.25, 0.001)
        slack_y = min(abs(step_lat) * 0.25, 0.001)
        if fx < -slack_x or fx > nlon - 1 + slack_x:
            return None
        if fy < -slack_y or fy > nlat - 1 + slack_y:
            return None
        ix = max(0, min(nlon - 2, math.floor(fx)))
        iy = max(0, min(nlat - 2, math.floor(fy)))
        tx = min(1.0, max(0.0, fx - ix))
        ty = min(1.0, max(0.0, fy - iy))
        target_x = (lon_min + ix * step_lon, lon_min + (ix + 1) * step_lon)
        target_y = (lat_min + iy * step_lat, lat_min + (iy + 1) * step_lat)

        corners = {}
        max_column = max(lon_col, lat_col, mmi_col)
        for line in text:
            if "</grid_data>" in line:
                break
            parts = line.split()
            if len(parts) <= max_column:
                continue
            try:
                grid_lon = float(parts[lon_col])
                grid_lat = float(parts[lat_col])
            except ValueError:
                continue
            col = next((i for i, value in enumerate(target_x)
                        if abs(grid_lon - value) <= slack_x), None)
            row = next((i for i, value in enumerate(target_y)
                        if abs(grid_lat - value) <= slack_y), None)
            if col is None or row is None:
                continue
            try:
                corners[(col, row)] = float(parts[mmi_col])
            except ValueError:
                continue
            if len(corners) == 4:
                break
        if len(corners) < 4:
            return None

        low_mmi = corners[(0, 0)] * (1 - tx) + corners[(1, 0)] * tx
        high_mmi = corners[(0, 1)] * (1 - tx) + corners[(1, 1)] * tx
        return low_mmi * (1 - ty) + high_mmi * ty
    except (KeyError, TypeError, ValueError, IndexError, OSError):
        return None


def distance_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    radius = 6371.0088
    phi1, phi2 = math.radians(lat1), math.radians(lat2)
    d_phi = phi2 - phi1
    d_lambda = math.radians(lon2 - lon1)
    h = (math.sin(d_phi / 2) ** 2
         + math.cos(phi1) * math.cos(phi2) * math.sin(d_lambda / 2) ** 2)
    return 2 * radius * math.asin(min(1.0, math.sqrt(h)))


def process_event(feature: dict, lat: float, lon: float, client: Client):
    event_id = feature.get("id", "")
    properties = feature.get("properties", {}) or {}
    coordinates = (feature.get("geometry", {}) or {}).get("coordinates", [None, None])
    event_lon, event_lat = coordinates[0], coordinates[1]

    detail_url = EVENT_QUERY + "?" + urllib.parse.urlencode(
        {"format": "geojson", "eventid": event_id}
    )
    detail = client.json(detail_url)
    if not detail:
        return None, "no event detail"
    coverage_kind, mmi_url = pick_mmi_coverage(detail)
    if not mmi_url:
        return None, "no ShakeMap MMI grid"
    if coverage_kind == "covjson":
        coverage = client.json(mmi_url)
        if not coverage:
            return None, "empty MMI coverage"
        mmi = sample_mmi(coverage, lat, lon)
    else:
        grid_xml = client.bytes(mmi_url)
        if not grid_xml:
            return None, "empty legacy grid"
        mmi = sample_legacy_mmi(grid_xml, lat, lon)
    if mmi is None:
        return None, "location outside ShakeMap grid"

    timestamp = properties.get("time")
    time_utc = (
        (datetime(1970, 1, 1, tzinfo=timezone.utc) + timedelta(milliseconds=timestamp))
        .strftime("%Y-%m-%d %H:%M UTC")
        if timestamp is not None else "unknown"
    )
    result = Result(
        mmi=mmi,
        magnitude=float(properties.get("mag") or 0.0),
        distance_km=distance_km(lat, lon, float(event_lat), float(event_lon)),
        time_utc=time_utc,
        place=properties.get("place") or "(unknown location)",
        event_id=event_id,
        event_url=properties.get("url") or f"https://earthquake.usgs.gov/earthquakes/eventpage/{event_id}",
        mmi_url=mmi_url,
    )
    return result, None


def print_table(results: list):
    def shorten(text: str, width: int = 48) -> str:
        return text if len(text) <= width else text[:width - 3] + "..."

    header = f"{'Rank':>4}  {'MMI':>4}  {'Mag':>4}  {'km':>7}  {'Origin time (UTC)':<16}  Place"
    print(header)
    print("-" * len(header))
    for result in results:
        print(
            f"{result.rank:>4}  {result.mmi:>4.1f}  {result.magnitude:>4.1f}  "
            f"{result.distance_km:>7.0f}  {result.time_utc:<16}  {shorten(result.place)}"
        )


def write_csv(path: Path, results: list):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "rank", "local_mmi", "magnitude", "distance_km", "origin_time_utc",
            "place", "event_id", "usgs_url", "shakemap_mmi_url",
        ])
        for result in results:
            writer.writerow([
                result.rank, f"{result.mmi:.2f}", result.magnitude,
                f"{result.distance_km:.1f}", result.time_utc, result.place,
                result.event_id, result.event_url, result.mmi_url,
            ])


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Find earthquakes at or above a minimum magnitude (default 5.5) "
            "and rank them by modeled ShakeMap MMI at a chosen latitude/longitude."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        epilog=(
            "Example:\n"
            "  python usgs_local_mmi.py --lat 34.05 --lon -118.25 --radius-km 300 \\\n"
            "      --start 2019-01-01 --end 2020-01-01 --top 10 --csv results.csv"
        ),
    )
    parser.add_argument("--lat", type=float, required=True, help="target latitude (-90 to 90)")
    parser.add_argument("--lon", type=float, required=True, help="target longitude (-180 to 180)")
    parser.add_argument("--radius-km", type=float, default=500.0,
                        help="search radius around the target point")
    parser.add_argument("--start", default="1900-01-01",
                        help="start time (ISO 8601, UTC assumed if no timezone)")
    parser.add_argument("--end", default=None,
                        help="end time (default: now)")
    parser.add_argument("--min-magnitude", type=float, default=DEFAULT_MIN_MAGNITUDE,
                        help="minimum magnitude (values below 5.5 are allowed)")
    parser.add_argument("--top", type=int, default=20, help="number of results to display")
    parser.add_argument("--all", action="store_true", help="show every result instead of --top")
    parser.add_argument("--csv", type=Path, default=None, help="write ranked results to this CSV file")
    parser.add_argument("--timeout", type=float, default=30.0, help="HTTP timeout in seconds")
    parser.add_argument("--retries", type=int, default=3, help="HTTP retries per request")
    parser.add_argument("--cache-dir", type=Path,
                        default=Path.home() / ".cache" / "usgs-local-mmi",
                        help="directory for cached API responses")
    parser.add_argument("--no-cache", action="store_true", help="ignore and skip the response cache")
    parser.add_argument("--cache-days", type=float, default=7.0,
                        help="maximum age of cached responses")
    return parser


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    if not -90 <= args.lat <= 90 or not -180 <= args.lon <= 180:
        print("error: --lat must be in [-90, 90] and --lon in [-180, 180]", file=sys.stderr)
        return 2
    if not 0 < args.radius_km <= 20001.6:
        print("error: --radius-km must be in (0, 20001.6]", file=sys.stderr)
        return 2
    if args.top < 1:
        print("error: --top must be at least 1", file=sys.stderr)
        return 2
    try:
        start = parse_time(args.start)
        end = parse_time(args.end) if args.end else datetime.now(timezone.utc)
    except ValueError as exc:
        print(f"error: invalid date: {exc}", file=sys.stderr)
        return 2
    if start >= end:
        print("error: --start must be earlier than --end", file=sys.stderr)
        return 2

    client = Client(
        cache_dir=args.cache_dir,
        use_cache=not args.no_cache,
        cache_days=args.cache_days,
        timeout=args.timeout,
        retries=args.retries,
    )
    try:
        events = query_events(client, args, start, end)
    except (urllib.error.URLError, urllib.error.HTTPError, OSError, ValueError) as exc:
        print(f"error: catalog query failed: {exc}", file=sys.stderr)
        return 1

    area = f"within {args.radius_km:g} km"
    print(
        f"Searching {area} of ({args.lat:g}, {args.lon:g}) from "
        f"{iso_time(start)} to {iso_time(end)} for M>={args.min_magnitude:g}...",
        file=sys.stderr,
    )
    print(f"Candidate earthquakes with ShakeMaps: {len(events)}", file=sys.stderr)

    results = []
    skipped = {}
    for completed, event in enumerate(events, start=1):
        try:
            result, reason = process_event(event, args.lat, args.lon, client)
        except Exception as exc:  # keep one bad event from aborting the run
            result, reason = None, f"fetch error: {type(exc).__name__}: {exc}"
        if result is not None:
            results.append(result)
        else:
            skipped[reason] = skipped.get(reason, 0) + 1
        if completed % 25 == 0 or completed == len(events):
            print(f"  sampled {completed}/{len(events)} events", file=sys.stderr)

    results.sort(key=lambda item: (-item.mmi, -item.magnitude))
    for rank, result in enumerate(results, start=1):
        result.rank = rank
    shown = results if args.all else results[:args.top]

    print()
    if shown:
        print_table(shown)
    else:
        print("No earthquakes with MMI coverage at the requested location.")
    print()
    details = ", ".join(f"{reason}: {count}" for reason, count in sorted(skipped.items()))
    print(
        f"Local MMI found for {len(results)} of {len(events)} candidates"
        + (f" (skipped - {details})" if details else ""),
        file=sys.stderr,
    )

    if args.csv:
        try:
            write_csv(args.csv, shown)
            print(f"Wrote {len(shown)} rows to {args.csv}", file=sys.stderr)
        except OSError as exc:
            print(f"error: could not write CSV: {exc}", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
