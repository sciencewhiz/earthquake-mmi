# USGS Local MMI

`usgs_local_mmi.py` finds earthquakes near a chosen latitude/longitude and ranks
them by modeled ShakeMap MMI at that point. It uses the [USGS FDSN Event API](https://earthquake.usgs.gov/fdsnws/event/1/) and requires only the Python standard library.

## Requirements

- Python 3.8+ (tested on Python 3.11)
- Internet access to `earthquake.usgs.gov`

No third-party packages are needed.

## Usage

Search the full available catalog around a point with defaults:

```bash
python usgs_local_mmi.py --lat 35.77 --lon -117.64
```

Run `python usgs_local_mmi.py --help` for all options.

## Options

| Option | Default | Description |
| --- | --- | --- |
| `--lat`, `--lon` | required | Target coordinates. |
| `--radius-km` | `500` | Search radius around the target point. |
| `--start` | `1900-01-01` | Start time, ISO 8601 (UTC assumed). |
| `--end` | now | End time, ISO 8601. |
| `--min-magnitude` | `5.5` | Minimum magnitude. This is only a default; lower values are allowed. |
| `--top` | `20` | Number of ranked rows to print. |
| `--all` | off | Print all results instead of `--top`. |
| `--csv PATH` | none | Write ranked results to a CSV file. |
| `--timeout` | `30` | HTTP timeout in seconds. |
| `--retries` | `3` | Retries per failed request. |
| `--cache-dir` | `~/.cache/usgs-local-mmi` | Where cached responses are stored. |
| `--no-cache` | off | Ignore the response cache. |
| `--cache-days` | `7` | Maximum cached-response age. |

## How it works

1. Query the USGS catalog for earthquakes with ShakeMap products at or above
   the chosen magnitude, within the requested radius and time window. Results
   are paginated and de-duplicated.
2. For each candidate event, fetch its detail record and select the preferred
   ShakeMap product.
3. Sample MMI at the target coordinates:
   - Preferred: modern `coverage_mmi_*.covjson` grid, bilinearly interpolated.
   - Fallback: legacy `download/grid.xml`, streamed and bilinearly interpolated.
4. Skip events whose grid does not cover the target location.
5. Sort by local MMI descending, then by magnitude, and print/write the results.

## Output

The console table shows rank, local MMI, magnitude, distance from the target,
origin time, and place. The optional CSV contains:

`rank`, `local_mmi`, `magnitude`, `distance_km`, `origin_time_utc`, `place`,
`event_id`, `usgs_url`, `shakemap_mmi_url`.

A summary on stderr reports how many candidates were sampled and why any were
skipped.

## Important caveats

- The values are **modeled ShakeMap intensities**.
- Historical ShakeMaps come largely from the USGS ShakeMap Atlas (about
  14,100 events, 1900-2019). Coverage is not complete for every past earthquake.
- Some older products only provide `grid.xml`; these are supported, but the
  first download can be large (tens of MB). Cached files are reused.
- Distance is from the target coordinates to the reported epicenter; it is not
  a measure of rupture distance.
- Events are processed sequentially, so broad searches with many candidates
  take longer than the earlier parallel version.
- USGS may rate-limit very broad queries. Retries and caching are built in.

## License

BSD 3-Clause. See [LICENSE](LICENSE).
