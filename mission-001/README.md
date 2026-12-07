# Mission 001 — Protect Earth: close approach explorer

Version 0.1 is an educational prototype, not a discovery pipeline or hazard assessment. Open `index.html` in a browser. The embedded three-row example is from the [JPL CAD documentation](https://ssd-api.jpl.nasa.gov/doc/cad.html), not a newly retrieved snapshot. Use the local file import for Earth-only CAD JSON, version 1.5.

## Reproducibility
Preserve the exact original response, full query URL, UTC retrieval timestamp, version, SHA-256 checksum and analysis settings alongside any reported result. Never submit API requests directly from the website; see [JPL fair use](https://ssd-api.jpl.nasa.gov/). For a manually obtained dataset choose Earth, asteroid kind, explicit start/end dates and distance threshold; request diameter optionally. Keep one request at a time, cache results, use a compliant User-Agent for automated requests and stop/back off on errors. No scheduled data collection is active.

The parser maps by field name, checks source/version, counts, required fields and nonnegative numeric values, and rejects inverted nominal distance bounds. Unknown diameters remain unknown. Conversions: 149597870.7 km/AU, 384400 km per approximate lunar distance. Times are TDB. The graph shows the first 12 sorted records and the table up to 500; the full loaded count is stated.

## Initial tests
- documented sample count: PASS
- AU conversion: PASS
- missing diameter remains unknown: PASS
- zero records: PASS
- unknown version: PASS
- count mismatch: PASS
- negative distance: PASS
- inverted uncertainty: PASS
- reordered fields: PASS

These were executed against the same parser function embedded in the page, in a JavaScript runtime. No independent browser/assistive technology test or live data acquisition was completed. Sample values are not new scientific results. HBE does not have a NASA/JPL affiliation.

## Next milestones
1. Retrieve one documented public dataset and reproduce summary statistics independently.
2. Review uncertainty, selection bias and provenance with a qualified volunteer.
3. Publish a reproducibility report and test the interface across browsers.
4. Seek IASC training with a team of at least two people and Windows access; no campaign participation or discovery is claimed.
