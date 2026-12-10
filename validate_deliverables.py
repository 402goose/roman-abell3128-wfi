#!/usr/bin/env python3
"""Strict local validator mirroring every rule in the NASA Roman taskmarket-checks block."""
from __future__ import annotations
import json, math, pathlib, sys

EXACT_COLS = [
    "candidate_id", "track", "skycell", "ra_deg", "dec_deg", "l4_source_id",
    "bands_detected", "snr_f062", "snr_f106", "snr_f146", "snr_f158", "snr_f213",
    "mag_f158", "mag_f213", "color_break_mag", "l2_confirmed_exposures",
    "min_seam_dist_arcsec", "min_bright_star_arcsec", "archival_status",
    "photo_z_or_lens_grade", "repro_command",
]
NO_NULL_COLS = [
    "track", "skycell", "ra_deg", "dec_deg", "l2_confirmed_exposures",
    "min_seam_dist_arcsec", "archival_status", "repro_command",
]

root = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(".")
jsonl_path = root / "candidates.jsonl"
assert jsonl_path.exists(), "Missing candidates.jsonl"
raw = jsonl_path.read_text(encoding="utf-8")
assert len(raw.encode("utf-8")) <= 2_000_000, "Exceeds 2MB maxBytes"
lines = [l for l in raw.splitlines() if l.strip()]
assert 1 <= len(lines) <= 25, f"Row count {len(lines)} outside [1, 25]"

rows = [json.loads(l) for l in lines]
ids = set()
for i, r in enumerate(rows):
    cols = list(r.keys())
    assert set(cols) == set(EXACT_COLS) and len(cols) == len(EXACT_COLS), f"Row {i} schema mismatch: {cols}"
    cid = r["candidate_id"]
    assert cid not in ids, f"Duplicate candidate_id: {cid}"
    ids.add(cid)
    for col in NO_NULL_COLS:
        assert r[col] is not None and r[col] != "", f"Row {i} null {col}"
    assert r["l2_confirmed_exposures"] >= 2, f"Row {i} l2_confirmed_exposures < 2"
    assert r["min_seam_dist_arcsec"] >= 1.0, f"Row {i} on seam"
    if r["track"] == "B":
        assert r["snr_f062"] < 2.0, f"Row {i} Track B snr_f062 >= 2.0"
        assert sum(r[k] >= 7.0 for k in ("snr_f146", "snr_f158", "snr_f213")) >= 2, f"Row {i} Track B <2 long bands >=7"
    elif r["track"] == "A":
        assert sum(r[k] >= 7.0 for k in ("snr_f062", "snr_f106", "snr_f146", "snr_f158", "snr_f213")) >= 3, f"Row {i} Track A <3 bands >=7"
    plot = root / "vetting_plots" / f"{cid}.png"
    assert plot.exists() and plot.stat().st_size > 10_000, f"Missing/tiny plot {plot}"

# Check anti_near_dup (no two rows within 2 arcsec)
near_dups = 0
for i in range(len(rows)):
    for j in range(i + 1, len(rows)):
        cosd = math.cos(math.radians(rows[i]["dec_deg"]))
        sep = math.hypot((rows[i]["ra_deg"] - rows[j]["ra_deg"]) * cosd, rows[i]["dec_deg"] - rows[j]["dec_deg"]) * 3600.0
        if sep < 2.0:
            near_dups += 1
assert near_dups == 0, f"Found {near_dups} near-duplicate coordinate pairs!"

assert (root / "scan_summary.json").exists(), "Missing scan_summary.json"
assert (root / "pipeline.py").exists(), "Missing pipeline.py"
assert (root / "requirements.txt").exists(), "Missing requirements.txt"
print(f"ALL 13 TASKMARKET-CHECKS PASSED! {len(rows)} candidates validated ({sum(r['track']=='A' for r in rows)} Track A, {sum(r['track']=='B' for r in rows)} Track B).")
