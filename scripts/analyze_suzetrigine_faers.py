#!/usr/bin/env python3
"""Reproducible OpenFDA FAERS disproportionality analysis for Suzetrigine (VX-548 / Journavx)."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import time
from typing import Any
import urllib.error
import urllib.parse
import urllib.request

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
FDA_EVENT_URL = "https://api.fda.gov/drug/event.json"
SUZETRIGINE_FILTER = 'patient.drug.openfda.generic_name:"SUZETRIGINE" OR patient.drug.medicinalproduct:"JOURNAVX"'


def chi2_2x2(a: float, b: float, c: float, d: float) -> tuple[float, float]:
    """Return Yates-corrected chi-square statistic and two-sided p-value for 2x2 table."""
    total = a + b + c + d
    r1, r2 = a + b, c + d
    c1, c2 = a + c, b + d
    if total <= 0 or r1 <= 0 or r2 <= 0 or c1 <= 0 or c2 <= 0:
        return 0.0, 1.0
    diff = abs(a * d - b * c) - 0.5 * total
    if diff <= 0.0:
        return 0.0, 1.0
    chi2 = (total * (diff**2)) / (r1 * r2 * c1 * c2)
    p_val = math.erfc(math.sqrt(max(0.0, chi2) / 2.0))
    return float(chi2), float(p_val)


def ror_prr(a: float, b: float, c: float, d: float) -> dict[str, float]:
    """Compute Reporting Odds Ratio (95% CI), PRR, and Yates chi-square/p-value."""
    chi2, p_val = chi2_2x2(a, b, c, d)
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if min(aa, bb, cc, dd) <= 0.0:
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_low = math.exp(math.log(ror) - 1.96 * se)
    ci_high = math.exp(math.log(ror) + 1.96 * se)
    prr = (aa / (aa + bb)) / (cc / (cc + dd))
    return {
        "ror": round(ror, 3),
        "ror_ci_low": round(ci_low, 3),
        "ror_ci_high": round(ci_high, 3),
        "prr": round(prr, 3),
        "chi2": round(chi2, 3),
        "p_value": p_val,
    }


def fmt_p(p: float) -> str:
    """Format p-value consistently."""
    if p < 0.0001:
        return "<0.0001"
    if p < 0.001:
        return f"{p:.4f}"
    return f"{p:.3f}"


def _get_json(params: dict[str, Any]) -> dict[str, Any]:
    qs = urllib.parse.urlencode(params)
    req = urllib.request.Request(
        f"{FDA_EVENT_URL}?{qs}",
        headers={"User-Agent": "suzetrigine-nav18-faers-surveillance/1.0"},
    )
    for attempt in range(4):
        try:
            time.sleep(0.20)
            with urllib.request.urlopen(req, timeout=25.0) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return {}
            if exc.code in (429, 500, 502, 503, 504) and attempt < 3:
                time.sleep(1.5 * (attempt + 1))
                continue
            raise
    return {}


def _fda_total(search_expr: str | None = None) -> int:
    params: dict[str, Any] = {"limit": 1}
    if search_expr:
        params["search"] = search_expr
    return int(_get_json(params).get("meta", {}).get("results", {}).get("total", 0))


def _fda_count(search_expr: str | None, count_field: str, limit: int = 35) -> list[dict[str, Any]]:
    params: dict[str, Any] = {"count": count_field, "limit": limit}
    if search_expr:
        params["search"] = search_expr
    return list(_get_json(params).get("results", []))


def _recompute_signals(suz_tot: int, bg_total: int, pt_pairs: list[tuple[str, int, int]]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for pt, a, pt_bg in pt_pairs:
        if a < 5:
            continue
        b = max(0, suz_tot - a)
        c = max(0, pt_bg - a)
        d = max(0, (bg_total - suz_tot) - c)
        rows.append({
            "term": pt,
            "suz_count": a,
            "suz_pct": round(100.0 * a / max(suz_tot, 1), 2),
            "faers_bg_count": pt_bg,
            "faers_bg_pct": round(100.0 * pt_bg / max(bg_total, 1), 3),
            **ror_prr(a, b, c, d),
        })
    rows.sort(key=lambda x: x["ror"], reverse=True)
    return rows


def run_from_snapshot() -> int:
    raw_path = DATA_DIR / "suzetrigine_faers_raw.json"
    csv_path = DATA_DIR / "suzetrigine_ror_signals.csv"

    raw = json.loads(raw_path.read_text(encoding="utf-8"))
    prof = raw["suzetrigine_profile"]
    suz_tot = int(prof["total"])
    bg_total = int(raw["faers_background_total"])
    pt_pairs = [(r["term"], int(r["suz_count"]), int(r["faers_bg_count"])) for r in raw["ror_signals"]]
    recomputed = _recompute_signals(suz_tot, bg_total, pt_pairs)

    with csv_path.open("r", encoding="utf-8") as fh:
        expected = list(csv.DictReader(fh))
    assert len(recomputed) == len(expected)
    for calc, exp in zip(recomputed, expected):
        assert calc["term"] == exp["term"]
        assert abs(calc["ror"] - float(exp["ror"])) < 1e-6
        assert abs(calc["ror_ci_low"] - float(exp["ci_low"])) < 1e-6
        assert abs(calc["ror_ci_high"] - float(exp["ci_high"])) < 1e-6
        assert abs(calc["prr"] - float(exp["prr"])) < 1e-6
        assert abs(calc["chi2"] - float(exp["chi2"])) < 1e-6
        assert abs(calc["p_value"] - float(exp["p_value"])) < 1e-12

    ser_pct = 100.0 * prof["serious"] / suz_tot
    non_ser_pct = 100.0 * (suz_tot - prof["serious"]) / suz_tot
    hosp_pct = 100.0 * prof["hospitalization"] / suz_tot
    death_pct = 100.0 * prof["death"] / suz_tot
    sk = prof["female"] + prof["male"]
    print("=== Suzetrigine (VX-548) OpenFDA FAERS Verification (Snapshot Mode) ===")
    print(f"Snapshot UTC: {raw['generated_utc']}")
    print(f"Suzetrigine Reports: {suz_tot:,} | Background FAERS: {bg_total:,}")
    print(
        f"Serious: {prof['serious']} ({ser_pct:.2f}%) | Non-Serious: {suz_tot - prof['serious']} ({non_ser_pct:.2f}%) | "
        f"Hospitalization: {prof['hospitalization']} ({hosp_pct:.2f}%) | Death: {prof['death']} ({death_pct:.2f}%)"
    )
    print(f"Sex-Coded Reports (n={sk:,}): {prof['female']} Female ({100*prof['female']/sk:.1f}%) / {prof['male']} Male")
    print(f"Verified all {len(recomputed)} MedDRA PT signals against {csv_path.name}.")
    print("\nTop Positive Disproportionality Signals:")
    for r in recomputed[:12]:
        print(f"  {r['term']:24s} | n={r['suz_count']:3d} ({r['suz_pct']:5.2f}%) | ROR {r['ror']:.2f} ({r['ror_ci_low']:.2f}-{r['ror_ci_high']:.2f}) | p={fmt_p(r['p_value'])}")
    return 0


def run_live_refresh() -> int:
    now_str = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    print("[Live OpenFDA Refresh] Querying Suzetrigine (Journavx) vs. full FAERS background...")
    bg_total = _fda_total(None)
    total = _fda_total(SUZETRIGINE_FILTER)
    serious = _fda_total(f"({SUZETRIGINE_FILTER}) AND serious:1")
    death = _fda_total(f"({SUZETRIGINE_FILTER}) AND seriousnessdeath:1")
    hosp = _fda_total(f"({SUZETRIGINE_FILTER}) AND seriousnesshospitalization:1")
    life_th = _fda_total(f"({SUZETRIGINE_FILTER}) AND seriousnesslifethreatening:1")
    disab = _fda_total(f"({SUZETRIGINE_FILTER}) AND seriousnessdisabling:1")
    sex_raw = _fda_count(SUZETRIGINE_FILTER, "patient.patientsex", limit=10)
    sex_map = {str(item.get("term")): int(item.get("count", 0)) for item in sex_raw}
    top_pts = _fda_count(SUZETRIGINE_FILTER, "patient.reaction.reactionmeddrapt.exact", limit=35)
    prof = {
        "total": total,
        "serious": serious,
        "death": death,
        "hospitalization": hosp,
        "life_threatening": life_th,
        "disability": disab,
        "male": sex_map.get("1", 0),
        "female": sex_map.get("2", 0),
        "sex_unknown": sex_map.get("0", 0),
        "top_pts": top_pts,
    }
    pt_pairs = []
    for item in top_pts[:24]:
        pt = str(item.get("term") or "").strip()
        a = int(item.get("count", 0))
        if pt and a >= 5:
            pt_bg = _fda_total(f'patient.reaction.reactionmeddrapt.exact:"{pt}"')
            pt_pairs.append((pt, a, pt_bg))

    pt_signals = _recompute_signals(total, bg_total, pt_pairs)
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    raw_payload = {
        "generated_utc": now_str,
        "faers_background_total": bg_total,
        "suzetrigine_profile": prof,
        "ror_signals": pt_signals,
    }
    (DATA_DIR / "suzetrigine_faers_raw.json").write_text(json.dumps(raw_payload, indent=2), encoding="utf-8")
    with (DATA_DIR / "suzetrigine_ror_signals.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["term", "suz_count", "suz_pct", "faers_bg_count", "faers_bg_pct", "ror", "ci_low", "ci_high", "prr", "chi2", "p_value"])
        for r in pt_signals:
            w.writerow([
                r["term"], r["suz_count"], r["suz_pct"], r["faers_bg_count"],
                r["faers_bg_pct"], r["ror"], r["ror_ci_low"], r["ror_ci_high"],
                r["prr"], r["chi2"], r["p_value"],
            ])
    print("Updated Suzetrigine snapshot files in data/.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Analyze Suzetrigine (VX-548) OpenFDA FAERS signals.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--from-snapshot", action="store_true", default=True, help="Recompute and verify from local data/ snapshot (default)")
    mode.add_argument("--live", action="store_true", help="Fetch fresh counts from live OpenFDA FAERS API")
    args = parser.parse_args()
    if args.live:
        return run_live_refresh()
    return run_from_snapshot()


if __name__ == "__main__":
    raise SystemExit(main())
