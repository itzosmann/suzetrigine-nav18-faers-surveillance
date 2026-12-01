# Extended Post-Marketing Pharmacovigilance of Suzetrigine (VX-548 / Journavx): OpenFDA FAERS Disproportionality Analysis

**Author:** Muhammad Usman Ahmad  
**Affiliation:** Shihezi University (石河子大学), Shihezi, Xinjiang, China  
**Contact:** `20203114024@stu.shzu.edu.cn` · `dr.m.usman.ahmad@gmail.com`  
**Repository:** `https://github.com/itzosmann/suzetrigine-nav18-faers-surveillance`

## Overview

This repository provides the standalone Python disproportionality script, derived OpenFDA FAERS dataset, API snapshot, and READUS-PV checklist supporting an extended post-marketing safety audit of **suzetrigine (`VX-548` / Journavx)**—the first selective peripheral voltage-gated sodium channel 1.8 (`NaV1.8`) inhibitor approved for moderate-to-severe acute pain—across **`n = 1,653` individual case safety reports** benchmarked against **`21,054,159` background FAERS reports** through December 2026.

## Principal Quantitative Findings

- **Overall Acute Safety Footprint:** `86.39%` (`n = 1,428`) of suzetrigine reports were non-serious; serious outcomes occurred in `13.61%` (`n = 225`), hospitalization in `5.38%` (`n = 89`), and fatal reports in `0.73%` (`n = 12`). Among sex-coded reports (`n = 1,058`), `67.01%` (`n = 709`) were female.
- **Peripheral Sensory & Epidermal Pruriceptor Signal Cluster:** Paraesthesia (`ROR 9.56`, `n = 111`), burning sensation (`ROR 7.23`), pruritus (`ROR 6.98`, `n = 190`), muscle spasms (`ROR 5.63`), skin burning sensation (`ROR 4.68`), rash (`ROR 4.61`), hypoaesthesia (`ROR 4.08`), and off-label use (`15.06%`, `ROR 4.08`), alongside lower drug-ineffective reporting vs. FAERS background (`ROR 0.78`, `p = 0.032`).

## Repository Contents

```text
.
├── LICENSE
├── README.md
├── requirements.txt
├── checklists/
│   └── reporting_checklist_READUS_PV.md
├── data/
│   ├── suzetrigine_faers_raw.json
│   └── suzetrigine_ror_signals.csv
└── scripts/
    └── analyze_suzetrigine_faers.py
```

## Query Architecture & Statistics

- **API Endpoint:** U.S. FDA OpenFDA Drug Adverse Event API (`https://api.fda.gov/drug/event.json`).
- **Exposure Clause:** `patient.drug.openfda.generic_name:"SUZETRIGINE" OR patient.drug.medicinalproduct:"JOURNAVX"`.
- **Disproportionality:** 2×2 contingency tables comparing suzetrigine (`n = 1,653`) against all remaining FAERS reports (`21,054,159 - 1,653`) for Reporting Odds Ratios (`ROR`), 95% confidence intervals, Proportional Reporting Ratios (`PRR`), Yates continuity-corrected `chi^2`, and two-sided `p`-values.

## Reproducibility Usage

Python ≥ 3.10 standard library only:

```bash
# 1. Recompute and verify all 24 MedDRA PT disproportionality signals from snapshot
python3 scripts/analyze_suzetrigine_faers.py --from-snapshot

# 2. (Optional) Refresh live counts directly from OpenFDA FAERS API
python3 scripts/analyze_suzetrigine_faers.py --live
```

## License

Analysis code is licensed under the **MIT License** ([LICENSE](LICENSE)). Derived summary tables are licensed under **CC BY 4.0**; underlying safety reports derive from public U.S. FDA OpenFDA records.
