"""Extract every wild-type yeast ADH1 ethanol/acetaldehyde/NAD+/NADH initial-rate block
from R. Gould's raw data file rmg.std (Gould PhD thesis 1988, ADH375) into one tidy CSV.

Run from anywhere:  python extract_gould_rmg.py
Writes ../Gould1988_rmg_raw_rates.csv and prints validation checks.

Every block is curated by hand (CURATED_73 for the 17 pH 7.3 experiments, copied verbatim
from notebooks/ADH_characterization/Gould_1990/Gould_1990_rmg_extraction.ipynb cell 5;
CURATED_PH for the other pH values). The A/I column units in the file headers are often
wrong, so units below were checked against the numeric ranges. Every block not included
is listed in EXCLUDED with a reason; the script fails if a block is in neither.
"""
from pathlib import Path
import re
import numpy as np
import pandas as pd

import os
HERE = Path(__file__).resolve().parent
ENZYME_DIR = HERE.parent.parent
GOULD_DIR = ENZYME_DIR / "data" / "sources" / "ADH375_Gould1988"
RMG = Path(os.environ.get("GOULD_RMG_PATH", GOULD_DIR / "rmg.std"))
OUT = GOULD_DIR / "Gould1988_rmg_raw_rates.csv"
REF73 = GOULD_DIR / "wild_type_rates_pH7.3.csv"


# ---------------------------------------------------------------- parser
# parse_rmg from Gould_1990_rmg_extraction.ipynb cell 3, plus: keep the raw rate token
# (so the rate is written exactly as in the file) and the file line number of each row.
def parse_rmg(path):
    blocks = []
    cur = None
    expect_delete_nums = False
    for lineno, raw in enumerate(Path(path).read_text(encoding="ascii").splitlines(), 1):
        s = raw.strip()
        if not s:
            continue
        up = s.upper()
        if up.startswith("*TITLE"):
            cur = dict(title_full=s[6:].strip(), header=[], cols=None, delete_nums=[],
                       has_delete=False, rows=[], tokens=[], lines=[], section="header")
            cur["key"] = cur["title_full"].split()[0] if cur["title_full"] else ""
            blocks.append(cur)
            expect_delete_nums = False
            continue
        if cur is None:
            continue  # banner before first *TITLE
        if up.startswith("*DATA"):
            cur["cols"] = s.split()[1:]
            cur["section"] = "data"
            expect_delete_nums = False
            continue
        if up.startswith("*EOD") or up.startswith("*EOF"):
            cur["section"] = "post"
            expect_delete_nums = False
            continue
        if up.startswith("*DELETE") or up == "DELETE":
            cur["has_delete"] = True
            expect_delete_nums = True
            continue
        if expect_delete_nums:
            toks = s.split()
            if toks and all(re.fullmatch(r"\d+(\.\d+)?", t) for t in toks):
                cur["delete_nums"] = [int(float(t)) for t in toks]
                expect_delete_nums = False
                continue
            expect_delete_nums = False
        if cur["section"] == "header":
            cur["header"].append(s)
        elif cur["section"] == "data":
            toks = s.split()
            try:
                cur["rows"].append([float(t) for t in toks])
                cur["tokens"].append(toks)
                cur["lines"].append(lineno)
            except ValueError:
                cur["header"].append(s)
    return blocks


# ---------------------------------------------------------------- pH 7.3 curation
# Copied verbatim from Gould_1990_rmg_extraction.ipynb cell 5 (do not edit here).
KPO4 = "82.5-83 mM KPO4, 40 mM KCl"

CURATED_73 = {
    # ---- Panel A: NADH inhibition, vary NAD+ (forward, fixed ethanol) ----
    "KAKIQ1":  dict(direction="fwd", A=("NAD","uM"),  I=("NADH","uM"),
                    fixed={"Ethanol":250.0}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="A", note="1983 prep"),
    "KAKIQ2B": dict(direction="fwd", A=("NAD","uM"),  I=("NADH","uM"),
                    fixed={"Ethanol":250.0}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="A", note=""),
    "KAADH1":  dict(direction="fwd", A=("NAD","uM"),  I=("NADH","uM"),
                    fixed={"Ethanol":250.0}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="A", thesis_panel="A", enzyme_nN=1.1,
                    note="1986 ADH1 prep; PhD thesis Fig. 5A (WT ADHI, 1.1 nN)"),
    # ---- Panel B: NAD+ inhibition, vary NADH (reverse, fixed acetaldehyde) ----
    "KQKIA1":  dict(direction="rev", A=("NADH","uM"), I=("NAD","uM"),
                    fixed={"Acetaldehyde":6.0}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="B", note="header A/I mislabeled mM (are uM)"),
    "KQKIA2":  dict(direction="rev", A=("NADH","uM"), I=("NAD","mM"),
                    fixed={"Acetaldehyde":8.0}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="B", note=""),
    "KQADH1":  dict(direction="rev", A=("NADH","uM"), I=("NAD","mM"),
                    fixed={"Acetaldehyde":4.0}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="B", note=""),
    "KQADH1C": dict(direction="rev", A=("NADH","mM"), I=("NAD","mM"),
                    fixed={"Acetaldehyde":5.0}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="B", thesis_panel="B", enzyme_nN=0.2,
                    note="10/9/87; A(NADH) in mM; PhD thesis Fig. 5B (WT ADHI, 0.2 nN)"),
    # ---- Panel C: acetaldehyde inhibition, vary ethanol (forward, fixed NAD+) ----
    "KBKIP1":  dict(direction="fwd", A=("Ethanol","mM"), I=("Acetaldehyde","uM"),
                    fixed={"NAD":1.36}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="C", note=""),
    "KBKIP2":  dict(direction="fwd", A=("Ethanol","mM"), I=("Acetaldehyde","uM"),
                    fixed={"NAD":1.25}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="C", note="20 uL enzyme 1/100 ADC prep 2"),
    "KBADH1":  dict(direction="fwd", A=("Ethanol","mM"), I=("Acetaldehyde","uM"),
                    fixed={"NAD":1.5}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="C",
                    note="velocities pre-corrected; HEADER lists EtOH 25/33.3/50/100 mM but "
                         "col A is actually 15/25/40/100 mM (header/data discrepancy). "
                         "KBADH1C (10/9/87) is the corrected re-run whose header 25/33/50/100 "
                         "matches its data; prefer KBADH1C for fitting"),
    "KBADH1C": dict(direction="fwd", A=("Ethanol","mM"), I=("Acetaldehyde","mM"),
                    fixed={"NAD":2.0}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="C", thesis_panel="D", enzyme_nN=5.6,
                    note="10/9/87; I(acet) in mM; corrected re-run of KBADH1 "
                         "(header EtOH matches data); PhD thesis Fig. 5D (WT ADHI, 5.6 nN)"),
    # ---- Panel D: ethanol inhibition, vary acetaldehyde (reverse, fixed NADH) ----
    "KPKIB1":  dict(direction="rev", A=("Acetaldehyde","mM"), I=("Ethanol","mM"),
                    fixed={"NADH":0.6}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="D", note="header I mislabeled uM (is mM)"),
    "KPKIB3":  dict(direction="rev", A=("Acetaldehyde","mM"), I=("Ethanol","mM"),
                    fixed={"NADH":0.45}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="D", note="A(acet) in mM despite uM header"),
    "KPADH1":  dict(direction="rev", A=("Acetaldehyde","mM"), I=("Ethanol","mM"),
                    fixed={"NADH":0.212}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="D",
                    note="NO header; conditions ASSUMED identical to KPADH1C (NADH 0.212 mM)"),
    "KPADH1C": dict(direction="rev", A=("Acetaldehyde","mM"), I=("Ethanol","mM"),
                    fixed={"NADH":0.212}, pH=7.3, buffer=KPO4, temp_C=30,
                    Vscale=100, panel="D", thesis_panel="C", enzyme_nN=0.8,
                    note="10/9/87; PhD thesis Fig. 5C (WT ADHI, 0.8 nN)"),
    # ---- out of panel (extracted, not on the 2x2 diagnostic) ----
    "KBKIQ":   dict(direction="fwd", A=("Ethanol","mM"), I=("NADH","mM"),
                    fixed={"NAD":2.0}, pH=7.3, buffer="83.3 mM KPO4, 40 mM KCl", temp_C=30,
                    Vscale=100, panel=None, note="9/16/87 randomness test; inhibitor NADH vs EtOH"),
    "ETHSATH1":dict(direction="fwd", A=("Ethanol","M"), I=None,
                    fixed={"NAD":1.0}, pH=7.3, buffer="83 mM KPO4, 40 mM KCl", temp_C=30,
                    Vscale=100, panel=None, note="ethanol saturation; col A is in M (0.002-2 M), not mM: read as mM the "
                         "apparent Km would be ~0.02 mM vs published Kb 21 mM; "
                         "S col = V/A, dropped"),
}

# Extra notes / enzyme amounts for the pH 7.3 blocks, added here (CURATED_73 kept verbatim).
EXTRA_73 = {
    "KQADH1C": dict(note="header says 5 mM acetaldehyde (used); thesis Fig. 5B caption says 4 mM"),
    "KBADH1C": dict(note="header 2 mM NAD+ (used); thesis Fig. 5D caption says 2.1 mM; "
                         "rates are about half what the stated 5.6 nN predicts (see gould_raw_data/README.md)"),
    "KPADH1C": dict(note="thesis Fig. 5C caption says 0.22 mM NADH"),
    "KBKIQ":   dict(enzyme_nN=3.1, note="enzyme 3.1 nN from thesis Fig. 7A caption (2 mM NAD+, NADH 0/0.041/0.083/0.17 mM)"),
    "ETHSATH1": dict(enzyme_nN=0.45, note="enzyme 0.45 nN from thesis Fig. 9 caption; caption says 2 mM NAD+, "
                          "header 1 mM (used); points above 1 M ethanol are not in thesis Fig. 9"),
}
BUF73 = {  # buffer as written in each block header (CURATED_73 lumps them)
    "KAKIQ1": "phosphate/KCl (header gives none; assumed 83 mM K phosphate, 40 mM KCl)",
    "KBKIP1": "83 mM K phosphate, 40 mM KCl",
    "KBKIP2": "82.5 mM K phosphate, 40 mM KCl",
    "KQKIA1": "82.5 mM K phosphate, 40 mM KCl",
    "KPKIB1": "82.5 mM K phosphate, 40 mM KCl",
    "KQKIA2": "82.5 mM K phosphate, 40 mM KCl",
    "KPKIB3": "82.5 mM K phosphate, 40 mM KCl",
    "KAKIQ2B": "82.5 mM K phosphate, 40 mM KCl",
    "KAADH1": "phosphate/KCl (header gives none; assumed 83 mM K phosphate, 40 mM KCl)",
    "KBADH1": "phosphate/KCl (header gives none; assumed 83 mM K phosphate, 40 mM KCl)",
    "KPADH1": "phosphate/KCl (no header; assumed 83 mM K phosphate, 40 mM KCl)",
    "KQADH1": "82.5 mM K phosphate, 40 mM KCl",
    "ETHSATH1": "83 mM K phosphate, 40 mM KCl",
    "KBKIQ": "83.3 mM K phosphate, 40 mM KCl",
    "KBADH1C": "83 mM K phosphate, 40 mM KCl",
    "KPADH1C": "83 mM K phosphate, 40 mM KCl",
    "KQADH1C": "83 mM K phosphate, 40 mM KCl",
}

# ---------------------------------------------------------------- other pH values
PPI = "10 mM Na pyrophosphate + Na phosphate, I = 0.1 (Gould 1990 methods)"
CARB = "Na carbonate/bicarbonate, I = 0.1 (Gould 1990 methods)"
PPI9 = "10 mM Na pyrophosphate, 0.5 mM EDTA (header); thesis Table 6 says pyrophosphate-phosphate"


def blk(direction, A, I, fixed, pH, buffer, Vscale=100, note="", vnote=None):
    return dict(direction=direction, A=A, I=I, fixed=fixed, pH=pH, buffer=buffer,
                temp_C=30, Vscale=Vscale, note=note, vnote=vnote)


CURATED_PH = {}
# ---- forward NADH-inhibition series (Ka, Kiq) vs pH, 200 mM ethanol, A and I in mM ----
_kakiq = {"KAKIQ55": (5.5, PPI), "KAKIQ60": (6.0, PPI), "KAKIQ65": (6.5, PPI),
          "KAKIQ70": (7.0, PPI), "KAKIQ75": (7.5, PPI), "KAKIQ80": (8.0, PPI),
          "KAKIQ85": (8.5, PPI), "KAKIQ92P": (9.2, PPI), "KAKIQ92C": (9.2, CARB),
          "KAKIQ95": (9.5, CARB), "KAKIQ10": (10.0, CARB)}
_kakiq_notes = {
    "KAKIQ55": "pH from header/name",
    "KAKIQ65": "rate scale not stated (header 'V * dA340/MIN'); x100 assumed, x1 would be impossibly fast",
    "KAKIQ70": "header: 'wild type enzyme', 'all numbers entered as mM'",
    "KAKIQ75": "header ethanol typo 'EHANOL'; thesis tables list this pH as 7.6",
    "KAKIQ92P": "header: pyrophosphate buffer",
    "KAKIQ92C": "header: carbonate buffer; header concentrations identical to KAKIQ92P",
    "KAKIQ95": "pH from name only; buffer carbonate assumed (methods: carbonate above pH 9.2)",
    "KAKIQ10": "pH 10 from name only; header is a copy of KAKIQ95 (same 211 assays and ladders); buffer carbonate assumed",
}
for k, (ph, buf) in _kakiq.items():
    CURATED_PH[k] = blk("fwd", ("NAD", "mM"), ("NADH", "mM"), {"Ethanol": 200.0}, ph, buf,
                        note=_kakiq_notes.get(k, ""))
# ---- reverse NAD+-inhibition series (Kq, Kia) vs pH, 4 mM acetaldehyde ----
_kqkia = {"KQKIA55": (5.5, "uM", 4.0), "KQKIA6": (6.0, "uM", 4.0), "KQKIA65": (6.5, "uM", 4.16),
          "KQKIA7": (7.0, "mM", 4.0), "KQKIA75": (7.5, "uM", 4.0), "KQKIA8": (8.0, "uM", 4.0),
          "KQKIA85": (8.5, "uM", 4.0), "KQKIA92": (9.2, "uM", 4.0)}
_kqkia_notes = {
    "KQKIA55": "pH 5.5 from name only; header is a copy of KQKIA6 (same ladders and 211 assay)",
    "KQKIA6": "pH from name only",
    "KQKIA7": "A (NADH) entered in mM here (0.04-0.166), unlike the rest of the series",
    "KQKIA75": "NAD+ level 0.75 mM in data vs 0.81 mM in header (data used)",
}
for k, (ph, aunit, ach) in _kqkia.items():
    base = f"header labels NADH 'mM' but values are uM" if aunit == "uM" else ""
    note = "; ".join(x for x in [base, _kqkia_notes.get(k, ""), "pH from name; buffer from header (pyrophosphate-phosphate)"] if x)
    CURATED_PH[k] = blk("rev", ("NADH", aunit), ("NAD", "mM"), {"Acetaldehyde": ach}, ph, PPI, note=note)
# ---- reverse acetaldehyde saturation vs pH, 0.21 mM NADH, no inhibitor ----
_kp = {"KP55": (5.5, PPI, 1), "KP6": (6.0, PPI, 1), "KP65": (6.5, PPI, 1), "KP7": (7.0, PPI, 1),
       "KP75": (7.5, PPI, 1), "KP8": (8.0, PPI, 1), "KP85": (8.5, PPI, 100),
       "KP92C": (9.2, CARB, 100), "KP92P": (9.2, PPI, 100), "KP95": (9.5, CARB, 100),
       "KP10": (10.0, CARB, 100)}
_kp_notes = {
    "KP65": "header pH left blank; 6.5 from name",
    "KP85": "header states x100 (values 2-11)",
    "KP92C": "header says dA340/min (x1) but values 0.7-4.4 would use up 0.21 mM NADH (A340 about 1.3) in under 2 min; x100 assumed as in KP85",
    "KP92P": "header says dA340/min (x1) but values 0.9-4.4 would use up 0.21 mM NADH in under 2 min; x100 assumed as in KP85",
    "KP95": "no header; NADH 0.21 mM and buffer (carbonate) assumed from the series; x100 assumed (values 0.34-2.95)",
    "KP10": "pH 10 from name; header (a copy) says pH 9.5; header says x1 but x100 assumed: with x1 the rate would jump 25-fold from pH 9.5 to 10; buffer carbonate assumed",
}
for k, (ph, buf, vs) in _kp.items():
    CURATED_PH[k] = blk("rev", ("Acetaldehyde", "mM"), None, {"NADH": 0.21}, ph, buf, Vscale=vs,
                        note=_kp_notes.get(k, ""),
                        vnote=("x100 inferred, header says x1" if k in ("KP92C", "KP92P", "KP10")
                               else "x100 inferred, no header" if k == "KP95" else None))
# ---- forward ethanol saturation vs pH (no headers), companion of the butanol PH*B series ----
_phe = {"PH6E": (6.0, PPI), "PH65E": (6.5, PPI), "PH7E": (7.0, PPI), "PH75E": (7.5, PPI),
        "PH8E": (8.0, PPI), "PH85E": (8.5, PPI), "PH7PE": (7.0, "unknown: 'P' suffix, pH 7 buffer variant (possibly phosphate only)"),
        "PH9E": (9.0, PPI), "PH95E": (9.5, CARB), "PH9CE": (9.0, "carbonate assumed from 'C' suffix (as KAKIQ92C, KP92C)")}
PHE_NOTE = ("no header: wild type and ethanol inferred (Vmax rises 2.2-fold from pH 6 to 8.5 as thesis Table 10 WT V1; "
            "companion PH*B header says ADH1); NAD+ 2 mM ASSUMED (thesis Table 22 / Fig. 12 butanol companion used 2 mM); "
            "rate x100 assumed; pH from name")
for k, (ph, buf) in _phe.items():
    extra = "; ethanol levels identical to the butanol PH6B block (15.2-202 mM)" if k == "PH6E" else ""
    CURATED_PH[k] = blk("fwd", ("Ethanol", "mM"), None, {"NAD": 2.0}, ph, buf, note=PHE_NOTE + extra,
                        vnote="x100 assumed, no header")
# ---- pH 9.0 product inhibition, all four patterns (thesis Table 6) ----
CURATED_PH["KQKIA9H1"] = blk("rev", ("NADH", "uM"), ("NAD", "mM"), {"Acetaldehyde": 4.0}, 9.0, PPI9,
                             note="header labels I (NAD+) uM but values 0-2.05 are mM")
CURATED_PH["KPKIB9H1"] = blk("rev", ("Acetaldehyde", "mM"), ("Ethanol", "mM"), {"NADH": 0.210}, 9.0, PPI9,
                             note="header inhibitor line reads 'mM NAD' but I label says ethanol; ethanol (0-400 mM) used")
CURATED_PH["KBKIP9H1"] = blk("fwd", ("Ethanol", "mM"), ("Acetaldehyde", "uM"), {"NAD": 1.58}, 9.0, PPI9)
CURATED_PH["KBKIP9BH1"] = blk("fwd", ("Ethanol", "mM"), ("Acetaldehyde", "mM"), {"NAD": 1.42}, 9.0, PPI9,
                              note="header labels I (acetaldehyde) uM but values 0-3.0 are mM")
CURATED_PH["KAKIQ9H1"] = blk("fwd", ("NAD", "mM"), ("NADH", "uM"), {"Ethanol": 300.0}, 9.0, PPI9)
# ---- protium (NADH) halves of the wild-type NADD isotope-effect series ----
CURATED_PH["WTV2H6"] = blk("rev", ("Acetaldehyde", "mM"), None, {"NADH": 0.152}, 6.0, PPI,
                           note="NADH control of NADD isotope pair (thesis Table 18); buffer assumed (pH-series buffer)")
CURATED_PH["WTV2H7"] = blk("rev", ("Acetaldehyde", "mM"), None, {"NADH": 0.152}, 7.2, PPI,
                           note="header says pH 6.0 (copied); pH 7.2 from the paired WTV2D7 header, same 211 assay, and thesis Table 18; buffer assumed")
CURATED_PH["WTV2H8"] = blk("rev", ("Acetaldehyde", "mM"), None, {"NADH": 0.211}, 8.0, PPI,
                           note="NADH control of NADD isotope pair; buffer assumed (pH-series buffer)")
CURATED_PH["WTV2H92"] = blk("rev", ("Acetaldehyde", "mM"), None, {"NADH": 0.193}, 9.2, PPI,
                            note="NADH control of NADD isotope pair (thesis Table 18 lists pH 9.0); buffer assumed pyrophosphate-phosphate")

# ---------------------------------------------------------------- excluded blocks
EXCLUDED = {}
for k in ["HE604", "HE656", "HE707", "HE757", "HE801", "HE849", "HE897", "HE955", "HE709"]:
    EXCLUDED[k] = ("probably the Arg-47 (H47R) mutant: no enzyme named, but apparent Km(ethanol) 145->46 mM "
                   "and a 9-fold Vmax rise from pH 6 to 9.5 match thesis Table 10 Arg-47, not wild type")
for k in ["HBUOH605", "HBUOH660", "HBUOH709", "HBUOH758", "HBUOH804", "HBUOH850", "HBUOH895",
          "HBUOH956", "HBUOH708", "HBUOH92"]:
    EXCLUDED[k] = "butanol substrate (alternative substrate); Vmax pH profile matches the Arg-47 mutant"
for k in ["PH6B", "PH65B", "PH7B", "PH75B", "PH8B", "PH85B", "PH7PB", "PH9B", "PH95B", "PH9CB"]:
    EXCLUDED[k] = "butanol substrate (alternative substrate), wild type"
for k in ["PYRADH1", "PYRADH1B"]:
    EXCLUDED[k] = "pyrazole dead-end inhibition (has pyrazole = 0 rows)"
EXCLUDED["H1PYRUC"] = "pyrazole vs NAD+ dead-end series, uninhibited (I = 0) part"
for k in ["H1PYRUC2", "H1PYRUC3", "H1PYRUC4"]:
    EXCLUDED[k] = "pyrazole dead-end inhibition (pyrazole 53-212 uM)"
EXCLUDED["NP25"] = "pyrazole, stopped-flow NAD+ binding (not steady-state rates)"
EXCLUDED["TFEETH"] = "trifluoroethanol dead-end inhibition (has TFE = 0 rows)"
for k in ["KPKIBBT9", "KPKIBBT9C", "KBKIPBT9", "KQKIABT9", "KAKIQBT9"]:
    EXCLUDED[k] = "butanol/butyraldehyde product-inhibition series ('BT9'); only KPKIBBT9 has a header"
EXCLUDED["QUICK"] = "no header, conditions unknown; sits in the butanol BT9 series"
for k in ["WTV2D89", "WTV2D6", "WTV2D7", "WTV2D8"]:
    EXCLUDED[k] = "deuterated coenzyme (NADD) isotope-effect run"

# ---------------------------------------------------------------- thesis-match audit
# Explicit audit of every included wild-type block against Gould's 1988 PhD thesis
# (ADH375) figures and tables: (in_thesis, thesis_match).
THESIS_MATCH = {
    # --- 6 pixel-verified pH 7.3 thesis-figure blocks (196 rows; 192 excluding ETHSATH1 >= 1.5 M) ---
    "KAADH1":   ("yes", "Gould 1988 thesis Fig. 5A (p. 73; Table 4, pH 7.3; pixel-verified 32/32 pts)"),
    "KQADH1C":  ("yes", "Gould 1988 thesis Fig. 5B (p. 73; Table 4, pH 7.3; pixel-verified 37/37 pts)"),
    "KPADH1C":  ("yes", "Gould 1988 thesis Fig. 5C (p. 73; Table 4, pH 7.3; pixel-verified 32/32 pts)"),
    "KBADH1":   ("yes", "Gould 1988 thesis Fig. 5D (p. 73; Table 4, pH 7.3; pixel-verified 32/32 pts; caption lists KBADH1C conditions)"),
    "KBKIQ":    ("yes", "Gould 1988 thesis Fig. 7A (p. 77; pH 7.3 randomness test; pixel-verified 32/32 pts)"),
    "ETHSATH1": ("yes", "Gould 1988 thesis Fig. 9 (p. 81; pH 7.3 ethanol saturation; 27 pts <= 1 M EtOH plotted; 4 pts >= 1.5 M flagged no)"),
    # --- 5 pH 9.0 product-inhibition blocks -> Thesis Table 6 (160 rows) ---
    "KAKIQ9H1":  ("yes", "Gould 1988 thesis Table 6 (p. 84; pH 9.0 wild-type product inhibition)"),
    "KQKIA9H1":  ("yes", "Gould 1988 thesis Table 6 (p. 84; pH 9.0 wild-type product inhibition)"),
    "KBKIP9H1":  ("yes", "Gould 1988 thesis Table 6 (p. 84; pH 9.0 wild-type product inhibition)"),
    "KBKIP9BH1": ("yes", "Gould 1988 thesis Table 6 (p. 84; pH 9.0 wild-type product inhibition, high AcH replicate)"),
    "KPKIB9H1":  ("yes", "Gould 1988 thesis Table 6 (p. 84; pH 9.0 wild-type product inhibition)"),
    # --- 23 pH-series blocks (pH 6.0-9.2) -> Thesis Tables 10 & 19 / Fig. 11 (552 rows) ---
    **{k: ("yes", "Gould 1988 thesis Table 10 & Fig. 11 (pp. 90, 96; WT pH 6.0-9.2 Ka/Kiq series)")
       for k in ("KAKIQ60", "KAKIQ65", "KAKIQ70", "KAKIQ75", "KAKIQ80", "KAKIQ85", "KAKIQ92P", "KAKIQ92C")},
    **{k: ("yes", "Gould 1988 thesis Table 10 & Fig. 11 (pp. 90, 96; WT pH 6.0-9.2 Kq/Kia series)")
       for k in ("KQKIA6", "KQKIA65", "KQKIA7", "KQKIA75", "KQKIA8", "KQKIA85", "KQKIA92")},
    **{k: ("yes", "Gould 1988 thesis Table 10, Table 19 & Fig. 11 (pp. 90, 96, 138; WT pH 6.0-9.2 Kp series)")
       for k in ("KP6", "KP65", "KP7", "KP75", "KP8", "KP85", "KP92P", "KP92C")},
    # --- 4 NADD normal-NADH control blocks -> Thesis Table 18 (40 rows) ---
    **{k: ("yes", "Gould 1988 thesis Table 18 (WT acetaldehyde-reduction NADH control for NADD isotope effects)")
       for k in ("WTV2H6", "WTV2H7", "WTV2H8", "WTV2H92")},
    # --- 28 EXCLUDED / UNVERIFIED blocks (616 rows; retained in CSV with in_thesis='no') ---
    **{k: ("no", "Excluded: early 1983 preliminary pH 7.3 run not matched to thesis Fig. 5/Table 4 (8-21% internal fit error, constants 2-8x off Table 4)")
       for k in ("KAKIQ1", "KAKIQ2B", "KBKIP1", "KBKIP2", "KQKIA1", "KQKIA2", "KPKIB1", "KPKIB3")},
    "KPADH1":  ("no", "Excluded: no header in rmg.std; superseded by KPADH1C (plotted in thesis Fig. 5C)"),
    "KQADH1":  ("no", "Excluded: earlier 1986 run superseded by KQADH1C (plotted in thesis Fig. 5B)"),
    "KBADH1C": ("no", "Excluded: anomalous 10/9/87 run (0.5x expected rates at 5.6 nN, Kb=51 mM); thesis Fig. 5D plots KBADH1 instead"),
    **{k: ("no", "Excluded: extreme pH (5.5, 9.5, or 10.0) omitted from published wild-type thesis Tables 10 & 19 (pH 6.0-9.2 only)")
       for k in ("KAKIQ55", "KAKIQ95", "KAKIQ10", "KQKIA55", "KP55", "KP95", "KP10")},
    **{k: ("no", "Excluded: headerless PH*E block in rmg.std (unverifiable substrate/NAD+/scale; apparent Km 1.6-2.0x above thesis Table 10 at pH 8-9)")
       for k in ("PH6E", "PH65E", "PH7E", "PH75E", "PH8E", "PH85E", "PH7PE", "PH9E", "PH95E", "PH9CE")},
}

# ---------------------------------------------------------------- build table
SP = {"Ethanol": "ethanol_mM", "Acetaldehyde": "acetaldehyde_mM", "NAD": "NAD_mM", "NADH": "NADH_mM"}
NAME = {"Ethanol": "ethanol", "Acetaldehyde": "acetaldehyde", "NAD": "NAD", "NADH": "NADH"}
FACT = {"uM": 1e-3, "mM": 1.0, "M": 1000.0}
COLS = ["dataset", "ref_id", "source_location", "experiment", "series", "enzyme", "T_C", "pH", "buffer",
        "direction", "varied", "inhibitor", "ethanol_mM", "acetaldehyde_mM", "NAD_mM", "NADH_mM", "rate",
        "rate_units", "rate_scale", "enzyme_nN", "in_thesis", "thesis_match", "deleted_in_file", "digitized", "notes"]


def clean(x):
    return float(f"{x:.10g}")


def build():
    blocks = parse_rmg(RMG)
    by_key = {b["key"]: b for b in blocks}
    assert len(blocks) == 113 and len(by_key) == 113, (len(blocks), len(by_key))
    inc = {**{k: ("73", m) for k, m in CURATED_73.items()}, **{k: ("ph", m) for k, m in CURATED_PH.items()}}
    both = set(inc) & set(EXCLUDED)
    missing = set(by_key) - set(inc) - set(EXCLUDED)
    unknown = (set(inc) | set(EXCLUDED)) - set(by_key)
    assert not both and not missing and not unknown, (both, missing, unknown)

    recs = []
    for b in blocks:  # file order
        k = b["key"]
        if k not in inc:
            continue
        src, m = inc[k]
        cols = b["cols"]
        iA, iV = cols.index("A"), cols.index("V")
        iI = cols.index("I") if m["I"] else None
        if src == "73":
            extra = EXTRA_73.get(k, {})
            nn = m.get("enzyme_nN", extra.get("enzyme_nN"))
            buffer = BUF73[k]
            notes = "; ".join(x for x in [m["note"], extra.get("note", "")] if x)
            vnote = None
        else:
            nn, buffer, notes, vnote = None, m["buffer"], m["note"], m["vnote"]
        a_sp, a_un = m["A"]
        notes = "; ".join(x for x in [f"A column = {NAME[a_sp]} in {a_un}" +
                                      (f", I column = {NAME[m['I'][0]]} in {m['I'][1]}" if m["I"] else ""),
                                      notes] if x)
        scale = m["Vscale"]
        units = f"dA340/min x{scale}" if scale != 1 else "dA340/min"
        if vnote:
            units += f" ({vnote})"
        dels = set(b["delete_nums"])
        for n, (row, toks) in enumerate(zip(b["rows"], b["tokens"]), 1):
            conc = {c: 0.0 for c in SP.values()}
            for sp, val in m["fixed"].items():
                conc[SP[sp]] = val
            conc[SP[a_sp]] = clean(row[iA] * FACT[a_un])
            series, inhib = "", ""
            if m["I"]:
                i_sp, i_un = m["I"]
                lvl = clean(row[iI] * FACT[i_un])
                conc[SP[i_sp]] = lvl
                inhib = NAME[i_sp]
                series = f"{NAME[i_sp]} {lvl:g} mM"
            in_th, th_match = THESIS_MATCH[k]
            if k == "ETHSATH1" and conc["ethanol_mM"] >= 1500.0:
                in_th = "no"
                th_match = "Excluded: ETHSATH1 >= 1.5 M ethanol omitted from Gould 1988 thesis Fig. 9 (p. 81)"
            recs.append(dict(
                dataset="Gould1988_rmg", ref_id="ADH375",
                source_location=f"rmg.std block {b['title_full']}",
                experiment=k, series=series, enzyme="yeast ADH1 wild type", T_C=m["temp_C"], pH=m["pH"],
                buffer=buffer, direction={"fwd": "EtOH-ox", "rev": "AcH-red"}[m["direction"]],
                varied=NAME[a_sp], inhibitor=inhib, **conc, rate=toks[iV], rate_units=units,
                rate_scale=scale, enzyme_nN=nn, in_thesis=in_th, thesis_match=th_match,
                deleted_in_file="yes" if n in dels else "no",
                digitized="no", notes=notes))
    df = pd.DataFrame(recs)[COLS]
    return df, blocks, by_key


def validate(df, blocks, by_key):
    print(f"blocks: {len(blocks)}; included {df.experiment.nunique()}; excluded {len(EXCLUDED)}")
    # 1. row counts per block equal data rows in the file
    for k, g in df.groupby("experiment"):
        assert len(g) == len(by_key[k]["rows"]), k
    print(f"[OK] row counts match file for all included blocks; total rows {len(df)}")
    # 2. plausible ranges (mM)
    lim = {"NAD_mM": (0.01, 5), "NADH_mM": (0.0, 1.0), "acetaldehyde_mM": (0.0, 12), "ethanol_mM": (0.0, 2000)}
    for c, (lo, hi) in lim.items():
        nz = df.loc[df[c] > 0, c]
        assert nz.max() <= hi and nz.min() >= (lo if c == "NAD_mM" else 0), (c, nz.min(), nz.max())
        print(f"[OK] {c}: nonzero range {nz.min():g} - {nz.max():g}")
    assert (df.rate.astype(float) > 0).all()
    # each row must contain both substrates of its direction
    fwd = df.direction == "EtOH-ox"
    assert ((df.loc[fwd, "NAD_mM"] > 0) & (df.loc[fwd, "ethanol_mM"] > 0)).all()
    assert ((df.loc[~fwd, "NADH_mM"] > 0) & (df.loc[~fwd, "acetaldehyde_mM"] > 0)).all()
    print("[OK] every row has both substrates of its direction")
    # 3. pH 7.3 subset reproduces wild_type_rates_pH7.3.csv
    ref = pd.read_csv(REF73)
    sub = df[df.pH == 7.3]
    assert len(sub) == len(ref) == 582, (len(sub), len(ref))
    for k, r in ref.groupby("experiment", sort=False):
        s = sub[sub.experiment == k]
        assert len(s) == len(r), k
        for a, b in [("Ethanol", "ethanol_mM"), ("Acetaldehyde", "acetaldehyde_mM"), ("NAD", "NAD_mM"),
                     ("NADH", "NADH_mM"), ("v", "rate")]:
            assert np.allclose(r[a].values, s[b].astype(float).values, rtol=1e-9, atol=1e-12), (k, a)
    print(f"[OK] pH 7.3 subset ({len(sub)} rows, {sub.experiment.nunique()} blocks) matches {REF73.name} row by row")
    print("pH values:", sorted(df.pH.unique()))
    print(df.groupby("pH").agg(blocks=("experiment", "nunique"), rows=("rate", "size")).to_string())
    print("deleted_in_file = yes:", df[df.deleted_in_file == "yes"][["experiment", "source_location"]].to_string())


if __name__ == "__main__":
    df, blocks, by_key = build()
    validate(df, blocks, by_key)
    df.to_csv(OUT, index=False, encoding="utf-8")
    print(f"wrote {OUT} ({len(df)} rows)")
