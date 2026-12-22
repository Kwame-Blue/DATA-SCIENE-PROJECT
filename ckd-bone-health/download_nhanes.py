"""Download and merge NHANES files for the eGFR vs femoral BMD project.

"""
from pathlib import Path
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd

RAW = Path("data/raw")
BASE = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public"

# (label, start-year folder, file suffix, years of data the cycle represents).
# The 2017-Mar 2020 pre-pandemic file uses a "P_" prefix and replaces the
# 2017-18 cycle (do not use both). The 3.2 years value is to be verified in
# the NHANES weighting guidance.
CYCLES = [
    ("2005-06", 2005, "_D", 2.0),
    ("2007-08", 2007, "_E", 2.0),
    ("2009-10", 2009, "_F", 2.0),
    ("2013-14", 2013, "_H", 2.0),
    ("2017-20", 2017, None, 3.2),
]

# Component -> base file name.
COMPONENTS = {
    "demo": "DEMO",      # age, sex, race, survey design and weights
    "bmx": "BMX",        # BMI
    "biopro": "BIOPRO",  # serum creatinine (LBXSCR)
    "femur": "DXXFEM",   # femoral BMD
}

# Columns kept from the merged files. Weight columns are handled separately
# because the name differs between cycles.
KEEP = ["SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "BMXBMI",
        "LBXSCR", "DXXNKBMD", "DXXOFBMD", "SDMVPSU", "SDMVSTRA"]
WEIGHT_COLS = ["WTMEC2YR", "WTMECPRP"]  # 2-year cycles / 2017-20 file

# Columns that must exist in every cycle, otherwise stop with a clear error.
REQUIRED = ["RIDAGEYR", "RIAGENDR", "LBXSCR", "DXXNKBMD"]


def fetch_xpt(year: int, stem: str) -> pd.DataFrame:
    """Download one XPT file once, then read it from the local cache."""
    RAW.mkdir(parents=True, exist_ok=True)
    path = RAW / f"{year}_{stem}.xpt"
    if not path.exists():
        url = f"{BASE}/{year}/DataFiles/{stem}.xpt"
        req = Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urlopen(req) as resp:
            path.write_bytes(resp.read())
    return pd.read_sas(path, format="xport")


def load_cycle(label: str, year: int, suffix: str | None, years: float) -> pd.DataFrame:
    frames = []
    for base in COMPONENTS.values():
        stem = f"P_{base}" if suffix is None else f"{base}{suffix}"
        frames.append(fetch_xpt(year, stem).set_index("SEQN"))
    # inner join: keep only participants present in every component
    df = pd.concat(frames, axis=1, join="inner").copy()
    df = df.loc[:, ~df.columns.duplicated()].reset_index()

    # keep only the needed columns (and copy, which defragments the frame)
    wanted = KEEP + [c for c in WEIGHT_COLS if c in df.columns]
    df = df[[c for c in wanted if c in df.columns]].copy()

    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        raise KeyError(f"{label}: missing columns {missing}. Check the codebook.")

    df["cycle"] = label
    df["cycle_years"] = years
    return df


def ckd_epi_2021(scr_mg_dl: pd.Series, age: pd.Series, female: pd.Series) -> pd.Series:
    """CKD-EPI 2021 creatinine equation (race-free), mL/min/1.73 m2."""
    kappa = np.where(female, 0.7, 0.9)
    alpha = np.where(female, -0.241, -0.302)
    ratio = scr_mg_dl / kappa
    egfr = (
        142
        * np.minimum(ratio, 1) ** alpha
        * np.maximum(ratio, 1) ** -1.200
        * 0.9938 ** age
        * np.where(female, 1.012, 1.0)
    )
    return pd.Series(egfr, index=scr_mg_dl.index)


def build_dataset() -> pd.DataFrame:
    df = pd.concat([load_cycle(*c) for c in CYCLES], ignore_index=True).copy()
    df["female"] = df["RIAGENDR"] == 2

  
    df["egfr"] = ckd_epi_2021(df["LBXSCR"], df["RIDAGEYR"], df["female"])


    base_wt = df["WTMECPRP"].where(df["cycle"] == "2017-20", df["WTMEC2YR"])
    total_years = sum(c[3] for c in CYCLES)
    df["wt_combined"] = base_wt * df["cycle_years"] / total_years
    return df


def analysis_sample(df: pd.DataFrame, bmd: str = "DXXNKBMD", min_age: int = 50) -> pd.DataFrame:
    """Adults with valid BMD and eGFR, aged min_age and over."""
    mask = df[bmd].notna() & df["egfr"].notna() & (df["RIDAGEYR"] >= min_age)
    return df[mask].copy()


if __name__ == "__main__":
    data = build_dataset()
    print(data.shape)
    print(data.columns.tolist())
    print(data.groupby("cycle").size())
    sample = analysis_sample(data)
    print(len(sample))
    print(pd.cut(sample["egfr"], [0, 30, 45, 60, 90, 300], right=False)
            .value_counts().sort_index())