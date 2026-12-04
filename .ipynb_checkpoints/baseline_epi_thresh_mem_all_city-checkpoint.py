#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Author: Juliane Oliveira
Affiliation: CIDACS / FIOCRUZ

AESOP – Moving Epidemic Method (MEM)
Step 2: Compute baselines and epidemic thresholds per municipality

This script:
- loads municipal-level surveillance data,
- loads the selected seasonal definition and delta per municipality,
- applies the MEM to estimate epidemic periods,
- computes baselines and intensity thresholds,
- and saves the final MEM outputs.

"""

# ============================================================
# Imports
# ============================================================

import numpy as np
import pandas as pd

from datetime import datetime
from pathlib import Path
import re

import functions_mem as fm

# ============================================================
# Configuration
# ============================================================

#DATA_PATH = "/opt/storage/shared/aesop/aesop_shared/ensamble_modelling"
#INPUT_DATA_FILE = "aesop_2026_01_21_mun.parquet"
#SEASON_KEY_FILE = "def_sea_MEM_out_27_01_2026.parquet"

VIS_DIR = Path("/opt/storage/refined/aesop/visualization")

# date codes -> regex with the same shape
_DATE_REGEX = {"%Y": r"\d{4}", "%m": r"\d{2}", "%d": r"\d{2}"}


def latest_dated_file(
    directory: Path,
    prefix: str,
    suffix: str,
    date_format: str,
) -> tuple[Path, date]:
    """Return (path, date) of the file '<prefix><date><suffix>' with the latest date in its name."""
    date_regex = re.escape(date_format)
    for code, rx in _DATE_REGEX.items():
        date_regex = date_regex.replace(re.escape(code), rx)
    pattern = re.compile(rf"^{re.escape(prefix)}({date_regex}){re.escape(suffix)}$")

    candidates = []
    for p in Path(directory).glob(f"{prefix}*{suffix}"):
        m = pattern.match(p.name)
        if not m:
            continue
        try:
            candidates.append((datetime.strptime(m.group(1), date_format).date(), p))
        except ValueError:
            continue  # impossible date, e.g. 2026_13_40

    if not candidates:
        raise FileNotFoundError(f"No {prefix}<{date_format}>{suffix} files found in {directory}")

    file_date, path = max(candidates)
    print(f"Using {path.name} ({file_date:%Y-%m-%d})")
    return path, file_date


# Visualization data: aesop_YYYY_MM_DD_mun.parquet
DATA_PATH, data_date = latest_dated_file(VIS_DIR, "aesop_", "_mun.parquet", "%Y_%m_%d")

# Season definition (def_sea output): def_sea_MEM_out_DD_MM_YYYY.parquet
SEA_PATH, sea_date = latest_dated_file(VIS_DIR, "def_sea_MEM_out_", ".parquet", "%d_%m_%Y")

if sea_date < data_date:
    print(f"Note: season definition ({sea_date}) is older than the data ({data_date}).")

OUTPUT_PREFIX = "mem_output"

# Seasons used to estimate baselines and thresholds
SEASONS_FOR_BASELINE = [2022, 2023, 2024, 2025]

# Columns required for MEM processing
COLUMNS_TO_KEEP = [
    "co_uf",
    "nm_uf",
    "nm_municipio",
    "co_ibge",
    "epiyear",
    "epiweek",
    "year_week",
    "atend_totais",
    "atend_ivas",
    "ra_atend_ivas",
    "ra_atend_ivas_ma",
]


# ============================================================
# Load data
# ============================================================

#df = pd.read_parquet(Path(DATA_PATH) / INPUT_DATA_FILE)
#sea_key = pd.read_parquet(Path(DATA_PATH) / SEASON_KEY_FILE)

df = pd.read_parquet(DATA_PATH)
sea_key = pd.read_parquet(SEA_PATH)

df = df[COLUMNS_TO_KEEP]


# ============================================================
# Run MEM: baselines and thresholds per municipality
# ============================================================

results = []

for co_ibge in df.co_ibge.unique():

    # --------------------------------------------------------
    # Retrieve selected season definition and delta
    # --------------------------------------------------------
    row = sea_key.loc[sea_key.co_ibge == co_ibge].head(1)

    if row.empty:
        print(f"⚠️ No season/delta found for municipality {co_ibge}")
        continue

    # Extract week number from strings like "season_w42", "season_w32", "season_w0"
    week_start_seas = int(
        row["season_def"]
        .str.extract(r"w(\d+)")
        .iloc[0, 0]
    )

    delta_used = row["delta_used"].iloc[0]

    # --------------------------------------------------------
    # Prepare municipal time series
    # --------------------------------------------------------
    set_muni = df[df.co_ibge == co_ibge].copy()

    # Smooth ILI/IVAS series using 4-week moving average
    set_muni["atend_ivas_ma"] = (
        set_muni["atend_ivas"]
        .rolling(window=4, min_periods=1)
        .mean()
    )

    # --------------------------------------------------------
    # Define season variable
    # --------------------------------------------------------
    # If week_start_seas == 0, use calendar epidemiological year
    if week_start_seas == 0:
        col_year = "epiyear"
    else:
        set_muni = fm.add_sea(set_muni, n_week=week_start_seas)
        col_year = f"season_w{week_start_seas}"

    # --------------------------------------------------------
    # Run MEM to identify epidemic periods
    # --------------------------------------------------------
    summary, details = fm.mem_epidemic_period(
        set_muni,
        col_year=col_year,
        col_series="atend_ivas_ma",
        delta=delta_used,
    )

    # --------------------------------------------------------
    # Compute baselines and intensity thresholds
    # --------------------------------------------------------
    (
        baseline,
        post_baseline,
        epidemic_threshold,
        post_threshold,
        df_thresholds_intensity,
    ) = fm.baseline_thresholds(
        set_muni,
        summary,
        lst_sea=SEASONS_FOR_BASELINE,
        value_col="atend_ivas",
        col_year=col_year,
        col_week="epiweek",
    )

    # --------------------------------------------------------
    # Store results
    # --------------------------------------------------------
    summary = summary.assign(
        co_ibge=co_ibge,
        week_start_seas=week_start_seas,
        col_year_str=col_year,
        baseline=baseline,
        post_baseline=post_baseline,
        epidemic_threshold=epidemic_threshold,
        post_threshold=post_threshold,
        low_level=df_thresholds_intensity.value.iloc[0],
        medium_level=df_thresholds_intensity.value.iloc[1],
        high_level=df_thresholds_intensity.value.iloc[2],
    )

    results.append(summary)


# ============================================================
# Save output
# ============================================================

final = pd.concat(results, ignore_index=True)

out_file = (
    Path(DATA_PATH)
    / f"{OUTPUT_PREFIX}_{datetime.now():%d_%m_%Y}.parquet"
)

final.to_parquet(out_file)

print(f"Saved MEM output to: {out_file}")
print(f"Number of municipalities processed: {final.co_ibge.nunique()}")






