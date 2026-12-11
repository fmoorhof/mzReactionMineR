#!/usr/bin/env python3
"""Match mzMine features to pool substrates and export sample-level area matrices.

The script compares each feature's m/z range with substrate M+H values using a
configurable tolerance. Retention-time proximity and optional plate subpool
metadata rank candidate matches; the selected feature areas are then aggregated
per sample and substrate. It writes an Excel workbook with the area matrix and
matching details, plus optional CSV exports.
"""

# run with testpy11 conda env and not r-lsp (like for the R code)



import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Literal
from openpyxl import Workbook, load_workbook
from openpyxl.utils.dataframe import dataframe_to_rows

import pandas as pd

from matrix_enrichment import build_enrichment_matrices


META_STOP_COL = "height"  # sample columns start after this in filtered_features.csv
DEFAULT_RT_COL = "rt"
DEFAULT_POOLS_RT_COL = "Retention time"
DEFAULT_POOLS_POOL_COL = "Pool"
DEFAULT_XLSX_OUT = "data/purines/DataMatrix/out_data_matrix.xlsx"
DEFAULT_FILTERED = "data/purines/FilteredFeatureTables/EGL20261105_plate 1,5,9,13 P_full_feature_table.csv"


def _normalize_sample_key(value: str) -> str:
    """Normalize sample names so they match across different naming conventions.

    This removes common prefixes such as ``datafile.``, strips an optional Excel/R
    leading ``X`` from numeric sample names, and keeps only the filename component
    when file paths have been embedded in the column header.
    """
    s = str(value).strip()
    if s.startswith("datafile."):
        s = s[len("datafile.") :]
    # R sometimes prefixes column names that start with digits with 'X'
    if len(s) > 1 and s[0] == "X" and s[1].isdigit():
        s = s[1:]
    # keep only the filename part if paths slipped in
    s = Path(s).name
    return s


def _read_plate_subpools(
    path: Path,
    filename_col: str = "filename",
    subpool_col: str = "Subpool",
) -> dict[str, str]:
    """Read a plate metadata CSV and map sample names to subpool identifiers.

    The returned dictionary can be used to prioritize pool matches by sample
    subpool, but it also accepts name variants without extensions for convenience.
    """
    df = pd.read_csv(path, sep=";")  # bug risk: caution: adapt the separator if neeeded!!!!
    missing = [c for c in [filename_col, subpool_col] if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns in {path}: {missing}")

    out: dict[str, str] = {}
    for _, row in df.iterrows():
        fn = _normalize_sample_key(row[filename_col])
        sp = str(row[subpool_col]).strip()
        if fn and sp and sp.lower() != "nan":
            out[fn] = sp
            out[Path(fn).stem] = sp  # also allow matching without extension
    return out


def _resolve_column_name(columns: list[str], preferred: str | None, fallback_names: tuple[str, ...]) -> str:
    """Resolve a metadata column name from a few common naming variants."""
    if preferred is not None and preferred in columns:
        return preferred

    normalized = {
        "".join(ch.lower() for ch in str(c) if ch.isalnum()): c for c in columns
    }
    for name in fallback_names:
        key = "".join(ch.lower() for ch in name if ch.isalnum())
        if key in normalized:
            return normalized[key]
    raise ValueError(
        f"Could not find a suitable column for {preferred or fallback_names[0]}. "
        f"Available columns: {list(columns)}"
    )


def _read_plate_sample_lookup(
    path: Path,
    filename_col: str = "filename",
    value_col: str | None = None,
    value_name: str = "value",
) -> dict[str, str]:
    """Map sample names from the plate metadata to a single metadata value.

    This is used to add derived columns such as Enzyme number to the output area matrix.
    """
    df = pd.read_csv(path, sep=";")
    if filename_col not in df.columns:
        raise ValueError(f"Missing required filename column '{filename_col}' in {path}")

    if value_col is None:
        value_col = _resolve_column_name(
            list(df.columns),
            preferred=None,
            fallback_names=("Enzyme", "EnzymeNumber", "enzyme_number", "Enzyme number"),
        )

    if value_col not in df.columns:
        raise ValueError(
            f"Could not find the {value_name} column '{value_col}' in {path}. "
            f"Available columns: {list(df.columns)}"
        )

    out: dict[str, str] = {}
    for _, row in df.iterrows():
        sample_key = _normalize_sample_key(row[filename_col])
        value = str(row[value_col]).strip()
        if not sample_key or not value or value.lower() == "nan":
            continue
        out[sample_key] = value
        out[Path(sample_key).stem] = value
    return out


def _parse_float_series(series: pd.Series) -> pd.Series:
    """Parse a pandas series containing numbers stored as strings.

    The parser accepts empty cells, ``NA`` markers and European decimal commas,
    returning a numeric series with non-numeric values coerced to ``NaN``.
    """
    s = series.astype(str).str.strip()
    s = s.replace(["", "NA", "NaN", "nan"], pd.NA)
    s = s.str.replace(",", ".", regex=False)
    return pd.to_numeric(s, errors="coerce")


def _unique_preserve_order(values: list[str]) -> list[str]:
    """Return unique values while preserving the order of first appearance."""
    seen: set[str] = set()
    out: list[str] = []
    for v in values:
        if v not in seen:
            seen.add(v)
            out.append(v)
    return out


def _read_filtered(path: Path) -> pd.DataFrame:
    """Load and normalize the filtered feature table used for matching.

    The function validates the required m/z and retention time columns, converts
    all numeric fields to consistent float types, and identifies the sample columns
    by locating the metadata stop marker ``height``.
    """
    df = pd.read_csv(path)

    required = ["mz_range.min", "mz_range.max", "id", DEFAULT_RT_COL]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns in {path}: {missing}")

    df["mz_range.min"] = _parse_float_series(df["mz_range.min"])
    df["mz_range.max"] = _parse_float_series(df["mz_range.max"])
    df[DEFAULT_RT_COL] = _parse_float_series(df[DEFAULT_RT_COL])
    df["id"] = df["id"].astype(str)

    if META_STOP_COL not in df.columns:
        raise ValueError(
            f"Expected column '{META_STOP_COL}' in {path} to detect sample columns. "
            f"Columns are: {list(df.columns)[:15]} ..."
        )

    stop_idx = df.columns.get_loc(META_STOP_COL)
    if not isinstance(stop_idx, int):
        raise ValueError(
            f"Column '{META_STOP_COL}' appears multiple times in {path}; cannot infer sample columns reliably."
        )
    sample_cols = list(df.columns)[stop_idx + 1 :]
    if not sample_cols:
        raise ValueError(f"No sample columns found after '{META_STOP_COL}' in {path}")

    for col in sample_cols:
        df[col] = _parse_float_series(df[col])

    # Optional columns (only used for reporting in extra sheets)
    if "mz" in df.columns:
        df["mz"] = _parse_float_series(df["mz"])

    return df


def _read_pools(path: Path) -> pd.DataFrame:
    """Load the substrate pool table from the pool CSV file.

    The pools file is expected to be a semicolon-separated export with decimal
    commas, and the function normalizes the relevant columns to the formats used
    throughout the matching pipeline.
    """
    # pools.csv is semicolon-separated and uses decimal commas
    df = pd.read_csv(path, sep=";", engine="python")

    required = ["Name", "M+H"]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns in {path}: {missing}")

    keep_cols = ["Name", "M+H"]
    if DEFAULT_POOLS_RT_COL in df.columns:
        keep_cols.append(DEFAULT_POOLS_RT_COL)
    if DEFAULT_POOLS_POOL_COL in df.columns:
        keep_cols.append(DEFAULT_POOLS_POOL_COL)

    df = df[keep_cols].copy()
    df["Name"] = df["Name"].astype(str).str.strip()
    df["M+H"] = _parse_float_series(df["M+H"])
    if DEFAULT_POOLS_RT_COL in df.columns:
        df[DEFAULT_POOLS_RT_COL] = _parse_float_series(df[DEFAULT_POOLS_RT_COL])
    if DEFAULT_POOLS_POOL_COL in df.columns:
        df[DEFAULT_POOLS_POOL_COL] = df[DEFAULT_POOLS_POOL_COL].astype(str).str.strip()
    df = df.dropna(subset=["M+H"]).reset_index(drop=True)

    if df.empty:
        raise ValueError(f"No numeric M+H values parsed from {path}")

    return df


@dataclass(frozen=True)
class Match:
    """A single candidate match between one feature and one pool substrate."""

    feature_idx: int
    substrate: str
    pool_mh: float
    pool_rt: float
    feature_rt: float
    delta_rt: float
    pool: str | None


def _safe_sheet_name(name: str) -> str:
    """Sanitize a text label so it is valid as an Excel worksheet name."""
    # Excel sheet names: max 31 chars, cannot contain: : \ / ? * [ ]
    bad = [":", "\\", "/", "?", "*", "[", "]"]
    for ch in bad:
        name = name.replace(ch, "-")
    name = name.strip() or "Sheet"
    return name[:31]


def _match_features_to_pools(
    filtered: pd.DataFrame,
    pools: pd.DataFrame,
    tolerance: float,
    rt_tol: float,
    rt_col: str = DEFAULT_RT_COL,
    pools_rt_col: str = DEFAULT_POOLS_RT_COL,
) -> list[Match]:
    """Find all pool-to-feature candidate matches within the m/z tolerance.

    Retention time is not used as a hard filter; instead it is stored on each
    match so downstream code can rank and prioritize hits by closeness to the
    pool RT while still preserving m/z-only matches when needed.
    """
    # IMPORTANT: We do *not* require an RT hit. RT is used only to rank matches.
    matches: list[Match] = []

    mh_values = pools["M+H"].to_numpy()
    names = pools["Name"].to_list()
    rt_values = (
        pools[pools_rt_col].to_numpy()
        if pools_rt_col in pools.columns
        else [float("nan")] * len(pools)
    )
    pools_values = (
        pools[DEFAULT_POOLS_POOL_COL].to_list()
        if DEFAULT_POOLS_POOL_COL in pools.columns
        else [None] * len(pools)
    )

    mz_min = filtered["mz_range.min"].to_numpy()
    mz_max = filtered["mz_range.max"].to_numpy()
    feature_rt = (
        filtered[rt_col].to_numpy() if rt_col in filtered.columns else [float("nan")] * len(filtered)
    )

    for i in range(len(filtered)):
        lo = mz_min[i]
        hi = mz_max[i]
        rt_f = feature_rt[i] if i < len(feature_rt) else float("nan")
        if pd.isna(lo) or pd.isna(hi):
            continue

        lo2 = lo - tolerance
        hi2 = hi + tolerance

        for substrate, mh, rt_p, pool_code in zip(names, mh_values, rt_values, pools_values):
            if not (lo2 <= mh <= hi2):
                continue

            if not pd.isna(rt_f) and not pd.isna(rt_p):
                delta = abs(float(rt_f) - float(rt_p))
            else:
                delta = float("nan")

            matches.append(
                Match(
                    feature_idx=i,
                    substrate=substrate,
                    pool_mh=float(mh),
                    pool_rt=float(rt_p) if not pd.isna(rt_p) else float("nan"),
                    feature_rt=float(rt_f) if not pd.isna(rt_f) else float("nan"),
                    delta_rt=float(delta) if not pd.isna(delta) else float("nan"),
                    pool=pool_code,
                )
            )

    return matches


def _aggregate(values: pd.Series, how: Literal["max", "sum", "mean"]) -> float:
    """Aggregate a set of candidate feature areas using the selected strategy."""
    values = values.dropna()
    if values.empty:
        return float("nan")
    if how == "max":
        return float(values.max())
    if how == "sum":
        return float(values.sum())
    if how == "mean":
        return float(values.mean())
    raise ValueError(f"Unknown aggregation: {how}")


def build_area_matrix(
    filtered: pd.DataFrame,
    pools: pd.DataFrame,
    tolerance: float,
    rt_tol: float,
    aggregation: Literal["max", "sum", "mean"] = "max",
    include_all_substrates: bool = True,
    substrate_order: Literal["pools-file", "alphabetical", "custom"] = "pools-file",
    substrate_order_file: Path | None = None,
    rt_col: str = DEFAULT_RT_COL,
    pools_rt_col: str = DEFAULT_POOLS_RT_COL,
    sample_to_subpool: dict[str, str] | None = None,
    sample_to_enzyme: dict[str, str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build the sample-by-substrate area matrix and the matching trace table.

    Each feature is compared against pool entries by m/z tolerance, and the
    resulting matches are ranked by retention-time and subpool agreement before
    aggregation into a final per-sample/per-substrate signal value.
    """
    stop_idx = filtered.columns.get_loc(META_STOP_COL)
    if not isinstance(stop_idx, int):
        raise ValueError(
            f"Column '{META_STOP_COL}' appears multiple times in filtered table; cannot infer sample columns reliably."
        )
    sample_cols = list(filtered.columns)[stop_idx + 1 :]

    if substrate_order == "custom":
        if substrate_order_file is None:
            raise ValueError("substrate_order='custom' requires substrate_order_file")
        custom = [
            line.strip()
            for line in substrate_order_file.read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
        expected_substrates = custom
    elif substrate_order == "alphabetical":
        expected_substrates = sorted(_unique_preserve_order(pools["Name"].astype(str).tolist()))
    else:
        expected_substrates = _unique_preserve_order(pools["Name"].astype(str).tolist())

    matches = _match_features_to_pools(
        filtered=filtered,
        pools=pools,
        tolerance=tolerance,
        rt_tol=rt_tol,
        rt_col=rt_col,
        pools_rt_col=pools_rt_col,
    )
    if not matches:
        empty = pd.DataFrame(index=sample_cols)
        if include_all_substrates and expected_substrates:
            empty = empty.reindex(columns=expected_substrates)
        if sample_to_enzyme is not None:
            enzyme_col = [sample_to_enzyme.get(_normalize_sample_key(s), pd.NA) for s in sample_cols]
            empty = pd.DataFrame({"sample": sample_cols, "enzyme": enzyme_col}).merge(
                empty.reset_index().rename(columns={"index": "sample"}),
                on="sample",
                how="left",
            )
            empty = empty[["sample", "enzyme", *expected_substrates]] if expected_substrates else empty[["sample", "enzyme"]]
        else:
            empty = empty.reset_index().rename(columns={"index": "sample"})
            empty = empty[["sample", *empty.columns[1:]]]
        return empty, pd.DataFrame()

    # Long form: one row per (sample, substrate, matched feature)
    records: list[dict] = []
    for m in matches:
        row = filtered.iloc[m.feature_idx]
        feature_id = row.get("id")
        lo = row.get("mz_range.min")
        hi = row.get("mz_range.max")
        mz_feature = row.get("mz") if "mz" in filtered.columns else float("nan")

        for sample in sample_cols:
            sample_key = _normalize_sample_key(sample)
            sample_subpool = None
            if sample_to_subpool is not None:
                sample_subpool = sample_to_subpool.get(sample_key) or sample_to_subpool.get(Path(sample_key).stem)

            rt_hit = False
            if rt_tol and rt_tol > 0 and pd.notna(m.delta_rt):
                rt_hit = bool(float(m.delta_rt) <= float(rt_tol))

            pool_hit = False
            if sample_subpool is not None and m.pool is not None and str(m.pool).strip() != "":
                pool_hit = str(m.pool).strip() == str(sample_subpool).strip()

            if sample_subpool is None:
                tier = 1 if rt_hit else 2
            else:
                tier = 1 if (pool_hit and rt_hit) else 2 if pool_hit else 3 if rt_hit else 4

            if pool_hit and rt_hit:
                match_class = "mz+rt+pool"
            elif pool_hit:
                match_class = "mz+pool"
            elif rt_hit:
                match_class = "mz+rt"
            else:
                match_class = "mz"

            records.append(
                {
                    "sample": sample,
                    "substrate": m.substrate,
                    "area": row[sample],
                    "feature_id": feature_id,
                    "pool_mh": m.pool_mh,
                    "mz_range_min": lo,
                    "mz_range_max": hi,
                    "mz_feature": mz_feature,
                    "rt_feature": m.feature_rt,
                    "rt_pool": m.pool_rt,
                    "delta_rt": m.delta_rt,
                    "pool": m.pool,
                    "rt_hit": rt_hit,
                    "sample_subpool": sample_subpool,
                    "pool_hit": pool_hit if sample_subpool is not None else pd.NA,
                    "tier": tier,
                    "match_class": match_class,
                }
            )

    long_df = pd.DataFrame.from_records(records)

    # Aggregate within the *best* tier per (sample, substrate)
    best_tier = (
        long_df.groupby(["sample", "substrate"], as_index=False)
        .agg(best_tier=("tier", "min"))
    )
    tmp = long_df.merge(best_tier, on=["sample", "substrate"], how="left")
    tmp = tmp[tmp["tier"] == tmp["best_tier"]]

    grouped = (
        tmp.groupby(["sample", "substrate"], as_index=False)["area"]
        .apply(lambda s: _aggregate(s, aggregation))
    )

    matrix = grouped.pivot(index="sample", columns="substrate", values="area")
    # Preserve input order (samples as they appear in the feature table; substrates as configured)
    matrix = matrix.reindex(index=sample_cols)
    if include_all_substrates and expected_substrates:
        matrix = matrix.reindex(columns=expected_substrates)
    else:
        matrix = matrix.reindex(columns=sorted(matrix.columns.tolist()))

    matrix = matrix.reset_index().rename(columns={"index": "sample"})
    if sample_to_enzyme is not None:
        matrix.insert(1, "enzyme", [sample_to_enzyme.get(_normalize_sample_key(s), pd.NA) for s in matrix["sample"]])
        matrix = matrix[["sample", "enzyme", *[c for c in matrix.columns if c not in {"sample", "enzyme"}]]]

    return matrix, long_df


def build_info_sheets(
    long_df: pd.DataFrame,
    sample_order: list[str],
    substrate_order: list[str],
) -> dict[str, pd.DataFrame]:
    """Create metadata matrices matching the area matrix shape.

    For each sample/substrate pair, the function selects the representative
    feature from the best available match tier and pivots the metadata into one
    worksheet per field (RT, m/z range, pool, tier, etc.).
    """
    sheets: dict[str, pd.DataFrame] = {}
    if long_df.empty:
        return sheets

    # Pick a representative feature per (sample, substrate):
    #   - restrict to the best tier first (pool/rt hierarchy)
    #   - then pick the max-area feature
    tmp = long_df.dropna(subset=["area"]).copy()
    if tmp.empty:
        return sheets

    if "tier" in tmp.columns:
        min_tier = tmp.groupby(["sample", "substrate"])["tier"].transform("min")
        tmp = tmp[tmp["tier"] == min_tier]

    idx = tmp.groupby(["sample", "substrate"])["area"].idxmax()
    best = tmp.loc[idx]

    def pivot_field(field: str) -> pd.DataFrame:
        df = best.pivot(index="sample", columns="substrate", values=field)
        df = df.reindex(index=sample_order, columns=substrate_order)
        return df

    # One sheet per info field
    sheets["feature_id"] = pivot_field("feature_id")
    sheets["mz_feature"] = pivot_field("mz_feature")
    sheets["mz_range_min"] = pivot_field("mz_range_min")
    sheets["mz_range_max"] = pivot_field("mz_range_max")
    sheets["rt_feature"] = pivot_field("rt_feature")
    sheets["rt_pool"] = pivot_field("rt_pool")
    sheets["delta_rt"] = pivot_field("delta_rt")
    sheets["pool_mh"] = pivot_field("pool_mh")
    sheets["pool"] = pivot_field("pool")

    # Matching hierarchy/debugging
    if "tier" in best.columns:
        sheets["tier"] = pivot_field("tier")
    if "match_class" in best.columns:
        sheets["match_class"] = pivot_field("match_class")
    if "rt_hit" in best.columns:
        sheets["rt_hit"] = pivot_field("rt_hit")
    if "pool_hit" in best.columns:
        sheets["pool_hit"] = pivot_field("pool_hit")
    if "sample_subpool" in best.columns:
        sheets["sample_subpool"] = pivot_field("sample_subpool")

    return sheets


def write_excel_multi_sheet(
    out_xlsx: Path,
    area_matrix: pd.DataFrame,
    info_sheets: dict[str, pd.DataFrame],
    long_df: pd.DataFrame | None = None,
    enrichment_matrices: dict[str, pd.DataFrame] | None = None,
    append_existing: bool = True,
) -> None:
    """Write the area matrix plus metadata sheets to a multi-sheet Excel file."""
    out_xlsx.parent.mkdir(parents=True, exist_ok=True)

    if append_existing and out_xlsx.exists():
        wb = load_workbook(out_xlsx)
    else:
        wb = Workbook()
        # Remove default empty sheet in newly created workbooks
        if wb.sheetnames == ["Sheet"]:
            wb.remove(wb["Sheet"])

    def _append_df(df: pd.DataFrame, sheet_name: str, index: bool) -> None:
        ws = wb[sheet_name] if sheet_name in wb.sheetnames else wb.create_sheet(sheet_name)
        clean_df = df.astype(object).where(pd.notna(df), None)

        if ws.max_row <= 1 and ws.max_column <= 1 and ws.cell(1, 1).value is None:
            rows = dataframe_to_rows(clean_df, index=index, header=True)
        else:
            rows = dataframe_to_rows(clean_df, index=index, header=False)

        for row in rows:
            if any(v is not None for v in row):
                ws.append(row)

    # First sheet: append current "short" area matrix
    _append_df(area_matrix, "area", index=False)

    if enrichment_matrices is not None:
        for name, df in enrichment_matrices.items():
            _append_df(df, _safe_sheet_name(name), index=False)

    # Optional: append full long table for traceability in Excel
    if long_df is not None and not long_df.empty:
        _append_df(long_df, "matches_long", index=False)

    for name, df in info_sheets.items():
        _append_df(df, _safe_sheet_name(name), index=True)

    wb.save(out_xlsx)


def _collect_filtered_files(filtered: Path | None, filtered_dir: Path | None) -> list[Path]:
    """Return one filtered table or all CSV tables in a directory."""
    if filtered is not None:
        return [filtered]
    if filtered_dir is None:
        return [Path(DEFAULT_FILTERED)]
    if not filtered_dir.is_dir():
        raise NotADirectoryError(f"Filtered feature list directory not found: {filtered_dir}")

    files = sorted(
        (
            path
            for path in filtered_dir.iterdir()
            if path.is_file() and path.suffix.lower() == ".csv"
        ),
        key=lambda path: path.name.casefold(),
    )
    if not files:
        raise FileNotFoundError(f"No CSV filtered feature lists found in {filtered_dir}")
    return files


def _default_xlsx_path(filtered_path: Path, out_dir: Path) -> Path:
    """Name an automatic workbook after its filtered feature table."""
    return out_dir / f"{filtered_path.stem}.xlsx"


def _process_filtered_file(
    filtered_path: Path,
    enrichment_filtered_path: Path | None,
    out_xlsx: Path,
    out_csv: Path | None,
    out_long: Path | None,
    pools: pd.DataFrame,
    args: argparse.Namespace,
    sample_to_subpool: dict[str, str] | None,
    sample_to_enzyme: dict[str, str] | None,
) -> None:
    """Process one feature table and write its configured outputs."""
    filtered = _read_filtered(filtered_path)
    matrix, long_df = build_area_matrix(
        filtered=filtered,
        pools=pools,
        tolerance=args.tolerance,
        rt_tol=args.rt_tol,
        aggregation=args.aggregation,
        include_all_substrates=args.include_all_substrates,
        substrate_order=args.substrate_order,
        substrate_order_file=args.substrate_order_file,
        sample_to_subpool=sample_to_subpool,
        sample_to_enzyme=sample_to_enzyme,
    )

    enrichment_filtered_path = enrichment_filtered_path or filtered_path
    if not enrichment_filtered_path.is_file():
        raise FileNotFoundError(
            f"Enrichment input not found: {enrichment_filtered_path}. "
            "Run the R workflow to export the 3x-filtered feature table with NC samples, or pass --enrichment-filtered."
        )
    enrichment_filtered = _read_filtered(enrichment_filtered_path)
    enrichment_area_matrix, _ = build_area_matrix(
        filtered=enrichment_filtered,
        pools=pools,
        tolerance=args.tolerance,
        rt_tol=args.rt_tol,
        aggregation=args.aggregation,
        include_all_substrates=args.include_all_substrates,
        substrate_order=args.substrate_order,
        substrate_order_file=args.substrate_order_file,
        sample_to_subpool=sample_to_subpool,
        sample_to_enzyme=sample_to_enzyme,
    )
    enrichment_matrices = build_enrichment_matrices(enrichment_area_matrix)

    # Preserve explicit sample/substrate orders in all sheets.
    stop_idx = filtered.columns.get_loc(META_STOP_COL)
    if not isinstance(stop_idx, int):
        raise ValueError(
            f"Column '{META_STOP_COL}' appears multiple times in filtered table; cannot infer sample columns reliably."
        )
    sample_cols = list(filtered.columns)[stop_idx + 1 :]
    if args.substrate_order == "custom" and args.substrate_order_file is not None:
        substrate_cols = [
            line.strip()
            for line in args.substrate_order_file.read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
    elif args.substrate_order == "alphabetical":
        substrate_cols = sorted(_unique_preserve_order(pools["Name"].astype(str).tolist()))
    else:
        substrate_cols = _unique_preserve_order(pools["Name"].astype(str).tolist())

    info_sheets = build_info_sheets(
        long_df=long_df,
        sample_order=sample_cols,
        substrate_order=substrate_cols,
    )
    write_excel_multi_sheet(
        out_xlsx,
        matrix,
        info_sheets,
        long_df=long_df,
        enrichment_matrices=enrichment_matrices,
        append_existing=args.out_xlsx is not None,
    )
    print(f"Wrote Excel workbook: {out_xlsx} (area shape={matrix.shape})")

    if out_csv is not None:
        out_csv.parent.mkdir(parents=True, exist_ok=True)
        matrix.to_csv(out_csv, index=False)
        print(f"Wrote area CSV: {out_csv}")
    if out_long is not None and not long_df.empty:
        out_long.parent.mkdir(parents=True, exist_ok=True)
        long_df.to_csv(out_long, index=False)
        print(f"Wrote long CSV: {out_long} (rows={len(long_df)})")


def main() -> None:
    """Command-line entry point for matching feature tables to pool substrates."""
    parser = argparse.ArgumentParser(
        description=(
            "Match filtered mzMine feature table peaks to pool substrates by M+H. "
            "A pool entry matches a feature if pool M+H is within [mz_range.min, mz_range.max] ± tolerance. "
            "RT and plate subpool are used to rank/prioritize matches (not to drop m/z hits). "
            "Outputs the area matrix, 10x, 5x, and 3x NC-enrichment matrices, and traceability sheets."
        )
    )
    filtered_group = parser.add_mutually_exclusive_group()
    filtered_group.add_argument(
        "--filtered",
        type=Path,
        default=None,
        help="Path to one filtered feature table CSV. Defaults to the configured purines feature table.",
    )
    filtered_group.add_argument(
        "--filtered-dir",
        type=Path,
        default=None,
        help="Process every CSV directly inside this folder (not recursive), one workbook per file.",
    )
    parser.add_argument(
        "--enrichment-filtered",
        type=Path,
        default=None,
        help="Optional 3x-NC-filtered feature table retaining NC samples; defaults to the same file as --filtered. Not available with --filtered-dir.",
    )
    parser.add_argument(
        "--reference-masses",
        type=Path,
        default=Path("data/purines/2OGD Screen Purines and Aminoacid similars Masses LCMS.csv"),
        help="Path to pools.csv (semicolon-separated, decimal commas).",
    )
    parser.add_argument(
        "--tolerance",
        type=float,
        default=0.0125,
        help="Allowed absolute deviation (in m/z units). Default: 0.0125",
    )
    parser.add_argument(
        "--rt-tol",
        type=float,
        default=0.05,
        help="Allowed absolute deviation in retention time (same units as filtered 'rt', most likely minutes). Default: 0.05",
    )
    parser.add_argument(
        "--metafile",
        type=Path,
        default=Path("data/purines/Metafile screen purines_rep1.csv"),
        help="Optional plate metadata CSV (e.g. mock_data/plate5.csv) to prioritize matches by sample subpool.",
    )
    parser.add_argument(
        "--metafile-filename-col",
        type=str,
        default="filename",
        help="Column in --metafile that contains the filename (must match sample column names). Default: filename",
    )
    parser.add_argument(
        "--metafile-subpool-col",
        type=str,
        default="Subpool",
        help="Column in --metafile that contains the subpool code. Default: Subpool",
    )
    parser.add_argument(
        "--metafile-enzyme-col",
        type=str,
        default=None,
        help="Column in --metafile that contains the enzyme number. If omitted, the script tries common names like Enzyme, Enzyme number, or EnzymeNumber.",
    )
    parser.add_argument(
        "--pool",
        type=str,
        default=None,
        help="Optional pool code to filter pools.csv (matches the 'Pool' column).",
    )
    parser.add_argument(
        "--include-all-substrates",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Ensure output matrix has a fixed substrate column set (fills missing with NaN). Default: enabled.",
    )
    parser.add_argument(
        "--substrate-order",
        choices=["pools-file", "alphabetical", "custom"],
        default="pools-file",
        help="Column order for substrates in the output matrix.",
    )
    parser.add_argument(
        "--substrate-order-file",
        type=Path,
        default=None,
        help="If --substrate-order custom: path to a text file with one substrate name per line.",
    )
    parser.add_argument(
        "--aggregation",
        choices=["max", "sum", "mean"],
        default="max",
        help="How to combine multiple matching features per (sample, substrate).",
    )
    parser.add_argument(
        "--out-xlsx",
        type=Path,
        default=None,
        help="Explicit output XLSX path for a single input. By default, output is named after the input CSV in --out-dir.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path(DEFAULT_XLSX_OUT).parent,
        help="Directory for automatically named XLSX outputs. Default: data/purines/DataMatrix.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="(Optional) Output CSV path for the sample×substrate area matrix.",
    )
    parser.add_argument(
        "--out-long",
        type=Path,
        default=None,
        help="(Optional) Output CSV path for the long match table (traceability).",
    )

    args = parser.parse_args()
    filtered_files = _collect_filtered_files(args.filtered, args.filtered_dir)
    batch_mode = args.filtered_dir is not None
    if batch_mode and args.out_xlsx is not None:
        parser.error("--out-xlsx cannot be used with --filtered-dir; use --out-dir instead.")
    if batch_mode and args.enrichment_filtered is not None:
        parser.error("--enrichment-filtered cannot be used with --filtered-dir; each input file is used.")
    if batch_mode and (args.out is not None or args.out_long is not None):
        parser.error("--out and --out-long cannot be used with --filtered-dir.")

    output_paths = [
        args.out_xlsx or _default_xlsx_path(filtered_path, args.out_dir)
        for filtered_path in filtered_files
    ]
    if len(set(output_paths)) != len(output_paths):
        parser.error("Input files produce duplicate output names; use separate input folders.")

    pools = _read_pools(args.reference_masses)

    sample_to_subpool = None
    sample_to_enzyme = None
    if args.metafile is not None:
        sample_to_subpool = _read_plate_subpools(
            args.metafile,
            filename_col=args.metafile_filename_col,
            subpool_col=args.metafile_subpool_col,
        )
        sample_to_enzyme = _read_plate_sample_lookup(
            args.metafile,
            filename_col=args.metafile_filename_col,
            value_col=args.metafile_enzyme_col,
            value_name="enzyme",
        )

    if args.pool is not None:
        if DEFAULT_POOLS_POOL_COL not in pools.columns:
            raise ValueError(
                f"--pool was provided but pools.csv has no column '{DEFAULT_POOLS_POOL_COL}'."
            )
        pools = pools[pools[DEFAULT_POOLS_POOL_COL] == args.pool].reset_index(drop=True)
        if pools.empty:
            raise ValueError(f"No pools rows matched --pool {args.pool!r}")

    for filtered_path, out_xlsx in zip(filtered_files, output_paths):
        _process_filtered_file(
            filtered_path=filtered_path,
            enrichment_filtered_path=args.enrichment_filtered,
            out_xlsx=out_xlsx,
            out_csv=args.out,
            out_long=args.out_long,
            pools=pools,
            args=args,
            sample_to_subpool=sample_to_subpool,
            sample_to_enzyme=sample_to_enzyme,
        )


if __name__ == "__main__":
    main()
