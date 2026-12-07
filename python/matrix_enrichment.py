"""Build sample-level area matrices filtered by enrichment over NC controls."""

import pandas as pd


def build_enrichment_matrices(
    area_matrix: pd.DataFrame,
    control_label: str = "NC",
) -> dict[str, pd.DataFrame]:
    """Keep sample areas meeting fixed fold-change cutoffs over the maximum NC area.

    Rows without a mapped enzyme and NC rows are excluded. Missing NC peak areas
    are treated as zero; sample cells without a positive area or below the cutoff
    are left blank.
    """
    required = {"sample", "enzyme"}
    missing = required.difference(area_matrix.columns)
    if missing:
        raise ValueError(
            f"Area matrix is missing required columns for NC comparison: {sorted(missing)}"
        )

    enzyme = area_matrix["enzyme"].astype("string").str.strip().str.casefold()
    control_rows = enzyme.eq(control_label.strip().casefold()).fillna(False)
    sample_rows = enzyme.notna() & enzyme.ne("") & ~control_rows
    if not control_rows.any():
        raise ValueError(
            f"No samples mapped to enzyme '{control_label}' were found for enrichment comparison."
        )

    id_columns = ["sample", "enzyme"]
    value_columns = [column for column in area_matrix.columns if column not in id_columns]
    control_areas = area_matrix.loc[control_rows, value_columns].apply(
        pd.to_numeric, errors="coerce"
    )
    max_control_area = control_areas.max(axis=0, skipna=True).fillna(0.0)

    sample_data = area_matrix.loc[sample_rows, id_columns + value_columns].copy()
    sample_areas = sample_data[value_columns].apply(pd.to_numeric, errors="coerce")

    matrices: dict[str, pd.DataFrame] = {}
    for sheet_name, factor in (
        ("area_10x_NC", 10.0),
        ("area_5x_NC", 5.0),
        ("area_3x_NC", 3.0),
    ):
        meets_cutoff = (
            sample_areas.gt(0)
            & sample_areas.ge(max_control_area * factor, axis="columns")
        )
        matrix = sample_data.copy()
        matrix[value_columns] = sample_areas.where(meets_cutoff)
        matrices[sheet_name] = matrix.reset_index(drop=True)

    return matrices
