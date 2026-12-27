import pandas as pd
COMPLEX_ID = 'complex_multidata_id'
PROTEIN_ID = 'protein_multidata_id'


def get_involved_complex_composition_from_protein(proteins: pd.DataFrame,
                                                  complex_compositions: pd.DataFrame) -> pd.DataFrame:
    """
    Returns a table of complex with all proteins declared in proteins.
    """
    multidata_protein = set(proteins.index)

    complex_counts_filtered = complex_compositions[
        complex_compositions['protein_multidata_id'].isin(multidata_protein)
    ]

    if complex_counts_filtered.empty:
        return pd.DataFrame(columns=complex_compositions.columns)

    counts_per_complex = complex_counts_filtered.groupby(COMPLEX_ID)[PROTEIN_ID].transform('size')
    complex_composition_complete = complex_counts_filtered[
        counts_per_complex >= complex_counts_filtered['total_protein']
    ]

    return complex_composition_complete


# Return a dict mapping complex_id to an array of row numbers within counts that correspond to
# the ids of its constituent proteins
def map_complex_to_protein_row_ids(complex_composition: pd.DataFrame, counts: pd.DataFrame) -> dict:
    complex_to_protein_row_ids = {}
    if not complex_composition.empty:
        row_lookup = {mid: idx for idx, mid in enumerate(counts.index)}
        for complex_id, grp in complex_composition.groupby(COMPLEX_ID):
            complex_to_protein_row_ids[complex_id] = [row_lookup[x] for x in grp[PROTEIN_ID].values]
    return complex_to_protein_row_ids
