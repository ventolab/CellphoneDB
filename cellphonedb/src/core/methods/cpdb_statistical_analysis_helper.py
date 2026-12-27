from typing import Tuple, Optional
from functools import partial
from multiprocessing.pool import Pool
import pandas as pd
import numpy as np
from scipy import sparse
from cellphonedb.src.core.core_logger import core_logger
from cellphonedb.src.core.models.complex import complex_helper
from tqdm.std import tqdm


def _aggregate_cluster_means(codes: np.ndarray, values: np.ndarray, n_clusters: int) -> np.ndarray:
    """Compute per-cluster mean along axis=1 (genes x cells -> genes x clusters) via sparse SpMM."""
    n_cells = len(codes)
    counts_per_cluster = np.bincount(codes, minlength=n_clusters).astype(np.float32)
    inv_counts = np.divide(1.0, counts_per_cluster, out=np.zeros_like(counts_per_cluster), where=counts_per_cluster > 0)
    M = sparse.csr_matrix(
        (inv_counts[codes], (np.arange(n_cells, dtype=np.int32), codes)),
        shape=(n_cells, n_clusters),
        dtype=np.float32,
    )
    return np.asarray(values @ M, dtype=np.float32)


def _benjamini_hochberg(pvals: np.ndarray) -> np.ndarray:
    """Compute Benjamini-Hochberg FDR-adjusted q-values for a 1D array of p-values."""
    n = len(pvals)
    if n == 0:
        return np.array([], dtype=np.float64)
    order = np.argsort(pvals, kind='mergesort')
    ranked_p = pvals[order].astype(np.float64)
    ranks = np.arange(1, n + 1, dtype=np.float64)
    q_ranked = ranked_p * (n / ranks)
    q_ranked = np.minimum.accumulate(q_ranked[::-1])[::-1]
    q_ranked = np.clip(q_ranked, 0.0, 1.0)
    qvals = np.empty(n, dtype=np.float64)
    qvals[order] = q_ranked
    return qvals


def get_significant_means(real_mean_analysis: pd.DataFrame,
                          result_percent: pd.DataFrame,
                          min_significant_mean: float = None) -> pd.DataFrame:
    """
    Get the significant means for gene1_gene2|cluster1_cluster2.

    For statistical_analysis `min_significant_mean` needs to be provided
    and if `result_percent > min_significant_mean` then sets the value to
    NaN otherwise uses the mean.
    For analysis and degs analysis `min_significant_mean` is NOT provided
    and uses `result_percent == 0` to set NaN, otherwise uses the mean.

    Parameters
    ----------
    real_mean_analysis : pd.DataFrame
        Mean results for each gene|cluster combination
    result_percent : pd.DataFrame
        Percent results for each gene|cluster combination
    min_significant_mean : float,optional
        Filter value for result_percent, it's used for statistical_analysis
        but it should be 0 for Non-statistical and DEGs analysis.

    Example
    -------
    INPUT:

    real mean
                cluster1    cluster2    cluster
    ensembl1    0.1         1.0         2.0
    ensembl2    2.0         0.1         0.2
    ensembl3    0.3         0.0         0.5

    result percent

                cluster1    cluster2    cluster
    ensembl1    0.0         1.0         1.0
    ensembl2    0.04        0.03        0.62
    ensembl3    0.3         0.55        0.02

    min_significant_mean = 0.05

    RESULT:

                cluster1    cluster2    cluster
    ensembl1    0.1         NaN         NaN
    ensembl2    2.0         0.1         NaN
    ensembl3    NaN         NaN         0.5

    Returns
    -------
    pd.DataFrame
        Significant means data frame. Columns are cluster interactions (cluster1|cluster2)
        and rows are NaN if there is no significant interaction or the mean value of the
        interaction if it is a significant interaction.
    """
    significant_means = real_mean_analysis.values.copy()
    if min_significant_mean:
        mask = result_percent > min_significant_mean
    else:
        mask = result_percent == 0
    significant_means[mask] = np.nan
    return pd.DataFrame(significant_means,
                        index=real_mean_analysis.index,
                        columns=real_mean_analysis.columns)


def shuffle_meta(meta: pd.DataFrame, rng: Optional[np.random.Generator] = None) -> pd.DataFrame:
    """
    Permutes the cell_type labels randomly using an explicit numpy Generator when provided.
    """
    meta_copy = meta.copy()
    if rng is None:
        rng = np.random.default_rng()
    vals = meta_copy['cell_type'].to_numpy(copy=True)
    rng.shuffle(vals)
    meta_copy['cell_type'] = vals
    return meta_copy


def build_clusters(meta: pd.DataFrame,
                   counts: pd.DataFrame,
                   complex_to_protein_row_ids: dict,
                   skip_percent: bool) -> dict:
    """
    Builds a cluster structure and calculates the means values.

    This method builds the means and percent values for each cluster and stores
    the results in a dictionary with the following keys: 'names', 'means' and
    'percents'.

    Parameters
    ----------
    meta: pd.DataFrame
        Meta data.
    counts: pd.DataFrame
        Counts data
    complex_composition: pd.DataFrame
        Complex data.
    skip_percent: bool
        Aggregate means by cell types:
            - True for statistical analysis
            - False for non-statistical and DEGs analysis
    Returns
    -------
    dict: Dictionary containing the following:
        - names: cluster names
        - means: cluster means
        - percents: cluster percents
    """

    CELL_TYPE = 'cell_type'

    meta[CELL_TYPE] = meta[CELL_TYPE].astype('category')
    cluster_names = meta[CELL_TYPE].cat.categories
    codes = meta[CELL_TYPE].cat.codes.to_numpy(dtype=np.int32)
    n_clusters = len(cluster_names)
    counts_vals = np.asarray(counts.values, dtype=np.float32)

    cluster_means = pd.DataFrame(
        _aggregate_cluster_means(codes, counts_vals, n_clusters),
        index=counts.index,
        columns=cluster_names.to_list()
    )
    if not skip_percent:
        cluster_pcts = pd.DataFrame(
            _aggregate_cluster_means(codes, (counts_vals > 0).astype(np.float32), n_clusters),
            index=counts.index,
            columns=cluster_names.to_list()
        )
    else:
        cluster_pcts = pd.DataFrame(index=counts.index, columns=cluster_names.to_list())

    # Complex genes cluster counts
    if complex_to_protein_row_ids:
        cluster_means_x = cluster_means.values
        complex_cluster_means = pd.DataFrame(
            {complex_id: cluster_means_x[protein_row_ids].min(axis=0)
             for complex_id, protein_row_ids in complex_to_protein_row_ids.items()},
            index=cluster_means.columns
        ).T
        cluster_means = pd.concat([cluster_means, complex_cluster_means])
        cluster_pcts_x = cluster_pcts.values
        if not skip_percent:
            complex_cluster_pcts = pd.DataFrame(
                {complex_id: cluster_pcts_x[protein_row_ids].min(axis=0)
                 for complex_id, protein_row_ids in complex_to_protein_row_ids.items()},
                index=cluster_pcts.columns
            ).T
            cluster_pcts = pd.concat([cluster_pcts, complex_cluster_pcts])
    return {'names': cluster_names, 'means': cluster_means, 'percents': cluster_pcts}


def filter_counts_by_interactions(counts: pd.DataFrame,
                                  interactions: pd.DataFrame) -> pd.DataFrame:
    """
    Removes counts if is not defined in interactions components
    """
    multidata_genes_ids = pd.concat([interactions['multidata_1_id'],
                                     interactions['multidata_2_id']]).drop_duplicates().tolist()

    counts_filtered = counts.filter(multidata_genes_ids, axis=0)

    return counts_filtered


def filter_empty_cluster_counts(counts: pd.DataFrame) -> pd.DataFrame:
    """
    Remove count with all values to zero
    """
    if counts.empty:
        return counts

    row_sums = np.asarray(counts.values).sum(axis=1)
    return counts.loc[row_sums > 0]


def mean_pvalue_result_build(real_mean_analysis: pd.DataFrame, result_percent: pd.DataFrame,
                             interactions_data_result: pd.DataFrame) -> pd.DataFrame:
    """
    Merges the pvalues and means in one table
    """
    mean_pvalue_result = pd.DataFrame(index=real_mean_analysis.index)
    for interaction_cluster in real_mean_analysis.columns.values:
        mean_pvalue_result[interaction_cluster] = real_mean_analysis[interaction_cluster].astype(str).str.cat(
            result_percent[interaction_cluster].astype(str), sep=' | ')

    mean_pvalue_result = pd.concat([interactions_data_result, mean_pvalue_result], axis=1, join='inner', sort=False)

    return mean_pvalue_result


def get_cluster_combinations(cluster_names: np.array, microenvs: pd.DataFrame = pd.DataFrame()) -> np.array:
    """
    Calculates and sorts combinations of clusters.

    Generates all possible combinations between the `cluster_names` provided.
    Combinations include each cluster with itself.
    If `microenvs` is provided then the combinations are limited to the
    clusters within each microenvironment as specified.

    Parameters
    ----------
    cluster_names: np.array
        Array of cluster names.
    microenvs: pd.DataFrame
        Microenvironments data.

    Example
    -------
    INPUT
    cluster_names = ['cluster1', 'cluster2', 'cluster3']

    RESULT
    [('cluster1','cluster1'),('cluster1','cluster2'),('cluster1','cluster3'),
     ('cluster2','cluster1'),('cluster2','cluster2'),('cluster2','cluster3'),
     ('cluster3','cluster1'),('cluster3','cluster2'),('cluster3','cluster3')]

    if microenvironments are provided combinations are performed only within each microenv

    INPUT
    cluster_names = ['cluster1', 'cluster2', 'cluster3']
    microenvs = [
        ('cluster1', 'env1'),
        ('cluster2', 'env1'),
        ('cluster3', 'env2')]

    RESULT
    [('cluster1','cluster1'),('cluster1','cluster2'),
     ('cluster2','cluster1'),('cluster2','cluster2'),
     ('cluster3','cluster3')]

    Returns
    -------
    np.array
        An array of arrays representing cluster combinations. Each inner array
        represents the combination of two clusters.
    """
    result = np.array([])
    if microenvs.empty:
        result = np.array(np.meshgrid(cluster_names.values, cluster_names.values)).T.reshape(-1, 2)
    else:
        core_logger.info('Limiting cluster combinations using microenvironments')
        cluster_combinations = []
        for me in microenvs["microenvironment"].unique():
            me_cell_types = microenvs[microenvs["microenvironment"] == me]["cell_type"]
            combinations = np.array(np.meshgrid(me_cell_types, me_cell_types))
            cluster_combinations.extend(combinations.T.reshape(-1, 2))
        result = pd.DataFrame(cluster_combinations).drop_duplicates().to_numpy()
    core_logger.debug(f'Using {len(result)} cluster combinations for analysis')
    return result


def build_result_matrix(interactions: pd.DataFrame, cluster_combinations: list, separator: str) -> pd.DataFrame:
    """
    builds an empty cluster matrix to fill it later
    """
    columns = []

    for cluster_interaction in cluster_combinations:
        columns.append('{}{}{}'.format(cluster_interaction[0], separator, cluster_interaction[1]))

    result = pd.DataFrame(index=interactions.index, columns=columns, dtype=float)

    return result


def mean_analysis(interactions: pd.DataFrame,
                  clusters: dict,
                  cluster_combinations: list,
                  separator: str) -> pd.DataFrame:
    """
    Calculates the mean for the list of interactions and for each cluster

    Based on the interactions from CellPhoneDB database (gene1|gene2) and each
    cluster means (gene|cluster) this method calculates the mean of an interaction
    (gene1|gene2) and a cluster combination (cluster1|cluster2). When any of the
    values is 0, the result is set to 0, otherwise the mean is used. The following
    expression is used to get the result `(x > 0) * (y > 0) * (x + y) / 2` where
    `x = mean(gene1|cluster1)` and `y = mean(gene2|cluster2)` and the output is
    expected to be mean(gene1|gene2, cluster1|cluster2).


    Parameters
    ----------
    interactions: pd.DataFrame
        Interactions from CellPhoneDB database. Gene names will be taken from
        here and interpret as 'multidata_1_id' for gene1 and 'multidata_2_id'
        for gene2.
    clusters: dict
        Clusters information. 'means' key will be used to get the means of a
        gene/cluster combination/
    cluster_combinations: list
        List of cluster interactions obtained from the combination of the cluster
        names and possibly filtered using microenvironments.
    separator: str
        Character to use as a separator when joining cluster as column names.


    Example
    ----------
        cluster_means
                   cluster1    cluster2    cluster3
        ensembl1     0.0         0.2         0.3
        ensembl2     0.4         0.5         0.6
        ensembl3     0.7         0.0         0.9

        interactions:

        ensembl1,ensembl2
        ensembl2,ensembl3

        RESULT:
                              cluster1_cluster1   cluster1_cluster2   ...   cluster3_cluster2   cluster3_cluster3
        ensembl1_ensembl2     mean(0.0,0.4)*      mean(0.0,0.5)*            mean(0.3,0.5)       mean(0.3,0.6)
        ensembl2_ensembl3     mean(0.4,0.7)       mean(0.4,0.0)*            mean(0.6,0.0)*      mean(0.6,0.9)


        results with * are 0 because one of both components is 0.

    Returns
    -------
    DataFrame
        A DataFrame where each column is a cluster combination (cluster1|cluster2)
        and each row represents an interaction (gene1|gene2). Values are the mean
        for that interaction and that cluster combination.
    """
    GENE_ID1 = 'multidata_1_id'
    GENE_ID2 = 'multidata_2_id'

    cluster1_names = cluster_combinations[:, 0]
    cluster2_names = cluster_combinations[:, 1]
    gene1_ids = interactions[GENE_ID1].values
    gene2_ids = interactions[GENE_ID2].values

    x = clusters['means'].loc[gene1_ids, cluster1_names].values
    y = clusters['means'].loc[gene2_ids, cluster2_names].values

    result = pd.DataFrame(
        (x > 0) * (y > 0) * (x + y) / 2,
        index=interactions.index,
        columns=(pd.Series(cluster1_names) + separator + pd.Series(cluster2_names)).values)

    return result


def percent_analysis(clusters: dict,
                     threshold: float,
                     interactions: pd.DataFrame,
                     cluster_combinations: list,
                     separator: str) -> (pd.DataFrame, pd.DataFrame):
    """
    Calculates the percents for cluster interactions and for each gene
    interaction.

    This method builds a gene1|gene2,cluster1|cluster2 table of percent values.
    As the first step, calculates the percents for each gene|cluster. The cluster
    percent is 0 if the number of positive cluster cells divided by total of
    cluster cells is greater than threshold and 1 if not. If one of both is NOT 0
    then sets the value to 0 else sets the value to 1. Then it calculates the
    percent value of the interaction.

    Parameters
    ----------
    clusters: dict
        Clusters information. 'percents' key will be used to get the percent of a
        gene/cell combination.
    threshold: float
        Cutoff value for percentages (number of positive clusters cells divided
        by total of cluster cells). All values above this one will be set to 0
        and all below will be set to 1. The following expression is used to
        apply this rule: `((x > threshold) * (y > threshold)).astype(int)
    interactions: pd.DataFrame
        Interactions from CellPhoneDB database. Gene names will be taken from
        here and interpret as 'multidata_1_id' for gene1 and 'multidata_2_id'
        for gene2.
    cluster_combinations: list
        A list of cluster interactions obtained from the combination of the cluster
        names and possibly filtered using microenvironments.
    separator: str
        Character to use as a separator when joining cluster as column names.


    Example
    ----------
        INPUT:

        threshold = 0.1
        cluster1 = cell1,cell2
        cluster2 = cell3

                     cell1       cell2      cell3
        ensembl1     0.0         0.6         0.3
        ensembl2     0.1         0.05        0.06
        ensembl3     0.0         0.0         0.9

        interactions:

        ensembl1,ensembl2
        ensembl1,ensembl3


        (after percents calculation)

                     cluster1    cluster2
        ensembl1     0           0
        ensembl2     1           1
        ensembl3     1           0

        RESULT:
                            cluster1_cluster1   cluster1_cluster2   cluster2_cluster1   cluster2_cluster2
        ensembl1_ensembl2   (0,1)-> 0           (0,1)-> 0           (0,1)->0            (0,1)->0
        ensembl1_ensembl3   (0,1)-> 0           (0,0)-> 1           (0,1)->0            (0,0)->1


    Returns
    ----------
    pd.DataFrame:
        A DataFrame where each column is a cluster combination (cluster1|cluster2)
        and each row represents an interaction (gene1|gene2). Values are the percent
        values calculated for each interaction and cluster combination.
    """
    GENE_ID1 = 'multidata_1_id'
    GENE_ID2 = 'multidata_2_id'

    cluster1_names = cluster_combinations[:, 0]
    cluster2_names = cluster_combinations[:, 1]
    gene1_ids = interactions[GENE_ID1].values
    gene2_ids = interactions[GENE_ID2].values

    x = clusters['percents'].loc[gene1_ids, cluster1_names].values
    y = clusters['percents'].loc[gene2_ids, cluster2_names].values

    result = pd.DataFrame(
        ((x > threshold) * (y > threshold)).astype(int),
        index=interactions.index,
        columns=(pd.Series(cluster1_names) + separator + pd.Series(cluster2_names)).values)

    return result


def _prepare_permutation_arrays(meta: pd.DataFrame,
                                counts: pd.DataFrame,
                                interactions: pd.DataFrame,
                                cluster_combinations: np.ndarray,
                                complex_to_protein_ids: dict,
                                real_mean_analysis: pd.DataFrame) -> dict:
    """Precompute pure-NumPy index mappings once so permutation iterations avoid pandas overhead."""
    cat = meta['cell_type'].astype('category')
    cluster_names = list(cat.cat.categories)
    ct_to_col = {name: i for i, name in enumerate(cluster_names)}
    codes = cat.cat.codes.to_numpy(dtype=np.int32)
    n_clusters = len(cluster_names)

    counts_arr = np.asarray(counts.values, dtype=np.float32)
    n_simple = counts_arr.shape[0]
    row_lookup = {mid: idx for idx, mid in enumerate(counts.index)}

    complex_ids = list(complex_to_protein_ids.keys())
    complex_row_specs = []
    for offset, cid in enumerate(complex_ids):
        row_lookup[cid] = n_simple + offset
        complex_row_specs.append(np.asarray(complex_to_protein_ids[cid], dtype=np.int32))

    gene1_idx = np.asarray([row_lookup[mid] for mid in interactions['multidata_1_id'].values], dtype=np.int32)
    gene2_idx = np.asarray([row_lookup[mid] for mid in interactions['multidata_2_id'].values], dtype=np.int32)
    c1_idx = np.asarray([ct_to_col[c] for c in cluster_combinations[:, 0]], dtype=np.int32)
    c2_idx = np.asarray([ct_to_col[c] for c in cluster_combinations[:, 1]], dtype=np.int32)

    return {
        'counts_arr': counts_arr,
        'codes': codes,
        'n_clusters': n_clusters,
        'complex_row_specs': complex_row_specs,
        'gene1_idx': gene1_idx,
        'gene2_idx': gene2_idx,
        'c1_idx': c1_idx,
        'c2_idx': c2_idx,
        'real_mean_vals': np.asarray(real_mean_analysis.values, dtype=np.float32),
    }


def _statistical_analysis_fast(perm_ctx: dict, master_seed: int, iteration_number: int) -> np.ndarray:
    """Run one independent permutation using per-iteration SeedSequence and pure NumPy arrays."""
    rng = np.random.default_rng(np.random.SeedSequence([master_seed, int(iteration_number)]))
    shuffled_codes = rng.permutation(perm_ctx['codes'])
    simple_means = _aggregate_cluster_means(shuffled_codes, perm_ctx['counts_arr'], perm_ctx['n_clusters'])

    complex_row_specs = perm_ctx['complex_row_specs']
    if complex_row_specs:
        n_simple, n_clusters = simple_means.shape
        all_means = np.empty((n_simple + len(complex_row_specs), n_clusters), dtype=np.float32)
        all_means[:n_simple] = simple_means
        for idx, prot_rows in enumerate(complex_row_specs):
            all_means[n_simple + idx] = simple_means[prot_rows].min(axis=0)
    else:
        all_means = simple_means

    x = all_means[perm_ctx['gene1_idx'][:, None], perm_ctx['c1_idx'][None, :]]
    y = all_means[perm_ctx['gene2_idx'][:, None], perm_ctx['c2_idx'][None, :]]
    shuffled_means = ((x > 0) & (y > 0)) * (x + y) * np.float32(0.5)

    # Use '>=' (as high as or higher than observed) so constant/tied values yield p = 1.0, not 0.0.
    return np.packbits(shuffled_means >= perm_ctx['real_mean_vals'], axis=None)


def shuffled_analysis(iterations: int,
                      meta: pd.DataFrame,
                      counts: pd.DataFrame,
                      interactions: pd.DataFrame,
                      cluster_combinations: list,
                      complex_to_protein_ids: dict,
                      real_mean_analysis: pd.DataFrame,
                      threads: int,
                      separator: str,
                      debug_seed: int = -1) -> list:
    """
    Shuffles meta labels and evaluates empirical null means across iterations.

    Each iteration derives an independent RNG stream from ``SeedSequence([master_seed, iter])``
    so forked multiprocessing workers never duplicate permutations and results are identical
    regardless of ``threads``.
    """
    master_seed = int(debug_seed) if (debug_seed is not None and debug_seed >= 0) else int(np.random.SeedSequence().entropy)
    perm_ctx = _prepare_permutation_arrays(
        meta, counts, interactions, cluster_combinations, complex_to_protein_ids, real_mean_analysis
    )
    results = []
    if threads == 1:
        progress_step = max(1, int(round(iterations / 100)))
        for i in range(iterations):
            result = _statistical_analysis_fast(perm_ctx, master_seed, i)
            if i % progress_step == 0:
                print("{}%".format(int(round(100 * i / max(1, iterations)))), end=' ')
            results.append(result)
    else:
        with Pool(processes=threads) as pool:
            statistical_analysis_thread = partial(_statistical_analysis_fast, perm_ctx, master_seed)
            for result in tqdm(pool.imap(statistical_analysis_thread, range(iterations)),
                               total=iterations):
                results.append(result)
    return results


def _statistical_analysis(cluster_combinations,
                          counts,
                          interactions,
                          meta,
                          complex_to_protein_ids: dict,
                          separator,
                          real_mean_analysis: pd.DataFrame,
                          iteration_number,
                          master_seed: Optional[int] = None) -> np.ndarray:
    """
    Shuffles meta dataset and calculates the means (kept for backward compatibility).
    """
    seed = int(np.random.SeedSequence().entropy) if master_seed is None else int(master_seed)
    rng = np.random.default_rng(np.random.SeedSequence([seed, int(iteration_number)]))
    shuffled_meta = shuffle_meta(meta, rng=rng)
    shuffled_clusters = build_clusters(shuffled_meta,
                                       counts,
                                       complex_to_protein_ids,
                                       skip_percent=True)

    shuffled_mean_analysis = mean_analysis(interactions,
                                           shuffled_clusters,
                                           cluster_combinations,
                                           separator)

    result_mean_analysis = shuffled_greater_than_real(shuffled_mean_analysis,
                                                      real_mean_analysis)
    return result_mean_analysis


def shuffled_greater_than_real(shuffled_mean_analysis: pd.DataFrame,
                               real_mean_analysis: pd.DataFrame):
    return np.packbits(shuffled_mean_analysis.values >= real_mean_analysis.values, axis=None)


def build_percent_result(real_mean_analysis: pd.DataFrame, real_percents_analysis: pd.DataFrame,
                         statistical_mean_analysis: list, interactions: pd.DataFrame, cluster_combinations: list,
                         base_result: pd.DataFrame, separator: str) -> pd.DataFrame:
    """
    Calculates the pvalues after statistical analysis.

    If real_percent or real_mean are zero, result_percent is 1

    If not:
    Calculates how many shuffled means are bigger than real mean and divides it for the number of
    the total iterations

    Parameters
    ----------
    real_mean_analysis: pd.DataFrame
        Means cluster analysis
    real_percents_analysis: pd.DataFrame
        Percents cluster analysis
    statistical_mean_analysis: list
        Statistical means analysis
    base_result: pd.DataFrame
        Contains the index and columns that will be used by the returned object

    Example
    -------
        INPUT:

        real_mean_analysis:
                      cluster1_cluster1   cluster1_cluster2 ...
        interaction1  0.5                 0.4
        interaction2  0.0                 0.2


        real_percents_analysis:
                      cluster1_cluster1   cluster1_cluster2 ...
        interaction1  1                   0
        interaction2  0                   1

        statistical means:
        [
                        cluster1_cluster1   cluster1_cluster2 ...
        interaction1    0.6                 0.1
        interaction2    0.0                 0.2

        ,
                      cluster1_cluster1   cluster1_cluster2 ...
        interaction1  0.5                 0.4
        interaction2  0.0                 0.6
        ]

        iterations = 2


        RESULT:

                        cluster1_cluster1   cluster1_cluster2 ...
        interaction1    1                   1
        interaction2    1                   0.5

    Returns
    -------
    pd.DataFrame
        A DataFrame with interactions as rows and cluster combinations as columns.
    """
    core_logger.info('Building Pvalues result')
    percent_result = np.zeros(real_mean_analysis.shape, dtype=np.float64)
    result_size = percent_result.size
    result_shape = percent_result.shape

    for statistical_mean in statistical_mean_analysis:
        percent_result += np.unpackbits(statistical_mean, axis=None)[:result_size].reshape(result_shape)
    percent_result = (percent_result + 1.0) / (len(statistical_mean_analysis) + 1.0)

    mask = (real_mean_analysis.values == 0) | (real_percents_analysis.values == 0)

    percent_result[mask] = 1.0

    return pd.DataFrame(percent_result, index=base_result.index, columns=base_result.columns)


def build_fdr_result(pvalues_df: pd.DataFrame,
                     real_mean_analysis: pd.DataFrame,
                     real_percents_analysis: pd.DataFrame) -> pd.DataFrame:
    """
    Compute Benjamini-Hochberg FDR-adjusted q-values across all tested expressed
    interaction x cell-type pairs; untested/unexpressed entries are set to 1.0.
    """
    core_logger.info('Building BH-FDR qvalues result')
    tested_mask = (real_mean_analysis.values > 0) & (real_percents_analysis.values > 0)
    qvalues = np.ones(pvalues_df.shape, dtype=np.float64)
    if tested_mask.any():
        qvalues[tested_mask] = _benjamini_hochberg(pvalues_df.values[tested_mask])
    return pd.DataFrame(qvalues, index=pvalues_df.index, columns=pvalues_df.columns)


def interacting_pair_build(interactions: pd.DataFrame) -> pd.Series:
    """
    Returns the interaction result formatted with prefixes
    """

    def get_interactor_name(interaction: pd.Series, suffix: str) -> str:
        if interaction['is_complex{}'.format(suffix)]:
            return interaction['name{}'.format(suffix)]

        return interaction['gene_name{}'.format(suffix)]

    interacting_pair = interactions.apply(
        lambda interaction: '{}_{}'.format(get_interactor_name(interaction, '_1'),
                                           get_interactor_name(interaction, '_2')), axis=1)

    interacting_pair.rename('interacting_pair', inplace=True)

    return interacting_pair


def build_significant_means(real_mean_analysis: pd.DataFrame,
                            result_percent: pd.DataFrame,
                            min_significant_mean: float = None) -> Tuple[pd.Series, pd.DataFrame]:
    """
    Calculates the significant means and adds rank (number of non-empty entries divided by total entries)


    """
    significant_means = get_significant_means(real_mean_analysis, result_percent, min_significant_mean)
    significant_mean_rank = significant_means.count(axis=1)  # type: pd.Series
    number_of_clusters = len(significant_means.columns)
    significant_mean_rank = significant_mean_rank.apply(lambda rank: rank / number_of_clusters)
    significant_mean_rank = significant_mean_rank.round(3)
    significant_mean_rank.name = 'rank'
    return significant_mean_rank, significant_means


def filter_interactions_by_counts(interactions: pd.DataFrame,
                                  counts: pd.DataFrame,
                                  complex_composition: pd.DataFrame) -> pd.DataFrame:
    multidatas = set(counts.index)

    if not complex_composition.empty:
        multidatas.update(complex_composition['complex_multidata_id'].to_list())
        multidatas.update(complex_composition['protein_multidata_id'].to_list())

    mask = (
        interactions['multidata_1_id'].isin(multidatas)
        & interactions['multidata_2_id'].isin(multidatas)
    )
    return interactions.loc[mask]


def prefilters(interactions: pd.DataFrame,
               counts: pd.DataFrame,
               complexes: pd.DataFrame,
               complex_compositions: pd.DataFrame):
    """
    - Finds the complex defined in counts and calculates their counts values
    - Remove interactions if the simple component ensembl is not in the counts list
    - Remove interactions if the complex component is not in the calculated complex list
    - Remove undefined simple counts
    - Merge simple filtered counts and calculated complex counts
    - Remove duplicated counts
    """
    counts_filtered = filter_empty_cluster_counts(counts)
    complex_composition_filtered, counts_complex = get_involved_complex_from_counts(counts_filtered,
                                                                                    complex_compositions)

    interactions_filtered = filter_interactions_by_counts(interactions,
                                                          counts_filtered,
                                                          complex_composition_filtered)

    counts_simple = filter_counts_by_interactions(counts_filtered, interactions_filtered)

    counts_filtered = pd.concat([counts_simple, counts_complex], sort=False)
    counts_filtered = counts_filtered[~counts_filtered.index.duplicated()]

    return interactions_filtered, counts_filtered, complex_composition_filtered


def get_involved_complex_from_counts(
    counts: pd.DataFrame,
    complex_composition: pd.DataFrame
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Finds the complexes defined in counts and calculates the counts values

    Parameters
    ----------
    counts: pd.DataFrame
        Counts data.
    complex_composition: pd.DataFrame
        complexes

    Returns
    -------
    Tuple: A tuple containing:
        - complex_composition filtered
        - counts filtered
    """
    proteins_in_complexes = set(complex_composition['protein_multidata_id'].drop_duplicates().tolist())

    # Remove counts that can't be part of a complex
    counts_filtered = counts.loc[counts.index.isin(proteins_in_complexes)]

    # Find complexes with all components defined in counts
    complex_composition_filtered = complex_helper.get_involved_complex_composition_from_protein(counts_filtered,
                                                                                                complex_composition)

    if complex_composition_filtered.empty:
        return complex_composition_filtered, pd.DataFrame(columns=counts.columns)

    available_complex_proteins = set(complex_composition_filtered['protein_multidata_id'].drop_duplicates().to_list())

    # Remove counts that are not defined in selected complexes
    counts_filtered = counts_filtered.loc[counts_filtered.index.isin(available_complex_proteins)]

    return complex_composition_filtered, counts_filtered


def add_multidata_and_means_to_counts(counts: pd.DataFrame, genes: pd.DataFrame, counts_data: str):
    """Adds multidata and means to counts

    This method merges multidata ids into counts data using counts_data
    as column name for the genes. Then sorts the counts columns based on
    the cell names, makes sure count data is of type float32 and finally
    calculates the means grouped by id_multidata.

    Parameters
    ----------
    counts: pd.DataFrame
        Raw counts data from provide the input file.
    genes: pd.DataFrame
        Curated gene data from the CellPhoneDB database.
    counts_data: str
        Gene identifier ('ensembl' or 'hgnc_symbol')

    Returns
    -------
    Tuple: A tuple containing:
        - counts: counts data merged with multidata and indexed by id_multidata
        - counts_relations: a subset of counts with only id_multidata and all gene identifiers
    """
    # sort cell names
    cells_names = sorted(counts.columns)

    # add id multidata to counts input
    counts = counts.merge(
        genes[['id_multidata', 'ensembl', 'gene_name', 'hgnc_symbol']],
        left_index=True,
        right_on=counts_data
    )

    counts_relations = counts[['id_multidata', 'ensembl', 'gene_name', 'hgnc_symbol']].copy()

    # Assign index explicitly rather than set_index(inplace=True) to avoid Pandas wide-DataFrame column loss (PR #227)
    multidata_idx = counts['id_multidata'].to_numpy()
    counts = counts[cells_names]
    counts.index = pd.Index(multidata_idx, name='id_multidata')
    if np.any(counts.dtypes.values != np.dtype('float32')):
        counts = counts.astype(np.float32)
    counts = counts.groupby(counts.index).mean()

    return counts, counts_relations
