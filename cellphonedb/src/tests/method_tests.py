import gzip
import os
import re
import fnmatch
import shutil
import tempfile
import unittest
import zipfile
import numpy as np
import pandas as pd
from scipy import io as spio, sparse

from cellphonedb.utils import search_utils, db_utils, file_utils, scoring_utils
from cellphonedb.src.core.utils import cellsign
from cellphonedb.src.core.preprocessors import method_preprocessors
from cellphonedb.src.core.methods import (
    cpdb_analysis_method,
    cpdb_statistical_analysis_method,
    cpdb_degs_analysis_method,
    cpdb_statistical_analysis_helper,
)

RELEASED_VERSION = "v5.0.0"
script_dir = os.path.dirname(os.path.abspath(__file__))
repo_root = os.path.abspath(os.path.join(script_dir, "..", "..", ".."))
target_dir = os.path.join(script_dir, "test_data")
GENERATED_CPDB_PATTERN = "cellphonedb_*.zip"
downloaded_db_dir = os.path.join(target_dir, "downloaded_db")
DOWNLOADED_DB_FILE = os.path.join(downloaded_db_dir, "cellphonedb.zip")
generated_db_dir = os.path.join(target_dir, "generated_db")
output_dir = os.path.join(target_dir, "out")
BUNDLED_V5_DIR = os.path.join(repo_root, "NatureProtocols2024_case_studies", "v5.0.0")

CELLPHONEDB_FILES = [
    'complex_composition_table.csv',
    'gene_synonym_to_gene_name.csv',
    'interaction_table.csv',
    'complex_table.csv',
    'gene_table.csv',
    'multidata_table.csv',
    'receptor_to_transcription_factor.csv',
]

TEST_FILES_PATH = os.path.join(repo_root, "example_data", "test_data")
META_FILE_PATH = os.path.join(TEST_FILES_PATH, 'test_meta.txt')
COUNTS_FILE_PATH = os.path.join(TEST_FILES_PATH, 'test.h5ad')
MICROENVS_FILE_PATH = os.path.join(TEST_FILES_PATH, 'test_microenviroments.txt')
DEGS_FILE_PATH = os.path.join(TEST_FILES_PATH, 'test_degs.txt')
ACTIVE_TFS_PATH = os.path.join(TEST_FILES_PATH, 'test_active_tfs.txt')


def _copy_local_v5_db(src_dir: str, dst_dir: str) -> None:
    os.makedirs(dst_dir, exist_ok=True)
    for fname in os.listdir(src_dir):
        src_path = os.path.join(src_dir, fname)
        dst_path = os.path.join(dst_dir, fname)
        if os.path.isdir(src_path):
            if os.path.exists(dst_path):
                shutil.rmtree(dst_path)
            shutil.copytree(src_path, dst_path)
        else:
            shutil.copy2(src_path, dst_path)
    # In NatureProtocols2024_case_studies/v5.0.0, transcription_factor_input.csv is inside sources/
    tf_in_sources = os.path.join(dst_dir, "sources", "transcription_factor_input.csv")
    tf_in_root = os.path.join(dst_dir, "transcription_factor_input.csv")
    if os.path.exists(tf_in_sources) and not os.path.exists(tf_in_root):
        shutil.copy2(tf_in_sources, tf_in_root)


class UnitTests(unittest.TestCase):

    def setUp(self):
        os.makedirs(target_dir, exist_ok=True)
        os.makedirs(output_dir, exist_ok=True)
        os.makedirs(downloaded_db_dir, exist_ok=True)
        os.makedirs(generated_db_dir, exist_ok=True)
        if not os.path.exists(DOWNLOADED_DB_FILE):
            local_override = os.environ.get("CPDB_LOCAL_DB_DIR", BUNDLED_V5_DIR)
            if os.path.isdir(local_override) and os.path.exists(os.path.join(local_override, "cellphonedb.zip")):
                _copy_local_v5_db(local_override, downloaded_db_dir)
                _copy_local_v5_db(local_override, generated_db_dir)
            else:
                db_utils.download_database(downloaded_db_dir, RELEASED_VERSION)
                db_utils.download_database(generated_db_dir, RELEASED_VERSION)

    def test_compare_downloaded_created_dbs(self):
        for f in os.listdir(generated_db_dir):
            if re.search(r"cellphonedb_.*\.zip", f):
                os.remove(os.path.join(generated_db_dir, f))
        db_utils.create_db(generated_db_dir)
        generated_db_file = None
        for f in os.listdir(generated_db_dir):
            if fnmatch.fnmatch(f, GENERATED_CPDB_PATTERN):
                generated_db_file = f
                break
        self.assertIsNotNone(generated_db_file)
        with zipfile.ZipFile(os.path.join(generated_db_dir, generated_db_file), 'r') as zip_ref:
            zip_ref.extractall(generated_db_dir)
        with zipfile.ZipFile(DOWNLOADED_DB_FILE, 'r') as zip_ref:
            zip_ref.extractall(downloaded_db_dir)
        for f in CELLPHONEDB_FILES:
            generated_db_f = os.path.join(generated_db_dir, f)
            downloaded_db_f = os.path.join(downloaded_db_dir, f)
            with open(generated_db_f, 'r', encoding='utf-8') as fp:
                generated_count = sum(1 for _ in fp)
            with open(downloaded_db_f, 'r', encoding='utf-8') as fp:
                downloaded_count = sum(1 for _ in fp)
            self.assertEqual(
                generated_count,
                downloaded_count,
                f"Line count in {f} differs between generated ({generated_count}) and downloaded ({downloaded_count}) DB",
            )

    def test_search_db(self):
        results, complex_name2proteins, protein2Info, complex2Info, resource2Complex2Acc, proteinAcc2Name = \
            search_utils.search('ENSG00000134780,integrin_a10b1_complex', DOWNLOADED_DB_FILE)
        self.assertGreater(len(results), 1)

    def test_search_utils_pandas2_and_empty_filter(self):
        interactions, genes, _, _, _, _ = db_utils.get_interactions_genes_complex(DOWNLOADED_DB_FILE)
        ac = search_utils.autocomplete_query(genes, interactions, 'CXCL')
        self.assertFalse(ac.empty)
        self.assertTrue(any('CXCL' in str(v) for v in ac['value']))

        # Verify search_analysis_results returns all relevant rows when all filters are None (matching docstring)
        sig_df = pd.DataFrame({
            'id_cp_interaction': ['CPI-1'],
            'interacting_pair': ['LIG_REC'],
            'partner_a': ['simple:P1'],
            'partner_b': ['simple:P2'],
            'gene_a': ['LIG'],
            'gene_b': ['REC'],
            'directionality': ['Ligand-Receptor'],
            'classification': ['Test'],
            'A|B': [1.5],
        })
        dec_df = pd.DataFrame({'gene_name': ['LIG', 'REC'], 'id_cp_interaction': ['CPI-1', 'CPI-1']})
        res = search_utils.search_analysis_results(significant_means=sig_df, deconvoluted=dec_df)
        self.assertEqual(len(res), 1)

    def test_basic_method(self):
        self.assertTrue(os.path.exists(TEST_FILES_PATH), f"{TEST_FILES_PATH} does not exist")
        analysis_result = cpdb_analysis_method.call(
            cpdb_file_path=DOWNLOADED_DB_FILE,
            meta_file_path=META_FILE_PATH,
            counts_file_path=COUNTS_FILE_PATH,
            counts_data='ensembl',
            output_path=output_dir,
            microenvs_file_path=MICROENVS_FILE_PATH,
            separator="|",
            threshold=0.1,
            result_precision=3,
            debug=False,
            output_suffix="unit_basic",
            score_interactions=True,
            threads=1,
        )
        for key in ('deconvoluted', 'deconvoluted_percents', 'means_result', 'interaction_scores'):
            self.assertIn(key, analysis_result)
            self.assertFalse(analysis_result[key].empty, f'{key} dataframe is empty')

    def test_statistical_method(self):
        self.assertTrue(os.path.exists(TEST_FILES_PATH), f"{TEST_FILES_PATH} does not exist")
        analysis_result = cpdb_statistical_analysis_method.call(
            cpdb_file_path=DOWNLOADED_DB_FILE,
            meta_file_path=META_FILE_PATH,
            counts_file_path=COUNTS_FILE_PATH,
            counts_data='ensembl',
            output_path=output_dir,
            microenvs_file_path=MICROENVS_FILE_PATH,
            active_tfs_file_path=ACTIVE_TFS_PATH,
            iterations=50,
            threshold=0.1,
            threads=1,
            debug_seed=42,
            result_precision=3,
            pvalue=0.05,
            subsampling=False,
            separator='|',
            debug=False,
            output_suffix="unit_stat",
            score_interactions=True,
        )
        for key in ('deconvoluted', 'deconvoluted_percents', 'means', 'pvalues', 'qvalues', 'significant_means', 'interaction_scores'):
            self.assertIn(key, analysis_result)
            self.assertFalse(analysis_result[key].empty, f'{key} dataframe is empty')
        # CellSign outputs must always be DataFrame instances (never the pd.DataFrame class)
        self.assertIsInstance(analysis_result['CellSign_active_interactions'], pd.DataFrame)
        self.assertIsInstance(analysis_result['CellSign_active_interactions_deconvoluted'], pd.DataFrame)
        # Phipson-Smyth finite-sample p-values must be strictly > 0
        ct_cols = [c for c in analysis_result['pvalues'].columns if '|' in c]
        self.assertGreater(analysis_result['pvalues'][ct_cols].to_numpy().min(), 0.0)

    def test_deg_method(self):
        self.assertTrue(os.path.exists(TEST_FILES_PATH), f"{TEST_FILES_PATH} does not exist")
        analysis_result = cpdb_degs_analysis_method.call(
            cpdb_file_path=DOWNLOADED_DB_FILE,
            meta_file_path=META_FILE_PATH,
            counts_file_path=COUNTS_FILE_PATH,
            degs_file_path=DEGS_FILE_PATH,
            counts_data='ensembl',
            microenvs_file_path=MICROENVS_FILE_PATH,
            active_tfs_file_path=ACTIVE_TFS_PATH,
            threshold=0.1,
            result_precision=3,
            separator='|',
            debug=False,
            output_path=output_dir,
            output_suffix="unit_deg",
            score_interactions=True,
            threads=1,
        )
        for key in ('deconvoluted', 'deconvoluted_percents', 'means', 'relevant_interactions', 'significant_means', 'interaction_scores'):
            self.assertIn(key, analysis_result)
            self.assertFalse(analysis_result[key].empty, f'{key} dataframe is empty')
        self.assertIsInstance(analysis_result['CellSign_active_interactions'], pd.DataFrame)
        self.assertIsInstance(analysis_result['CellSign_active_interactions_deconvoluted'], pd.DataFrame)

    def test_cellsign_method3_zeros_orientation_complex_and_effect(self):
        # Construct binary relevant_interactions with:
        # 1) CPI-1: simple LIG1 -> complex BMPR1A_BMPR2 (gene_b=np.nan), relevant in A|B (1) and irrelevant in B|A (0)
        # 2) CPI-2: simple INS -> INSR (inhibitory Effect=-1 on FOXO1), relevant in A|B (1)
        rel_df = pd.DataFrame({
            'id_cp_interaction': ['CPI-1', 'CPI-2'],
            'interacting_pair': ['BMP4_BMPR1A_BMPR2', 'INS_INSR'],
            'partner_a': ['simple:P12644', 'simple:P01308'],
            'partner_b': ['complex:BMPR1A_BMPR2', 'simple:P06213'],
            'gene_a': ['BMP4', 'INS'],
            'gene_b': [np.nan, 'INSR'],
            'A|B': [1, 1],
            'B|A': [0, 0],
        })
        receptor2tfs = {
            'BMPR1A_BMPR2': [('ZGLP1', 1), ('SMAD1', 1)],
            'INSR': [('FOXO1', -1)],
        }
        # ZGLP1 and SMAD1 active in B (receiver in A|B, sender in B|A); FOXO1 active in B (contradicts INSR)
        active_tfs = {'ZGLP1': ['B'], 'SMAD1': ['B'], 'FOXO1': ['B']}
        act, dec = cellsign.find_active_interactions(rel_df, receptor2tfs, active_tfs, '|')

        # Only CPI-1 should survive (CPI-2 is Effect=-1 inhibitory); B|A must remain 0 (not flipped from 0 -> 1!)
        self.assertEqual(act['id_cp_interaction'].tolist(), ['CPI-1'])
        self.assertEqual(int(act.loc[act['id_cp_interaction'] == 'CPI-1', 'A|B'].iloc[0]), 1)
        self.assertEqual(int(act.loc[act['id_cp_interaction'] == 'CPI-1', 'B|A'].iloc[0]), 0)
        # Both ZGLP1 and SMAD1 must be reported (no premature return), strictly on receiver B
        self.assertEqual(set(dec['active_TF']), {'ZGLP1', 'SMAD1'})
        self.assertEqual(set(dec['active_celltype']), {'B'})
        self.assertEqual(set(dec['celltype_pairs']), {'A|B'})

        # Empty active_tfs must return DataFrame instances, not the class
        empty_a, empty_d = cellsign.find_active_interactions(rel_df, receptor2tfs, {}, '|')
        self.assertIsInstance(empty_a, pd.DataFrame)
        self.assertIsInstance(empty_d, pd.DataFrame)

    def test_statistical_rng_thread_independence_ties_and_small_iterations(self):
        # Constant expression across all cells must give p = 1.0 (not 0.0 from strict '>')
        counts_const = pd.DataFrame(np.ones((2, 20), dtype=np.float32), index=[10, 20], columns=[f"c{i}" for i in range(20)])
        meta_const = pd.DataFrame({'cell_type': ['A'] * 10 + ['B'] * 10}, index=counts_const.columns)
        inter = pd.DataFrame({'multidata_1_id': [10], 'multidata_2_id': [20]}, index=[0])
        cl = cpdb_statistical_analysis_helper.build_clusters(meta_const.copy(), counts_const, {}, skip_percent=False)
        comb = cpdb_statistical_analysis_helper.get_cluster_combinations(cl['names'])
        base = cpdb_statistical_analysis_helper.build_result_matrix(inter, comb, '|')
        rm = cpdb_statistical_analysis_helper.mean_analysis(inter, cl, comb, '|')
        rp = cpdb_statistical_analysis_helper.percent_analysis(cl, 0.1, inter, comb, '|')
        # Also verifies iterations < 50 with threads=1 does not raise ZeroDivisionError
        shuf = cpdb_statistical_analysis_helper.shuffled_analysis(
            10, meta_const.copy(), counts_const, inter, comb, {}, rm, threads=1, separator='|', debug_seed=7
        )
        pvals = cpdb_statistical_analysis_helper.build_percent_result(rm, rp, shuf, inter, comb, base, '|')
        self.assertTrue(np.allclose(pvals.values, 1.0))

        # Signal dataset: threads=1 and threads=2 with same debug_seed must be bit-identical
        rng = np.random.default_rng(123)
        mat = rng.uniform(0.0, 0.5, size=(2, 40)).astype(np.float32)
        mat[0, :20] += 4.0
        mat[1, 20:] += 4.0
        counts_sig = pd.DataFrame(mat, index=[10, 20], columns=[f"c{i}" for i in range(40)])
        meta_sig = pd.DataFrame({'cell_type': ['A'] * 20 + ['B'] * 20}, index=counts_sig.columns)
        cls = cpdb_statistical_analysis_helper.build_clusters(meta_sig.copy(), counts_sig, {}, skip_percent=False)
        cbs = cpdb_statistical_analysis_helper.get_cluster_combinations(cls['names'])
        rms = cpdb_statistical_analysis_helper.mean_analysis(inter, cls, cbs, '|')
        rps = cpdb_statistical_analysis_helper.percent_analysis(cls, 0.1, inter, cbs, '|')
        bs = cpdb_statistical_analysis_helper.build_result_matrix(inter, cbs, '|')
        s1 = cpdb_statistical_analysis_helper.shuffled_analysis(40, meta_sig.copy(), counts_sig, inter, cbs, {}, rms, threads=1, separator='|', debug_seed=42)
        s2 = cpdb_statistical_analysis_helper.shuffled_analysis(40, meta_sig.copy(), counts_sig, inter, cbs, {}, rms, threads=2, separator='|', debug_seed=42)
        p1 = cpdb_statistical_analysis_helper.build_percent_result(rms, rps, s1, inter, cbs, bs, '|')
        p2 = cpdb_statistical_analysis_helper.build_percent_result(rms, rps, s2, inter, cbs, bs, '|')
        q1 = cpdb_statistical_analysis_helper.build_fdr_result(p1, rms, rps)
        self.assertTrue(np.array_equal(p1.values, p2.values))
        self.assertAlmostEqual(float(p1.at[0, 'A|B']), 1.0 / 41.0)
        self.assertGreaterEqual(float(q1.at[0, 'A|B']), float(p1.at[0, 'A|B']))

    def test_scoring_collision_constitutive_and_negative_safety(self):
        # Monomeric gene ID 100 ("GALR1") collides by name with complex ID 200 ("GALR1" = 100 + 101),
        # and gene ID 102 is constitutively expressed (= 2.0 in all clusters).
        counts = pd.DataFrame(
            [
                [5.0, 5.0, 0.0, 0.0],  # 100: GALR1 (only in A)
                [0.0, 0.0, 5.0, 5.0],  # 101: GPR151 (only in B -> complex 200 = 0 everywhere)
                [2.0, 2.0, 2.0, 2.0],  # 102: constitutive receptor (= 2.0 everywhere)
                [-1.0, 4.0, 0.0, 0.0], # 103: contains negative value (must not crash with NaN/KeyError)
            ],
            index=pd.Index([100, 101, 102, 103], name='id_multidata'),
            columns=['c1', 'c2', 'c3', 'c4'],
        )
        meta = pd.DataFrame({'cell_type': ['A', 'A', 'B', 'B']}, index=counts.columns)
        genes = pd.DataFrame({'protein_id': [100, 101, 102, 103], 'gene_name': ['GALR1', 'GPR151', 'CONST', 'NEG']})
        comp_comp = pd.DataFrame({'complex_multidata_id': [200, 200], 'protein_multidata_id': [100, 101]})
        comp_exp = pd.DataFrame({'complex_multidata_id': [200], 'name': ['GALR1']})
        interactions = pd.DataFrame({
            'id_cp_interaction': ['CPI-MONO', 'CPI-COMP', 'CPI-NEG'],
            'multidata_1_id': [100, 200, 103],
            'multidata_2_id': [102, 102, 102],
        })
        means = pd.DataFrame({
            'id_cp_interaction': ['CPI-MONO', 'CPI-COMP', 'CPI-NEG'],
            'interacting_pair': ['GALR1_CONST', 'GALR1_CONST', 'NEG_CONST'],
            'A|B': [3.5, 0.0, 1.5],
            'B|A': [0.0, 0.0, 0.0],
        })
        scores = scoring_utils.score_interactions_based_on_participant_expressions_product(
            cpdb_file_path="",
            counts=counts,
            means=means,
            separator="|",
            metadata=meta,
            threshold=0.1,
            cell_type_col_name="cell_type",
            threads=1,
            scaling_mode="minmax_safe",
            preloaded_db=(interactions, genes, comp_comp, comp_exp),
        )
        # Monomeric GALR1 (100) in A (=10) * constitutive CONST (102) in B (=10) -> 100.0 (NOT overwritten by complex 200!)
        self.assertAlmostEqual(float(scores.loc[0, 'A|B']), 100.0)
        # Complex GALR1 (200) is 0 everywhere -> score 0.0
        self.assertAlmostEqual(float(scores.loc[1, 'A|B']), 0.0)
        # Negative gene (103) clipped cleanly without NaN/KeyError
        self.assertFalse(np.isnan(float(scores.loc[2, 'A|B'])))

    def test_sparse_mtx_gz_and_meta_equal_unique(self):
        # Verify compressed 10x CellRanger v3+ .mtx.gz + allowed_genes filtering
        with tempfile.TemporaryDirectory() as tmpd:
            mat = sparse.csr_matrix([[0.0, 2.0], [3.0, 0.0], [1.0, 1.0]], dtype=np.float32)
            with gzip.open(os.path.join(tmpd, 'matrix.mtx.gz'), 'wb') as gz:
                spio.mmwrite(gz, mat)
            with gzip.open(os.path.join(tmpd, 'barcodes.tsv.gz'), 'wt', encoding='utf-8') as gz:
                gz.write("cell_1\ncell_2\n")
            with gzip.open(os.path.join(tmpd, 'features.tsv.gz'), 'wt', encoding='utf-8') as gz:
                gz.write("G1\tG1\nG2\tG2\nG3\tG3\n")
            df = file_utils._read_mtx(tmpd, allowed_genes={'G1', 'G3'})
            self.assertEqual(df.index.tolist(), ['G1', 'G3'])
            self.assertEqual(df.columns.tolist(), ['cell_1', 'cell_2'])

        # Verify Issue #197: unique cells == unique cell_types when columns are unnamed
        meta_raw = pd.DataFrame({'barcode': ['c1', 'c2'], 'group': ['t1', 't2']})
        meta_proc = method_preprocessors.meta_preprocessor(meta_raw)
        self.assertEqual(meta_proc.index.tolist(), ['c1', 'c2'])
        self.assertEqual(meta_proc['cell_type'].tolist(), ['t1', 't2'])


if __name__ == "__main__":
    unittest.main()
