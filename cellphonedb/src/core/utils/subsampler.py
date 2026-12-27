import numpy as np
import pandas as pd
from fbpca import pca
from geosketch import gs
from cellphonedb.src.core.core_logger import core_logger


class Subsampler(object):
    def __init__(self, log: bool, num_pc: int = 100, num_cells: int = None, verbose: bool = True, debug_seed: int = None):
        """
        Parameters
        ----------
        log: bool
            If true, each element of counts array will be converted to its natural logarithm before subsampling
        num_pc: int
            Number of principal components to be used during sub-sampling (for more information see:
            https://github.com/brianhie/geosketch)
        num_cells: int
            Number of samples to obtain from counts
        verbose: bool
        debug_seed: int, optional
            Non-negative integer seed to obtain reproducible sub-sampling across runs
        """
        self.verbose = verbose
        self.log = log
        self.num_pc = num_pc
        self.num_cells = num_cells
        self.debug_seed = debug_seed
        if debug_seed is not None and debug_seed >= 0:
            np.random.seed(debug_seed)

    def subsample(self, counts: pd.DataFrame) -> pd.DataFrame:
        """
        Parameters
        ----------
        counts: pd.DataFrame
            counts DataFrame to be sub-sampled
        Returns
        -------
        pd.DataFrame
            Sub-sampled counts using the parameters passed in __init__ method
        """
        input_cells = counts.shape[1]

        if self.num_cells is None:
            self.num_cells = int(input_cells / 3)

        core_logger.info('Subsampling {} to {}'.format(input_cells, self.num_cells))

        counts_t = counts.T

        if self.log:
            pca_input = np.log1p(counts_t)
        else:
            pca_input = counts_t

        try:
            k = min(self.num_pc, pca_input.shape[0] - 1, pca_input.shape[1] - 1)
            if k < 1:
                raise ValueError(f"Cannot compute PCA on shape {pca_input.shape}")
            u, s, vt = pca(pca_input.values, k=k)
            x_dimred = u[:, :k] * s[:k]
            sketch_index = gs(x_dimred, self.num_cells, replace=False)
            x_matrix = counts_t.iloc[sketch_index]
        except Exception as e:
            core_logger.warning('Subsampling failed (returning full counts): {}'.format(e))
            return counts

        core_logger.info('Done subsampling {} to {}'.format(input_cells, self.num_cells))

        return x_matrix.T
