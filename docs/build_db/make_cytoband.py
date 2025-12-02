import sys
import pandas as pd
cyto = pd.read_csv(sys.argv[1], sep='\t', header=None, dtype=str)
chromosome = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']
cyto_ = cyto[cyto[0].isin(chromosome)].copy()
cyto_[3] = cyto_[0].str.replace('chr', '') + cyto_[3]
cyto_.to_csv(sys.argv[2], sep='\t', index=False, columns=[0, 1, 2, 3], header=False)
