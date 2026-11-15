import click
import pandas as pd
from glob import glob
import os
import re
from collections import defaultdict

@click.command()
@click.option(
    '-i', '--input-fns',
    required=True,
    multiple=True,
    type=click.Path(exists=True),
    help=''
)
@click.option(
    '-o', '--output-fn',
    required=True,
    type=click.Path(),
    help='Filename for the filtered output CSV.'
)
def build_entry_id_map(input_fns, output_fn):
    entry_ids = []
    aa_ids = []
    dict_gene_names = defaultdict(list)
    for fn in input_fns:
        with open(fn, 'r') as f:
            lines = f.read().splitlines()
        aa_ids += lines

        d, bn = os.path.split(fn)
        d, gene = os.path.split(d)
        entry_id = re.search(rf"(.+)_{gene}.names", bn).group(1)
        entry_id = entry_id.rstrip("_RF")
        entry_ids += [entry_id]*len(lines)

        dict_gene_names[gene] += lines

    df = pd.DataFrame(zip(aa_ids, entry_ids), columns=['aa_ids','entry_ids'])
    df['source_defline'] = ''
    
    df.to_csv(output_fn, index=False, sep='\t')

    
    return df


if __name__ == '__main__':
    build_entry_id_map()