import click
import pandas as pd
from glob import glob
import os
import re
from collections import defaultdict
import argparse

@click.command()
@click.argument(
    'input_fns',
    nargs=-1,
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
            for c in lines:
                m = re.search(r'^(.+)_TRINITY.+$', c)
                if m is not None:
                    eid = m.group(1).rstrip('_RF')
                    entry_ids.append(eid)
                    aa_ids.append(c)
            

    df = pd.DataFrame(zip(aa_ids, entry_ids), columns=['aa_id','entry_id'])
    df['source_defline'] = ''
    df['source'] = 'shiri_isolates'
    
    (
        df[['aa_id','entry_id','source_defline','source']]
        .to_csv(output_fn, index=False, sep='\t')
    )    

    
    return df


if __name__ == '__main__':
    build_entry_id_map()