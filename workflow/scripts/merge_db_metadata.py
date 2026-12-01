import click
import pandas as pd
from glob import glob
import os
import re
from collections import defaultdict
from ete4 import NCBITaxa


@click.command()
@click.argument(
    'input_fns',
    nargs=-1,
)
@click.option(
    '-md', '--mmdb-fn',
    required=True,
    type=click.Path(),
    help='Filename for the merged CSV.'
)

@click.option(
    '-o', '--output-fn',
    required=True,
    type=click.Path(),
    help='Filename for the merged CSV.'
)
def main(input_fns, mmdb_fn, output_fn):
    df_out = []
    for fn in input_fns:
        df = pd.read_csv(fn)
        df_out.append(df[['entry_id','tax_id','data_type']])

    df = pd.read_csv(mmdb_fn, sep='\t')
    df[['entry_id','tax_id']] = df[['genome','taxid']]
    dict_type = {
        'transcriptome':'TSA',
        'sag':'SAG',
        'isolate':'genome',
        'mag':'MAG'
    }
    df['data_type'] = df['sequence_type'].map(dict_type)
    ncbi = NCBITaxa()
    fillnas = []
    for l in df.loc[df['tax_id'].isna(),'lineage_assignment'].values:
        nms = [m for m in re.findall(r'[^;]+(?=;|$)', l)]
        tid = 0
        i = -1
        while not tid:
            nm = nms[i]
            tr = ncbi.get_name_translator([nm])
            if tr:
                tid = tr[nm][0]
            else:
                i -=1            
        fillnas.append(tid)

    df.loc[df['tax_id'].isna(),'tax_id'] = fillnas
        
    df['tax_id'] = df['tax_id'].astype(int)
    df_out.append(df[['entry_id','tax_id','data_type']])

    df_out = pd.concat(df_out, axis=0)
    df_out.to_csv(output_fn, index=False)

    
    return df


if __name__ == '__main__':
    main()