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
    help='Filename for the merged CSV.'
)
def main(input_fns, output_fn):
    df_out = []
    for fn in input_fns:
        df = pd.read_csv(fn)
        df_out.append(df[['entry_id','tax_id','data_type']])

    df_out = pd.concat(df_out, axis=0)
    df_out.to_csv(output_fn, index=False)

    
    return df


if __name__ == '__main__':
    main()