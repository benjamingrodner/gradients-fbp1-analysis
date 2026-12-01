import click
import pandas as pd
import re
from collections import defaultdict
from Bio import SeqIO

@click.command()
@click.option(
    '-i', '--input-fn',
    required=True,
    type=click.Path(),
    help='Filename for the filtered output CSV.'
)
@click.option(
    '-o', '--output-fn',
    required=True,
    type=click.Path(),
    help='Filename for the filtered output CSV.'
)
def build_entry_id_map(input_fn, output_fn):
    entry_ids = []
    aa_ids = []
    dict_gene_names = defaultdict(list)
    with open(input_fn, 'r') as f:
        for record in SeqIO.parse(f, 'fasta'):
            nm = record.id
            if 'mmdb' in nm:
                m = re.match(r"^.+\s(.*)-", record.description)
                if m is None:
                    raise ValueError(f'could not parse {record.id} {record.description}')
                aa_ids.append(nm)
                entry_ids.append(m.group(1))

    df = pd.DataFrame(zip(aa_ids, entry_ids), columns=['aa_id','entry_id'])
    df['source_defline'] = ''
    df['source'] = 'marmicrodb'
    
    (
        df[['aa_id','entry_id','source_defline','source']]
        .to_csv(output_fn, index=False, sep='\t')
    )

    return df


if __name__ == '__main__':
    build_entry_id_map()