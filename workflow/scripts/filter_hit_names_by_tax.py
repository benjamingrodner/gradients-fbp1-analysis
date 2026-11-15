# Initially written by Gemini flash 3 free tier 10 Nov 2026
### Prompt:
# Please write a python script that takes the following inputs via click:
# -i filename of a csv with a column "entry_id"
# -m filename of a csv with columns "entry_id" and "tax_id"
# -c filename of a yaml file with the key ["prevalence"] containing the sub-key ["ttnames"]
# -o filename of an output csv 

# Load each input file -i and -m and -c
# Merge -i and -m left-wise to get a new "tax_id" column in the -i table
# Use ete4 to get the taxonomic lineage of each unique taxid in the new table
# Get a list of taxnames from the -c file using the keys ["prevalence"]["ttnames"] and convert to taxids
# For each taxonomic lineage make a dict mapping the original "tax_id" value to a boolean describing whether or not the lineage of the tax_id includes one of the ttname taxids
# Map the dict to the against the "tax_id" column in the -i table to make a new boolean column
# Filter on the boolean column to only keep true rows
# Write the new table to the output filename

# Edited by Ben Grodner

#!/usr/bin/env python3
import click
import pandas as pd

@click.command()
@click.option(
    '-i', '--input-csv',
    required=True,
    type=click.Path(exists=True),
    help='Filename of the input CSV with an "aa_id" column.'
)
@click.option(
    '-h', '--hit-names-fns',
    required=True,
    multiple=True,
    type=click.Path(exists=True),
    help='Filenames of the hmm hit seq names txt files with no header.'
)
@click.option(
    '-o', '--output-csv',
    required=True,
    type=click.Path(),
    help='Filename for the filtered output CSV.'
)
def main(input_csv, hit_names_fns, output_csv):
    click.echo(f"Loading input files...")
    df_i = pd.read_csv(input_csv)
    hit_names = []
    for fn in hit_names_fns:
        hit_names += pd.read_csv(fn, header=None).iloc[:, 0].tolist()

    
    # 5. Filter on the boolean column to keep only True rows
    filtered_df = df_i[df_i['aa_id'].isin(hit_names)]

    # Drop the temporary helper column if desired, or keep it for inspection
    # filtered_df = filtered_df.drop(columns=['matches_target'])

    # 6. Write to output CSV
    click.echo(f"Writing {len(filtered_df)} filtered rows to {output_csv}...")
    filtered_df.to_csv(output_csv, index=False)
    click.echo("Done!")

if __name__ == '__main__':
    main()