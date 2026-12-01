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
import yaml
from ete4 import NCBITaxa

@click.command()
@click.option(
    '-i', '--input-csv',
    required=True,
    type=click.Path(exists=True),
    help='Filename of the input CSV with an "entry_id" column.'
)
@click.option(
    '-m', '--mapping-csv',
    required=True,
    type=click.Path(exists=True),
    help='Filename of the mapping CSV with "entry_id" and "tax_id" columns.'
)
@click.option(
    '-c', '--config-yaml',
    required=True,
    type=click.Path(exists=True),
    help='Filename of the YAML configuration file containing prevalence.ttnames.'
)
@click.option(
    '-o', '--output-csv',
    required=True,
    type=click.Path(),
    help='Filename for the filtered output CSV.'
)
def process_taxonomy_data(input_csv, mapping_csv, config_yaml, output_csv):
    """
    Merges entry data with tax_ids, queries taxonomic lineages using ete4,
    filters rows based on target taxonomic groups, and writes the output.
    """
    click.echo(f"Loading input files...")
    df_i = pd.read_csv(input_csv, sep='\t')
    df_m = pd.read_csv(mapping_csv)
    
    with open(config_yaml, 'r') as f:
        config = yaml.safe_load(f)

    # 1. Merge -i and -m left-wise on 'entry_id'
    click.echo("Merging input and mapping tables...")
    if 'entry_id' not in df_i.columns or 'entry_id' not in df_m.columns or 'tax_id' not in df_m.columns:
        raise click.BadParameter("Required columns ('entry_id', 'tax_id') missing from input/mapping CSVs.")
    
    merged_df = pd.merge(df_i, df_m[['entry_id', 'tax_id']], on='entry_id', how='left')

    # Check for missing tax_ids after the left merge
    missing_tax_mask = merged_df['tax_id'].isna()
    if missing_tax_mask.any():
        unique_missing_entries = merged_df.loc[missing_tax_mask, 'entry_id'].unique()
        click.echo(f"Warning: Found {len(unique_missing_entries)} unique entry_id(s) with missing tax_id:")
        for entry_id in unique_missing_entries:
            click.echo(f"  - {entry_id}")

    # Initialize ETE4 NCBI taxonomy interface
    ncbi = NCBITaxa()

    # 2. Extract and convert target taxnames from YAML to taxids
    click.echo("Extracting target taxa from YAML config...")
    try:
        ttnames = config['prevalence']['ttnames']
    except KeyError:
        raise click.BadParameter("YAML file must contain ['prevalence']['ttnames'] keys.")

    # Translate names to taxids using ETE4
    name_to_ids = ncbi.get_name_translator(ttnames)
    target_taxids = set()
    for name, taxids in name_to_ids.items():
        target_taxids.update(taxids)
    
    # Also check if any items in ttnames were already numeric taxids or strings of ints
    for item in ttnames:
        try:
            target_taxids.add(int(item))
        except (ValueError, TypeError):
            pass

    click.echo(f"Resolved {len(target_taxids)} target taxon ID(s) from configuration.")

    # 3. Get unique tax_ids from the merged table and compute lineage mapping
    unique_taxids = merged_df['tax_id'].dropna().unique()
    click.echo(f"Fetching lineages for {len(unique_taxids)} unique tax_ids...")

    taxid_match_dict = {}
    for tid in unique_taxids:
        # Get lineage (list of ancestor taxids including the tax_id itself)
        lineage = ncbi.get_lineage(int(tid))
        # Check if any target taxid is present in the lineage
        has_match = not target_taxids.isdisjoint(lineage)
        taxid_match_dict[tid] = has_match

    # 4. Map the dictionary against the 'tax_id' column to create a boolean column
    click.echo("Applying lineage filters...")
    merged_df['matches_target'] = merged_df['tax_id'].map(taxid_match_dict).fillna(False)

    # 5. Filter on the boolean column to keep only True rows
    filtered_df = merged_df[merged_df['matches_target']].copy()

    # Drop the temporary helper column if desired, or keep it for inspection
    # filtered_df = filtered_df.drop(columns=['matches_target'])

    # 6. Write to output CSV
    click.echo(f"Writing {len(filtered_df)} filtered rows to {output_csv}...")
    filtered_df.to_csv(output_csv, index=False)
    click.echo("Done!")

if __name__ == '__main__':
    process_taxonomy_data()