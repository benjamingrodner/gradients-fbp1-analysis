rule get_barnacle_tidy:
    input:
        fmt_bigtable,
    output:
        temp(fmt_barnacle_tidy),
    threads: config['build_barnacle_tidy']['threads']
    resources:
        mem_mb=config['build_barnacle_tidy']['mem_mb'],
    log:
        "logs/get_barnacle_tidy/{tensor}/{batch}.log"
    benchmark:
        "benchmarks/get_barnacle_tidy/{tensor}/{batch}.benchmark.txt"
    conda:
        "../envs/python.yaml"
    params:
        metadata = config['metadata_metat'],
    shell:
        """
        python get_barnacle_tidy.py \
            -p {input:q} \
            -c config.yaml \
            -w {wildcards.tensor} \
            -m {params.metadata} \
            -o {output:q} \
            --threads {threads} \
            --memory {resources.mem_mb} \
            2> {log:q}
        """

rule merge_barnacle_tidy:
    input:
        expand(
            fmt_barnacle_tidy, 
            batch=config['build_barnacle_tidy']['batches_to_run'], 
            tensor='{tensor}'
        ),
    output:
        fmt_barnacle_merge_tidy,
    shell:
        """
        awk 'FNR==1 && NR!=1 {{next}} {{print}}' {input:q} \
            > {output:q}
        """

rule get_edited_metadata:
    input:
        config['metadata_metat'],
    output:
        fn_edited_metadata,
    conda:
        "../envs/python.yaml"
    log:
        "logs/get_edited_metadata.log"
    run:
        metadata = pd.read_csv(input[0])
        # Get nofilter norep column
        metadata['sample_nofilt_norep'] = [
            re.sub(r'(?:\.0\.2um|\.3um|)\.\w+$','',s) 
            for s in metadata[config['sample_filt_rep_colname']]
        ]
        # Get treatment-timepoint for rexp
        tt = []
        for s in metadata['sample_nofilt_norep'].values:
            match = re.search(r'(?<=rexp\d\.).+\..+$', s)
            if match is not None:
                match = match.group(0)
            tt.append(match)
        metadata['treatment_inctime'] = tt
        # Split rexp batch
        batches_rexp = []
        for b, s in metadata[[config['batch_colname'],config['sample_filt_rep_colname']]].values:
            match = re.search(r'rexp\d',s)
            if match is not None:
                b += f'-{match.group(0)}'
            batches_rexp.append(b)
        metadata['batch_meta_rexpsplit'] = batches_rexp
        # Write out 
        metadata.to_csv(output[0], index=False)


rule get_barnacle_metadata:
    input:
        fn_edited_metadata
    output:
        fn_barnacle_metadata,
    conda:
        "../envs/python.yaml"
    log:
        "logs/get_barnacle_metadata.log"
    run:
        df = pd.read_csv(input[0])
        samples = []
        reps = []
        batches = []
        for sfr, b in df[[config['sample_filt_rep_colname'],'batch_meta_rexpsplit']].values:
            match = re.search(config['sample_filt_rep_regex'], sfr)
            match2 = re.search(config['sample_rep_regex'], sfr)
            if match:
                s, r = [match.group(m) for m in ['sample','rep']]
            elif match2:
                s, r = [match2.group(m) for m in ['sample','rep']]
            else:
                raise ValueError(f"Could not match regex to sample id {sr}")
            samples.append(s)
            reps.append(r)
            batches.append(b)
        df_out = pd.DataFrame({
            config['sample_colname']: samples,
            config['rep_colname']: reps,
            config['batch_colname']: batches,
        }).drop_duplicates()
        df_out.to_csv(output[0], index=False)
