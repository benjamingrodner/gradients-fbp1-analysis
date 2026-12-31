# Source batches are Parquet names. Incubation IDs are metadata labels only.
barnacle_cfg = config["build_barnacle_tidy"]
barnacle_batches = barnacle_cfg["batches_to_run"]
split_tensors = "|".join(re.escape(name) for name, spec in barnacle_cfg["dict_tensors"].items()
                         if spec["filtsize_to_tax"]) or "(?!)"
unsplit_tensors = "|".join(re.escape(name) for name, spec in barnacle_cfg["dict_tensors"].items()
                           if not spec["filtsize_to_tax"]) or "(?!)"

rule barnacle_settings:
    output:
        dir_barnacle_tidy + "/settings.yaml"
    params:
        contents=yaml.safe_dump({"build_barnacle_tidy": barnacle_cfg}, sort_keys=True)
    shell:
        "printf '%s' {params.contents:q} > {output:q}"


rule get_barnacle_tidy:
    input:
        parquet=fmt_custom_ann,
        metadata=config["metadata_metat"],
        settings=rules.barnacle_settings.output[0],
        script=config["dir_scripts"] + "/get_barnacle_tidy.py",
    output:
        tidy=temp(fmt_barnacle_tidy),
        counts=temp(fmt_barnacle_counts),
    wildcard_constraints:
        tensor=split_tensors,
        batch="[^/]+"
    threads: barnacle_cfg["threads"]
    resources:
        mem_mb=barnacle_cfg["mem_mb"]
    log:
        "logs/get_barnacle_tidy/{tensor}/{batch}.log"
    benchmark:
        "benchmarks/get_barnacle_tidy/{tensor}/{batch}.benchmark.txt"
    conda:
        "../envs/python.yaml"
    params:
        count_args=lambda wc, output: ["--counts-output", output.counts] if "counts" in output.keys() else []
    shell:
        r"""
        python {input.script:q} -p {input.parquet:q} -m {input.metadata:q} \
            -c {input.settings:q} -w {wildcards.tensor:q} -o {output.tidy:q} \
            {params.count_args:q} --threads {threads} --memory {resources.mem_mb}MB > {log:q} 2>&1
        """


use rule get_barnacle_tidy as get_barnacle_unsplit with:
    output:
        tidy=temp(fmt_barnacle_tidy)
    wildcard_constraints:
        tensor=unsplit_tensors,
        batch="[^/]+"


rule merge_barnacle_tidy:
    input:
        expand(fmt_barnacle_tidy, batch=barnacle_batches, allow_missing=True)
    output:
        fmt_barnacle_merge_tidy
    wildcard_constraints:
        tensor="[^/]+"
    shell:
        r"""
        awk '
            BEGIN {{
                # Check ordered pandas CSV headers before emitting any rows.
                if (ARGC < 2) {{
                    print "No tidy tables supplied" > "/dev/stderr"
                    exit 1
                }}
                for (i = 1; i < ARGC; i++) {{
                    file = ARGV[i]
                    if ((getline header < file) != 1 || header ~ /^[[:space:]]*$/) {{
                        print "Missing or unreadable CSV header:", file > "/dev/stderr"
                        exit 1
                    }}
                    close(file)
                    sub(/\r$/, "", header)
                    if (i == 1) expected = header
                    if (header != expected) {{
                        print "Incompatible CSV header:", file, "expected", expected, "got", header > "/dev/stderr"
                        exit 1
                    }}
                }}
            }}
            FNR == 1 && NR != 1 {{ next }}
            {{ print }}
        ' {input:q} > {output:q}
        """


use rule merge_barnacle_tidy as merge_barnacle_counts with:
    input:
        expand(fmt_barnacle_counts, batch=barnacle_batches, allow_missing=True)
    output:
        fmt_barnacle_merge_counts
    wildcard_constraints:
        tensor=split_tensors


rule get_edited_metadata:
    input:
        metadata=config['metadata_metat'],
        settings=ancient(config['fn_config']),
        script=config['dir_scripts'] + "/get_edited_metadata.py",
    # Only these two configuration fields affect metadata derivation.
    params:
        columns=tuple(config['build_barnacle_tidy'][k] for k in
                      ('sample_filt_rep_colname', 'batch_colname')),
    output:
        fn_edited_metadata,
    conda:
        "../envs/python-plots.yaml"
    log:
        "logs/get_edited_metadata.log"
    shell:
        r"""
        python {input.script:q} --input {input.metadata:q} --config {input.settings:q} \
            --output {output:q} > {log:q} 2>&1
        """


rule get_barnacle_metadata:
    input:
        metadata=fn_edited_metadata,
        settings=config['fn_config'],
        script=config['dir_scripts'] + "/get_barnacle_metadata.py",
    output:
        fn_barnacle_metadata,
    conda:
        "../envs/python.yaml"
    log:
        "logs/get_barnacle_metadata.log"
    shell:
        r"""
        python {input.script:q} --input {input.metadata:q} --config {input.settings:q} \
            --output {output:q} > {log:q} 2>&1
        """
