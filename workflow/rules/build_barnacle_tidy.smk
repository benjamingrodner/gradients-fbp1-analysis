rule get_barnacle_tidy:
    input:
        parquet = fmt_custom_ann,
        metadata = config['metadata_metat'],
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
        cfg = config['fn_config'],
        script = config['dir_scripts'] + "/get_barnacle_tidy.py"
    shell:
        """
        python {params.script:q} \
            -p {input.parquet:q} \
            -c {params.cfg:q} \
            -w {wildcards.tensor:q} \
            -m {input.metadata:q} \
            -o {output:q} \
            --threads {threads} \
            --memory {resources.mem_mb}MB \
            > {log:q} 2>&1
        """

rule merge_barnacle_tidy:
    input:
        [
            fmt_barnacle_tidy.format(
                batch=b, 
                tensor='{tensor}'
            ) for b in config['build_barnacle_tidy']['batches_to_run']
        ],
    output:
        fmt_barnacle_merge_tidy,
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


rule get_edited_metadata:
    input:
        metadata=config['metadata_metat'],
        settings=config['fn_config'],
        script=config['dir_scripts'] + "/get_edited_metadata.py",
    output:
        fn_edited_metadata,
    conda:
        "../envs/python.yaml"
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
