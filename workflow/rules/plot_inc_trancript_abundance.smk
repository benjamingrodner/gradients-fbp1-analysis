# Incubation endpoints are selected from the shared Barnacle tables by metadata.
inc_cfg = config["transcript_plots"]["inc"]
inc_tensors = inc_cfg["tensors"]

# Snapshot effective settings, including command-line overrides. Plot appearance and
# selected genes do not affect library assembly or the all-KO model fits.
inc_model = {
    "plot_groups": inc_cfg["plot_groups"],
    # The model checks treatment membership. Only the figure needs display order.
    "dict_rexp_order": {exp: sorted(labels) for exp, labels in inc_cfg["dict_rexp_order"].items()},
}
inc_model["deseq"] = {k: v for k, v in inc_cfg["deseq"].items() if k != "significance_column"}
inc_settings = {
    "model": {"transcript_plots": {"genes": [], "inc": inc_model}},
    "plot": {"transcript_plots": {"genes": config["transcript_plots"]["genes"],
                                  "inc": inc_cfg}},
}

rule inc_settings:
    output:
        fmt_inc_settings
    wildcard_constraints:
        stage="model|plot"
    params:
        contents=lambda wc: yaml.safe_dump(inc_settings[wc.stage], sort_keys=True)
    shell:
        "printf '%s' {params.contents:q} > {output:q}"


rule run_inc_deseq:
    input:
        counts=fmt_barnacle_merge_counts,
        metadata=fn_edited_metadata,
        settings=fmt_inc_settings.format(stage="model"),
        script=fn_run_inc_deseq,
        helper=fn_inc_data,
    output:
        stats=directory(fmt_deseq_inc)
    wildcard_constraints:
        tensor="[^/]+"
    threads: inc_cfg["deseq"]["threads"]
    log:
        fmt_inc_deseq_log
    conda:
        "../envs/deseq.yaml"
    shell:
        r"""
        python {input.script:q} --config {input.settings:q} --metadata {input.metadata:q} \
            --counts {input.counts:q} --threads {threads} --output {output.stats:q} > {log:q} 2>&1
        """


rule plot_inc_abundance:
    input:
        stats=fmt_deseq_inc,
        tidy=fmt_barnacle_merge_tidy,
        metadata=fn_edited_metadata,
        settings=fmt_inc_settings.format(stage="plot"),
        script=fn_plot_inc_abundance,
        helper=fn_inc_data,
    output:
        plots=directory(fmt_inc_plots)
    wildcard_constraints:
        tensor="[^/]+"
    log:
        fmt_inc_plot_log
    conda:
        "../envs/python-plots.yaml"
    shell:
        r"""
        python {input.script:q} --config {input.settings:q} --metadata {input.metadata:q} \
            --tidy {input.tidy:q} --stats {input.stats:q} --output {output.plots:q} > {log:q} 2>&1
        """


rule plot_inc_abundance_all:
    input:
        expand(fmt_inc_plots, tensor=inc_tensors)
