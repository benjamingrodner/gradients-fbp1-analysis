
rule plot_transcript_abundance:
    input:
        tidy=fmt_barnacle_merge_tidy,
        metadata=fn_edited_metadata,
        settings=fn_transcript_plot_config,
        centers=fn_latitude_centers,
        plotter=fn_plot_transcript_abundance,
    output:
        # The available fractions and configured groups determine the file set.
        plots=directory(fmt_transcript_plots),
    wildcard_constraints:
        tensor="[^/]+",
        gene="(?!inc$)[^/]+",  # Reserve the incubation output directory.
    log:
        fmt_transcript_plot_log
    benchmark:
        fmt_transcript_plot_benchmark
    conda:
        "../envs/python-plots.yaml"
    shell:
        r"""
        python {input.plotter:q} \
            --tidy {input.tidy:q} \
            --metadata {input.metadata:q} \
            --config {input.settings:q} \
            --gene {wildcards.gene:q} \
            --outdir {output.plots:q} \
            > {log:q} 2>&1
        """

rule plot_transcript_abundance_all:
    input:
        expand(
            fmt_transcript_plots,
            tensor=config['build_barnacle_tidy']['dict_tensors'].keys(),
            gene=config['transcript_plots']['genes'],
        ),
