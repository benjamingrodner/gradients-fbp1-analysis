rule build_prevalence_fig:
    input:
        fn_entry_ids = fn_db_hit_entry_ids_taxfilt,
        fns_hitnames = fn_hit_names_prevalence,
        fn_clusters = fn_db_clusters_target_merge,
        fn_metadata = fn_db_meta,
    output:
        fn_prevalence_fig,
    log:
        "logs/build_prevalence_fig.log"
    threads: 1
    conda:
        "../envs/python.yaml"
    params:
        script=config['dir_scripts'] + "/build_prevalence_fig.py",
        genes=PGENES
    shell:
        """
        python {params.script:q} \
            --entry-id-map {input.fn_entry_ids:q}\
            --genes {params.genes} \
            --contig-name-files {input.fns_hitnames:q} \
            --cluster-globs {input.fn_clusters:q} \
            --metadata {input.fn_metadata:q} \
            --output-prefix {output:q} \
            2> {log:q}
        """


