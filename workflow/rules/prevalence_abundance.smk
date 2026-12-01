rule build_prevalence_table:
    input:
        fn_entry_ids = fn_db_hit_entry_ids_taxfilt,
        fns_hitnames = [
            fmt_hmm_hitnames_db.format(gene=g, batch='db')
            for g in PGENES
        ],
        fn_clusters = [
            fmt_db_clusters_gene.format(gene=g) for g in PGENES
        ],
        fn_metadata = fn_db_meta,
    output:
        fn_prevalence_table,
    log:
        "logs/build_prevalence_table.log"
    threads: 1
    conda:
        "../envs/python.yaml"
    params:
        script=config['dir_scripts'] + "/build_prevalence_table.py",
        genes=PGENES,
        config=config['fn_config'],
    shell:
        """
        python {params.script:q} \
            --entry-id-map {input.fn_entry_ids:q}\
            --genes {params.genes} \
            --contig-name-files {input.fns_hitnames:q} \
            --cluster-globs {input.fn_clusters:q} \
            --metadata {input.fn_metadata:q} \
            --output {output:q} \
            --config {params.config:q} \
            2> {log:q}
        """

rule plot_prevalence_fig_genome:
    input:
        fn_prevalence_table
    output:
        fn_prevalence_fig_genome,
    log:
        "logs/plot_prevalence_fig_genome.log"
    threads: 1
    conda:
        "../envs/python-plots.yaml"
    params:
        script=config['dir_scripts'] + "/plot_prevalence_fig.py",
        genes=PGENES,
        config=config['fn_config'],
        dtps=['genome'],
        figsize=config['prevalence']['figsize_genome'],
    shell:
        """
        python {params.script:q} \
            --prevalence-table {input:q} \
            --genes {params.genes} \
            --output {output:q} \
            --config {params.config:q} \
            --dtps {params.dtps} \
            --figsize {params.figsize} \
            2> {log:q}
        """

rule plot_prevalence_fig_tsa:
    input:
        fn_prevalence_table
    output:
        fn_prevalence_fig_tsa,
    log:
        "logs/plot_prevalence_fig_tsa.log"
    threads: 1
    conda:
        "../envs/python-plots.yaml"
    params:
        script=config['dir_scripts'] + "/plot_prevalence_fig.py",
        genes=PGENES,
        config=config['fn_config'],
        dtps=['TSA'],
        figsize=config['prevalence']['figsize_tsa'],
    shell:
        """
        python {params.script:q} \
            --prevalence-table {input:q} \
            --genes {params.genes} \
            --output {output:q} \
            --config {params.config:q} \
            --dtps {params.dtps} \
            --figsize {params.figsize} \
            2> {log:q}
        """

rule plot_prevalence_fig_all:
    input:
        fn_prevalence_table
    output:
        fn_prevalence_fig_all,
    log:
        "logs/plot_prevalence_fig_all.log"
    threads: 1
    conda:
        "../envs/python-plots.yaml"
    params:
        script=config['dir_scripts'] + "/plot_prevalence_fig.py",
        genes=PGENES,
        config=config['fn_config'],
        dtps=['genome','TSA','SAG','MAG'],
        mincounts=[0,1,0,0],
        figsize=config['prevalence']['figsize_all'],
    shell:
        """
        python {params.script:q} \
            --prevalence-table {input:q} \
            --genes {params.genes} \
            --output {output:q} \
            --config {params.config:q} \
            --dtps {params.dtps} \
            --mincounts {params.mincounts} \
            --figsize {params.figsize} \
            2> {log:q}
        """

