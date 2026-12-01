rule merge_db_fns_to_search:
    input:
        get_db_fns_seqs_to_search,
    output:
        temp(fmt_seqs_to_search.format(batch='db')),
    log:
        "logs/merge_fns_to_search.log"
    benchmark:
        "benchmarks/merge_fns_to_search.benchmark.txt"
    shell:
        """
        > {output:q} 2> {log:q}
        for fn in {input:q}; do
            if [[ $fn == *.gz ]]; then
                zcat "$fn" >> {output:q} 2>> {log:q}
            else
                cat "$fn" >> {output:q} 2>> {log:q}
            fi
        done
        """ 

rule hmmsearch_db:
    input:
        fn_seqs = fmt_seqs_to_search.format(batch='db'),
        fn_hmm = lambda w: config['dict_gene_hmmprofile'][w.gene],
    output:
        fn_table_hmm = fmt_table_hmm_db.format(gene='{gene}', batch='db'),
        fn_table_hmm_domain = fmt_table_hmm_domain_db.format(gene='{gene}', batch='db'),
        fn_stdout_hmm = temp(fmt_stdout_hmm_db.format(gene='{gene}', batch='db')),
        fn_hmm_hitnames = fmt_hmm_hitnames_db.format(gene='{gene}', batch='db'),
    params:
        thresh_score = config['hmmsearch']['thresh_score']
    log:
        "logs/hmmsearch/{gene}/db.log"
    benchmark:
        "benchmarks/hmmsearch/{gene}/db.benchmark.txt"
    threads:
        config['hmmsearch']['threads'],
    resources:
        mem_mb=config['hmmsearch']['mem_mb'],
        runtime=config['hmmsearch']['runtime'],
    conda:
        "../envs/hmmer.yaml"
    shell:
        """
        hmmsearch \
            --tblout {output.fn_table_hmm:q} \
            --domtblout {output.fn_table_hmm_domain:q} \
            -o {output.fn_stdout_hmm:q} \
            -T {params.thresh_score} \
            --cpu {threads} \
            {input.fn_hmm:q} \
            {input.fn_seqs:q} \
            2> {log:q}

        # Get headers from hmmtable
        # ignore Grep's exit status if it didn't find any matches
        (set +o pipefail; grep -v '^#' {output.fn_table_hmm} \
            | awk '{{print $1}}' \
            > {output.fn_hmm_hitnames}) \
            2>> {log:q} 
        """

rule get_db_hit_seqs:
    input:
        fn_hmm_hitnames_all = [
            fmt_hmm_hitnames_db.format(gene=g, batch='db') for g in GENES_DB_HMM
        ],
        fn_db_seqs = fmt_seqs_to_search.format(batch='db'),
    output:
        fn_db_hitseqs_all,
    log:
        "logs/get_db_hit_seqs.log"
    benchmark:
        "benchmarks/get_db_hit_seqs.benchmark.txt"
    threads: 4
    conda:
        "../envs/seqkit.yaml"
    shell:
        """
        seqkit grep -j {threads} \
            -f <(cat {input.fn_hmm_hitnames_all:q}) \
            {input.fn_db_seqs:q} \
            > {output:q} \
            2> {log:q}
        """


rule split_db_hitseqs_by_gene:
    input:
        fn_hitnames = fmt_hmm_hitnames_db.format(gene='{gene}', batch='db'),
        fn_db_seqs = fn_db_hitseqs_all,
    output:
        fmt_hmm_hitseqs_db.format(gene='{gene}', batch='db'),
    log:
        "logs/get_db_hit_seqs_target/{gene}.log"
    benchmark:
        "benchmarks/get_db_hit_seqs_target/{gene}.benchmark.txt"
    threads: config['hmmsearch']['threads']
    conda:
        "../envs/seqkit.yaml"
    shell:
        """
        seqkit grep -j {threads} \
            -f {input.fn_hitnames} \
            {input.fn_db_seqs:q} \
            > {output:q} \
            2> {log:q}
        """

rule merge_hmmsearch_db_headers:
    input:
        [fmt_hmm_hitnames_db.format(gene=g, batch='db') for g in GENES_DB_HMM],
    output:
        fn_db_hitnames_all
    shell:
        "cat {input:q} > {output:q}" 


rule get_hmms_db_best_hit:
    input:
        [fmt_table_hmm_db.format(gene=g, batch='db') for g in GENES_DB_HMM],
    output:
        fn_db_best_hit,
    log:
        "logs/get_hmms_db_best_hit.log"
    params: 
        script=config['dir_scripts'] + "/get_hmms_best_hit.py",
    shell:
        """
        python {params.script:q} \
            -i {input:q} \
            -o {output:q} \
            2> {log:q}
        """


    
