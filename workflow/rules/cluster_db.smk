import os

rule get_marferret_entry_ids:
    input:
        fn_aainfo = config['marferret']['fn_aainfo'],
        fns_hmm_hitnames = [
            fmt_hmm_hitnames_db.format(gene=g, batch='db') for g in GENES_DB_CLUST_EID
        ],
    output:
        fn_marf_hit_entry_ids,
    log:
        "logs/get_marferret_entry_ids.txt"
    shell:
        """
        echo \
            'aa_id\tentry_id\tsource_defline\tsource' \
            > {output:q}  2> {log:q}
        zgrep \
            -f <(cat {input.fns_hmm_hitnames}) {input.fn_aainfo:q} \
            | awk '{{print $0 "\tmarferret"}}' \
            >> {output:q} 2> {log:q}
        """
        # {{ zcat {input.fn_aainfo:q} || {{ rc=$?; (( rc == 141 )); }}; }}  | head -1 > {output:q} 2> {log:q}

rule get_isolate_entry_ids:
    input:
        fns_hmm_hitnames = [
            fmt_hmm_hitnames_db.format(gene=g, batch='db') for g in GENES_DB_CLUST_EID
        ],
    output:
        fn_iso_hit_entry_ids,
    log:
        "logs/get_isolate_entry_ids.log"
    threads: 1
    conda:
        "../envs/python.yaml"
    params:
        script=config['dir_scripts'] + "/get_isolate_entry_ids.py",
    shell:
        """
        python {params.script:q} \
            {input:q} \
            -o {output:q} \
            2> {log:q}
        """

rule get_marmicrodb_entry_ids:
    input:
        fn_db_hitseqs_all,
    output:
        fn_mmdb_hit_entry_ids,
    log:
        "logs/get_marferret_entry_ids.txt"
    conda:
        "../envs/python.yaml"
    params:
        script=config['dir_scripts'] + "/get_mmdb_entry_ids.py",
    shell:
        """
        python {params.script:q} \
            -i {input:q} \
            -o {output:q} \
            2> {log:q}
        """


rule merge_entry_ids:
    input:
        fn_marf_hit_entry_ids,
        fn_iso_hit_entry_ids,
        fn_mmdb_hit_entry_ids,
    output:
        fn_db_hit_entry_ids,
    log:
        "logs/merge_entry_ids.log"
    shell:
        """
        awk 'FNR>1 || NR==1' {input:q} > {output:q}
        """

rule merge_db_metadata:
    input:
        fn_marf = config['marferret']['metadata'],
        fn_iso = config['shiri_isolates']['metadata'],
        fn_mmdb = config['marferret']['mmdb_metadata'],
    output:
        fn_db_meta,
    log:
        "logs/merge_db_metadata.log"
    threads: 1
    conda:
        "../envs/python.yaml"
    params:
        script=config['dir_scripts'] + "/merge_db_metadata.py",
    shell:
        """
        python {params.script:q} \
            {input.fn_marf:q} {input.fn_iso:q} \
            -md {input.fn_mmdb} \
            -o {output:q} \
            2> {log:q}
        """


rule filter_entry_ids_by_tax:
    input:
        fn_entry_id_map = fn_db_hit_entry_ids,
        fn_db_metadata = fn_db_meta,
    output:
        fn_db_hit_entry_ids_taxfilt,
    log:
        "logs/filter_entry_ids_by_tax.txt"
    conda:
        "../envs/python.yaml"
    params: 
        script=config['dir_scripts'] + "/filter_entry_ids_by_tax.py",
        fn_config=config['fn_config'],
    shell:
        """
        python {params.script:q} \
            -i {input.fn_entry_id_map:q} \
            -m {input.fn_db_metadata:q} \
            -c {params.fn_config:q} \
            -o {output:q} \
            2> {log:q}
        """


rule filter_hit_names_by_tax:
    input:
        fn_entry_id_map = fn_db_hit_entry_ids_taxfilt,
        fn_hmm_hitnames_all = [
            fmt_hmm_hitnames_db.format(gene=g, batch='db') for g in PGENES_EXTRA
        ],
    output:
        fn_hit_names_prevalence,
    log:
        "logs/filter_hit_names_by_tax.txt"
    conda:
        "../envs/python.yaml"
    params: 
        script=config['dir_scripts'] + "/filter_hit_names_by_tax.py",
    shell:
        """
        python {params.script:q} \
            {input.fn_hmm_hitnames_all:q} \
            -i {input.fn_entry_id_map:q} \
            -o {output:q} \
            2> {log:q}
        """



###########################
## Main target genes plotted in tree
# split by species and cluster individually
###########################

checkpoint split_db_seqs_entry_id:
    input:
        fn_seqs = fmt_hmm_hitseqs_db.format(gene='{gene}', batch='db'),
        fn_eids = fn_db_hit_entry_ids,
    output:
        fastas=directory(dir_split_db_seqs_entry_id),
    log:
        "logs/split_db_seqs_entry_id/{gene}.log"
    threads: 1
    conda:
        "../envs/python.yaml"
    params:
        script=config['dir_scripts'] + "/split_db_seqs_entry_id.py",
    shell:
        """
        python {params.script:q} \
            -f {input.fn_seqs:q} \
            -m {input.fn_eids:q} \
            -o {output.fastas:q} \
            2> {log:q}
        """

def outputs_cluster_db_seqs(wildcards, which='clusters'):
    # Snakemake reevaluates this function after the checkpoint completes.
    fasta_dir = checkpoints.split_db_seqs_entry_id.get(gene=wildcards.gene).output.fastas

    gw = glob_wildcards(f'{fasta_dir}/{{entry}}.fasta')
    if which == 'clusters':
        return expand(
            fmt_db_clusters_entry, 
            gene=wildcards.gene, entry=gw.entry
        )
    elif which == 'rep_seqs':
        return expand(
            fmt_db_rep_seqs_entry,
            gene=wildcards.gene, entry=gw.entry
        )
    else:
        raise ValueError("Must specify 'which' as 'clusters' or 'rep_seqs'")


rule cluster_db_seqs_target:
    input:
        fmt_split_db_seqs_entry_id,
    output:
        fn_db_rep_seqs = fmt_db_rep_seqs_entry,
        fn_db_clusters = fmt_db_clusters_entry,
    params:
        bn_cluster = lambda wildcards, input, output: output.fn_db_rep_seqs.replace('_rep_seq.fasta',''),
        dir_tmp = lambda wildcards, input, output: os.path.dirname(output.fn_db_rep_seqs),
        min_seq_id = config['cluster_db_seqs']['min_seq_id'],
        coverage = config['cluster_db_seqs']['coverage'],
        cov_mode = config['cluster_db_seqs']['cov_mode'],
        clust_mode = config['cluster_db_seqs']['clust_mode'],
    log:
        "logs/cluster_db_seqs_target/{gene}/{entry}.log"
    benchmark:
        "benchmarks/cluster_db_seqs_target/{gene}/{entry}.benchmark.txt"
    threads:
        config['cluster_db_seqs']['threads'],
    resources:
        mem_mb=config['cluster_db_seqs']['mem_mb'],
        runtime=config['cluster_db_seqs']['runtime'],
    conda:
        "../envs/mmseqs2.yaml"
    shell:
        """
        mmseqs easy-cluster \
            {input:q} \
            {params.bn_cluster:q} \
            {params.dir_tmp:q} \
            --min-seq-id {params.min_seq_id} \
            -c {params.coverage} \
            --cov-mode {params.cov_mode} \
            --cluster-mode {params.clust_mode} \
            2> {log:q}
        """

rule merge_db_clusters_gene:
    input:
        fns_clust = lambda w: outputs_cluster_db_seqs(w, which='clusters'),
    output:
        fmt_db_clusters_gene,
    shell:
        """
        cat {input:q} > {output:q}
        """
        
rule merge_db_rep_seqs_gene:
    input:
        fns_seqs = lambda w: outputs_cluster_db_seqs(w, which='rep_seqs'),
    output:
        fmt_db_rep_seqs_gene,
    shell:
        """
        cat {input:q} > {output:q}
        """

rule merge_db_clusters_all:
    input:
        fns_clust = expand(fmt_db_clusters_gene, gene=GENES_DB_CLUST_EID),
    output:
        fn_db_clusters_all,
    shell:
        """
        cat {input:q} > {output:q}
        """
        
rule merge_db_rep_seqs_all:
    input:
        fns_seqs = expand(fmt_db_rep_seqs_gene, gene=GENES_DB_CLUST_EID),
    output:
        fn_db_rep_seqs_all,
    shell:
        """
        cat {input:q} > {output:q}
        """



###########################
## Genes added to tree as outgroup
# Often abundant, presence in many species, don't cluster by species, cluster all together
###########################


rule get_db_seqs_outgroup:
    input:
        fn_hmm_hitnames_all = [
            fmt_hmm_hitnames_db.format(gene=g, batch='db') for g in OGENES
        ],
        fn_db_seqs = fn_db_hitseqs_all,
    output:
        fn_db_hit_seqs_outgroup,
    log:
        "logs/get_db_seqs_outgroup.log"
    benchmark:
        "benchmarks/get_db_seqs_outgroup.benchmark.txt"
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


rule cluster_db_seqs_outgroup:
    input:
        fn_db_hit_seqs_outgroup,
    output:
        fn_db_rep_seqs = fn_db_rep_seqs_outgroup,
        fn_db_clusters = fn_db_clusters_outgroup,
    params:
        bn_cluster = lambda wildcards, input, output: output.fn_db_rep_seqs.replace('_rep_seq.fasta',''),
        dir_tmp = lambda wildcards, input, output: os.path.dirname(output.fn_db_rep_seqs),
        min_seq_id = config['cluster_db_seqs_outgroup']['min_seq_id'],
        coverage = config['cluster_db_seqs_outgroup']['coverage'],
        cov_mode = config['cluster_db_seqs_outgroup']['cov_mode'],
        clust_mode = config['cluster_db_seqs_outgroup']['clust_mode'],
    log:
        "logs/cluster_db_seqs_outgroup.log"
    benchmark:
        "benchmarks/cluster_db_seqs_outgroup.benchmark.txt"
    threads:
        config['cluster_db_seqs_outgroup']['threads'],
    resources:
        mem_mb=config['cluster_db_seqs_outgroup']['mem_mb'],
        runtime=config['cluster_db_seqs_outgroup']['runtime'],
    conda:
        "../envs/mmseqs2.yaml"
    shell:
        """
        mmseqs easy-cluster \
            {input:q} \
            {params.bn_cluster:q} \
            {params.dir_tmp:q} \
            --min-seq-id {params.min_seq_id} \
            -c {params.coverage} \
            --cov-mode {params.cov_mode} \
            --cluster-mode {params.clust_mode} \
            2> {log:q}
        """





