version 1.1

workflow panoply_scion_workflow {
  input {
    String ome
    File pome_gct_file
    File mrna_gct_file
    File? TF_file         # regulator/TF gene list; if omitted, falls back to list bundled into the Docker image
    File yaml             # master parameter file

    String? gene_id_col
    String? ptm_type
    String? clustering_method
    Float? weight_threshold
    Boolean? normalize
    String? ptm_sep
    Int? seed
    Int? nb_trees

    Int? n_permutations
    String? permute_dim
    Int? base_seed
    Float? target_fdr

    Int num_cores = 8
    Int memory = 32
    Int disk_space = 50
    Int num_preemptions = 0
  }

  call panoply_scion_run_real {
    input:
      ome = ome,
      mrna_gct_file = mrna_gct_file,
      pome_gct_file = pome_gct_file,
      TF_file = TF_file,
      yaml = yaml,
      gene_id_col = gene_id_col,
      ptm_type = ptm_type,
      clustering_method = clustering_method,
      weight_threshold = weight_threshold,
      normalize = normalize,
      num_cores = num_cores,
      ptm_sep = ptm_sep,
      seed = seed,
      nb_trees = nb_trees,
      n_permutations = n_permutations,
      memory = memory,
      disk_space = disk_space,
      num_preemptions = num_preemptions
  }

  scatter (i in range(panoply_scion_run_real.permutation_count)) {
    call panoply_scion_run_permutation {
      input:
        yaml = yaml,
        target_rds = panoply_scion_run_real.target_rds,
        reg_rds = panoply_scion_run_real.reg_rds,
        cluster_assignment_rds = panoply_scion_run_real.cluster_assignment_rds,
        params_rds = panoply_scion_run_real.params_rds,
        index = i + 1,
        base_seed = base_seed,
        permute_dim = permute_dim,
        num_cores = num_cores,
        memory = memory,
        disk_space = disk_space,
        num_preemptions = num_preemptions
    }
  }

  call panoply_scion_aggregate_fdr {
    input:
      network_rds = panoply_scion_run_real.network_rds,
      network_tsv = panoply_scion_run_real.network_tsv,
      permutation_files = panoply_scion_run_permutation.permutation_rds,
      yaml = yaml,
      target_fdr = target_fdr,
      num_preemptions = num_preemptions
  }

  output {
    File real_network_tsv = panoply_scion_run_real.network_tsv
    File thresholded_network_tsv = panoply_scion_aggregate_fdr.thresholded_network_tsv
    File fdr_curve_pdf = panoply_scion_aggregate_fdr.fdr_curve_pdf
    File weight_comparison_pdf = panoply_scion_aggregate_fdr.weight_comparison_pdf
    File? network_plot_png = panoply_scion_aggregate_fdr.network_plot_png
    File fdr_result_rds = panoply_scion_aggregate_fdr.fdr_result_rds
    File results_tar = panoply_scion_aggregate_fdr.results_tar
  }

  meta {
    author : "Natalie Clark"
    email : "nclark@broadinstitute.org"
  }
}

task panoply_scion_run_real {
  input {
    String ome
    File mrna_gct_file
    File pome_gct_file
    File? TF_file
    File yaml
    String? gene_id_col
    String? ptm_type
    String? clustering_method
    Float? weight_threshold
    Boolean? normalize
    Int num_cores
    String? ptm_sep
    Int? seed
    Int? nb_trees
    Int? n_permutations
    Int memory
    Int disk_space
    Int num_preemptions
  }

  command <<<
    set -euo pipefail
    Rscript /prot/proteomics/Projects/PGDAC/src/scion_run_real.R \
      --target_data_file ~{mrna_gct_file} \
      --reg_data_file ~{pome_gct_file} \
      --ome ~{ome} \
      --yaml ~{yaml} \
      ~{if defined(gene_id_col) then "--gene_id_col '~{gene_id_col}'" else ""} \
      ~{if defined(ptm_type) then "--ptm_type ~{ptm_type}" else ""} \
      ~{if defined(TF_file) then "--reg_genes_file ~{TF_file}" else ""} --gene_list_header FALSE \
      ~{if defined(clustering_method) then "--clustering_method ~{clustering_method}" else ""} \
      ~{if defined(weight_threshold) then "--weightthreshold ~{weight_threshold}" else ""} \
      ~{if defined(normalize) then "--normalize ~{normalize}" else ""} \
      --num_cores ~{num_cores} \
      ~{if defined(ptm_sep) then "--ptm_sep '~{ptm_sep}'" else ""} \
      ~{if defined(seed) then "--seed ~{seed}" else ""} \
      ~{if defined(nb_trees) then "--nb_trees ~{nb_trees}" else ""} \
      ~{if defined(n_permutations) then "--n_permutations ~{n_permutations}" else ""} \
      --out_dir out

    cp out/network.tsv "out/~{ome}-SCION-network-full.tsv"
  >>>

  output {
    File network_tsv = "out/~{ome}-SCION-network-full.tsv"
    File network_rds = "out/network.rds"
    File target_rds = "out/target.rds"
    File reg_rds = "out/reg.rds"
    File cluster_assignment_rds = "out/cluster_assignment.rds"
    File params_rds = "out/params.rds"
    Int permutation_count = read_int("out/n_permutations.txt")
  }

  runtime {
    container : "broadcptacdev/panoply_scion:test"
    memory : "~{memory}GB"
    disks : "local-disk ~{disk_space} SSD"
    cpu : num_cores
    preemptible : num_preemptions
  }
}

task panoply_scion_run_permutation {
  input {
    File yaml
    File target_rds
    File reg_rds
    File cluster_assignment_rds
    File params_rds
    Int index
    Int? base_seed
    String? permute_dim
    Int num_cores
    Int memory
    Int disk_space
    Int num_preemptions
  }

  command <<<
    set -euo pipefail
    Rscript /prot/proteomics/Projects/PGDAC/src/scion_run_permutation.R \
      --target_rds ~{target_rds} \
      --reg_rds ~{reg_rds} \
      --cluster_assignment_rds ~{cluster_assignment_rds} \
      --params_rds ~{params_rds} \
      --index ~{index} \
      --yaml ~{yaml} \
      ~{if defined(base_seed) then "--base_seed ~{base_seed}" else ""} \
      ~{if defined(permute_dim) then "--permute_dim ~{permute_dim}" else ""} \
      --num_cores ~{num_cores} \
      --out_dir out
  >>>

  output {
    File permutation_rds = glob("out/permutation_*.rds")[0]
  }

  runtime {
    container : "broadcptacdev/panoply_scion:latest"
    memory : "~{memory}GB"
    disks : "local-disk ~{disk_space} SSD"
    cpu : num_cores
    preemptible : num_preemptions
  }
}

task panoply_scion_aggregate_fdr {
  input {
    File network_rds
    File network_tsv
    Array[File] permutation_files
    File yaml
    Float? target_fdr
    Int num_preemptions
  }

  command <<<
    set -euo pipefail
    mkdir -p permutations
    for f in ~{sep(" ", permutation_files)}; do
      cp "$f" permutations/
    done

    Rscript /prot/proteomics/Projects/PGDAC/src/scion_aggregate_fdr.R \
      --network_rds ~{network_rds} \
      --network_tsv ~{network_tsv} \
      --permutation_dir permutations \
      --yaml ~{yaml} \
      ~{if defined(target_fdr) then "--target_fdr ~{target_fdr}" else ""} \
      --out_dir out
  >>>

  output {
    File thresholded_network_tsv = "out/thresholded_network.tsv"
    File fdr_curve_pdf = "out/fdr_curve.pdf"
    File weight_comparison_pdf = "out/weight_comparison.pdf"
    File? network_plot_png = "out/network_plot.png"
    File fdr_result_rds = "out/fdr_result.rds"
    File results_tar = "out/scion_results.tar.gz"
  }

  runtime {
    container : "broadcptacdev/panoply_scion:latest"
    memory : "8GB"
    disks : "local-disk 20 SSD"
    cpu : 1
    preemptible : num_preemptions
  }
}
