version 1.0

#
# Cell Ranger GEX + CRISPR (Feature Barcode) workflow
#

workflow CellRangerGexCount {
  input {
    String sample_id

    Array[File] gex_fastqs_read1
    Array[File] gex_fastqs_read2
    Array[File] crispr_fastqs_read1
    Array[File] crispr_fastqs_read2

    String reference_tgz_url
    String output_gcs_prefix
    File   feature_reference_csv

    # Options
    String? library_chemistry = "auto"
    String? create_bam        = "true"
    Boolean check_library_compatibility = false

    # Resources / runtime
    Int n_cores = 16
    Int mem_gb  = 64
    Int disk_gb = 400
    String docker = "docker.io/xyscmbbb/cellranger:9.0.1"
  }

  call RunCellRangerGexCount {
    input:
      sample_id                   = sample_id,
      gex_fastqs_read1            = gex_fastqs_read1,
      gex_fastqs_read2            = gex_fastqs_read2,
      crispr_fastqs_read1         = crispr_fastqs_read1,
      crispr_fastqs_read2         = crispr_fastqs_read2,
      reference_tgz_url           = reference_tgz_url,
      output_gcs_prefix           = output_gcs_prefix,
      feature_reference_csv       = feature_reference_csv,
      library_chemistry           = select_first([library_chemistry, "auto"]),
      create_bam                  = select_first([create_bam, "true"]),
      check_library_compatibility = check_library_compatibility,
      n_cores                     = n_cores,
      mem_gb                      = mem_gb,
      disk_gb                     = disk_gb,
      docker                      = docker
  }

  output {
    String output_folder = RunCellRangerGexCount.output_folder
  }
}

task RunCellRangerGexCount {
  input {
    String sample_id

    Array[File] gex_fastqs_read1
    Array[File] gex_fastqs_read2
    Array[File] crispr_fastqs_read1
    Array[File] crispr_fastqs_read2

    String reference_tgz_url
    String output_gcs_prefix
    File   feature_reference_csv

    String library_chemistry = "auto"
    String create_bam        = "true"
    Boolean check_library_compatibility = false

    Int n_cores = 16
    Int mem_gb  = 64
    Int disk_gb = 400

    String docker = "docker.io/xyscmbbb/cellranger:9.0.1"
  }

  command <<<
    set -euo pipefail
    export TMPDIR="$(pwd)"

    log(){ echo "[$(date +'%F %T')] $*"; }

    mkdir -p ref gex_fastqs crispr_fastqs

    log "Fetching reference tarball..."
    gsutil -m cat "~{reference_tgz_url}" | tar -zx -C ref

    REF_PATH="$(find ref -mindepth 1 -maxdepth 1 -type d | head -n1)"
    log "Reference extracted at: ${REF_PATH}"

    # Helper to build a new FASTQ name from original basename:
    #   original: JL_084_it10_well_2_S1_L001_R1_001.fastq.gz
    #   sample_id: JL_084_it10_plate_3
    #   new: JL_084_it10_plate_3_S2_L001_R1_001.fastq.gz
    build_new_name() {
      local base="$1"
      local sample_id="~{sample_id}"

      # strip .fastq.gz
      local stem="${base%.fastq.gz}"

      # parse well number from "well_N"
      local well="1"
      if [[ "$stem" =~ well_([0-9]+)_ ]]; then
        well="${BASH_REMATCH[1]}"
      fi

      # tail after original "_S*_"
      # e.g. JL_084_it10_well_2_S1_L001_R1_001 -> L001_R1_001
      local tail
      tail="$(echo "$stem" | sed 's/.*_S[0-9]*_//')"

      # new basename
      echo "${sample_id}_S${well}_${tail}.fastq.gz"
    }

    log "Symlinking GEX FASTQs with new names..."
    for fq in ~{sep=' ' gex_fastqs_read1}; do
      base="$(basename "$fq")"
      new_base="$(build_new_name "$base")"
      ln -s "$fq" "gex_fastqs/$new_base"
    done
    for fq in ~{sep=' ' gex_fastqs_read2}; do
      base="$(basename "$fq")"
      new_base="$(build_new_name "$base")"
      ln -s "$fq" "gex_fastqs/$new_base"
    done

    log "Symlinking CRISPR FASTQs with new names..."
    for fq in ~{sep=' ' crispr_fastqs_read1}; do
      base="$(basename "$fq")"
      new_base="$(build_new_name "$base")"
      ln -s "$fq" "crispr_fastqs/$new_base"
    done
    for fq in ~{sep=' ' crispr_fastqs_read2}; do
      base="$(basename "$fq")"
      new_base="$(build_new_name "$base")"
      ln -s "$fq" "crispr_fastqs/$new_base"
    done

    # Helper to deduplicate sample names:
    # return 0 if NEW (not present in array) → OK to push
    # return 1 if already present
    uniq_push() {
      local v="$1"; shift
      for x in "$@"; do
        [[ "$x" == "$v" ]] && return 1
      done
      return 0
    }

    # Build sample lists from the *renamed* files (R1 only, per Cell Ranger convention)
    declare -a GEX_SAMPLES=()
    for fq in gex_fastqs/*_R1_*.fastq.gz; do
      base="$(basename "$fq")"
      # strip .fastq.gz and trailing _S*_L*_R*_* so only sample prefix remains
      sample="$(echo "$base" | sed 's/\.fastq\.gz$//' | sed 's/_S[0-9]*_L[0-9]*_R[12]_[0-9]*$//')"
      if uniq_push "$sample" "${GEX_SAMPLES[@]}"; then
        GEX_SAMPLES+=("$sample")
      fi
    done

    declare -a CRISPR_SAMPLES=()
    for fq in crispr_fastqs/*_R1_*.fastq.gz; do
      base="$(basename "$fq")"
      sample="$(echo "$base" | sed 's/\.fastq\.gz$//' | sed 's/_S[0-9]*_L[0-9]*_R[12]_[0-9]*$//')"
      if uniq_push "$sample" "${CRISPR_SAMPLES[@]}"; then
        CRISPR_SAMPLES+=("$sample")
      fi
    done

    log "GEX samples: ${GEX_SAMPLES[*]}"
    log "CRISPR samples: ${CRISPR_SAMPLES[*]}"

    log "Writing libraries.csv..."
    {
      echo "fastqs,sample,library_type"
      for s in "${GEX_SAMPLES[@]}"; do
        echo "$PWD/gex_fastqs,$s,Gene Expression"
      done
      for s in "${CRISPR_SAMPLES[@]}"; do
        echo "$PWD/crispr_fastqs,$s,CRISPR Guide Capture"
      done
    } > libraries.csv
    cat libraries.csv

    log "Running cellranger count..."
    cellranger count \
      --id="~{sample_id}" \
      --libraries="libraries.csv" \
      --transcriptome="${REF_PATH}" \
      --feature-ref="~{feature_reference_csv}" \
      --chemistry="~{library_chemistry}" \
      --create-bam="~{create_bam}" \
      --nosecondary \
      --localcores=~{n_cores} \
      --localmem=~{mem_gb} \
      --check-library-compatibility=~{if check_library_compatibility then "true" else "false"}

    log "Syncing results to GCS..."
    gsutil -m rsync -r "~{sample_id}" "~{output_gcs_prefix}/~{sample_id}"
  >>>

  output {
    String output_folder = "~{output_gcs_prefix}/~{sample_id}"
  }

  runtime {
    docker: docker
    cpu: n_cores
    memory: mem_gb + " GB"
    disks: "local-disk " + disk_gb + " SSD"
  }

  meta {
    author: "Yushan Xu"
    contributor: "Eugenio Mattei"
  }

  parameter_meta {
    gex_fastqs_read1: {description: "R1 FASTQs for GEX libraries (original well_i files in GCS)"}
    gex_fastqs_read2: {description: "R2 FASTQs for GEX libraries (original well_i files in GCS)"}
    crispr_fastqs_read1: {description: "R1 FASTQs for CRISPR libraries (original well_i files in GCS)"}
    crispr_fastqs_read2: {description: "R2 FASTQs for CRISPR libraries (original well_i files in GCS)"}
    reference_tgz_url: {description: "GCS URL to Cell Ranger reference tarball (.tar.gz)"}
    feature_reference_csv: {description: "Feature reference CSV describing CRISPR guides"}
    library_chemistry: {description: "Chemistry autodetect or explicit (e.g., auto, SC3Pv4)"}
    create_bam: {description: "Whether to create BAM (true/false as string)"}
    check_library_compatibility: {description: "Cell Ranger flag to enforce library compatibility check"}
    output_gcs_prefix: {description: "Destination GCS folder prefix for outputs"}
  }
}
