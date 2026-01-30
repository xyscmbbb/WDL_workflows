version 1.0

# This workflow processes ATAC-seq data using Cell Ranger ATAC.

workflow CellRangerAtacCount {
  input {
    String sample_id

    # ATAC FASTQs (paired-end); indexes optional
    Array[File] atac_fastqs_read1
    Array[File] atac_fastqs_read2
    Array[File]? atac_fastqs_i1
    Array[File]? atac_fastqs_i2

    String reference_tgz_url
    String output_gcs_prefix

    # Optional knobs
    String? atac_chemistry = "auto"     # e.g. "auto" (default)

    Int n_cores = 16
    Int mem_gb  = 64
    Int disk_gb = 400

    # Preemptibles (a.k.a. Spot VMs) — number of preemptible attempts
    Int preemptible_tries = 2

    # Provide an image that already contains cellranger-atac + gcloud/gsutil
    String docker = "docker.io/xyscmbbb/cellranger-atac:0.1.0"
  }

  call RunCellRangerAtacCount {
    input:
      sample_id          = sample_id,
      atac_fastqs_read1  = atac_fastqs_read1,
      atac_fastqs_read2  = atac_fastqs_read2,
      atac_fastqs_i1     = atac_fastqs_i1,
      atac_fastqs_i2     = atac_fastqs_i2,
      reference_tgz_url  = reference_tgz_url,
      output_gcs_prefix  = output_gcs_prefix,
      atac_chemistry     = atac_chemistry,
      n_cores            = n_cores,
      mem_gb             = mem_gb,
      disk_gb            = disk_gb,
      preemptible_tries  = preemptible_tries,
      docker             = docker
  }

  output {
    String output_folder = RunCellRangerAtacCount.output_folder
  }
}

task RunCellRangerAtacCount {
  input {
    String        sample_id
    Array[File]   atac_fastqs_read1
    Array[File]   atac_fastqs_read2
    Array[File]?  atac_fastqs_i1
    Array[File]?  atac_fastqs_i2

    String reference_tgz_url
    String output_gcs_prefix

    String? atac_chemistry = "auto"

    Int? n_cores = 16
    Int? mem_gb  = 64
    Int? disk_gb = 400

    # Number of preemptible attempts (Cromwell/Google backend)
    Int? preemptible_tries = 2

    String docker = "docker.io/xyscmbbb/cellranger-atac:0.1.0"
  }

  command <<<
    set -euo pipefail
    export TMPDIR="$(pwd)"   # ensure temps land on the attached disk

    log(){ echo "[$(date +"%F %T")] $*"; }
    export -f log

    mkdir -p ref atac_fastqs
    log "Downloading reference (streaming untar)..."
    gsutil -m cat "~{reference_tgz_url}" | tar -zx -C ref
    REF_PATH=$(find ref -mindepth 1 -maxdepth 1 -type d | head -n1)
    log "Reference unpacked at: ${REF_PATH}"

    log "Symlinking FASTQs into ./atac_fastqs"
    for fq in ~{sep=' ' atac_fastqs_read1}; do ln -s "$fq" atac_fastqs/; done
    for fq in ~{sep=' ' atac_fastqs_read2}; do ln -s "$fq" atac_fastqs/; done
    # Optional index reads, if provided
    if [[ "~{defined(atac_fastqs_i1) && length(select_first([atac_fastqs_i1, []])) > 0}" == "true" ]]; then
      for fq in ~{sep=' ' select_first([atac_fastqs_i1, []])}; do ln -s "$fq" atac_fastqs/; done
    fi
    if [[ "~{defined(atac_fastqs_i2) && length(select_first([atac_fastqs_i2, []])) > 0}" == "true" ]]; then
      for fq in ~{sep=' ' select_first([atac_fastqs_i2, []])}; do ln -s "$fq" atac_fastqs/; done
    fi

    log "Extracting unique ATAC sample prefixes from R1"
    ATAC_SAMPLES=()
    for fastq in ~{sep=' ' atac_fastqs_read1}; do
      bn=$(basename "$fastq")
      # strip .fastq.gz and standard Illumina suffix _S{n}_L{nnn}_R{1,2,3}_{nnn}
      sample=$(echo "$bn" | sed 's/\.fastq\.gz$//' | sed 's/_S[0-9]*_L[0-9]*_R[123]_[0-9]*$//')
      # uniquify
      if [[ ! " ${ATAC_SAMPLES[@]-} " =~ " ${sample} " ]]; then
        ATAC_SAMPLES+=("$sample")
        log "Found ATAC sample: $sample"
      fi
    done
    log "ATAC samples: ${ATAC_SAMPLES[*]-<none>}"

    # Join samples with commas for --sample
    SAMPLES_CSV=""
    if [[ ${#ATAC_SAMPLES[@]} -gt 0 ]]; then
      SAMPLES_CSV="$(IFS=,; echo "${ATAC_SAMPLES[*]}")"
    fi
    log "Comma-separated --sample: ${SAMPLES_CSV}"

    # Compose optional flags based on provided inputs
    OPTS=()
    ~{if defined(atac_chemistry) then 'OPTS+=("--chemistry=' + atac_chemistry + '")' else '' }

    log "Running cellranger-atac count..."
    cellranger-atac count \
      --id="~{sample_id}" \
      --fastqs="$PWD/atac_fastqs" \
      ~{if defined(atac_chemistry) then '' else ''} \
      --reference="${REF_PATH}" \
      --sample="${SAMPLES_CSV}" \
      --localcores=~{n_cores} \
      --localmem=~{mem_gb} \
      "${OPTS[@]}"

    log "Syncing results to GCS..."
    gsutil -m rsync -r "~{sample_id}" "~{output_gcs_prefix}/~{sample_id}"
    log "Done."
  >>>

  output {
    String output_folder = "~{output_gcs_prefix}/~{sample_id}"
  }

  runtime {
    docker: docker
    cpu: n_cores
    memory: mem_gb + " GB"
    disks: "local-disk " + disk_gb + " SSD"
    # Enable preemptibles; Cromwell on Google backend interprets this as the number
    # of preemptible attempts before falling back to a normal VM.
    preemptible: preemptible_tries
  }

  meta {
    author: "Yushan Xu"
    contributor: "Eugenio Mattei"
  }
}
