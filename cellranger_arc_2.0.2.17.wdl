version 1.0

#
# - Accepts explicit FASTQ file arrays (R1/R2) for GEX and ATAC
# - Requires ATAC I1/I2 index FASTQs and symlinks them into atac_fastqs/
# - Symlinks FASTQs into local folders
# - Auto-derives sample prefixes to build libraries.csv
# - Unpacks reference tgz from GCS URL
# - Runs cellranger-arc count and rsyncs outputs to GCS
#

workflow CellRangerArcCount {
  input {
    String sample_id

    # GEX FASTQs
    Array[File] gex_fastqs_read1
    Array[File] gex_fastqs_read2

    # ATAC FASTQs (paired-end; if you have R1/R3 scheme, pass those as read1/read2 respectively)
    Array[File] atac_fastqs_read1
    Array[File] atac_fastqs_read2

    # REQUIRED: ATAC index FASTQs to also place in atac_fastqs/
    Array[File] atac_fastqs_index1
    Array[File] atac_fastqs_index2

    # Reference (tgz) and output prefix (GCS)
    String reference_tgz_url
    String output_gcs_prefix

    # Resources & container
    Int n_cores = 16
    Int mem_gb  = 64
    Int disk_gb = 400
    Int preemptible_tries = 1
    String docker = "docker.io/xyscmbbb/cellranger-arc:0.1.0"
  }

  call RunCellRangerArcCount {
    input:
      sample_id            = sample_id,
      gex_fastqs_read1     = gex_fastqs_read1,
      gex_fastqs_read2     = gex_fastqs_read2,
      atac_fastqs_read1    = atac_fastqs_read1,
      atac_fastqs_read2    = atac_fastqs_read2,
      atac_fastqs_index1   = atac_fastqs_index1,
      atac_fastqs_index2   = atac_fastqs_index2,
      reference_tgz_url    = reference_tgz_url,
      output_gcs_prefix    = output_gcs_prefix,
      n_cores              = n_cores,
      mem_gb               = mem_gb,
      disk_gb              = disk_gb,
      preemptible_tries    = preemptible_tries,
      docker               = docker
  }

  output {
    String output_folder = RunCellRangerArcCount.output_folder
  }
}

task RunCellRangerArcCount {
  input {
    String sample_id

    Array[File] gex_fastqs_read1
    Array[File] gex_fastqs_read2

    Array[File] atac_fastqs_read1
    Array[File] atac_fastqs_read2

    # REQUIRED: ATAC I1/I2
    Array[File] atac_fastqs_index1
    Array[File] atac_fastqs_index2

    String reference_tgz_url
    String output_gcs_prefix

    Int? n_cores = 16
    Int? mem_gb  = 64
    Int? disk_gb = 400
    Int? preemptible_tries = 1
    String docker = "docker.io/xyscmbbb/cellranger-arc:0.1.0"
  }

  command <<<
    set -euo pipefail
    export TMPDIR="$(pwd)"

    log(){ echo "[$(date +"%F %T")] $*"; }
    export -f log

    mkdir -p ref gex_fastqs atac_fastqs

    log "Downloading and unpacking ARC reference..."
    gsutil -m cat "~{reference_tgz_url}" | tar -zx -C ref
    REF_PATH=$(find ref -mindepth 1 -maxdepth 1 -type d | head -n1)
    if [[ -z "${REF_PATH:-}" ]]; then
      echo "ERROR: Reference directory not found after unpacking." >&2
      exit 11
    fi
    log "Reference at: ${REF_PATH}"

    log "Symlinking GEX FASTQs..."
    for fq in ~{sep=' ' gex_fastqs_read1}; do ln -s "$fq" gex_fastqs/; done
    for fq in ~{sep=' ' gex_fastqs_read2}; do ln -s "$fq" gex_fastqs/; done

    log "Symlinking ATAC FASTQs..."
    for fq in ~{sep=' ' atac_fastqs_read1}; do ln -s "$fq" atac_fastqs/; done
    for fq in ~{sep=' ' atac_fastqs_read2}; do ln -s "$fq" atac_fastqs/; done

    # REQUIRED: ATAC I1/I2 index FASTQs
    log "Symlinking ATAC I1 FASTQs..."
    for fq in ~{sep=' ' atac_fastqs_index1}; do ln -s "$fq" atac_fastqs/; done

    log "Symlinking ATAC I2 FASTQs..."
    for fq in ~{sep=' ' atac_fastqs_index2}; do ln -s "$fq" atac_fastqs/; done

    # Extract sample prefixes from R1 filenames (Illumina standard suffix stripping)
    # Works for names like: <sample>_S1_L001_R1_001.fastq.gz (also R2/R3)
    extract_sample () {
      local f="$(basename "$1")"
      echo "${f%.fastq.gz}" | sed -E 's/_S[0-9]+_L[0-9]+_R[0-9]+_[0-9]+$//'
    }

    log "Collecting GEX sample prefixes..."
    declare -A GEX_SAMPLES=()
    for fq in ~{sep=' ' gex_fastqs_read1}; do
      s=$(extract_sample "$fq")
      [[ -n "$s" ]] && GEX_SAMPLES["$s"]=1
    done

    log "Collecting ATAC sample prefixes..."
    declare -A ATAC_SAMPLES=()
    for fq in ~{sep=' ' atac_fastqs_read1}; do
      s=$(extract_sample "$fq")
      [[ -n "$s" ]] && ATAC_SAMPLES["$s"]=1
    done

    # Robust logging for associative arrays
    if ((${#GEX_SAMPLES[@]})); then
      log "GEX samples:   ${!GEX_SAMPLES[@]}"
    else
      log "GEX samples:   <none>"
    fi

    if ((${#ATAC_SAMPLES[@]})); then
      log "ATAC samples:  ${!ATAC_SAMPLES[@]}"
    else
      log "ATAC samples:  <none>"
    fi

    # Build libraries.csv per Cell Ranger ARC spec
    # Columns: fastqs,sample,library_type
    log "Creating libraries.csv..."
    echo "fastqs,sample,library_type" > libraries.csv

    for s in "${!GEX_SAMPLES[@]}"; do
      echo "$PWD/gex_fastqs,$s,Gene Expression" >> libraries.csv
    done
    for s in "${!ATAC_SAMPLES[@]}"; do
      echo "$PWD/atac_fastqs,$s,Chromatin Accessibility" >> libraries.csv
    done

    log "---- libraries.csv ----"
    cat libraries.csv

    # Sanity checks
    if [[ ! -s libraries.csv ]]; then
      echo "ERROR: libraries.csv is empty." >&2
      exit 12
    fi
    if ! command -v cellranger-arc >/dev/null 2>&1; then
      echo "ERROR: cellranger-arc not found in PATH (check docker image)." >&2
      exit 13
    fi

    # Quick file counts (helps confirm inputs)
    log "GEX R1 files:  $(ls gex_fastqs/*R1*.fastq.gz 2>/dev/null | wc -l)"
    log "GEX R2 files:  $(ls gex_fastqs/*R2*.fastq.gz 2>/dev/null | wc -l)"
    log "ATAC R1 files: $(ls atac_fastqs/*R1*.fastq.gz 2>/dev/null | wc -l)"
    log "ATAC R2 files: $(ls atac_fastqs/*R2*.fastq.gz 2>/dev/null | wc -l)"
    log "ATAC I1 files: $(ls atac_fastqs/*I1*.fastq.gz 2>/dev/null | wc -l)"
    log "ATAC I2 files: $(ls atac_fastqs/*I2*.fastq.gz 2>/dev/null | wc -l)"

    log "Running cellranger-arc count..."
    cellranger-arc count \
      --id="~{sample_id}" \
      --reference="${REF_PATH}" \
      --libraries="libraries.csv" \
      --localcores="~{n_cores}" \
      --localmem="~{mem_gb}"

    log "Rsyncing outputs to GCS..."
    gsutil -m rsync -r "~{sample_id}" "~{output_gcs_prefix}/~{sample_id}"

    log "DONE."
  >>>

  output {
    String output_folder = "~{output_gcs_prefix}/~{sample_id}"
  }

  runtime {
    docker: docker
    cpu: n_cores
    memory: mem_gb + " GB"
    disks: "local-disk " + disk_gb + " SSD"
    preemptible: preemptible_tries
  }

  meta {
    author: "Yushan Xu"
    contributor: "Eugenio Mattei"
  }
}
