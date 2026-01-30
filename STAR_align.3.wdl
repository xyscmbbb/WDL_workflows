version 1.0

task StarAlignBulk_CopyToGCS_NoLocalOutputs {
  input {
    # FASTQs
    File fastq_r1
    File? fastq_r2

    # GCS path to STAR genomeDir (directory), e.g. gs://my-bucket/ref/star_hg38
    String ref_gcp

    # Naming
    String sample_id

    # GCS output base directory, e.g. gs://my-bucket/rnaseq/star_results
    String gcs_out_dir

    # STAR settings
    Int threads = 16
    Int outSAMmapqUnique = 60
    String readFilesCommand = "zcat"

    # Runtime / tools
    String docker_image = "google/cloud-sdk:slim"
    Int memory_gb = 64
    Int disk_gb = 300
  }

  command <<<
    set -euo pipefail

    echo "[INFO] STAR version:"
    STAR --version

    echo "[INFO] Copying genomeDir from GCS..."
    mkdir -p genomeDir
    gsutil -m cp -r "~{ref_gcp}"/* genomeDir/

    echo "[INFO] Contents of genomeDir:"
    ls genomeDir | head

    mkdir -p out

    echo "[INFO] Running STAR alignment..."
    if [[ "~{true='1' false='' defined(fastq_r2)}" = "1" ]]; then
      READS_IN="~{fastq_r1} ~{fastq_r2}"
      echo "[INFO] Paired-end"
    else
      READS_IN="~{fastq_r1}"
      echo "[INFO] Single-end"
    fi

    STAR \
      --runThreadN ~{threads} \
      --genomeDir genomeDir \
      --readFilesIn ${READS_IN} \
      --readFilesCommand ~{readFilesCommand} \
      --outFileNamePrefix out/~{sample_id}. \
      --outSAMtype BAM SortedByCoordinate \
      --outSAMattributes NH HI AS nM MD \
      --outSAMmapqUnique ~{outSAMmapqUnique} \
      --twopassMode Basic \
      --quantMode GeneCounts

    BAM="out/~{sample_id}.Aligned.sortedByCoord.out.bam"
    GENE_COUNTS="out/~{sample_id}.ReadsPerGene.out.tab"

    echo "[INFO] Copying outputs to GCS..."
    GCS_BASE="~{gcs_out_dir}"
    GCS_BASE="${GCS_BASE%/}"
    GCS_DEST="${GCS_BASE}/~{sample_id}"

    gsutil -m cp "${BAM}" "${GCS_DEST}/"
    gsutil -m cp "${GENE_COUNTS}" "${GCS_DEST}/"
    gsutil -m cp out/~{sample_id}.Log.final.out    "${GCS_DEST}/"
    gsutil -m cp out/~{sample_id}.Log.out          "${GCS_DEST}/"
    gsutil -m cp out/~{sample_id}.Log.progress.out "${GCS_DEST}/"
    gsutil -m cp out/~{sample_id}.SJ.out.tab       "${GCS_DEST}/"

    echo "[INFO] Writing a small manifest of what was copied..."
    cat > out/~{sample_id}.gcs_manifest.txt << EOF
GCS_DEST=${GCS_DEST}
BAM=${GCS_DEST}/~{sample_id}.Aligned.sortedByCoord.out.bam
GENE_COUNTS=${GCS_DEST}/~{sample_id}.ReadsPerGene.out.tab
LOG_FINAL=${GCS_DEST}/~{sample_id}.Log.final.out
LOG_OUT=${GCS_DEST}/~{sample_id}.Log.out
LOG_PROGRESS=${GCS_DEST}/~{sample_id}.Log.progress.out
SJ_OUT=${GCS_DEST}/~{sample_id}.SJ.out.tab
EOF

    # Also copy the manifest (tiny) so you can find outputs easily later
    gsutil -m cp out/~{sample_id}.gcs_manifest.txt "${GCS_DEST}/"

    echo "[INFO] Done."
  >>>

  output {
    # Return strings only (no local file delocalization).
    String gcs_dest              = "~{gcs_out_dir}/~{sample_id}"
  }

  runtime {
    docker: docker_image
    cpu: threads
    memory: "~{memory_gb} GB"
    disks: "local-disk ~{disk_gb} HDD"
  }
}

workflow BulkRnaSeqStar_CopyToGCS {
  input {
    File fastq_r1
    File? fastq_r2
    String ref_gcp
    String sample_id
    String gcs_out_dir
    Int threads = 16
  }

  call StarAlignBulk_CopyToGCS_NoLocalOutputs {
    input:
      fastq_r1    = fastq_r1,
      fastq_r2    = fastq_r2,
      ref_gcp     = ref_gcp,
      sample_id   = sample_id,
      gcs_out_dir = gcs_out_dir,
      threads     = threads
  }

  output {
    String gcs_dest        = StarAlignBulk_CopyToGCS_NoLocalOutputs.gcs_dest
  }
}
