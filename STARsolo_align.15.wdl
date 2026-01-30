version 1.0

workflow STARsolo {
    input {
        String sample_id
        # Pass arrays directly
        Array[File] fastqs_read1
        Array[File] fastqs_read2
        File bc_file
        String ref_uri
        String output_uri

        Int n_cores = 16
        Int mem = 64
        Int disk = 200 # Now this 200GB will be plenty
        Int preemptible = 2
        String soloUMIdedup_mode = "1MM_CR"
        String docker_image = "docker.io/xyscmbbb/star:2.7.11b"
    }

    call RunSTARsolo {
        input:
            sample_id = sample_id,
            fastqs_read1 = fastqs_read1,
            fastqs_read2 = fastqs_read2,
            bc_file = bc_file,
            ref_uri = ref_uri,
            output_uri = output_uri,
            n_cores = n_cores,
            mem = mem,
            disk = disk,
            preemptible = preemptible,
            soloUMIdedup_mode = soloUMIdedup_mode,
            docker_image = docker_image
    }

    output {
        String final_output = RunSTARsolo.final_output
    }
}

task RunSTARsolo {
    input {
        String sample_id
        Array[File] fastqs_read1
        Array[File] fastqs_read2
        File bc_file
        String ref_uri
        String output_uri
        Int n_cores
        Int mem
        Int disk
        Int preemptible
        String soloUMIdedup_mode
        String docker_image
    }

    command <<<
        set -euo pipefail

        log() { echo "[$(date +'%Y-%m-%d %H:%M:%S')] $1"; }

        log "START ~{sample_id}"

        # ---------------- 1) Reference genomeDir ----------------
        # Removed -m to save RAM. It is usually fast enough for one tarball/folder.
        log "Fetching reference: ~{ref_uri}"
        gsutil cp -r "~{ref_uri}" . 

        REF_BASENAME="$(basename "~{ref_uri}")"

        if [[ "${REF_BASENAME}" == *.tar.gz || "${REF_BASENAME}" == *.tgz ]]; then
            log "Unpacking reference archive: ${REF_BASENAME}"
            tar -xzf "${REF_BASENAME}"
            rm -f "${REF_BASENAME}"
            REF_DIR="$(find . -maxdepth 2 -type d -not -path './.' | head -n1)"
        else
            REF_DIR="${REF_BASENAME}"
        fi
        log "Using genomeDir: ${REF_DIR}"

        # ---------------- 2) Barcodes whitelist ----------------
        # We can pass the localized file directly to STAR, but cp is fine for short files
        cp "~{bc_file}" barcodes.txt

        # ---------------- 3) Setup Flags ----------------
        FILTER_OPTS=""
        if [[ "~{soloUMIdedup_mode}" == "1MM_CR" ]]; then
             FILTER_OPTS="--soloUMIfiltering MultiGeneUMI_CR"
        fi

        OUTDIR="~{sample_id}"
        mkdir -p "${OUTDIR}"

        # ---------------- 4) STARsolo ----------------
        # NOTE: STARsolo expects: --readFilesIn cDNA_reads Barcode_reads
        # Usually Read2 is cDNA and Read1 is Barcode/UMI for 10x
        
        log "Running STARsolo..."
        
        STAR \
            --runThreadN ~{n_cores} \
            --genomeDir "${REF_DIR}" \
            --readFilesIn ~{sep="," fastqs_read2} ~{sep="," fastqs_read1} \
            --readFilesCommand zcat \
            --runDirPerm All_RWX \
            --soloType CB_UMI_Simple \
            --soloCBwhitelist barcodes.txt \
            --soloCBstart 1 \
            --soloCBlen 16 \
            --soloUMIstart 17 \
            --soloUMIlen 12 \
            --limitBAMsortRAM 1500000000 \
            --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
            ${FILTER_OPTS} \
            --soloUMIdedup ~{soloUMIdedup_mode} \
            --clipAdapterType CellRanger4 \
            --soloCellFilter EmptyDrops_CR \
            --outFilterScoreMin 30 \
            --outSAMtype BAM SortedByCoordinate \
            --outSAMattributes CR UR CY UY CB UB \
            --outFileNamePrefix "${OUTDIR}/"

        log "STARsolo completed."

        # ---------------- 5) Upload results ----------------
        log "Uploading ~{sample_id} -> ~{output_uri}"
        gsutil -m cp -r "${OUTDIR}" "~{output_uri}/"
        log "DONE"
    >>>

    runtime {
        docker: docker_image
        memory: "~{mem} GB" 
        cpu: n_cores
        disks: "local-disk ~{disk} SSD"
        preemptible: preemptible
    }

    output {
        String final_output = "~{output_uri}/~{sample_id}"
    }
}