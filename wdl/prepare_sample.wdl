version 1.0

# PrepareSample (work in progress): BAM -> barcodes -> cell-type labels.
# Sample validity (valid-files list) is checked BEFORE the run, when building the sample table.
# Every task logs memory use every 30 s (mem_used_mb.txt) and prints its peak, to size memory by input size.
# Notebook equivalents: ExtractBarcodes = Cell 4; MakeLabels = Cell 5;
# SubsetAndUnalign = Cells 6-7; Align = Cell 9 (STAR) and Cell 11 (checks).

task ExtractBarcodes {
  input {
    File bam
    String sample_id
    String tools_image
  }

  Int disk_gb = ceil(size(bam, "GB") * 1.2) + 20

  command <<<
    set -euo pipefail
    # memory logging: used MB every 30 s -> mem_used_mb.txt
    ( while true; do
        echo "$(date +%T) $(awk '/MemTotal/{t=$2}/MemAvailable/{a=$2}END{print int((t-a)/1024)}' /proc/meminfo)" >> mem_used_mb.txt
        sleep 30
      done ) &
    MON=$!
    trap 'kill $MON 2>/dev/null || true' EXIT
    samtools view -@ 3 ~{bam} \
      | grep -o 'CB:Z:[^[:space:]]*' \
      | sed 's/^CB:Z://' \
      | awk '!seen[$0]++' \
      | LC_ALL=C sort > ~{sample_id}_bam_CBs.txt
    # awk keeps only distinct barcodes as it streams, so memory scales with the number of
    # barcodes (thousands), not reads; 'sort -u' on every read ran out of memory on large BAMs.
    echo "peak memory used (MB): $(sort -k2 -n mem_used_mb.txt | tail -1 | cut -d' ' -f2)"
    echo "input size (GB): $(ls -lL ~{bam} | awk '{printf "%.2f", $5/1e9}')"
  >>>

  output {
    File barcodes = "~{sample_id}_bam_CBs.txt"
    File mem_log = "mem_used_mb.txt"
  }

  runtime {
    docker: tools_image
    cpu: 4
    memory: "4 GB"
    disks: "local-disk ~{disk_gb} SSD"
    maxRetries: 1
  }
}

task MakeLabels {
  input {
    File script            # scripts/make_labels.py
    File bam_cbs
    File annotation        # cell_annotations.tsv
    String sample_id
    String tools_image
    Float min_frac = 0.5   # min fraction of BAM barcodes that must get a label; set in Terra if needed
  }

  command <<<
    set -euo pipefail
    # memory logging: used MB every 30 s -> mem_used_mb.txt
    ( while true; do
        echo "$(date +%T) $(awk '/MemTotal/{t=$2}/MemAvailable/{a=$2}END{print int((t-a)/1024)}' /proc/meminfo)" >> mem_used_mb.txt
        sleep 30
      done ) &
    MON=$!
    trap 'kill $MON 2>/dev/null || true' EXIT
    python3 ~{script} \
      --bam_cbs ~{bam_cbs} \
      --annotation ~{annotation} \
      --sample_id ~{sample_id} \
      --min_frac ~{min_frac} \
      --out_labels ~{sample_id}_labels.tsv \
      --out_barcodes ~{sample_id}_labeled_barcodes.txt \
      --out_batch ~{sample_id}_batch.txt
    echo "peak memory used (MB): $(sort -k2 -n mem_used_mb.txt | tail -1 | cut -d' ' -f2)"
  >>>

  output {
    File labels = "~{sample_id}_labels.tsv"
    File labeled_barcodes = "~{sample_id}_labeled_barcodes.txt"
    File batch = "~{sample_id}_batch.txt"
    File mem_log = "mem_used_mb.txt"
  }

  runtime {
    docker: tools_image
    cpu: 1
    memory: "8 GB"
    disks: "local-disk 20 HDD"
    maxRetries: 1
  }
}

task SubsetAndUnalign {
  input {
    File bam
    File labeled_barcodes
    String sample_id
    Int mem_base_gb = 8         # memory = mem_base_gb + mem_per_gb x BAM size (GB); guesses, tune from mem logs
    Float mem_per_gb = 0.5
  }

  # Rough disk estimate from the notebook run: 2.4 GB BAM -> 17 GB FASTQ -> intermediate BAMs.
  # 12x input + 20 GB is a guess for larger BAMs; adjust after measuring.
  Int disk_gb = ceil(size(bam, "GB") * 12) + 20
  Int memory_gb = ceil(mem_base_gb + mem_per_gb * size(bam, "GB"))

  command <<<
    set -euo pipefail
    # memory logging: used MB every 30 s -> mem_used_mb.txt
    ( while true; do
        echo "$(date +%T) $(awk '/MemTotal/{t=$2}/MemAvailable/{a=$2}END{print int((t-a)/1024)}' /proc/meminfo)" >> mem_used_mb.txt
        sleep 30
      done ) &
    MON=$!
    trap 'kill $MON 2>/dev/null || true' EXIT

    # keep only reads from labeled barcodes (notebook Cell 6)
    samtools view -@ 8 -b -D CB:~{labeled_barcodes} ~{bam} -o labeled.bam

    # BAM -> FASTQ -> unaligned BAM, keeping CB and UM tags (notebook Cell 7)
    samtools fastq -@ 8 -T CB,UM -0 labeled.fastq labeled.bam
    samtools import -0 labeled.fastq -T 'CB,UM' -o ~{sample_id}_labeled_unaligned.bam
    rm labeled.fastq

    # sanity check: unaligned reads must equal primary reads in the subset BAM
    n_unal=$(samtools view -@ 8 -c ~{sample_id}_labeled_unaligned.bam)
    n_prim=$(samtools view -@ 8 -c -F 0x900 labeled.bam)
    echo -e "unaligned_reads\t${n_unal}\nprimary_reads_in_subset\t${n_prim}" > ~{sample_id}_subset_counts.txt
    cat ~{sample_id}_subset_counts.txt
    if [ "$n_unal" != "$n_prim" ]; then
      echo "ERROR: unaligned read count ($n_unal) != primary read count ($n_prim)" >&2
      exit 1
    fi
    echo "peak memory used (MB): $(sort -k2 -n mem_used_mb.txt | tail -1 | cut -d' ' -f2)"
    echo "input size (GB): $(ls -lL ~{bam} | awk '{printf "%.2f", $5/1e9}')"
    echo "machine memory (GB): $(awk '/MemTotal/{printf "%.1f", $2/1048576}' /proc/meminfo)"
  >>>

  output {
    File unaligned_bam = "~{sample_id}_labeled_unaligned.bam"
    File counts = "~{sample_id}_subset_counts.txt"
    File mem_log = "mem_used_mb.txt"
  }

  runtime {
    docker: "quay.io/biocontainers/samtools:1.17--h00cdaf9_0"
    cpu: 8
    memory: "~{memory_gb} GB"
    disks: "local-disk ~{disk_gb} SSD"
    maxRetries: 1
  }
}

task Align {
  input {
    File unaligned_bam
    File star_index_tar        # tar of the primary-contig STAR index (folder star_index_primary)
    String sample_id
    String tools_image         # e.g. <dockerhub-user>/te-pipeline:0.1.0
    Int threads = 16
    Int mem_base_gb = 40        # STAR genome index needs ~30 GB regardless of input
    Float mem_per_gb = 1.0      # extra memory per GB of unaligned BAM (guess; tune from mem logs)
    Int expected_contigs = 25  # primary-only index; stops the run if the wrong index is supplied
  }

  # Peak = tar + unpacked index (the tar is deleted after unpacking) + unaligned BAM + STAR sort scratch (>=24 GB).
  # Rough estimate from the notebook run, not measured on larger BAMs.
  Int disk_gb = ceil(size(star_index_tar, "GB") * 2 + size(unaligned_bam, "GB") * 6) + 40
  Int memory_gb = ceil(mem_base_gb + mem_per_gb * size(unaligned_bam, "GB"))

  command <<<
    set -euo pipefail
    # memory logging: used MB every 30 s -> mem_used_mb.txt
    ( while true; do
        echo "$(date +%T) $(awk '/MemTotal/{t=$2}/MemAvailable/{a=$2}END{print int((t-a)/1024)}' /proc/meminfo)" >> mem_used_mb.txt
        sleep 30
      done ) &
    MON=$!
    trap 'kill $MON 2>/dev/null || true' EXIT

    mkdir -p index
    tar -xf ~{star_index_tar} -C index
    rm -f ~{star_index_tar} || echo "could not delete the index tar; continuing (needs more disk)"
    IDX=$(find index -name genomeParameters.txt -printf '%h\n' | head -1)
    echo "STAR index: $IDX"

    # same settings as the notebook (Cell 9)
    STAR-avx2 --runThreadN ~{threads} --genomeDir "$IDX" \
      --readFilesType SAM SE --readFilesIn ~{unaligned_bam} \
      --readFilesCommand samtools view -h --readFilesSAMattrKeep CB UM \
      --outFilterMultimapNmax 500 --outFilterMultimapScoreRange 5 \
      --limitOutSJcollapsed 5000000 \
      --outSAMattributes NH HI AS nM NM MD --outSAMunmapped Within \
      --outSAMtype BAM Unsorted \
      --outFileNamePrefix ~{sample_id}_labeled_

    # Sort with samtools instead of STAR: STAR sorts in memory and was killed at
    # "started sorting BAM" on a 10 GB sample; samtools sort spills to disk with a fixed memory cap.
    samtools sort -@ ~{threads} -m 1G -T sort_tmp \
      -o ~{sample_id}_labeled_Aligned.sortedByCoord.out.bam \
      ~{sample_id}_labeled_Aligned.out.bam
    rm ~{sample_id}_labeled_Aligned.out.bam

    # checks (notebook Cell 11)
    test -s ~{sample_id}_labeled_Log.final.out
    n=$(samtools view -H ~{sample_id}_labeled_Aligned.sortedByCoord.out.bam | grep -c '^@SQ')
    echo "contigs in header: $n (expected ~{expected_contigs})"
    if [ "$n" != "~{expected_contigs}" ]; then
      echo "ERROR: expected ~{expected_contigs} contigs, found $n" >&2
      exit 1
    fi
    grep -E "Number of input reads|Uniquely mapped reads %|% of reads mapped to multiple loci|% of reads mapped to too many loci" ~{sample_id}_labeled_Log.final.out
    echo "peak memory used (MB): $(sort -k2 -n mem_used_mb.txt | tail -1 | cut -d' ' -f2)"
    echo "input size (GB): $(ls -lL ~{unaligned_bam} | awk '{printf "%.2f", $5/1e9}')"
    echo "machine memory (GB): $(awk '/MemTotal/{printf "%.1f", $2/1048576}' /proc/meminfo)"
  >>>

  output {
    File aligned_bam = "~{sample_id}_labeled_Aligned.sortedByCoord.out.bam"
    File star_log = "~{sample_id}_labeled_Log.final.out"
    File mem_log = "mem_used_mb.txt"
  }

  runtime {
    docker: tools_image
    cpu: threads
    memory: "~{memory_gb} GB"
    disks: "local-disk ~{disk_gb} SSD"
    maxRetries: 1
  }
}

workflow PrepareSample {
  input {
    File bam
    String sample_id
    File annotation
    File make_labels_script
    File star_index_tar
    String tools_image
  }

  call ExtractBarcodes { input: bam = bam, sample_id = sample_id, tools_image = tools_image }

  call MakeLabels {
    input:
      script = make_labels_script,
      bam_cbs = ExtractBarcodes.barcodes,
      annotation = annotation,
      sample_id = sample_id,
      tools_image = tools_image
  }

  call SubsetAndUnalign {
    input:
      bam = bam,
      labeled_barcodes = MakeLabels.labeled_barcodes,
      sample_id = sample_id
  }

  call Align {
    input:
      unaligned_bam = SubsetAndUnalign.unaligned_bam,
      star_index_tar = star_index_tar,
      sample_id = sample_id,
      tools_image = tools_image
  }

  output {
    File bam_barcodes = ExtractBarcodes.barcodes
    File labels = MakeLabels.labels
    File labeled_barcodes = MakeLabels.labeled_barcodes
    File batch = MakeLabels.batch
    File unaligned_bam = SubsetAndUnalign.unaligned_bam
    File subset_counts = SubsetAndUnalign.counts
    File aligned_bam = Align.aligned_bam
    File star_log = Align.star_log
    Array[File] mem_logs = [ExtractBarcodes.mem_log, MakeLabels.mem_log, SubsetAndUnalign.mem_log, Align.mem_log]
  }
}
