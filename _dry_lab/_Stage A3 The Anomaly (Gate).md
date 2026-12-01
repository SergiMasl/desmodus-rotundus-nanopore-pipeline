# Stage 3: The Anomaly (Anomalous BLAST Bugs, Everywhere)


## 3.1 Goals:

- Find the anomalous gene that is found abundantly in the 500-650 bp bins. 
- Correctly identify it with BLAST and explain why it's abundant in the spleen. 


## 3.2 Trying to Run the Scripts:

First, we checked the University's cluster to see what modules were available and what we could use:

module avail blast
module load blast

which blastn
blastn -version

### Blast the sample (Attempt #1)

blastn -query spike_reads_500_650bp.fasta \
       -db nt \
       -remote \
       -out spike_blast_results.tsv \
       -outfmt "6 qseqid sacc stitle pident length mismatch gapopen qstart qend sstart send evalue bitscore"

Results:

No results came back, will describe in error section.


### Blast Run 1:

seqkit fq2fa run1_blast_sample.fastq > run1_blast_sample.fasta

blastn -query run1_blast_sample.fasta \
       -db nt \
       -remote \
       -out run1_blast_results.tsv \
       -outfmt "6 qseqid sacc stitle pident length mismatch gapopen qstart qend sstart send evalue bitscore"

Results:

No results came back, will describe in error section.


### Blast Run 2:

seqkit fq2fa run2_blast_sample.fastq > run2_blast_sample.fasta

blastn -query run2_blast_sample.fasta \
       -db nt \
       -remote \
       -out run2_blast_results.tsv \
       -outfmt "6 qseqid sacc stitle pident length mismatch gapopen qstart qend sstart send evalue bitscore"


### Results:

No results came back, will describe in error section.

I have done everything to try to BLAST these, and NCBI has been unresponsive for the MegaBLAST (BLASTn) step that I'm trying to do. I've tried over 3 days and let the script run just to come back with errors constantly. I've set time limits from 12 hours to a day, just for results to come back unresponsive.

### Example Error: 

[escott60@gal-i9 gate3_run]$ cat spike_pipeline_26312.err
[INFO] sample by number
[INFO] loading all sequences into memory...
[INFO] 30 sequences outputted
[INFO] sample by number
[INFO] loading all sequences into memory...
[INFO] 30 sequences outputted
SIGXCPU (24).
Error: [blastn] internal_error: (Severe Error) Blast search error: Details: search failed. # Informational Message: [blastsrv4.REAL]: Error: CPU usage limit was exceeded, resulting in SIGXCPU (24).
slurmstepd: error: *** JOB 26312 ON gal-c1 CANCELLED AT 2026-11-26T09:53:18 DUE TO TIME LIMIT ***

### This script did not work, either:

echo "Reads per reference sequence (run ${i}):"
        samtools view -F 2308 -q "$MAPQ_MIN" "$BAM" | cut -f3 | sort | uniq -c | sort -nr \
            | tee "${REPORT_DIR}/run${i}_per_reference.txt"

        # Negative control: length-matched-ish reads from OUTSIDE the window
        CTL_PCT="NA"
        if [[ -n "$pf" ]]; then
            CTL_RAW="${SAMPLE_DIR}/run${i}.outside.fastq"
            CTL="${SAMPLE_DIR}/run${i}.control.fastq"
            { seqkit seq --rna2dna -M 499 "$pf"; seqkit seq --rna2dna -m 651 "$pf"; } > "$CTL_RAW"
            seqkit sample -n "$CONTROL_N" -s "$SEED" "$CTL_RAW" > "$CTL"
            CTL_TOTAL=$(seqkit stats -T "$CTL" | awk 'NR==2{print $4}')
            minimap2 -ax map-ont -t "$THREADS" "$REF" "$CTL" 2>/dev/null \
                | samtools view -c -F 2308 -q "$MAPQ_MIN" - > "${ALIGN_DIR}/run${i}_control_mapped.txt"
            CTL_MAPPED=$(cat "${ALIGN_DIR}/run${i}_control_mapped.txt")
            CTL_PCT=$(pct "$CTL_MAPPED" "$CTL_TOTAL")
            rm -f "$CTL_RAW"
        fi

        printf "Run%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
            "$i" "${PR:-NA}" "${PB:-NA}" "$WR" "$WB" \
            "$(pct "$WR" "$PR")" "$(pct "$WB" "$PB")" \
            "$MR" "$MB" \
            "$(pct "$MR" "$WR")" "$(pct "$MB" "$WB")" \
            "$(pct "$MR" "$PR")" "$(pct "$MB" "$PB")" \
            "$CTL_PCT" >> "$SUMMARY"
    done

    echo
    echo "======================================"
    column -t -s$'\t' "$SUMMARY" || cat "$SUMMARY"
    echo "======================================"
    echo "Notes:"
    echo " - Mapped_pct_pass_* counts only window reads, so it is a LOWER BOUND on the"
    echo "   molecule's share of all passed reads/bases."
    echo " - 'NA' means no pass totals were supplied (set PASS1/PASS2 or *_READS/*_BASES)."
    echo "Summary: $SUMMARY"
}

#------------------------------------------------------------
#CLI
#------------------------------------------------------------
case "${1:-}" in
    identify)  identify ;;
    fetchref)  shift; fetchref "$@" ;;
    confirm)   [[ $# -ge 2 ]] || { echo "Usage: sbatch $SCRIPT confirm reference.fasta"; exit 1; }; confirm "$2" ;;
    quantify)  [[ $# -ge 2 ]] || { echo "Usage: sbatch $SCRIPT quantify reference.fasta"; exit 1; }; quantify "$2" ;;
    *)
        echo "Usage:"
        echo "  bash   $SCRIPT identify              (login node)"
        echo "  bash   $SCRIPT fetchref ACC [ACC...] (login node)"
        echo "  sbatch $SCRIPT confirm  reference.fasta"
        echo "  sbatch $SCRIPT quantify reference.fasta"
        exit 1
        ;;
esac

*No CPU usage was even reported; whenever I checked, it said ~0% CPU usage.*


## 3.3 Overcoming the BLAST Anomalies

*We used different strategies to overcome the strange error that would keep happening when scripts were sent from the HPC to NCBI.*

### BLAST Fix:

Use sftp to grab the Sample, Run 1 (500-650) bin file, and Run 2 (500-650) bin file.


**Example Commands:** 

- sftp (login information)
- get spike_reads_500_650bp.fasta path/to/local/device/folder #this is the sample information
- get run1_500-650.fasta path/to/local/device/folder
- get run2_500-650.fasta path/to/local/device/folder

Then, we used the NCBI website application, pasted the first 10 entries into BLASTn, and ran MEGAblast against NCBI's core nucleotide database (core_nt). We also tried the
RNA database (refseq_rna), but it also returned "predicted values" with lower match rates, so we assumed that the core_nt database was more frequently updated and most apt 
for this purpose. 

After this process and the strange NCBI bugs, we finally got the Top 5 matching results from the MEGAblastn searches. 


### Running Samples:

*Get all globins for analysis.

bash spike_pipeline.sh fetchref XM_024574664.3 XM_024574662.3 XM_037157363.2

Example Tabling Command for Run 1's Spike analysis:
*This was repeated for Run 2 and the sample.*

#!/usr/bin/env bash
set -eo pipefail
module load seqkit minimap2 samtools 2>/dev/null || true
B=~ /batspleen/gate2_run/fastq_by_bin #remove spaces from tildes or else they get marked out in .md formats
REF=~ /batspleen/gate3_run/spike_analysis/reference.fasta
OUT=~ /batspleen/gate3_run/bins_quantification.tsv
printf "Run\tBin\tReads\tBases\tMapped_reads\tMapped_bases\n" > "$OUT"
for run in 1 2; do
  for f in "$B"/run${run}_*.fastq; do
    bin=$(basename "$f" .fastq | sed "s/^run${run}_//")
    read -r R BASES < <(seqkit stats -T "$f" | awk 'NR==2{print $4, $5}')
    read -r MR MB < <(seqkit seq --rna2dna "$f" \
      | minimap2 -ax map-ont -t 2 "$REF" - 2>/dev/null \
      | samtools view -F 2308 \
      | awk '{r++; b+=length($10)} END{print r+0, b+0}')
    printf "Run%s\t%s\t%s\t%s\t%s\t%s\n" "$run" "$bin" "$R" "$BASES" "$MR" "$MB" >> "$OUT"
  done
done
# Totals and shares per run
awk -F'\t' 'NR>1{R[$1]+=$3; B[$1]+=$4; MR[$1]+=$5; MB[$1]+=$6}
  END{printf "\nRun\tPass_reads\tPass_bases\tMapped_reads\tMapped_bases\tPct_pass_reads\tPct_pass_bases\n";
      for (r in R) printf "%s\t%d\t%d\t%d\t%d\t%.3f\t%.3f\n", r, R[r], B[r], MR[r], MB[r], 100*MR[r]/R[r], 100*MB[r]/B[r]}' "$OUT" | tee -a "$OUT"


*Due to the high number of unmapped reads, we decided to see what the unmapped reads would lead to:*

**Check the unmapped reads:**

seqkit seq --rna2dna ~/batspleen/gate2_run/fastq_by_bin/run1_500-650.fastq \
  | minimap2 -ax map-ont spike_analysis/reference.fasta - 2>/dev/null \
  | samtools fastq -f 4 - | seqkit fq2fa | seqkit head -n 5 | seqkit seq -w 0


**Grab one of the unmapped entries and prepare it for BLAST processing:**

seqkit seq --rna2dna ~/batspleen/gate2_run/fastq_by_bin/run1_500-650.fastq \
  | seqkit grep -p c8c98bb4-dc42-424e-813c-c81e178aa676 | seqkit fq2fa | seqkit seq -w 0


cd ~/batspleen/gate3_run
read -p "Alpha accession(s): " ALPHA
bash spike_pipeline.sh fetchref XM_024574664.3 XM_024574662.3 $ALPHA
seqkit stats spike_analysis/reference.fasta
grep -ci error spike_analysis/reference.fasta



## Quantification Data:


### **Sample Info**

| Sample Run | Species Name           | Accession      | Mapped Reads | Mapped Bases | % Passed Reads | % Passed Bases | Molecule Name                           |
| ---------- | ---------------------- | -------------- | ------------ | ------------ | -------------- | -------------- | --------------------------------------- |
| Sample     | *Desmodus rotundus*    | XM_024574664.3 | 7            | 4,122        | 23.333         | 24.036         | Hemoglobin Subunit Beta (LOC112317580)  |
| Sample     | *Desmodus rotundus*    | XM_024574662.3 | 8            | 4,849        | 26.667         | 28.276         | Hemoglobin Subunit Beta (LOC112317579)  |
| Sample     | *Artibeus jamaicensis* | XM_037157363.2 | 12           | 6,583        | 40.000         | 38.387         | Hemoglobin Subunit Alpha (LOC119058257) |
| Sample     | **All globin (Total)** | —              | **27**       | **15,554**   | **90.000**     | **90.699**     | **Beta + Alpha**                        |


### **Run 1 — Share of Reads and Bases**

| Run   | Species Name           | Accession      | Mapped Reads | Mapped Bases   | % Passed Reads | % Passed Bases | Molecule Name                           |
| ----- | ---------------------- | -------------- | ------------ | -------------- | -------------- | -------------- | --------------------------------------- |
| Run 1 | *Desmodus rotundus*    | XM_024574662.3 | 43,330       | 21,505,376     | 5.419          | 2.702          | Hemoglobin Subunit Beta (LOC112317579)  |
| Run 1 | *Desmodus rotundus*    | XM_024574664.3 | 49,849       | 24,790,054     | 6.235          | 3.114          | Hemoglobin Subunit Beta (LOC112317580)  |
| Run 1 | *Artibeus jamaicensis* | XM_037157363.2 | 58,924       | 28,585,381     | 7.370          | 3.591          | Hemoglobin Subunit Alpha (LOC119058257) |
| Run 1 | **All globin (Total)** | —              | **152,103**  | **74,880,811** | **19.024**     | **9.407**      | **Beta + Alpha**                        |


### **Run 2 — Share of Reads and Bases**

| Run   | Species Name           | Accession      | Mapped Reads | Mapped Bases  | % Passed Reads | % Passed Bases | Molecule Name                           |
| ----- | ---------------------- | -------------- | ------------ | ------------- | -------------- | -------------- | --------------------------------------- |
| Run 2 | *Desmodus rotundus*    | XM_024574662.3 | 2,735        | 1,377,914     | 5.418          | 2.607          | Hemoglobin Subunit Beta (LOC112317579)  |
| Run 2 | *Desmodus rotundus*    | XM_024574664.3 | 3,185        | 1,595,650     | 6.309          | 3.019          | Hemoglobin Subunit Beta (LOC112317580)  |
| Run 2 | *Artibeus jamaicensis* | XM_037157363.2 | 3,711        | 1,837,036     | 7.351          | 3.476          | Hemoglobin Subunit Alpha (LOC119058257) |
| Run 2 | **All globin (Total)** | —              | **9,631**    | **4,810,600** | **19.078**     | **9.103**      | **Beta + Alpha**                        |


## 3.5 What Happened?

### Summary Rundown of Events:

- BLAST through the cluster did not work. Took a couple of days before we gave up completely on the cluster BLASTing, since the waiting did not return anything useful.
- We did not encounter the RNA-DNA conversion bug due to the extensive troubleshooting and code review, primarily focusing on why BLAST would time out. 
- The main debugging problem was supposed to be the RNA-DNA conversion, but the BLASTing turned out to be far more antagonistic.
- Regardless, the total hemoglobin passed reads came back at around 19% for Run 1 and Run 2, but at around 90% for the sample. 
- For Runs 1 and 2, Hemoglobin Subunit B returned at ~11.7% passed reads, while Hemoglobin Subunit A had around ~7.4% passed reads. 


## 3.6 Explanations

- Without the RNA-to-DNA conversion, uracil would be mistaken for an unidentified base or a gap since thymine is used instead in DNA. 
- Reads would have dropped significantly if minimap2 could not process the uracil with the fix seqkit seq --rna2dna.
- Proper processing with seqkit is essential before using commands like minimap2 or bowtie2. 
- About ~19% of all the mapped reads trace back to hemoglobin, which makes sense considering the filtering and immunologic functions of the spleen. 
- The 80% of remaining reads that have not traced back to hemoglobin may be associated with immune cells, molecules, or splenic pulp tissues. 

## 3.7 Next Steps

- Work on Stage 4
- Consider how to navigate the B stages
- **Try to avoid more HPC/BLAST server bugs as much as possible!!!**


