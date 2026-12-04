# SeqReads_to_Expression_PerturbationExp

RNA-seq and DNA-seq processing scripts and strain-specific reference files for *hns*-upshift, *dnaA*-upshift, and thymine-regulation experiments. Analyses start from paired-end clean FASTQ data supplied by the sequencing provider.

The RNA-seq workflow produces per-sample gene expression tables; downstream transcriptomic analyses use the TPM column. The DNA-seq workflow generates chromosome coverage and replication profiles for subsequent C-period estimation and analysis of replication dynamics.

## 1. Contents

| File or directory | Purpose |
|---|---|
| [AD_Uesed_RNA-seq_pip.py](Scripts/AD_Uesed_RNA-seq_pip.py) | RNA-seq entry script |
| [AD_Uesed_Deep_seq_for_DNAseq.py](Scripts/AD_Uesed_Deep_seq_for_DNAseq.py) | DNA-seq entry script |
| [RNA_seq_analyzer.py](Scripts/RNA_seq_analyzer.py) and [seq_utility.py](Scripts/seq_utility.py) | Alignment, counting, normalization, and coverage processing |
| [sciplot.py](Scripts/sciplot.py) | Plot styling for DNA-seq profiles |
| `Ref_Geno_Annotation/` | Reference genomes and annotations |

Keep the entry scripts and their supporting modules together in `Scripts/`. 

## 2. Reference files

All references are provided in `Ref_Geno_Annotation/`. RNA-seq requires a matched FASTA/GFF pair; the current DNA-seq entry script requires only a reference FASTA.

| Experiment and application | Reference genome | Annotation |
|---|---|---|
| Thymine-regulated strains, DNA-seq; MG reference | [1655_genome_Liu_lab_20220322.fa](Ref_Geno_Annotation/1655_genome_Liu_lab_20220322.fa) | Not required |
| *hns*-upshift, RNA-seq | [hns_titration_1655_genome_Liu_lab_AD260605.fa](Ref_Geno_Annotation/hns_titration_1655_genome_Liu_lab_AD260605.fa) | [hns_titration_Final_All_AD260606.gff](Ref_Geno_Annotation/hns_titration_Final_All_AD260606.gff) |
| *dnaA*-upshift, RNA-seq and DNA-seq | [RdnaA1_GTG_Strain_20240201_FromLDJ.fa](Ref_Geno_Annotation/RdnaA1_GTG_Strain_20240201_FromLDJ.fa) | [RdnaA1_GTG_Strain_20260604_FromLDJ.ManualChecked.sort_KanRtetRDnaAfragADadd.gff](Ref_Geno_Annotation/RdnaA1_GTG_Strain_20260604_FromLDJ.ManualChecked.sort_KanRtetRDnaAfragADadd.gff), for RNA-seq only |

FASTA sequence identifiers must match the first column of the corresponding GFF, and annotation coordinates must refer to the same reference sequence.

## 3. Requirements and execution

Use Linux or WSL with the following dependencies available in the active environment:
- **Sequence analysis:** Bowtie2, SAMtools, and HTSeq.
- **Python:** Python 3 with `numpy`, `pandas`, `scipy`, `matplotlib`, `seaborn`, `pysam`, `tqdm`, and `joblib`.
- **Shell utilities:** `cp`, `rm`, and `cut`.
HTSeq is required by the current RNA-seq workflow even when only `TPM` is used downstream. Dependency versions are not pinned in this directory.

### Input and configuration
Place each sample in a separate subdirectory containing its paired-end files, named `<sample>_1.fq.gz` and `<sample>_2.fq.gz` by default.

The entry scripts retain paths from the original computing environment. Update these settings before execution:
| Workflow | Settings |
|---|---|
| RNA-seq | `sample_dir`: input directory; `save_dir`: output directory; `genome_fa` and `gff`: matched reference files; `seq_data_suffix`: FASTQ filename suffix |
| DNA-seq | `parent_dir`: input directory; `exp_dir`: output directory; `ref_ps`: reference FASTA; `ori_site`: replication-origin coordinate; `bin_length`: target bin size |
When running from `Scripts/`, reference paths can be specified as `../Ref_Geno_Annotation/<filename>` or as absolute paths. Avoid spaces in paths. 
The current DNA-seq settings are `ori_site = 1` and `bin_length = 5000` bp. Check the coordinate convention against the selected reference and adjust thread settings to the available computing resources.

### Commands
Run the appropriate entry script from `Scripts/`:
```bash
cd /path/to/SeqReads_to_Expression_PerturbationExp/Scripts
# RNA-seq
python AD_Uesed_RNA-seq_pip.py
# DNA-seq
python AD_Uesed_Deep_seq_for_DNAseq.py
```
## 4. Outputs
| Workflow | Main outputs | Description |
|---|---|---|
| RNA-seq | `<sample>.expression_statistic.csv` | Gene identifiers, counts, and expression measures; use the `TPM` column for the downstream transcriptomic analyses described here |
| DNA-seq | `<sample>_depth_statistic.csv` and `<sample>_depth_statistic.svg` | coverage, relative replication positions, and replication profiles |
Results are written to a `<sample>_output/` subdirectory for each sample. The RNA-seq entry script also copies expression CSV files to the output root; the DNA-seq entry script collects CSV and SVG files in `all_rests/`.

In DNA-seq output, `Count` is the bin-averaged normalized coverage. In the current script, `genome_position` is not reordered in the same way as the coverage vector. Use `Relative_position` for relative replication profiles and verify the absolute-coordinate mapping before position-specific analyses. Use a new output directory when changing inputs, references, or analysis settings to avoid reusing previous results.

## 5. Code provenance and citation
The scripts used to align and process *dnaA*-upshift sequencing data were adapted primarily from [MinTTT/RNA_seq_pip](https://github.com/MinTTT/RNA_seq_pip), the sequencing-analysis repository associated with the study below. The scripts were configured and adapted for the reference genomes, annotations, and analysis settings used in the present study. Experiment-specific reference files are listed in Section 2.

Zhu, J., Chu, P. & Fu, X. Unbalanced response to growth variations reshapes the cell fate decision landscape. *Nature Chemical Biology* **19**, 1097-1104 (2023). https://doi.org/10.1038/s41589-023-01302-9.

When using the adapted scripts, please cite both the original study and the present study.
