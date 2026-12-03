# RNA-binding protein LARP6 coordinates hepatic stellate cell activation and liver fibrosis

Pipeline manifests and notebooks for the LARP6 eCLIP analysis in:

> Kim HY, Mizrahi O, Lee W, Rosenthal SB, Han C, Yee BA, Blue SM, Diaz J, Jonnalagadda JP, Street LA, Hokutan K, Jang H, Miciano C, Ma CT, Bobkov AA, Sergienko E, Jackson MR, Jovanović M, Stefanovic B, Kisseleva T, Yeo GW, Brenner DA. RNA-binding protein LARP6 coordinates hepatic stellate cell activation and liver fibrosis. *J Clin Invest* 2026;136(8):e197923. https://doi.org/10.1172/JCI197923

## Data

- GEO SuperSeries [GSE279065](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279065) (BioProject PRJNA1170278):
  - [GSE278725](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278725) (eCLIP): LARP6 IP and size-matched input, untreated (`ctrl`) and TGF-β1-treated HSCs, 2 replicates each (GSM8553790-GSM8553797). Processed files: 16 RPM bigWigs, 4 per-replicate `peakClusters.normed.compressed.bed` files, and 2 reproducible (IDR) peak BEDs `CTRL_rep1.vs.CTRL_rep2.bed` (627 peaks) and `TGFb_rep1.vs.TGFb_rep2.bed` (1,008 peaks).
  - [GSE279064](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279064) (RNA-seq and ribosome profiling, control vs LARP6 knockdown): processed by O. Mizrahi (see co-author analyses).
- eCLIP raw FASTQs on TSCC: `/projects/ps-yeolab4/seqdata/20220808_steven_lji/LARP6-{CTRL,TGFb}-{IP,INPUT}{1,2}_*_R1_001.fastq.gz` (in GEO; md5 list in `permanent_data/GEO_eCLIP/raw/raw_checksums.txt`). FASTQ names and pipeline sample names agree (`LARP6-CTRL-IP1` = `CTRL_IP1`, and so on), and GEO pairs them the same way.
- eCLIP processed outputs on TSCC: `/projects/ps-yeolab3/bay001/steven_larp6_clips_20220812/permanent_data/larp6_GRCh38/results/` (pipeline) and `larp6_GRCh38/IDR/LARP6_IDR/results/` (IDR). The 2 IDR BEDs and 4 per-replicate peak BEDs downloaded from GEO match these files by md5; the 16 bigWigs match the submission checksums (`permanent_data/GEO_eCLIP/processed/processed_checksums.txt`), which were taken from these files.
- The snRNA-seq/snATAC-seq data (GSE244832) were published earlier and were not analyzed by B. Yee.

## Contents

| File | Description | Feeds |
|---|---|---|
| `larp6_GRCh38.yaml` | Input manifest for the single-end eCLIP pipeline (`eCLIP_singleend_encode`, eclip 0.7.1, workflow `wf_encode_se_full_scatter`): UMI extraction, adapter trimming, RepBase repeat removal, STAR mapping to GRCh38 (GENCODE v40 index), UMI dedup, CLIPper, input normalization, RPM bigWigs. 4 IP/input pairs. | GEO bigWigs and per-replicate peak BEDs (md5 match); Methods "eCLIP data analysis" |
| `larp6_GRCh38/IDR/LARP6_IDR.yaml` | Input manifest for the IDR / merge-peaks pipeline (`eCLIP_full_IDR_pipeline_2inputs_scatter`, eclipidrmergepeaks 0.1.1, default cutoffs log2 FC >= 3, -log10 P >= 3). | GEO `CTRL_rep1.vs.CTRL_rep2.bed` and `TGFb_rep1.vs.TGFb_rep2.bed` (md5 match); 1,008 and 627 peaks in Results |
| `larp6_GRCh38/clip_analysis/clip_analysis_manifest.ipynb` | Annotates all peak BEDs with E. Van Nostrand's `annotate_peaks_bedformat_wproxdistal_lncRNA.pl` (hg38; script not included, path in the notebook) and plots region pie charts. Also wrote HOMER motif commands (motif results not used in the paper). | Region counts for Fig 4B (top) and Supplemental Fig 3B; gene counts in Results (probable for the pies; see notes). The annotated IDR files are the ones O. Mizrahi used (identical md5). |
| `01_annotations/reformat_annotations.ipynb` | Turns the annotated peaks into sorted tables (`chrom, start, end, log10p, log2fold, strand, genename, region`) and gene lists for collaborators. | Supplemental Table 1 (probable); peak-per-gene counts and fold changes in Results and Fig 4D data |
| `07_background_generation/generate_background.ipynb` | Shuffles the CTRL + TGF-β1 IDR peaks across the genome (bedtools shuffle, 5x as saved; no seed), annotates them with the same script and plots region pie charts. | Fig 4B background pie (probable) |
| `07_background_generation/reformat_annotations.ipynb` | Same table reformatting for the shuffled background. | Background tables given with Fig 4B (probable) |
| `06_conservation/conservation.ipynb` | Per-base conservation in a 60-nt window (30 nt each side) around the annotated start codon of each expressed protein-coding transcript (GENCODE v40; Salmon TPM > 1; 5′UTR and CDS >= 50 nt). Uses `hg38.phastCons100way.bw`. The Salmon `quant.sf` path (O. Mizrahi's) is replaced by `<salmon_quant_sf>`. | Supplemental Fig 3F (probable; see notes) |

### Numbers in the paper

From the GEO IDR BEDs and the annotated and reformatted peak files (`larp6_GRCh38/clip_analysis/inputs/*.annotated_proxdist_miRlncRNA`, `01_annotations/inputs/GRCh38/*.formatted.tsv`):

- Results ("LARP6 interacts with mature collagen mRNAs"): "we captured 1,008 binding sites (peaks) enriched 8-fold over input (P < 0.001) within 397 genes". `TGFb_rep1.vs.TGFb_rep2.bed` has 1,008 peaks; their annotation gives 397 named genes plus 2 peaks with no gene name.
- Same paragraph: "comprising 7.66%, 48.06%, and 31.54% of peaks in TGF-β1–stimulated HSCs". The annotation gives 77 5′UTR, 483 CDS and 317 3′UTR peaks. These are 7.66%, 48.06% and 31.54% of 1,005 peaks (1,008 minus the 3 intergenic peaks); of all 1,008 they are 7.64%, 47.92% and 31.45%. B. Yee's pie charts use all 1,008, so the published pie was made from this file by someone else.
- Same paragraph: "an approximately 38% reduction in total number of peaks (627)". `CTRL_rep1.vs.CTRL_rep2.bed` has 627 peaks.
- Next paragraph: "COL1A2 (53 peaks), COL1A1 (37 peaks), and COL3A1 (27 peaks)", "41 gene targets with at least 5 peaks ... and 20 targets in unstimulated cells": all match the formatted TGF-β1 and CTRL tables. "Almost half (47.6%) of the gene targets contained 1 binding site": 188 of 397 named genes (47.4%) have one peak.
- Same paragraph, log2 fold changes "~7.6, ~7.87, and 9.3" (COL1A1, COL1A2, COL3A1), "CCNI 5′UTR (8.9)" and "LRP1 CDS (7.83)": the top peaks in the TGF-β1 table are 7.69, 7.88, 9.31, 8.94 and 7.83.

## Tools

From the outputs and logs: eCLIP pipeline 0.7.1 (`/projects/ps-yeolab4/software/eclip/0.7.1`), cutadapt 1.14 (`*.fqTr.metrics`), STAR 2.7.6a (BAM `@PG` and `Log.out`), CLIPper 2.1.2 (path in the pipeline log), UMI-tools 1.0.0 (pipeline image `brianyee/umi_tools:1.0.0`), eclipidrmergepeaks 0.1.1 (CWL path in `IDR_LARP6_IDR_LOG.txt`; the wrapper's `VERSION-0.1.0` marker file is stale) with IDR 2.0.2 (image `brianyee/idr:2.0.2` in that CWL). UMI-tools and IDR versions come from the pipeline images, as no tool log with a version line survives. Methods ("eCLIP data analysis"): "unique molecular identifiers (UMIs) were extracted with UMI-tools (version 1.0.0), followed by trimming reads with cutadapt (version 2.5)". UMI-tools 1.0.0, STAR 2.7.6a and IDR 2.0.2 agree; the pipeline outputs show cutadapt 1.14, not 2.5.

Notebooks ran on a Python 3.9 kernel (`python3`; pandas, pybedtools, seaborn, matplotlib, pyBigWig, pysam, scipy, tqdm), except the pie charts in `clip_analysis_manifest.ipynb`, whose 2022 outputs came from the `python2essential-0.0.1` environment (the cell uses `iteritems`). `qtools.Submitter` (Yeo lab) wrote and submitted the annotation jobs.

## Co-author analyses (not included)

Co-author code is not published here. Author contributions: HYK and OM did the investigation and visualization; SBR the formal analysis; BAY, CM and others the investigation.

| Analysis | Who | Code |
|---|---|---|
| RNA-seq and ribosome profiling processing (GSE279064 wig files; Fig 6D-M) | Orel Mizrahi | `orel_mizrahi/projects/larp6/larp6_hg38/*/config/CONFIG_Copy_*.txt` (pipeline configs) |
| Translation efficiency, xtail (Fig 6I-J, 6N, Supplemental Table 2, GEO `GSE279064_translation_efficiency.txt`) | Orel Mizrahi (not stated) | Not found |
| RNA multiple alignment (LocARNA), RNAfold structures and SCI (Fig 4E-H, Supplemental Fig 5) | Orel Mizrahi (not stated) | `orel_mizrahi/projects/larp6/rna_conservation/bedtools_eclip_sequences.ipynb`, `orel_mizrahi/projects/larp6/rna_conservation/read_me.txt`, `orel_mizrahi/projects/larp6/rna_conservation/vienna/read_me.txt` |
| Merged eCLIP peak tables (2025) | Orel Mizrahi | `orel_mizrahi/projects/larp6/larp6_hg38/merge_eclip_peaks/read_me_merge_tables.txt`, `orel_mizrahi/projects/larp6/larp6_hg38/merge_eclip_peaks/keep_coor/read_me.txt` |
| Salmon quantification used for the expressed-transcript filter in `06_conservation` | Orel Mizrahi | `orel_mizrahi/projects/dna_conservation/salmon/read_me_txt` |
| eCLIP peak pie (Fig 4B top), GO enrichment (Fig 4C, 6N), peak-density plot (Fig 4D), fold-enrichment densities by region (Fig 6A-C), Supplemental Fig 3F plot | Not stated (likely H.Y. Kim / O. Mizrahi) | Not found |
| eCLIP read coverage on the collagen 5′SL (Supplemental Fig 4) | Not stated | Not found. B. Yee's exploratory `03_structure_analysis_rnafold/filter_peaks_and_get_seqs.ipynb` (2024-01-26; not included) wrote per-base IP/input RPM coverage for CTRL IDR peaks, including the COL1A1, COL1A2 and COL3A1 5′UTR/TIS peaks, but no plot of those files was found. C. Miciano's structure-plotting code (`charlene_miciano/...`) was adapted by B. Yee for exploratory plots that made no panel. |
| snRNA-seq / snATAC-seq (Fig 1-2), IP-MS (Fig 7), TR-FRET and ITC (Fig 5), imaging and spheroids | Not stated (Brenner/Kisseleva, Jovanović and SBP labs) | Not found |

## Notes

- Notebook outputs were cleared (outputs, execution counts and cell metadata). A pasted genome-browser screenshot (markdown attachment) was removed from `conservation.ipynb`; the markdown cell was kept.
- Paths refer to storage on the UCSD TSCC cluster. `/home/bay001/projects/steven_larp6_clips_20220812/permanent_data/` and `/tscc/nfs/home/bay001/projects/steven_larp6_clips_20220812/permanent_data/` are `/projects/ps-yeolab3/bay001/steven_larp6_clips_20220812/permanent_data/`; the IDR manifest points at the same pipeline results under the old `temporary_data/` path. BAMs, bigWigs, peak files and tables are not included.
- Fig 4B: B. Yee's pie charts (`clip_analysis_manifest.ipynb`) use all 1,008 peaks and show 7.6/47.9/31.4%; the published 7.66/48.06/31.54% leave out the 3 intergenic peaks (see above). The background pie came from `generate_background.ipynb`; the saved version shuffles 5x genome-wide, but 1x, 3x and 5x outputs, each with and without a gene restriction, are in `07_background_generation/outputs/` and the shuffle has no seed, so the panel cannot be matched to one file. Comparing the published background percentages to the six `*.annotated_proxdist_miRlncRNA` outputs would settle which was used.
- Supplemental Fig 3F: Results ("LARP6 interacts with mature collagen mRNAs") says "we determined the evolutionary conservation scores (phyloP100way) in the flanking 30 bp window on either side of the start codon ... (collagen targets conservation score ≥ 0.87)". `conservation.ipynb` uses phastCons100way, not phyloP100way. Its outputs give mean scores of 0.9998 (COL1A1), 0.9959 (COL1A2) and 0.9994 (COL3A1) over the 60-nt window, with a median of 0.587 over 17,918 transcripts. A cutoff of 0.87 fits the 0-1 phastCons scale; phyloP scores are not bounded by 1, so "phyloP100way" in the paper is probably a typo for phastCons100way. The panel itself was plotted by a co-author from these outputs (probable).
- Supplemental Table 1 (probable): the reformatted TSVs in `01_annotations/inputs/GRCh38/` (2022-12-12) are what the saved notebook writes. Earlier copies (2022-08-19, in `01_annotations/outputs/` and `for_cuijuan_20220818/peaks/`) hold the same rows in a different order.
- Left out (no published result traced; listed in MANIFEST): `03_structure_analysis_rnafold/add_seqdata_to_peaks.ipynb`, which adds genomic sequence to each IDR peak (`*.formatted.fasta.tsv`; O. Mizrahi holds identical copies, but his structure work re-extracts peak sequences with `bedtools getfasta` and uses Ensembl EPO alignments, and no code of his reads these files); a Skipper re-analysis of the same eCLIP data (July 2023; the paper uses CLIPper/IDR), DEWSeq differential binding, PRIESSTESS and RNAfold structure exploration, region-level normalization, eCLIP-input TPM (`tpm_rpkm.ipynb`, TPM >= 1 in inputs; Fig 4C's legend says the GO background was "RNA-seq genes with a minimum of 30 reads"), HOMER motifs, UCSC track hubs, and an rMATS splicing comparison (2025).

## License

See `LICENSE` (UC Regents, non-commercial academic use).
