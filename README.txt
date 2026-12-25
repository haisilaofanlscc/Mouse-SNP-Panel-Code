Supplementary Code: SNP panel selection in inbred mice
======================================================

Software
--------
PLINK 1.9 for genotype quality control and LD pruning; MATLAB for matrix
processing and candidate selection; MEGA12 for final tree construction and
inspection; Python 3 for panel annotation and unrooted RF comparisons.
The RF script requires numpy and ete3. The annotation script uses the Ensembl
REST service and requires network access for uncached variants.

Files and inputs
----------------
pipelines/MGI_phylogenetic_Plink_script.txt contains the REL-2021 quality-control
commands. pipelines/MouseW5B_process_script_v2.0_102635.txt is the earlier
preprocessing record. The MATLAB helper scripts convert GFF3 annotations, map
hSNP-associated annotations to GRCm39, assign temporary PLINK variant keys and
normalise sample names in exported VCFs.

Create input/ and output/ beside this README. Obtain mgp_REL2021_snps.vcf.gz
(Mouse Genomes Project REL-2021; GRCm39, Ensembl release 104) separately. To
rebuild the annotation inputs, supply the matching GENCODE GFF3 and the source
hSNP annotation workbook. matlab/PhylogeneticsTree.m reads a genotype MAT
file and GenList_hSNPrefM39.mat, and can resume from an optional checkpoint.
Check the filenames and expected MAT variables at the top of the script.
The default genotype filename (mgp_REL2021_Ldp4_257729_CS.mat) is an archived
input name, distinct from the manuscript's final 315,669-SNP VCF. Supply the
appropriate intermediates for the run being reproduced. Large input datasets,
intermediate MAT files and the comparison Newick files are not included in
this archive and must be obtained separately for local execution.

Workflow
--------
1. Follow the REL-2021 PLINK command record. The manuscript's final filtered
   dataset contains 315,669 LD-pruned SNPs across 51 strains.
2. Run matlab/gff3_to_mat.m followed by matlab/hSNP_pos_renew_M39.m. After
   each step, copy the generated MAT file from output/ to input/ for the
   subsequent script. Before running matlab/PhylogeneticsTree.m, set the input
   file paths, target panel size (Nresv), number of loci proposed for deletion
   per iteration (Npunch), and random seed. The script checks randomised
   locus deletions against the ordered neighbour-joining merge record.
   Nresv is the stopping threshold, not necessarily the final locus count.
   The script applies hSNP protection only when Nresv is set to
   20,000 or higher.
3. Annotate exported panel VCFs, for example:

   python python/annotate_panel_rsids.py input/panel512.vcf output/panel512_annotated.tsv --cache output/ensembl_cache.json

4. Compare the exported Newick trees on the same strain labels:

   python python/rf_distance.py input/benchmark.nwk input/panel512.nwk input/panel297.nwk --output output/rf_distance_matrix.tsv

Panel tables
------------
Supplementary Data 1 and 2 contain the 512- and 297-SNP panels in GRCm39
coordinates. The C... values used in intermediate files are chromosome-position
keys, not rsIDs. A panel rsID is assigned only when a unique Ensembl record
matches both position and alleles. Otherwise, the table uses a GRCm39
coordinate-and-allele identifier. The Ensembl check was performed on
2026-09-03. Where REF and ALT were exchanged to match the GRCm39 reference,
non-missing binary genotypes were recoded (0 <-> 1); missing entries were
unchanged. Supplementary Data 3 contains 202 annotation records for 196 unique
positions.
