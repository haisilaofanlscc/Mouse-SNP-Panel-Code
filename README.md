# SNP panel selection in inbred mice

This repository contains analysis scripts for the 512-SNP and 297-SNP candidate panels. For the complete distribution, download the **v1.0.0 source code** from [Releases](https://github.com/haisilaofanlscc/Mouse-SNP-Panel-Code/releases). The original [Supplementary Code S1 archive](Supplementary_Code_S1.zip) contains the ten study files only. The input utilities and synthetic tests in `tools/` were added separately to document the interfaces and are not historical analysis outputs.

## Quick check without study data

Run from the repository root in a Python 3.12 environment:

```sh
python -m pip install -r requirements.txt
python tools/test_example.py -v
```

The example converts three synthetic SNPs across four fictitious strains, checks sample order and interval encoding, rejects invalid inputs and calls the original RF script. The first tree has unrooted RF distances of 0 and 2 to the other two trees. The test does not run PLINK, MATLAB, MEGA or the Ensembl service.

## Study workflow

1. **Quality control.** Create `input/` and `output/`. Obtain the [Mouse Genomes Project REL-2021 SNP calls](https://www.jax.org/research-and-faculty/genetic-diversity-initiative/tools-data/diversity-outbred-reference-data) separately. Follow [the PLINK 1.9 commands](pipelines/MGI_phylogenetic_Plink_script.txt) in order, including the BIM key update. Keep the BED, BIM and FAM prefixes aligned. The other pipeline file documents earlier preprocessing.
2. **Sample order.** If PLINK produced duplicate family/sample labels, copy the exported VCF into `input/` and use `matlab/vcf_sample_rename.m` only for duplicated IDs. Verify names against the intended 51-strain order and save the expected IDs as `input/samples.txt`, one per line. Use the actual cleaned filename below.
3. **Genotypes.** Run the command below on the post-QC diploid VCF, before changing allele orientation for publication. The converter keeps VCF order and treats 0/0 and heterozygotes as 0, 1/1 as 1 and fully missing calls as 0.5. It accepts phased equivalents and haploid calls. It rejects partial missing calls, duplicate positions and non-biallelic records. Confirm that 23 means X in the recorded PLINK convention. The MAT file contains a loci-by-samples double matrix `snpv`, aligned `chrom`, `snpp`, `snpREF`, `snpALT` and a cell array `SampleName`. Existing files are not overwritten.

```sh
python tools/check_inputs.py input/genotypes.mat --from-vcf output/mgp_REL2021_LdW1p4v7R.vcf --samples input/samples.txt --loci 315669
```

4. **Annotations.** Follow [README.txt](README.txt) for the two MATLAB annotation scripts. Supply GENCODE M37 GFF3 and the source workbook `41588_2018_223_MOESM5_ESM.xlsx` (Sheet1); check gene matches and unmatched rows. Copy each intermediate to the next input directory. Check the interval MAT as follows:

```sh
python tools/check_inputs.py input/genotypes.mat --intervals input/GenList_hSNPrefM39.mat
```

   The original GFF parser subtracts 48 from the character X (giving 40), whereas the screening export compares against X (88). If the source confirms 40 means X, add `--copy-legacy-x input/intervals_X88.mat` to the command and use the new copy as `hSNP_mat`. This optional mapping aligns the new converter and interval inputs; it does not establish the encoding of a historical run.
5. **Selection.** In a working copy of `matlab/PhylogeneticsTree.m`, point `source_mat` to the new MAT, not the default 257729 file. Supply the interval file even for an unprotected run. Start without a checkpoint unless intentionally resuming a matching workspace. Set the seed, stopping threshold and proposal size for each run. The supplied defaults (300 and 4) do not run the complete study. Stage one proposes 8 loci; protection requires Nresv >= 20000. Fine screening proposes 4. Nresv is a threshold, not an observed panel size. Monitor progress: the loop has no retry cap. Random proposals, checkpoints and initial inputs affect the endpoint.
6. **Annotation and trees.** Use the original [annotation and RF commands](README.txt) with the actual output filenames. The annotation script needs Ensembl REST access for uncached sites. Construct final NJ trees in MEGA12 and export Newick files separately. Before RF comparison check that every tree contains the same unique labels:

```sh
python tools/check_inputs.py input/genotypes.mat --samples input/samples.txt --trees input/benchmark.nwk input/panel512.nwk input/panel297.nwk
python python/rf_distance.py input/benchmark.nwk input/panel512.nwk input/panel297.nwk --output output/rf_distance_matrix.tsv
```

The full input data, historical MAT workspaces and Newick trees are not bundled. The scripts and checks do not by themselves reproduce the exact selected loci or validate the published trees.

SHA-256 of the supplementary archive: `47547b80e60f16f49a6500e750db8fbc934631a4a242f5d27dd002f175584fd1`.
