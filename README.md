# metaDMG-cpp
## [![tests](https://github.com/metaDMG-dev/metaDMG-cpp/actions/workflows/make.yml/badge.svg)](https://github.com/metaDMG-dev/metaDMG-cpp/actions/workflows/make.yml) 

# Introduction

metaDMG-cpp is a fast and efficient method for estimating mutation and damage rates in ancient DNA data, especially from ancient metagenomes. It relies on commonly used alignment file formats bam/sam/sam.gz and can calculate the degree of damage from read data mapped against a single as well as multiple genomes. It is especially relevant for data where data have been mapped against multiple reference genomes or to speed up analysis for damage estimation for a single genome.

There are three possible modes for running metaDMG. In all cases, the program utilises the MD:Z field of the aux part of reads and is therefore reference-free.

1. Basic single genome analysis with one overall global estimate. Similar to the mapdamage2.0 programme (./metaDMG-cpp getdamage --run_mode 0).

2. Basic metagenomes (e.g. multiple genome alignments) analyses. Output is a damage estimate per reference, taxonomic name or accession no that includes all alignments without an LCA analysis (./metaDMG-cpp getdamage --run_mode 1).

3. Integrating a Least Common Ancestor algorithm (ngsLCA) which allows retrieving damage estimates for alignments classified to the given taxonomic levels (./metaDMG-cpp lca).

For all analyses, the output is a binary '.bdamage.gz' file, which contains a substitution matrix that can be accessed and read with the (./metaDMG print)' functionality.

# Installation

### Installing metaDMG-cpp using conda 
The easiest way to install metaDMG-cpp and its dependencies is using conda

```
conda install metaDMG
```
or the faster mamba

```
mamba install -c bioconda metaDMG
```

### To update using conda

```
conda update metaDMG
```

## For manual installation
### Dependencies
`metaDMG-cpp` requires `HTSlib`, a common library used for handling high-throughput sequencing data, `eigen3` and `gsl`.

On Ubuntu these can be installed with:
```
sudo apt install libgsl-dev libeigen3-dev
```

### Installing and compiling metaDMG
To install metaDMG-cpp do:
```
git clone https://github.com/metaDMG-dev/metaDMG-cpp.git
cd metaDMG-cpp
make
```

### Updating to latest version
For installing latest updates:

```
make clean
git pull https://github.com/metaDMG-dev/metaDMG-cpp.git
```


# Usage

Top-level and subcommand help:
```
./metaDMG-cpp --help
./metaDMG-cpp <subcommand> --help
./metaDMG-cpp <subcommand> -h
```

## PMD read-level scores
The `pmd` command assigns a PMD likelihood-ratio score to each mapped read. It
uses the read's `MD:Z` tag to reconstruct the aligned reference sequence and
prints one result per read to standard output:

```text
read_name<TAB>PMD: score
```

Basic usage:

```bash
./metaDMG-cpp pmd input.bam > input.pmd.tsv
./metaDMG-cpp pmd input.sam > input.pmd.tsv
./metaDMG-cpp pmd -T reference.fa input.cram > input.pmd.tsv
```

Options:

```text
-T FILE   reference file required for CRAM input
-@ INT    number of threads (accepted for compatibility; PMD is currently single-threaded)
-a 0|1    whether paired-end reads are included; 1 (default) keeps single-end/collapsed reads only
-q INT    minimum mapping quality (default: disabled)
-m        require mapped reads (PMD skips unmapped reads by default)
-v        verbose diagnostics
-h        show PMD help
```

Reads without a valid mapping are skipped. The PMD calculation uses the SAM
reverse-strand flag, base qualities, and the informative ancient-DNA
substitutions C→T and G→A. Reads must contain an `MD:Z` tag so the aligned
reference can be reconstructed.

The PMD implementation and its tests were revised after issues identified by
the user `@miwipe`, including incorrect handling of base-quality scores and
strand orientation.

## Filter existing bdamage output
`filter_bdamage` creates a subset of an existing `.bdamage.gz` file and (when available) matching `.stat.gz` and `.rlens.gz` files.

Important ID semantics:
- For `lca` output, IDs are taxids.
- For `getdamage --run_mode 1`, IDs are BAM reference offsets (tid), not taxids.

Basic usage:
```
./metaDMG-cpp filter_bdamage in.bdamage.gz --id 11 --out_prefix subset
```

Taxonomic expansion with descendants (from nodes):
```
./metaDMG-cpp filter_bdamage in.bdamage.gz --id 11 --out_prefix subset --nodes nodes.dmp.gz
```
This includes taxid `11` and all descendants of `11` from `nodes.dmp.gz`.

Resolve by reference/accession:
```
./metaDMG-cpp filter_bdamage in.bdamage.gz --resolve ref2 --bam reads.bam --out_prefix subset
./metaDMG-cpp filter_bdamage in.bdamage.gz --resolve ACC123 --acc2tax acc2taxid.map.gz --out_prefix subset
```

Filter on the number of alignments in each entry:
```
./metaDMG-cpp filter_bdamage in.bdamage.gz --min_nalign 100 --out_prefix subset
```
`--min_nalign` and `--max_nalign` were called `--min_reads` and `--max_reads`; the old names still work, but the count is alignments, not reads.

`filter_bdamage` reads both bdamage versions and always writes version 1 (see `doc/formats.tex`).

Companion files (`stat` and `rlens`):
- Auto-detected by prefix when omitted: `X.bdamage.gz` -> `X.stat.gz` and `X.rlens.gz`.
- Can be set explicitly: `--stat file.stat.gz --rlens file.rlens.gz`.

## Damage analysis (non-taxonomically assigned)
metaDMG-cpp calculates substitutions between reads and reference sequences. It can operate in three modes:

	- global mode (--run_mode 0): Substitution statistics are calculated across all references or chromosomes to which reads are aligned. This mode is typically used for sequence data derived from a single source (e.g., bone, tooth), where the goal is to obtain an overall DNA damage pattern.
	- local mode (--run_mode 1): Substitution statistics are computed for all unique references in your bam file. In this mode, if a read aligns to multiple references, it will be counted multiple times.
	- taxid mode (--run_mode 2): Substitution statistics are computed per taxid by mapping BAM reference names through `--acc2tax`.
For metagenomic data, the recommended workflow is to first use LCA (Lowest Common Ancestor), then run dfit, and finally aggregate the results.

```
./metaDMG-cpp getdamage [options] <in.bam>|<in.sam>|<in.cram>

Options:
  -n/--threads	        number of threads used for reading/writing (default: 4)
  -f/--fasta	        reference genome (required with CRAM)
  -l/--min_length	reads shorter than minlength will be discarded (default: 35)
  --edit_dist_min	minimum read edit distance (minimum number of nucleotide mismatches between read and reference, default: -1 disabled)
  --edit_dist_max	maximum read edit distance (maximum number of nucleotide mismatches between read and reference, disabled if not specified)
  --minAni/--min_ani	minimum ANI computed as 1 - NM/read_length (default: -1 disabled)
  --maxAni/--max_ani	maximum ANI computed as 1 - NM/read_length (default: -1 disabled)
  --maxdust		maximum DUST score (0-100, default: -1 disabled)
  --best_as		<0|1> keep only alignments with the best AS score per read; ties are kept. If enabled, AS tag is required.
  -p/--print_length	number of positions along the read termini that are used to estimate the damage (default: 5)
  -r/--run_mode	        0: **global**  (default)
                        1: **local** damage patterns will be calculated for each chr/scaffold contig.
                        2: **taxid** damage patterns will be calculated per taxid (requires --acc2tax)
  --acc2tax		accession to taxid table (required for --run_mode 2)
  -i/--ignore_errors    continue analyses even if there are errors
  -o/--out_prefix	output prefix (default: meta)
  -z/--rlens_flat_out	write flat read-length bin output (0/1, default: 0)
  -h/--help		show this help page
```

`getdamage` writes `<out_prefix>.bdamage.gz`, `<out_prefix>.rlens.gz` and `<out_prefix>.stat.gz`. The `.stat.gz` file has the header

```
taxid	nalign	nreads	mean_len	var_len	mean_gc	var_gc	lca	rank
```

`nalign` is the number of alignments and `nreads` the number of reads used for each id (a read with several alignments to the same id counts once). `nreads` assumes that the alignments of a read are adjacent, as in a name sorted BAM. See `doc/formats.tex` for details.

## metaDMG LCA analyses


### Taxonomic resource files
metaDMG-cpp lca performs a taxonomic classification using the naive lowest common ancestor algorithm as embedded in [ngsLCA](https://github.com/miwipe/ngsLCA). In addition, this version counts substitutions between read and reference on internal nodes within a taxonomy (e.g. from root to species level). To traverse up the taxonomic tree the program needs three files in NCBI taxonomy format. These can either be a custom taxonomy built as the NCBI taxonomy or simply rely on the NCBI taxonomy, or it can  be a combination. NOTE the taxonomy files have to reflect the version of the database you are using (missing reference names and taxids will be printed in the log file). 

**Downloading resource files for the program from NCBI**
``` 
mkdir ncbi_tax_dmp;
cd ncbi_tax_dmp/;
wget https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/new_taxdump/new_taxdump.zip;
unzip new_taxdump.zip;
wget https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid/nucl_gb.accession2taxid.gz;
gunzip nucl_gb.accession2taxid.gz;
```

Calculations, where each read, is classified to a given taxonomic level (based on the similarity of the alignments as specified below, we recommend --sim_score_low 0.95 --sim_score_high 1.0).  
```
./metaDMG-cpp lca [options]

Options:
  --threads			number of threads used for reading/writing (default: 4)
  --bam				input alignment file SAM/SAM.gz/BAM
  --names 			names.dmp.gz
  --nodes 			nodes.dmp.gz
  --acc2tax 		accesion to taxid table
  --edit_dist_min	minimum read edit distance (minimum number of nucleotide mismatches between read and reference, default: -1 disabled)
  --edit_dist_max	maximum read edit distance (maximum number of nucleotide mismatches between read and reference, disabled if not specified)
  --min_mapq		minimum mapping quality	(not desirable if you have aligned the reads using bowtie2 specifying the -k option)
  --min_length		minimum read length
  --sim_score_low	number between 0-1 
  --sim_score_high	number between 0-1
  --minAni/--min_ani	minimum ANI computed as 1 - NM/read_length (alias for --sim_score_low)
  --maxAni/--max_ani	maximum ANI computed as 1 - NM/read_length (alias for --sim_score_high)
  --maxdust		maximum DUST score (0-100, default: -1 disabled)
  --best_as		<0|1> keep only alignments with the best AS score per read; ties are kept. If enabled, AS tag is required.
  --fix_ncbi		<0|1> (default: 1) fixes ncbi taxonomy naming issue
  --discard 		<INT> Discard is a BAM/SAM flag bitmask: any read whose SAM FLAG shares a bit with <INT> is skipped before LCA/damage estimation. This mirrors the logic of samtools view -F <mask>.
  --how_many		integer for number of positions that are printed in the substitution matrix (default: 5)
  --lca_rank		(default: species) Can be family/genus/species. This function makes the summary statistics to be calculated for reads unique to the specified taxonomic rank, rather than summing up the tree from species. 
  --used_reads		<0|1> (default: 1) Controls whether metaDMG writes a BAM file containing the reads that passed all filters and were actually used for damage/LCA calculations.
  --famout		<0|1> (default: 1) Writes alignments for read groups whose LCA is family or a more specific rank to <out_prefix>.famoutreads.bam. Set to 0 to disable this output.
  Taxonomic rank levels are built into the executable, so LCA analyses do not depend on the current working directory or an external rank-level file.
  --maxreads INT	stop after processing this many read groups (default: -1, no limit)
  --rlens_flat_out <0|1>	write flat read-length bin output (default: 0; `-rfo` is an alias)
  --no_rank2species	<0|1> (default: 0) Controls how NCBI “no rank” nodes are treated when mapping taxonomic ranks to internal levels:
	1: treat "no rank" as if it were species level for the internal rank→level mapping (i.e., assign it the same level value as "species"). This is implemented in setlevels(…) by inserting "no rank" with the species level
	0: do not remap "no rank"; it won’t get a defined level from rank2level(…) (and is handled separately).
  --skip_no_rank	<0|1> (default: 1) Tells the LCA code whether to skip “no rank” nodes entirely during traversal/aggregation.
	1: skip “no rank” entries (the default)
	0: keep “no rank” nodes in the lineage
  --weight_type		<0|1> (default: 1) controls how multi‑mapped reads are weighted when metaDMG aggregates mismatch (damage) counts up the taxonomy during the LCA step
	0: “count every alignment”: if a read maps to k references, each alignment gets full weight (the read contributes k in total). This inflates counts for multi‑mappers. This is called “weight‑type 0” in the paper
	1: “fractional per‑read”: a read’s contribution is split across its k alignments (each gets weight 1/k), so the read contributes 1 in total. This avoids over‑counting multi‑mapped reads and is the recommended default
  -i/--ignore_errors	<0|1> (default: 0) continue analyses even if there are errors 1 or stop when error 0 
  --temp			temp prefix
  -o/--out_prefix 	output prefix
  --filtered_acc2tax	outputs a acc2tax file using just the accessions and taxid in your dataset, given a filename
  -h/--help		show this help page
```

 
# metaDMG dfit
Performing numerical optimization of the deamination frequencies based on the mismatch matrix (.bdamage.gz) to estimate four parameters: A,q,c,phi. Either applying a beta-binomial distribution or binomial distribution as the choice for likelihood model.

**A**: Amplitude of damage on position one.

**q**: Relative decrease of damage per position.

**c**: Background noise, equivalent to sequencing errors.

**phi**: signifies the uncertainty of beta-binomial model, with larger values indicating the probability of deamination is reduced to binomial distribution.

The optimization can be performed in three modes, all of which depends on the input parameters and information stored within the .bdamage.gz file, 

**global**: with one damage estimate for entire BAM file. 

**local**: damage estimate for all chromosomes/contigs/scaffolds present in BAM header.

**lca**: damage estimates of the nodes within the lca tree structure.

`./metaDMG-cpp dfit file.bdamage.gz ` 

A simple help page is printed with 

`./metaDMG-cpp dfit -h ` 

While an extended and full helppage is printed with --help and shown below.

```
	-> ./metaDMG-cpp dfit --help 
Extended helppage damage estimation using numerical optimization
Estimates damage in either local, global or lca mode depending on the bdamage input format
Dfit command performs either optimization of beta-binomial (default --nbootstrap = 0) or binomial model (--nbootstrap > 2)

Local mode: 	  damage estimated for each reference/chromosome in the BAM file
Global mode: 	  one damage estimate for whole BAM file
lca mode: 	  damage estimated over the lca tree at different ranks


--help 				 Print extended help page to see all options.

./metaDMG-cpp dfit file.bdamage.gz --names file.gz --nodes trestructure.gz --bam file.bam --showfits int --nopt int --nbootstrap int --printboot int --seed int --doCI int --CI float --lib <ds,ss> --out file

------------ Required ------------- 
./metaDMG-cpp dfit file.bdamage.gz 	 bdamage file contains the misincorporation matrix, in global mode from getdamage command or local mode from lca command

------------ Optional ------------- 

--names       #NCBI names.dmp file - option that prints taxonomic names to output  

--nodes       #needs taxonomic paths to calculate damage higher than species level

--bam 				In local mode - convert the internal id numbering from bdamage.gz to the reference in the bam header

--out 				 Prefix for output name

--nopt 				 Number of optimization calls (default: 10).

--seed 				 Seed value for random number generators (default: computer time).

--rand 				 Type of random number generator <0,1,2,3> 
	0: 				 drand48_r, default for linux or unix, not available for MacOS
	1: 				 std::uniform_int_distribution
	2: 				 rand_r
	3: 				 erand48, default for MacOS.

--threads:			 Number of threads, default = 1, i.e. no threading

--lib 				 double stranded (ds) use C>T (forward) and G>A (reverse); single stranded (ss) use C>T for both forward and reverse (default ds)

--nbootstrap		 number of bootstrap iterations. default: 1 -> use Beta-binomial model, -nbootstrap >1 use Binomial model 

---- Optimization model specific ---- 

------  Beta-binomial model ------

--showfits: 			 Verbose parameter, stored in the .dfit.txt.gz, default = 0, see documentation for full description of columns
		--showfits 0		 [id;A;q;c;phi;llh;ncall;sigmaD_old;Zfit_old;sigmaD_new;Zfit_new;llh_null;lrt] 
					 id:contig; A:amplitute of damage; q:decrease in damage; c:offset (background noise); phi:variance between Beta-binomial and binomial model
					 llh:minimized negative log-likelihood; ncall:optimization calls
					 sigmaD_old / Zfit_old: legacy standard deviation and score based on the original first-position approximation
					 sigmaD_new / Zfit_new: updated standard deviation and score based on a weighted effective N across positions
					 llh_null: log-likelihood of the no-damage model (A=0, constant background c)
					 lrt: likelihood-ratio test for damage, 2*(llh-llh_null); lrt>4 corresponds to Z>2, lrt>9 to Z>3

		--showfits 1		 [id;A;q;c;phi;llh;ncall;sigmaD_old;Zfit_old;sigmaD_new;Zfit_new;llh_null;lrt;
					 fwdxi;fwdxConfi;..;fwdxn;fwdxConfn..;
						 bwdx;dxConfn;..;bwdxn;bwdxConfn]
					 fwdx: damage estimates forward strand; fwdxConf: confidence interval; fbwdx: reverse strand; bwdxConfn: confidence interval.
	 					 i position 1 to position n (zero-index)

		--showfits 2		 [id;A;q;c;phi;llh;ncall;sigmaD_old;Zfit_old;sigmaD_new;Zfit_new;llh_null;lrt;
					 fwKi;fwNi;fwdxi;fwf0;fwdxConfi;..;fwKi;fwNi;fwdxi;fwfi;fwdxConfi..;
						 bwKi;bwNi;bwdxi;bwfi;bwdxConfi;..;bwKn;bwNn;bwdxn;fwfn;bwdxConfn]
					 fwKi: Number of transitions forward strand (C>T); fwNi: Number reference counts forward strand (C); fwfi: C>T frequency based on forward strand from bdamage file
				 bwKi: Number of transitions reverse strand (G>A); bwNi: Number reference counts reverse strand (G); bwfi: C>T frequency based on reverse strand from bdamage file


---------- Binomial model ----------

--showfits: 			 Verbose parameter, stored in the .dfit.txt.gz, default = 0
		--showfits 0		 [id;A;q;c;phi;llh;ncall;sigmaD_old;Zfit_old;sigmaD_new;Zfit_new;llh_null;lrt;A_b;q_b;c_b;phi_b;A_CI_l;A_CI_h;q_CI_l;q_CI_h;c_CI_l;c_CI_h;phi_CI_l;phi_CI_h] 
						 id;A;q;c;phi;llh;ncall;sigmaD_old;Zfit_old;sigmaD_new;Zfit_new estimates from beta-binomial (see above)
						 A_b;q_b;c_b;phi_b;A_CI_l;A_CI_h;q_CI_l;q_CI_h;c_CI_l;c_CI_h;phi_CI_l;phi_CI_h estimates binomial model with bootstrap method (*_b), confidence interval (*_CI_l) and  (*_CI_h)

	--showfits 1		 similar columns added as described above, using the bootstrap estimated parameters;

	--showfits 2		 similar columns added as described above, using the bootstrap estimated parameters;
--nbootstrap: 			 Number of bootstrap iterations, default = 1; values >1 enable bootstrap summaries
--printboot:			 Store all bootstrap iterations of [id,A_b,q_b,c_b,phi_b] in separate file, suffix: .boot.stat.gz (set >0 to enable)
--sigtype 			 Determines the bootstrap method <1,2,3>, default = 1
	1: 				 Resample K/N counts from the .bdamage format and recalculate frequencies
	2: 				 Resample reference and damage counts from the observed mismatch matrix
	3: 				 Draw K and N from binomial distributions estimated from the mismatch matrix
--CI: 				 Desired confidence interval, default = 0.95
--doCI: 			 Confidence interval type <1,2>
	1: 				 Mean and Standard Deviation-Based CI Calculation
	2: 				 Percentile CI Calculation

---------- Examples ----------
	 Local mode binomial:
 		 ./metaDMG-cpp getdamage Pitch6.bam -l 10 -p 15 -r 1 -o Pitch6getDMG
 		 ./metaDMG-cpp dfit Pitch6getDMG.bdamage.gz --showfits 1
	 Global mode binomial:
 		 ./metaDMG-cpp getdamage Pitch6.bam -l 10 -p 15 -r 0 -o Pitch6getDMG
 		 ./metaDMG-cpp dfit Pitch6getDMG.bdamage.gz --nbootstrap 2 --showfits 2
	 Lca mode beta-binomial:
 		 ./metaDMG-cpp lca --names names.dmp --nodes nodes.dmp --acc2tax acc2taxid.map.gz --weight_type 1 --fix_ncbi 0 --bam Pitch6.bam --out Pitch6lcatest 
 		 ./metaDMG-cpp dfit Pitch6lcatest.bdamage.gz --names names.dmp --nodes nodes.dmp --showfits 0
```

# metaDMG aggregate
Aggregating the lca statistics when transversing through the tree structure, creating files with prefix .aggregate.stat.txt.gz

`./metaDMG-cpp aggregate file.bdamage.gz --lcastat lca.stat --names names.dmp --nodes nodes.dmp --out file --dfit ` 

`--lcastat` is the preferred spelling for the LCA statistics input; `-lca` and
`-lcastat` are accepted aliases.

The aggregate output now includes rolled-up LCA statistics for:
- `mean_rlen`, `var_rlen`
- `mean_gc`, `var_gc`
- `mean_dust`, `var_dust`
- `mean_nspec`, `var_nspec`

Default aggregate columns (before optional dfit columns are appended):
`taxid	name	rank	nalign	nreads	mean_rlen	var_rlen	mean_gc	var_gc	mean_dust	var_dust	mean_nspec	var_nspec	lca	taxa_path`

```
	-> ./metaDMG-cpp aggregate -h 
    Aggregation of lca produced statistics (mean length, variance length, mean GC, variance GC, mean dust, variance dust, mean nspec, variance nspec) when transversing up the nodes of the tree structure
		./metaDMG-cpp aggregate file.bdamage.gz --names file.gz --nodes trestructure.gz --lcastat file.stat --out filename
--help 		 Print extended help page to see all options.
--names 	 names.dmp.gz
--nodes 	 nodes.dmp.gz
--lca 		 lcaout.stat lca produced statistics
--dfit 		 output from dfit function. Optional
--rlens 	 input rlens.gz to aggregate up taxonomy tree. Optional
--out 		 Suffix of output name with the predetermined prefix (.aggregate.stat.txt.gz)
```

# metaDMG print

`./metaDMG-cpp print file.bdamage.gz [-names file.gz -bam file.bam -ctga -countout] infile: (null) inbam: (null) names: (null) search: -1 ctga: 0 `

All options found below:

```
 ./metaDMG-cpp print 
 
 Usage: ./metaDMG-cpp print 
 
Example ./metaDMG-cpp print file.bdamage.gz -names names.dmp.gz 
	./metaDMG-cpp print file.bdamage.gz -r 9639 -ctga
	./metaDMG-cpp print file.bdamage.gz -countout 
Options:
  -ctga		ONLY print CT+ and GA- (the damage ones)
  -countout	print mismatch as counts and not as transition probabilites
  -r taxid	Only print for specific taxid
  -names	NCBI names.dmp.gz file - option to print taxonomic names instead of NCBI TaxID
  -bam		print referencenames (Accession No.) from bamfile, otherwise it prints NCBI TaxId. 


#### Header in print: taxid,nralign,orientation,position,AA,AC,AG,AT,CA,CC,CG,CT,GA,GC,GG,GT,TA,TC,TG,TT 
 ```

# metaDMG print_ugly

Legacy output command for printing `.bdamage.gz` results with optional taxonomy
and LCA statistics. The program currently warns that this functionality will be
removed, so new workflows should prefer `print` or the dedicated aggregation
commands.

```bash
./metaDMG-cpp print_ugly file.bdamage.gz --names names.dmp.gz \
  --nodes nodes.dmp.gz --lcastat file.stat.gz --bam input.bam \
  --out_prefix output
```

Options are `--names`, `--nodes`, `--lcastat`, `--bam`, and `--out_prefix`.
 
# metaDMG merge

`./metaDMG-cpp merge file.lca file.bdamage.gz ` 


All options found below:

```
./metaDMG-cpp merge 

Usage: ./metaDMG-cpp merge file.lca file.bdamage.gz [-names names.dmp.gz -bam <in.bam>|<in.sam>|<in.sam.gz> -howmany 5 -nodes nodes.dmp.gz]

Example
Options:
-howmany #integer for many positions.
-nodes #needs taxonomic paths to calculate damage higher than species level /ncbi_tax_dump_files/nodes.dmp.gz
-names #NCBI names.dmp file - option that prints taxonomic names to output  
```


# metaDMG mergedamage

Merges multiple `.bdamage.gz` and/or `.rlens.gz` files into combined summary files.  
Useful when aggregating results from multiple runs, libraries, or samples prior to downstream processing or visualization.

`./metaDMG-cpp mergedamage -b file1.bdamage file2.bdamage -r file1.rlens.gz file2.rlens.gz -out merged`

```
--b 		two or more bdamage files 
--r 		two or more rlens.gz files 
--out		Suffix of output name with the predetermined prefix
```

# Testing

The tests are split in two:

- `make unittest` builds and runs the small C++ unit tests
  (`test/unit/test_*.cpp`, binaries go to `test/bin/`; a new
  `test/unit/test_*.cpp` is picked up automatically) and the taxonomy-output sorting test
  (`misc/test_sort_taxonomy_output.sh`). They take a few seconds and need
  neither samtools nor the test data.
- `make regtest` runs `metaDMG-cpp` on the data in `test/` via
  `test/testAll2.sh` and compares the output with known results
  (`test/output.md5`). It needs samtools.

`make test` runs both, unit tests first. A single unit test can be built and
run on its own, e.g.:

```bash
make test/bin/test_dfit_bounds && test/bin/test_dfit_bounds
```

# New functionality: taxonomy output sorting

The new `misc/sort_taxonomy_output` utility sorts text output in depth-first
preorder according to the taxonomy tree. This keeps an internal taxonomic
node together with its descendants before continuing to the next branch.

It autodetects the following formats from their headers:

- `lca` output (`.lca.gz`)
- `dfit` output (`.dfit.gz`)
- taxonomic statistics and aggregate output (`.stat.gz`)

The input and `nodes.dmp` files may be compressed or uncompressed. The binary
`.bdamage.gz` format is intentionally not supported because its record order
does not affect the calculations. For large files, sorting is performed in
chunks using temporary files, so the entire input does not need to fit in
memory. Use `--format lca`, `--format dfit` or `--format stat` with a custom
header.

Build and run it with:

```bash
make -C misc sort_taxonomy_output

misc/sort_taxonomy_output \
  --input sample.lca.gz \
  --nodes nodes.dmp.gz \
  --output sample.sorted.lca.gz
```

This is new functionality. Please report any bugs, unexpected ordering, or
unsupported output formats through the GitHub issue tracker.
