# Understanding Paramask
Paramask can identify multicopy regions in our Porites Rus genome, which we suspect may be driving the PCA and the non-random association of individuals in our thermally associated subgroup. If we can remove multicopy regions, we expect the PCA to homogenize. If this occurs, then we can hypothesize and even identify specific multicopies present in the thermally associated subgroup that may allow corals to survive in warmer environments.

## Identifying Multicopy Regions
Paramask uses a combination of analyses to identify potential Multi-Copy (MC) regions, including Heterozygosities, Read Ratio Deviations, and Excess Depth. To elaborate, paramask uses the total population to model expected patterns between the minor allele frequency (MAF) and heterozygosity for both MC and Single Copy (CP) types, while accounting for the effects of inbreeding. SNPs are then classified as SC or MC based on their alignment to the SC or MC patterns of the model. Heterozygosity and MAF are calculated for each SNP across the population, and not for each individual or allele. 

Paramask also evaluates if a SNP is heterozygous, and if so, compares it’s allele depth to see if metrics are consistent. For a standard heterozygous example, we’d expect 50% of allele 1 and 50% of allele 2, but if instead it finds a heterozygous site that has a skewed allele ratio, like 75% allele 1 and 25% allele 2, then that may be a signal of a multicopy snp that may be collapsing onto a singular reference position and thus may be called as heterozygous, but in reality (for example) this may be one homozygous locus and one duplicated heterozygous locus collapsing onto the same reference region, in which the reference did not contain the multicopy site. 

Then, Paramask takes high confidence MC seeds and uses them as seeds to evaluate excess depth signatures of neighboring snps to determine the boundaries of multicopy regions. This is because an excess in depth can be created by multiple copies collapsing onto the same reference position, and is important because not all SNPs within a multicopy region may exhibit unusual heterozygosity or MAF patterns, but if many nearby neighbors do and there is the presence of excess depth, then this SNP may also be categorized as MC, especially if found between many high confident MC snps.

The combination of these analyses are how Paramask identifies MC regions. 

## Conceptual Workflow 
### Step 1: Prep paramask files 
Input: VCF file 
Output: *.het.stat.txt (used in step 2), *.cov.stat.txt (used in step 3), *.cov.gw.txt (used in step 3) 

### Step 2: Expectation Maximization (EM) and Read Ratio Deviation (RRD)
	Input: *.het.stat.txt 
contains heterozygosities, minor allele freqs, avg coverage for each snp across individuals (also contains avg coverage for het and homozygous sites), het allele ratio, and het allele deviation, etc for each snp (chrom, pos, non-missing). 
Output: *EMresults.het, and *EMresults.dist (distance cutoff identified, ours is 86bp)
EMresults.het file contains same at het stat, but includes log likelihood ratios, and the EM classifications (0=SC, 1=uncertain, 2=MC seed). L1 = Likelihood SC; L2 =  likelihood MC. 

### Step 3: Clustering and Excess Depth Analysis (by chromosome) 
Input: ${CHROM}.het, ${CHROM}.cov, .cov.gw.txt, EMresults.dist, ${CHROM_length}, config.txt
Config file contains chrom id and length, for array job. The heterozygosities, SNP coverages, genome wide coverages, and EMresults are then used to classify MC regions. 

Output: *.finalClass.bed

Chromosome	Start		End		type:0-single-copy;1-multi-copy		nSNPs	Cluster (all snps in this region are in cluster [ex: 1])
OZ037992.1	1		81829	0							97		0
OZ037992.1	81830	81872	1							6		1

Output: *.clusters.txt 
chromosome	position	cluster	emClass		clusterCause	CovHetOfLastSeed	CovGWHetOfLastSeed 	hetGenOfLastSeed (individuals that are het at this genotype)
OZ037992.1	81847	1		2			seed			22.846153			19.202976 				P-rus_023_S26:P-rus_239_S172:P-rus_259_S173:P-rus_277_S88:P-rus_282_S89
OZ037992.1	81865	1		1			bridge		29.5				20.365719				P-rus_023_S26:P-rus_239_S172:P-rus_259_S173:P-rus_277_S88:P-rus_282_S89
OZ037992.1	81870	1		2			seed			28.166666			20.365719				P-rus_259_S173:P-rus_277_S88
OZ037992.1	82379	2		2			seed			20.566668			20.253172				P-rus_081_S32:P-rus_203_S60:P-rus_268_S81:P-rus_283_S90:P-rus_312_S116
OZ037992.1	82397	2		2			seed			18.555555			17.348701 				P-rus_203_S60:P-rus_268_S81:P-rus_283_S90:P-rus_312_S116

Column Notes: 
emClass: 			0 = Single Copy; 1 = unknown; 2 = MultiCopy
clusterCause: 		seed = high confident multicopy, hetcov = predicted multicopy due to excess depth,  bridge = uncertain snp that is between multicopies but does not exhibit elevated depth signal 	
hetGenOfLastSeed: 	if seed, genotype is het; if hetcov or bridge, then the originating seed individuals are heterozygous. (see row 1 and 2, where hetGenOfLastSeed includes same individuals)

## Script 1: Preparing Inputs for Paramask and Identifying Potential MC Regions
In this step, we first prepare our inputs for Paramask by providing our VCF and calculating our heterozygosity stat file (for Step 2) and creating our depth/coverage files for step 3. After these are created, we conduct step 2: Expectation Maximization and Read Ratio Deviation to classify snps as single copy (EMclass 0), unknown (EMclass 1), or multicopy (EMclass 2). We also estimate a distance cutoff for Step 3: Clustering. 

```
cat 01.20_149_paramask_step1_and_2.sbatch 
#!/bin/bash
#SBATCH --job-name=149_paramask
#SBATCH -p serc,hns,spalumbi
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=paramask_run/149_paramask_%j.out
#SBATCH --error=paramask_run/149_paramask_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kaiku@stanford.edu

set -euo pipefail

# Load software
ml R/4.4.2
ml java/1.8.0_131

export R_LIBS_USER="$HOME/Rlibs"

# Define paths
PARAMASK="$SCRATCH/software/ParaMask"

R_SCRIPT="$HOME/Rlibs/ParaMaskEM/scripts/run_ParaMask_EM.R"

WORK="/scratch/users/kaiku/sept1_26_pipeline/149_oct_26_reanalysis/01_identify_repeats_via_paramask"

VCF="/scratch/users/kaiku/sept1_26_pipeline/149_oct_26_reanalysis/00_149_master_vcf/prus_149_master_biallelic_QUAL30_DP5_GQ20_mm80.vcf.gz"

OUTDIR="${SLURM_SUBMIT_DIR}/paramask_run/"

mkdir -p "$OUTDIR"
cd "$OUTDIR"

PREP_PREFIX="$OUTDIR/149_prep_paramask"
 
PREFIX="$OUTDIR/149_paramask"

######################################################## Step 1: Prepare input files ########################################################
echo "Starting Step 1: Input preparation"
date

java -Xmx48g -jar \
    "$PARAMASK/ParaMask/PrepareParaMaskInput_fromVCF.jar" \
    --vcf "$VCF" \
    --missingness 0.2 \
    --out "$PREP_PREFIX"

##########Step 1 — Input preparation
#Genome-wide VCF → Extracted genomic statistics

    #paramask_run/149_prep_paramask.het.stat.txt
        #used in step 2
    #paramask_run/149_prep_paramask.cov.stat.txt
        #used in step 3
    #paramask_run/149_prep_paramask.cov.gw.txt
        #used in step 3

######################################################### Step 2: EM and RRD ########################################################
echo "Starting Step 2: EM and RRD"
date

Rscript --vanilla "$R_SCRIPT" \
    --het "${PREP_PREFIX}.het.stat.txt" \
    --missingness 0.2 \
    --outdir "$OUTDIR" \
    --ID "149_paramask" \
    --verbose

#########Step 2 — EM, RRD and distance estimation

#Statistics → Initial SNP classifications

#paramask_run/149_paramask_EMresults.het
	#used in step3

#paramask_run/149_paramask_EMresults.dist
	#used for cutoffs

#Diagnostic PDFs

# Extract estimated distance cutoff
CUTOFF=$(tail -n 1 "${PREFIX}_EMresults.dist")

echo "Estimated distance cutoff: $CUTOFF"
```

## Script 2: Clustering, and Final EM Classifications accounting for depth. 
In our final script we are executing our Step 3: Clustering and Depth Analysis, by using high confidence MC's from Step 2 as seeds. At each seed, we then evaluate the classifications and depths of nearby SNPs to potentially infer the boundaries of the multicopy region. We do this faceted by each chromosome, so we included a configuration file that contains each chromosome's ID and length, so that we can submit an array of jobs for each chromosome. The resulting files have the final EM classifications, as well as cluster information for downstream analyses. 

```
cat 01.21_149_paramask_array_step3.sbatch 
#!/bin/bash
#SBATCH --job-name=149_paramask
#SBATCH -p serc,hns,spalumbi
#SBATCH --ntasks=1
#SBATCH --array=1-14
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=paramask_run/step_3_logs/149_paramask_%j.out
#SBATCH --error=paramask_run/step_3_logs/149_paramask_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kaiku@stanford.edu

set -euo pipefail

# Load software
ml R/4.4.2
ml java/1.8.0_131

export R_LIBS_USER="$HOME/Rlibs"

# Define paths
PARAMASK="$SCRATCH/software/ParaMask"
R_SCRIPT="$HOME/Rlibs/ParaMaskEM/scripts/run_ParaMask_EM.R"
WORK="/scratch/users/kaiku/sept1_26_pipeline/149_oct_26_reanalysis/01_identify_repeats_via_paramask"
VCF="/scratch/users/kaiku/sept1_26_pipeline/149_oct_26_reanalysis/00_149_master_vcf/prus_149_master_biallelic_QUAL30_DP5_GQ20_mm80.vcf.gz"
OUTDIR="${SLURM_SUBMIT_DIR}/paramask_run/"
mkdir -p "$OUTDIR"
PREP_PREFIX="$OUTDIR/149_prep_paramask"
PREFIX="$OUTDIR/149_paramask"

######################################################## Step 1: Prepare input files ########################################################
echo "Already completed Step 1: Input preparation"

######################################################### Step 2: EM and RRD ########################################################
echo "Already Completed Step 2: EM and RRD"

######################################################### Step 3: Cluster multicopy SNPs ########################################################
echo "Preparing Individual SNP Coverage and EM hetereozygosity files, faceted by chr"

CONFIG="$WORK/chrom_names_and_lenghts.txt"

CHROM=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $CONFIG | cut -f1)
#given our input file, f1 is our chrom name

CHROM_LENGTH=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $CONFIG | cut -f2)
#given our input file, f2 is our chrom length (bp).. we got this using bcftools view -h '${VCF}' | grep ^contig | head -14
    #14 is because first 14 lines are our chromosomes while any row afterwards is our unmapped contigs

CHROM_PREFIX="149_chrom_${SLURM_ARRAY_TASK_ID}_${CHROM}_paramask"

CHROM_OUTDIR="${OUTDIR}chr_${SLURM_ARRAY_TASK_ID}_${CHROM}/"

mkdir -p "$CHROM_OUTDIR"

awk -v chr="$CHROM" 'NR==1 {print; next} $1==chr {print}' paramask_run/149_prep_paramask.cov.stat.txt > ${CHROM_OUTDIR}/${CHROM}.cov.stat.txt

CHROM_COV_FILE="${CHROM_OUTDIR}/${CHROM}.cov.stat.txt"

echo "Made coverage file for ${CHROM}: ${CHROM_COV_FILE}"

awk -v chr="$CHROM" 'NR==1 {print; next} $1==chr {print}' paramask_run/149_paramask_EMresults.het > ${CHROM_OUTDIR}/${CHROM}_EMresults.het

CHROM_HET_FILE="${CHROM_OUTDIR}/${CHROM}_EMresults.het"

echo "Made coverage file for ${CHROM}: ${CHROM_HET_FILE}"

echo "Starting Step 3: Clustering"
date

java -Xmx48g -jar \
    "$PARAMASK/ParaMask/ParaMask_Cluster_Seeds.jar" \
    --cov "${CHROM_COV_FILE}" \
    --het "${CHROM_HET_FILE}" \
    --covgw "${PREP_PREFIX}.cov.gw.txt" \
    --cutoff "$CUTOFF" \
    --range 1,${CHROM_LENGTH}

##########Step 3 — Multicopy region clustering
#Individual SNP classifications → Genomic regions.finalClass.het

#.clusters.txt

#.finalClass.bed

echo "All three ParaMask steps completed."
date
```

## Understanding Final Outputs (Revisited)

```
Output: *.finalClass.bed

Chromosome	Start		End		type:0-single-copy;1-multi-copy		nSNPs	Cluster (all snps in this region are in cluster [ex: 1])
OZ037992.1	1		81829	0							97		0
OZ037992.1	81830	81872	1							6		1

Output: *.clusters.txt 
chromosome	position	cluster	emClass		clusterCause	CovHetOfLastSeed	CovGWHetOfLastSeed 	hetGenOfLastSeed (individuals that are het at this genotype)
OZ037992.1	81847	1		2			seed			22.846153			19.202976 				P-rus_023_S26:P-rus_239_S172:P-rus_259_S173:P-rus_277_S88:P-rus_282_S89
OZ037992.1	81865	1		1			bridge		29.5				20.365719				P-rus_023_S26:P-rus_239_S172:P-rus_259_S173:P-rus_277_S88:P-rus_282_S89
OZ037992.1	81870	1		2			seed			28.166666			20.365719				P-rus_259_S173:P-rus_277_S88
OZ037992.1	82379	2		2			seed			20.566668			20.253172				P-rus_081_S32:P-rus_203_S60:P-rus_268_S81:P-rus_283_S90:P-rus_312_S116
OZ037992.1	82397	2		2			seed			18.555555			17.348701 				P-rus_203_S60:P-rus_268_S81:P-rus_283_S90:P-rus_312_S116

Column Notes: 
emClass: 			0 = Single Copy; 1 = unknown; 2 = MultiCopy
clusterCause: 		seed = high confident multicopy, hetcov = predicted multicopy due to excess depth,  bridge = uncertain snp that is between multicopies but does not exhibit elevated depth signal 	
hetGenOfLastSeed: 	if seed, genotype is het; if hetcov or bridge, then the originating seed individuals are heterozygous. (see row 1 and 2, where hetGenOfLastSeed includes same individuals)
```
