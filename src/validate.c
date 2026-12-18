#include "cellcoal.h"
#ifdef _OPENMP
#include <omp.h>
#endif
#include "definitions.h"

/* Checks of the options: the modes, the combinations, the read-level options and the chromosome (blocks, regions) */

/* checks that need several options at once (after reading the command line) */
void CheckOptionCombinations (void)
	{
	if (doBCF == YES)
		{
		if (doZipVCF == YES || doPrintVCF == NO)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --bcf replaces the VCF file: it cannot be combined with --output vcf-gz or --output no-vcf\n\n");
			exit (-1);
			}
		if (numDataSets > 1 && doPrintSeparateReplicates == NO)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --bcf with several replicates needs --output replicate-folders (one BCF file per replicate)\n\n");
			exit (-1);
			}
		}
	{
	int artGiven = ExtraOptionGiven ("--artifact-cell-var") || ExtraOptionGiven ("--artifact-frac") || ExtraOptionGiven ("--artifact-frac-var");

	if (artifactRate < 0.0 || artifactRate >= 1.0 || (artifactRate == 0.0 && (artGiven || ExtraOptionGiven ("--artifact-rate"))))
		{
		fprintf (stderr, "\n!!! PARAMETER ERROR: --artifact-rate has to be from 0 to 1 (more than 0 to have artifacts), and --artifact-cell-var, --artifact-frac and --artifact-frac-var need it\n\n");
		exit (-1);
		}
	if (artifactRate > 0.0)
		{
		if (doNGS == NO && doBam == NO && doFastq == NO)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --artifact-rate needs read counts (-C) or reads (--bam, --fastq)\n\n");
			exit (-1);
			}
		if (artifactCellVar < 0.0 || artifactFrac <= 0.0 || artifactFrac >= 1.0 || artifactFracVar <= 0.0 || artifactFracVar >= artifactFrac * (1.0 - artifactFrac))
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --artifact-frac has to be between 0 and 1 and --artifact-frac-var between 0 and frac*(1-frac) (for example 0.9 and 0.01); --artifact-cell-var has to be 0 or more\n\n");
			exit (-1);
			}
		}
	}
	{
	/* --healthy: healthy cells (crypts that split off very early in development) among the -s cells */
	int hGiven = ExtraOptionGiven ("--healthy-crypts") || ExtraOptionGiven ("--healthy-early") || ExtraOptionGiven ("--healthy-depth");

	if (hGiven && healthyCells <= 0)
		{
		fprintf (stderr, "\n!!! PARAMETER ERROR: --healthy-early, --healthy-crypts and --healthy-depth need --healthy-cells (the number of healthy cells)\n\n");
		exit (-1);
		}
	if (healthyCells > 0)
		{
		if (doUserTree == YES || numDemes > 0 || cloneN > 0)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --healthy-cells builds the tree of the cells and cannot be combined with a user tree (-T), demes or clones\n\n");
			exit (-1);
			}
		if (numCells - healthyCells < 2)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --healthy-cells %d leaves fewer than 2 tumor cells: -s counts all the cells, healthy and tumor\n\n", healthyCells);
			exit (-1);
			}
		if (healthyCrypts < 0 || healthyCrypts > healthyCells)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --healthy-crypts (%d) has to be from 1 (0: one per cell) up to the number of healthy cells (%d)\n\n", healthyCrypts, healthyCells);
			exit (-1);
			}
		if (healthyEarly <= 0.0 || healthyEarly > 1.0 || healthyDepth <= 0.0 || healthyDepth >= 1.0)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --healthy-early has to be in (0, 1] and --healthy-depth in (0, 1)\n\n");
			exit (-1);
			}
		}
	}
	{
	/* --normal-bulk-depth: the healthy bulk of the reads mode (normal.bam) or, with read counts, one more sample of the VCF */
	int counts = (doNGS == YES && doBam == NO && doFastq == NO), readsMode = (doBam == YES || doFastq == YES);

	if (bulkDepth > 0.0 && !counts && !readsMode)
		{
		fprintf (stderr, "\n!!! PARAMETER ERROR: --normal-bulk-depth needs read counts (-C), where it is the normal bulk sample of the VCF, or reads (--bam, --fastq), where it is normal.bam\n\n");
		exit (-1);
		}
	if (bulkDepth > 0.0 && counts && doPrintVCF == NO)
		{
		fprintf (stderr, "\n!!! PARAMETER ERROR: with read counts --normal-bulk-depth is a sample of the VCF: it cannot be combined with --output no-vcf\n\n");
		exit (-1);
		}
	if (ExtraOptionGiven ("--normal-bulk-contamination") || ExtraOptionGiven ("--normal-bulk-name"))
		{
		if (bulkDepth <= 0.0)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --normal-bulk-contamination and --normal-bulk-name need --normal-bulk-depth (the depth of the normal bulk sample)\n\n");
			exit (-1);
			}
		if (!counts)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --normal-bulk-contamination and --normal-bulk-name are options of the read counts (-C): in the reads mode the bulk (normal.bam) is the healthy genome\n\n");
			exit (-1);
			}
		}
	{
	/* --tumor-bulk-depth: the tumor bulk sample of the VCF with read counts */
	int tbGiven = ExtraOptionGiven ("--tumor-bulk-purity") || ExtraOptionGiven ("--tumor-bulk-name");
	int tbCounts = (doNGS == YES && doBam == NO && doFastq == NO);

	if (tbGiven && tumorBulkDepth <= 0.0)
		{
		fprintf (stderr, "\n!!! PARAMETER ERROR: --tumor-bulk-purity and --tumor-bulk-name need --tumor-bulk-depth (the depth of the tumor bulk sample)\n\n");
		exit (-1);
		}
	if (tumorBulkDepth > 0.0)
		{
		if (!tbCounts)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --tumor-bulk-depth needs read counts (-C), where it is a sample of the VCF\n\n");
			exit (-1);
			}
		if (doPrintVCF == NO)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --tumor-bulk-depth is a sample of the VCF: it cannot be combined with --output no-vcf\n\n");
			exit (-1);
			}
		if (sequencingError <= 0.0)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --tumor-bulk-depth needs a sequencing error (-E, for example 0.001): the reads of the tumor cells add alleles that the healthy genome does not have, and without error their likelihood is zero\n\n");
			exit (-1);
			}
		if (tumorBulkPurity <= 0.0 || tumorBulkPurity > 1.0)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --tumor-bulk-purity is the fraction of the DNA of the tumor bulk that comes from the tumor cells: above 0 up to 1\n\n");
			exit (-1);
			}
		if (bulkDepth > 0.0 && strcmp (TBULK_NAME, BULK_NAME) == 0)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: --tumor-bulk-name has to be different from --normal-bulk-name (both are samples of the VCF)\n\n");
			exit (-1);
			}
		}
	}
	if (bulkTumor > 0.0 && sequencingError <= 0.0)
		{
		fprintf (stderr, "\n!!! PARAMETER ERROR: --normal-bulk-contamination needs a sequencing error (-E, for example 0.001): the reads of the tumor cells add alleles that a genotype of the healthy genome does not have, and without error their likelihood is zero\n\n");
		exit (-1);
		}
	if (bulkTumor < 0.0 || bulkTumor >= 1.0)
		{
		fprintf (stderr, "\n!!! PARAMETER ERROR: --normal-bulk-contamination is the fraction of tumor cells in the bulk and has to be from 0 up to (not including) 1\n\n");
		exit (-1);
		}
	}
	if (ampCellVar > 0.0 && (meanAmplificationError <= 0.0 || ampCellVar >= meanAmplificationError * (1.0 - meanAmplificationError)))
		{
		fprintf (stderr, "\n!!! PARAMETER ERROR: --amp-cell-var needs an amplification error (--amplification error) and a variance < mean*(1-mean) of --amplification error\n\n");
		exit (-1);
		}
	if (covAdoCorr != 0.0 && (alphaCellCoverage <= 0.0 || doADOcell == NO))
		{
		fprintf (stderr, "\n!!! PARAMETER ERROR: --cov-ado-corr needs coverage variation among cells (--depth cells) and ADO variation among cells (--ado cells)\n\n");
		exit (-1);
		}
	if (covDoubletCorr != 0.0 && (alphaCellCoverage <= 0.0 || meanDoubletRate <= 0))
		{
		fprintf (stderr, "\n!!! PARAMETER ERROR: --cov-doublet-corr needs coverage variation among cells (--depth cells) and doublets (--depth doublets)\n\n");
		exit (-1);
		}
	if (adoDoubletCorr != 0.0 && (doADOcell == NO || meanDoubletRate <= 0))
		{
		fprintf (stderr, "\n!!! PARAMETER ERROR: --ado-doublet-corr needs ADO variation among cells (--ado cells) and doublets (--depth doublets)\n\n");
		exit (-1);
		}
	}

/* The three ways CellCoal produces data: genotypes (no -C), read counts (-C) and reads (--bam, --fastq) */
int RunMode (void)
	{
	if (doBam || doFastq)
		return 2;
	return (doNGS == YES) ? 1 : 0;
	}

/* options of a mode that the other modes do not use: an error in reads mode, a warning without -C */
void CheckModeOptions (void)
	{
	int		reads = (RunMode () == 2), counts = (RunMode () == 1), genotypes = (RunMode () == 0);

	/* an infinite or huge rate of copy-number events would make the program allocate until the system kills it */
	if (!(lossRate >= 0.0 && lossRate <= 1000.0) || !(gainRate >= 0.0 && gainRate <= 1000.0))
		{
		fprintf (stderr, "\nERROR: --seg-loss-rate and --seg-gain-rate must be numbers from 0 to 1000\n");
		exit (-1);
		}
	struct { const char *name; int given; int countsOnly; } o[] =
		{
		{"-I (allelic imbalance)", doAllelicImbalance == YES, 1},
		{"-V (coverage overdispersion)", rateVarCoverage == YES, 1},
		{"-O (coverage overdispersion between sites)", alphaSiteCoverage > 0.0, 1},
		{"-R (haploid coverage reduction)", haploidCoverageReduction != 0.5, 1},
		{"-M (minimum pooled VAF)", minVAFvcf > 0.0, 1},
		{"--fast", fastMode != 0, 1},
		{"--min-alt-reads", minAltReads > 0, 1},
		{"--min-alt-vaf", minAltVaf > 0.0, 1},
		{"--keep-true-sites", keepTrueSites != 0, 1},
		{"--vcf-all-sites", vcfAllSites != 0, 1},
		{"--coverage", coverageWindow > 0, 1},
		{"-8, -9, -0, -Z, -z, --bcf (outputs of read counts)", doPrintCATG == YES || doPrintPILEUP == YES || doPrintBulk == YES || doBCF == YES || doZipVCF == YES, 1},
		{NULL, 0, 0}
		};
	struct { const char *name; int given; } both[] =
		{
		{"-J (coverage overdispersion between cells)", alphaCellCoverage > 0.0},
		{"-A (amplification error)", meanAmplificationError > 0.0},
		{"-E (sequencing error)", sequencingError > 0.0},
		{"-X (error matrix)", thereIsEij == YES},
		{"--gain-sd/--gain-len", gainSd > 0.0 || gainLen > 0.0 || gainSharedSd > 0.0},
		{"--amp-signature", ampSignatureFile != NULL},
		{"--artifact-rate", artifactRate > 0.0},
		{NULL, 0}
		};
	struct { const char *name; int given; } readsOnlyArg[] =
		{
		{"--read-len", ExtraOptionGiven ("--read-len")},
		{"--insert-mean", ExtraOptionGiven ("--insert-mean")},
		{"--insert-sd", ExtraOptionGiven ("--insert-sd")},
		{"--dup-mean", ExtraOptionGiven ("--dup-mean")},
		{"--qual-sd", ExtraOptionGiven ("--qual-sd")},
		{"--qual-slope", ExtraOptionGiven ("--qual-slope")},
		{"--strand-bias", ExtraOptionGiven ("--strand-bias")},
		{"--seq-context", ExtraOptionGiven ("--seq-context")},
		{"--damage", ExtraOptionGiven ("--damage")},
		{"--indel-rate", ExtraOptionGiven ("--indel-rate")},
		{"--indel-ins", ExtraOptionGiven ("--indel-ins")},
		{"--indel-len", ExtraOptionGiven ("--indel-len")},
		{"--indel-max", ExtraOptionGiven ("--indel-max")},
		{"--indel-tail", ExtraOptionGiven ("--indel-tail")},
		{"--indel-tail-exp", ExtraOptionGiven ("--indel-tail-exp")},
		{"--indel-repeat", ExtraOptionGiven ("--indel-repeat")},
		{"--germline-indel-rate", ExtraOptionGiven ("--germline-indel-rate")},
		{"--mappability", ExtraOptionGiven ("--mappability")},
		{"--map-drop", ExtraOptionGiven ("--map-drop")},
		{"--targets", ExtraOptionGiven ("--targets")},
		{"--off-target", ExtraOptionGiven ("--off-target")},
		{"--homopolymer-error", ExtraOptionGiven ("--homopolymer-error")},
		{NULL, 0}
		};
	int		k;

	if (reads && doPrintSNVgenotypes == YES)	/* the reads mode has no read counts per site, so there are no genotypes called from them (it used to crash) */
		{
		fprintf (stderr, "\n!!! PARAMETER ERROR: -1 (SNV genotypes called from the read counts) is not used with --bam/--fastq (reads mode), which has no read counts per site: the true genotypes of the sites are in truth.vcf\n\n");
		exit (-1);
		}
	if (reads)
		for (k=0; o[k].name; k++)
			if (o[k].given)
				{
				fprintf (stderr, "\n!!! PARAMETER ERROR: %s is an option of the read counts (-C) and is not used with --bam/--fastq (reads mode): the coverage varies with --depth cells and --gain-sd\n\n", o[k].name);
				exit (-1);
				}
	if (!reads)
		for (k=0; readsOnlyArg[k].name; k++)
			if (readsOnlyArg[k].given)
				{
				fprintf (stderr, "\n!!! PARAMETER ERROR: %s is an option of the reads mode and needs --bam and/or --fastq\n\n", readsOnlyArg[k].name);
				exit (-1);
				}
	if (genotypes)
		{
		for (k=0; o[k].name; k++)
			if (o[k].given)
				fprintf (stderr, "\nNote: %s is ignored without -C (genotypes mode: no reads are simulated)\n", o[k].name);
		for (k=0; both[k].name; k++)
			if (both[k].given)
				fprintf (stderr, "\nNote: %s is ignored without -C (genotypes mode: no reads are simulated)\n", both[k].name);
		}
	(void) counts;
	}

/* --vcf-fields: the fields of the FORMAT column of the VCF with read counts */
static const struct { const char *name; unsigned bit; } vcfFieldNames[] =
	{
	{"GT", VCF_GT}, {"DP", VCF_DP}, {"RC", VCF_RC}, {"AD", VCF_AD}, {"G10", VCF_G10}, {"G10N", VCF_G10N}, {"GL", VCF_GL}, {"GLN", VCF_GLN},
	{"PL", VCF_PL}, {"PLN", VCF_PLN}, {"ML", VCF_ML}, {"NG", VCF_NG}, {"DG", VCF_DG}, {"TG", VCF_TG}, {"CN", VCF_CN}, {NULL, 0}
	};

static void SetVCFFields (void)
	{
	char	*copy, *tok;
	int		k, found;

	vcfFieldMask = VCF_DEFAULT;
	if (vcfFieldsSpec == NULL || vcfFieldsSpec[0] == '\0')
		return;
	if (doNGS == NO)
		{
		fprintf (stderr, "\nERROR: --vcf-fields needs read counts (-C)\n");
		exit (-1);
		}
	vcfFieldMask = 0;
	copy = strdup (vcfFieldsSpec);
	for (tok=strtok (copy, ":,"); tok; tok=strtok (NULL, ":,"))
		{
		for (k=0, found=0; vcfFieldNames[k].name; k++)
			if (strcmp (tok, vcfFieldNames[k].name) == 0)
				{
				vcfFieldMask |= vcfFieldNames[k].bit;
				found = 1;
				}
		if (!found)
			{
			fprintf (stderr, "\nERROR: --vcf-fields: %s is not a field (GT DP RC AD G10 G10N GL GLN PL PLN ML NG DG TG CN)\n", tok);
			exit (-1);
			}
		}
	free (copy);
	if (vcfFieldMask == 0)
		{
		fprintf (stderr, "\nERROR: --vcf-fields needs at least one field\n");
		exit (-1);
		}
	}

void CheckReadOptions (void)
	{
	SetVCFFields ();
	if (gainSd > 0.0 || gainLen > 0.0 || gainSharedSd > 0.0)
		{
		if (!(gainLen > 0.0 && (gainSd > 0.0 || gainSharedSd > 0.0)))
			{
			fprintf (stderr, "\nERROR: --gain-len and --gain-sd (or --gain-shared-sd, or both) go together\n");
			exit (-1);
			}
		if (doNGS == NO)
			{
			fprintf (stderr, "\nERROR: --gain-sd and --gain-shared-sd need read counts (-C)\n");
			exit (-1);
			}
		}

	if (ampSignatureFile != NULL)
		{
		if (doNGS == NO || meanAmplificationError <= 0.0)
			{
			fprintf (stderr, "\nERROR: --amp-signature needs read counts (-C) and an amplification error (--amplification error)\n");
			exit (-1);
			}
		if (alphabet == BINARY)
			{
			fprintf (stderr, "\nERROR: --amp-signature needs the DNA alphabet\n");
			exit (-1);
			}
		SetupAmpSignature (ampSignatureFile);
		}

	if (adoBlockLen > 0.0 && (doADOsite == YES || (fixedADOrate <= 0 && doADOcell == NO)))
		{
		fprintf (stderr, "\nERROR: --ado-block needs allelic dropout (--ado mean or --ado cells) and cannot be combined with ADO among sites (--ado sites)\n");
		exit (-1);
		}

	/* read-level simulator: --bam, --fastq */
	if (doBam || doFastq)
		{
		if (doNGS == NO || alphabet == BINARY || ploidy != 2)
			{
			fprintf (stderr, "\nERROR: --bam/--fastq need the mean coverage (-C) and diploid DNA\n");
			exit (-1);
			}
		if ((fixedADOrate > 0 || doADOcell == YES || doADOsite == YES) && adoBlockLen <= 0.0)
			{
			fprintf (stderr, "\nERROR: in reads mode the allelic dropout has to come in segments (--ado-block L, e.g. 3000): with dropout independent at every site almost no fragment of %d bp survives\n", 2 * readLen);
			exit (-1);
			}
		if (readLen < 20 || readLen > 400 || insertMean < readLen || insertSd < 0.0 || dupMean < 0.0)
			{
			fprintf (stderr, "\nERROR: bad --read-len/--insert-mean/--insert-sd/--dup-mean\n");
			exit (-1);
			}
		if (qualSd < 0.0 || qualSd > 3.0 || qualSlope < -6.0 || qualSlope > 6.0 || strandBias < 0.0 || strandBias > 1.0)
			{
			fprintf (stderr, "\nERROR: bad --qual-sd (0 to 3), --qual-slope (-6 to 6) or --strand-bias (0 to 1)\n");
			exit (-1);
			}
		if (strlen (seqContextFile) > 0 && sequencingError <= 0.0)
			{
			fprintf (stderr, "\nERROR: --seq-context needs a sequencing error (-E) greater than 0\n");
			exit (-1);
			}
		if (indelRate < 0.0 || indelIns < 0.0 || indelIns > 1.0 || indelLen < 1.0 || indelMax < 1 || indelMax > 100 || indelTail < 0.0 || indelTail > 1.0 || indelTailExp < 0.0 || indelRepeat < 0.0 || germIndelRate < 0.0)
			{
			fprintf (stderr, "\nERROR: bad --indel-rate (0 or more), --indel-ins (0 to 1), --indel-len (1 or more), --indel-max (1 to 100), --indel-tail (0 to 1), --indel-tail-exp, --indel-repeat (0 or more) or --germline-indel-rate (0 or more)\n");
			exit (-1);
			}
		if (mapDrop < 0.0 || mapDrop > 1.0 || (mapDrop > 0.0 && strlen (mappabilityFile) == 0) || (mapDrop > 0.0 && doBam == NO))
			{
			fprintf (stderr, "\nERROR: --map-drop has to be from 0 to 1 and needs --mappability and --bam (the FASTQ files are the reads before the alignment)\n");
			exit (-1);
			}
		if (strlen (targetsFile) > 0 && strlen (fastaFile) == 0)
			{
			fprintf (stderr, "\nERROR: --targets needs a real chromosome (--fasta, with --region for a part of it): the targets are regions of the genome with coordinates\n");
			exit (-1);
			}
		if (offTarget < 0.0 || offTarget > 1.0 || (ExtraOptionGiven ("--off-target") && strlen (targetsFile) == 0))
			{
			fprintf (stderr, "\nERROR: --off-target has to be from 0 to 1 and needs --targets\n");
			exit (-1);
			}
		if (homoError < 0.0 || homoError > 0.1)
			{
			fprintf (stderr, "\nERROR: bad --homopolymer-error (0 to 0.1)\n");
			exit (-1);
			}
		/* the VCF of read counts and genotype likelihoods does not exist in this mode */
		doPrintVCF = NO;
		}
	if (compressLevel < 1 || compressLevel > 9)
		{
		fprintf (stderr, "\nERROR: --compress-level has to be between 1 and 9\n");
		exit (-1);
		}
	}

/* the options that need a chromosome (blocks, a real reference, regions of rates), and the setup of the chromosome */
void CheckChromosomeOptions (void)
	{
	if (coverage > 1e6)
		{
		fprintf (stderr, "\nERROR: the mean coverage -C (%g) is too large: the maximum is 1000000\n", coverage);
		exit (-1);
		}

	/* single-nucleotide deletions (-d) are a model of isolated sites: with a chromosome (blocks, real reference) or reads, deletions are small indels */
	if (deletionRate > 0.0 && (blocksN > 0 || strlen (fastaFile) > 0 || doBam == YES || doFastq == YES))
		{
		fprintf (stderr, "\nERROR: -d (single-nucleotide deletions of the sites) cannot be used with a chromosome in blocks, a reference (--fasta) or reads.\n");
		fprintf (stderr, "Use --indel-rate (with --indel-ins, --indel-len, --indel-max) to simulate small insertions and deletions along the chromosome.\n");
		exit (-1);
		}

	/* regional mutation rates need a chromosome with coordinates: a simulated one in blocks or a real one (--blocks, --fasta) */
	if (strlen (regionRatesFile) > 0)
		{
		if (blocksN == 0 && strlen (fastaFile) == 0)
			{
			fprintf (stderr, "\nERROR: --region-rates needs a chromosome with coordinates: use --blocks (simulated chromosome) or --fasta (real chromosome).\n");
			fprintf (stderr, "Without them the sites of the simulation have no position, so there are no regions.\n");
			exit (-1);
			}
		if (doGeneticSignatures == YES)
			{
			fprintf (stderr, "\nERROR: --region-rates cannot be combined with mutational signatures\n");
			exit (-1);
			}
		regionRatesOn = YES;
		rateVarAmongSites = YES;
		}

	/* chromosome in blocks (--blocks, --fasta): the reference and the number of blocks */
	if (blocksN > 0 || strlen (fastaFile) > 0)
		{
		if (doUserGenome == YES || (SNPrate > 0 && (strlen (germlineVcf) > 0 || strlen (germlinePop) > 0)))
			{
			fprintf (stderr, "\nERROR: --blocks/--fasta cannot be combined with --mutation genome, and --germline-vcf with --mutation germline-rate\n");
			exit (-1);
			}
		BlocksSetup ();
		if (strlen (fastaFile) > 0)
			{
			doUserGenome = YES;
			snprintf (userGenomeFile, sizeof(userGenomeFile), "%s", fastaFile);
			}
		if (adoSeedOpt == 0)
			adoSeedOpt = originalSeed + 1;
		}
	}
