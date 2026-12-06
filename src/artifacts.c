/* --artifact-rate: early artifacts of the amplification (PTA) on one haplotype.
   At a few sites of a cell, one haplotype has a wrong base in a fraction f of its templates, with f close to 1 (the artifact then looks like
   a heterozygous mutation of the cell, VAF about f/2) or any other Beta(mean, var). The events are independent between cells, rare per site,
   and the base comes from the profile of the amplification errors (--amp-signature, the matrix -X otherwise).
   They are not mutations: the true genotypes, the genotype likelihoods and --keep-true-sites do not know them; the list of events is
   written to artifacts.tsv and the sites of the VCF that have one carry INFO/ARTIFACT (read counts). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "cellcoal.h"

double			artifactRate = 0.0, artifactCellVar = 0.0, artifactFrac = 0.9, artifactFracVar = 0.01;
double			*cellArtRate = NULL;
ArtifactRec		*artList = NULL;
long			artN = 0, artCap = 0;
static FILE		*artFile = NULL;

/* the rate of every cell: the same for all, or gamma distributed among cells (--artifact-cell-var) with the mean --artifact-rate */
void SetupArtifacts (long int *seed)
	{
	int		i;

	if (artifactRate <= 0.0)
		return;
	free (cellArtRate);
	cellArtRate = (double*) Checked (malloc((numCells+1) * sizeof(double)), "Could not allocate the artifact rates of the cells\n");
	for (i=0; i<numCells+1; i++)
		{
		if (artifactCellVar > 0.0)
			{
			double shape = artifactRate * artifactRate / artifactCellVar;

			cellArtRate[i] = RandomGamma (shape, seed) * artifactCellVar / artifactRate;
			}
		else
			cellArtRate[i] = artifactRate;
		if (cellArtRate[i] > 1.0)
			cellArtRate[i] = 1.0;
		}
	}

/* the base of the artifact: drawn from the substitutions of the error profile for this allele at this site */
int ArtifactBase (long j, int allele, long int *seed)
	{
	double	u = RandomUniform (seed), cum = 0.0, tot = 0.0;
	int		l;

	for (l=0; l<4; l++)
		if (l != allele)
			tot += AmpSub (j, allele, l);
	if (!(tot > 0.0))
		return (allele + 1) & 3;
	u *= tot;
	for (l=0; l<4; l++)
		if (l != allele)
			{
			cum += AmpSub (j, allele, l);
			if (u <= cum)
				return l;
			}
	return (allele + 1) & 3;
	}

/* read counts: does the haplotype hap (allele) of cell i have an artifact at site j? The probability is the rate of the cell, shared between
   the two haplotypes and relative to the context of the site with --amp-signature (the mean over the genome stays the rate) */
int ArtifactAt (int i, long j, int hap, int allele, double *f, int *alt, long int *seed)
	{
	double	p;

	if (cellArtRate == NULL || allele < 0 || allele > 3)
		return 0;
	p = 0.5 * cellArtRate[i] * AmpSiteMult (j, allele);
	if (RandomUniform (seed) >= p)
		return 0;
	*alt = ArtifactBase (j, allele, seed);
	*f = RandomBetaMeanVar (artifactFrac, artifactFracVar, seed);
	return 1;
	}

void ArtifactRecord (int i, long j, int hap, int allele, int alt, double f)
	{
	#pragma omp critical(artlist)
		{
		if (artN == artCap)
			{
			artCap = artCap ? 2 * artCap : 1024;
			artList = (ArtifactRec*) Checked (realloc (artList, artCap * sizeof(ArtifactRec)), "Could not allocate the list of artifacts\n");
			}
		artList[artN].cell = i;  artList[artN].site = j;  artList[artN].hap = hap;
		artList[artN].allele = allele;  artList[artN].alt = alt;  artList[artN].f = f;
		artN++;
		}
	}

static int CmpArt (const void *a, const void *b)
	{
	const ArtifactRec *x = (const ArtifactRec*) a, *y = (const ArtifactRec*) b;

	if (x->cell != y->cell)
		return (x->cell > y->cell) - (x->cell < y->cell);
	if (x->site != y->site)
		return (x->site > y->site) - (x->site < y->site);
	return (x->hap > y->hap) - (x->hap < y->hap);
	}

/* artifacts.tsv: the events of the replicate (position 1 is the first site of the replicate or block) */
void WriteArtifacts (int replicate)
	{
	char	path[4*MAX_NAME];
	long	k;

	if (artifactRate <= 0.0)
		return;
	if (artFile == NULL)
		{
		snprintf (path, sizeof(path), "%s/artifacts.tsv", resultsDir);
		if ((artFile = fopen (path, "w")) == NULL)
			{
			fprintf (stderr, "Can't open \"%s\"\n", path);
			exit (-1);
			}
		fprintf (artFile, "replicate\tcell\tposition\thaplotype\ttrue_allele\tartifact_allele\tfraction_of_templates\n");
		}
	qsort (artList, artN, sizeof(ArtifactRec), CmpArt);
	for (k=0; k<artN; k++)
		{
		const ArtifactRec *a = &artList[k];

		if (doUserTree == NO)
			fprintf (artFile, "%d\t%s%04d", replicate + 1, inCellName, a->cell + 1);
		else
			fprintf (artFile, "%d\t%s", replicate + 1, cellNames[a->cell]);
		fprintf (artFile, "\t%ld\t%s\t%c\t%c\t%.4f\n", a->site + 1, a->hap == MATERNAL ? "maternal" : "paternal", "ACGT"[a->allele], "ACGT"[a->alt], a->f);
		}
	fflush (artFile);
	artN = 0;
	}
