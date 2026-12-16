/*
	CellCoal - streamed reads and the CATG, PILEUP, VCF and bulk outputs
	See cellcoal.h for the shared declarations. This file was split from cellcoal.c.
*/
#include "cellcoal.h"
#ifdef _OPENMP
#include <omp.h>
#endif
#include "definitions.h"

/********************* PrintCATG  ************************/
/**	CATG output format with read counts
	http://nbviewer.jupyter.org/gist/dereneaton/d2fd4e70d29f5ee5d195/testing_cat.ipynb#View-the-.cat-results-files

	The first line has the number of samples and the number of sites.
	Following this is a transposed data matrix with the consensus base calls where each row is a site and each column a different sample.
	To the right of each site is a tab-separated list of counts of the four bases at that site in the order C,A,T,G.

	12 44500
	1A0	1B0	1C0	1D0	2E0	2F0	2G0	2H0	3I0
	YCCCCCCCCCCC	10,0,10,0	20,0,0,0	20,0,0,0	20,0,0, ...
	GGGGGGGGGGGG	0,0,0,20	0,0,0,20	0,0,0,20	0,0,0,20 ...
	AAAAAAAAAAAA	0,20,0,0	0,20,0,0	0,20,0,0	0,20,0,0 ...
	CCCCCCCCCCCC	20,0,0,0	20,0,0,0	20,0,0,0	20,0,0,0 ...
	AAAAAAAAAAAA	0,20,0,0	0,20,0,0	0, 20,0,0	0,20,0,0 ...
	...
*/
/* Maximum likelihood alleles of the SNV sites. When the reads are streamed the window of sites does not hold them
   any more, so they are kept in a compact store: one byte per cell and SNV (maternal allele in the low nibble,
   paternal in the high nibble, 15 = missing). */
void MLPairAt (int i, int q, int *m, int *p)
	{
	int j = SNVsites[q];

	if (streamMode == YES)
		{
		unsigned char b = mlStore[(long long) q * (numCells+1) + i];

		*m = ((b & 15) == 15) ? MISSING : (int) (b & 15);
		*p = ((b >> 4) == 15) ? MISSING : (int) (b >> 4);
		}
	else if (cell[i].hasDoublet == NO)
		{
		*m = CS(i,j).MLmatAllele;
		*p = CS(i,j).MLpatAllele;
		}
	else
		{
		*m = CD(i,j).MLmatAlleleDoublet;
		*p = CD(i,j).MLpatAlleleDoublet;
		}
	}

/* ML alleles of the site j (the q-th SNV) of all the cells, taken from the window into the store */
static void StoreMLAlleles (int q, int j)
	{
	int		i, m, p;
	unsigned char *dst = mlStore + (long long) q * (numCells+1);

	for (i=0; i<numCells+1; i++)
		{
		if (cell[i].hasDoublet == NO)
			{
			m = CS(i,j).MLmatAllele;
			p = CS(i,j).MLpatAllele;
			}
		else
			{
			m = CD(i,j).MLmatAlleleDoublet;
			p = CD(i,j).MLpatAlleleDoublet;
			}
		dst[i] = (unsigned char) (((m == MISSING) ? 15 : m) | (((p == MISSING) ? 15 : p) << 4));
		}
	}

void PrintCATGHeader (FILE *fp)
	{
	int	i;

	fprintf (fp,"%d %d\n",NUM_TAXA, numSNVs);
	for (i=0; i<numCells; i++)
		fprintf (fp,"%s ", CellLabel (i));

	if (numOutgroup == 1) fprintf (fp,"%s ", outCellName);
	}

/* one line of the CATG file: starts with a newline, then the IUPAC codes and the read counts of the cells */
static void CATGSiteLine (FILE *fp, int j)
	{
	int	i;

	fprintf (fp,"\n");
	for (i=0; i<NUM_TAXA; i++)
		fprintf (fp,"%c",WhichIUPAC(CS(i,j).MLmatAllele, CS(i,j).MLpatAllele));

		/* decide per cell (the original tested cell[numCells+1].hasDoublet, one element past the end of the array) */
	for (i=0; i<NUM_TAXA; i++)
		{
		if (cell[i].hasDoublet == NO)
			fprintf (fp,"\t%d,%d,%d,%d", CS(i,j).readCount[C], CS(i,j).readCount[A], CS(i,j).readCount[T], CS(i,j).readCount[G]);
		else
			fprintf (fp,"\t%d,%d,%d,%d", CD(i,j).readCountDoublet[C], CD(i,j).readCountDoublet[A], CD(i,j).readCountDoublet[T], CD(i,j).readCountDoublet[G]);
		}
	}

void PrintCATG (FILE *fp)
	{
	int	snv;

	PrintCATGHeader (fp);
	for (snv=0; snv<numSNVs; snv++)
		CATGSiteLine (fp, SNVsites[snv]);
	fprintf (fp,"\n");
	}


/********************* PrintPILEUP  ************************/
/**	PILEUP output format with read counts
	http://samtools.sourceforge.net/pileup.shtml
 
 seq1 272 T 24  ,.$.....,,.,.,...,,,.,..^+. <<<+;<<<<<<<<<<<=<;<;7<&
 seq1 273 T 23  ,.....,,.,.,...,,,.,..A <<<;<<<<<<<<<3<=<<<;<<+
 seq1 274 T 23  ,.$....,,.,.,...,,,.,...    7<7;<;<<<<<<<<<=<;<;<<6
 seq1 275 A 23  ,$....,,.,.,...,,,.,...^l.  <+;9*<<<<<<<<<=<<:;<<<<
 seq1 276 G 22  ...T,,.,.,...,,,.,....  33;+<<7=7<<7<&<<1;<<6<
 seq1 277 T 22  ....,,.,.,.C.,,,.,..G.  +7<;<<<<<<<&<=<<:;<<&<
 seq1 278 G 23  ....,,.,.,...,,,.,....^k.   %38*<<;<7<<7<=<<<;<<<<<
 seq1 279 C 23  A..T,,.,.,...,,,.,..... ;75&<<<<<<<<<=<<<9<<:<<
 where each line consists of
 chromosome,		1-based coordinate, 		reference base, 		the number of reads covering the site, 		read bases  		base qualities.
 
 
 At the read base column, a dot stands for a match to the reference base on the forward strand, a comma for a match on the reverse strand, `ACGTN' for a mismatch on the forward strand and `acgtn' for a mismatch on the reverse strand. A pattern `\+[0-9]+[ACGTNacgtn]+' indicates there is an insertion between this reference position and the next reference position.
 
 The byte representing quality runs from 0x21 (lowest quality; '!' in ASCII) to 0x7e (highest quality; '~' in ASCII). Here are the quality value characters in left-to-right increasing order of quality (ASCII):

 */
static void PileupSite (FILE *fp, int j)
	{
	int		i, k;
	int		referenceAllele;

	/* PILEUP: CHROMOSOME */
	fprintf (fp,"%d", 1);
	
	/* PILEUP: POSITION */
	fprintf (fp,"\t%d", j+1);

	/* PILEUP: REFERENCE allele(s) => healthy root alleles */
	referenceAllele = allSites[j].referenceAllele;
	fprintf (fp,"\t%c", WhichNuc(referenceAllele));
	
	for (i=0; i<NUM_TAXA; i++)
		{
		/* PILEUP: NUMBER OF READS */
		fprintf (fp, "\t%d\t", CS(i,j).numReads);
		
		/* PILEUP: READ BASES */
		/* every read is written, also the reads (errors) of bases that are not in
		   any genotype of the site; earlier versions left them out, so the bases
		   column could be shorter than the depth */
		for (k=0; k<CS(i,j).readCount[A]; k++)
			fprintf (fp, "%c", referenceAllele == A ? '.' : 'A');
		for (k=0; k<CS(i,j).readCount[C]; k++)
			fprintf (fp, "%c", referenceAllele == C ? '.' : 'C');
		for (k=0; k<CS(i,j).readCount[G]; k++)
			fprintf (fp, "%c", referenceAllele == G ? '.' : 'G');
		for (k=0; k<CS(i,j).readCount[T]; k++)
			fprintf (fp, "%c", referenceAllele == T ? '.' : 'T');

		fprintf (fp, "\t");
		
		/* PILEUP: READ QUALITIES */  /* put always highest quality */
		for (k=0; k<CS(i,j).numReads; k++)
			fprintf (fp, "~");
			}
	
	fprintf (fp,"\n");
	}

void PrintPILEUP (FILE *fp)
	{
	int		snv;

	for (snv=0; snv<numSNVs; snv++)
		PileupSite (fp, SNVsites[snv]);
	}



/********************* PrintVCF  ************************/
/**	VCF output format with read counts
*/

/********************* fast VCF formatting helpers ************************/
/* Output-identical replacements for the many tiny fprintf calls used to write each VCF genotype field */

static inline char *VCF_PutUInt (char *p, unsigned long long n)
	{
	char	t[24];
	int		k = 0;

	/* the values written are almost always small: skip the digit reversal for them */
	if (n < 10)
		{
		*p++ = (char)('0' + n);
		return p;
		}
	if (n < 100)
		{
		*p++ = (char)('0' + n / 10);
		*p++ = (char)('0' + n % 10);
		return p;
		}
	if (n < 1000)
		{
		*p++ = (char)('0' + n / 100);
		*p++ = (char)('0' + (n / 10) % 10);
		*p++ = (char)('0' + n % 10);
		return p;
		}
	do
		{
		t[k++] = (char)('0' + n % 10);
		n /= 10;
		}
	while (n);
	while (k)
		*p++ = t[--k];
	return p;
	}

static inline char *VCF_PutInt (char *p, int v)
	{
	if (v < 0)
		{
		*p++ = '-';
		return VCF_PutUInt (p, (unsigned long long)(-(long long)v));
		}
	return VCF_PutUInt (p, (unsigned long long)v);
	}

/* same text as sprintf("%.2f", x). Fast path when x*100 is not within 1e-6 of a rounding tie
   (the error of x*100 is < 1e-8 for |x| < 1e5); otherwise defer to the C library */
static char *VCF_PutF2 (char *p, double x)
	{
	double				ax = fabs (x), v, fl, fr;
	unsigned long long	n;

	if (!(ax < 1e5))
		return p + sprintf (p, "%.2f", x);
	v  = ax * 100.0;
	fl = (double)(unsigned long long) v;	/* v >= 0 and < 1e7, so this is floor (v) */
	fr = v - fl;
	if (fabs (fr - 0.5) < 1e-6)
		return p + sprintf (p, "%.2f", x);
	n = (unsigned long long)(fr > 0.5 ? fl + 1.0 : fl);
	if (signbit (x))
		*p++ = '-';
	p = VCF_PutUInt (p, n / 100);
	*p++ = '.';
	*p++ = (char)('0' + (n % 100) / 10);
	*p++ = (char)('0' + (n % 100) % 10);
	return p;
	}

/* a log10 likelihood; a value that is not finite (a likelihood of exactly zero, e.g. with no sequencing error) is written as '.', the VCF missing value */
static inline char *VCF_PutLL (char *p, double x)
	{
	if (!isfinite (x))
		{
		*p++ = '.';
		return p;
		}
	return VCF_PutF2 (p, x);
	}

#define VCF_ROOM(fp,buf,p)	do { if ((p) - (buf) > 3000) { fwrite ((buf), 1, (size_t)((p) - (buf)), (fp)); (p) = (buf); } } while (0)

/* GT index of an allele: . missing, 0 reference, or its position among the alternate alleles of the site */
static char *VCF_PutGTAllele (char *p, int allele, int referenceAllele, const SiteStr *st)
	{
	int		l;

	if (allele == MISSING)
		*p++ = '.';
	else if (allele == referenceAllele)
		*p++ = '0';
	else
		for (l=0; l<st->numAltAlleles; l++)
			if (st->alternateAlleles[l] == allele)
				{
				p = VCF_PutInt (p, l+1);
				break;
				}
	return p;
	}

#define VCFHAS(bits) ((vcfFieldMask & (bits)) != 0)

/* the FORMAT column: the fields of --vcf-fields in a fixed order */
static void VCFFormatColumn (FILE *fp)
	{
	static const struct { unsigned bit; const char *name; } fields[] =
		{ {VCF_GT, "GT"}, {VCF_DP, "DP"}, {VCF_RC, "RC"}, {VCF_AD, "AD"}, {VCF_G10, "G10"}, {VCF_G10N, "G10N"}, {VCF_GL, "GL"}, {VCF_GLN, "GLN"}, {VCF_PL, "PL"}, {VCF_PLN, "PLN"},
		  {VCF_ML, "ML"}, {VCF_NG, "NG"}, {VCF_DG, "DG"}, {VCF_TG, "TG"}, {VCF_CN, "CN"}, {0, NULL} };
	int		k, n = 0;

	fputc ('\t', fp);
	for (k=0; fields[k].name; k++)
		if (VCFHAS(fields[k].bit) && (fields[k].bit != VCF_CN || CN_EVENTS))
			fprintf (fp, "%s%s", n++ ? ":" : "", fields[k].name);
	}

/* writes the tab-started genotype fields (GT ... TG) of one cell at one SNV site */
static void VCFCellFields (FILE *fp, CellSiteStr *cs, const double *glp, DoubletSiteStr *ds, int hasDoublet, SiteStr *st, int referenceAllele, int npairs, const int *pa1, const int *pa2, int cellIdx, int siteIdx)
	{
	char	buf[4096], *p = buf;
	double	(*LG)[4], (*NLG)[4], LGs[4][4], NLGs[4][4];
	double	(*L[2])[4];			/* the likelihoods and the normalized likelihoods */
	char	txt[2][4][4][400];	/* text of the G10 / G10N values (a %.2f of a huge double can be long) */
	int		txtLen[2][4][4];
	int		*rc, numReads, MLm, MLp, l, k, a1, a2, v, nf = 0;
	int		MLmatAllele = cs->MLmatAllele, MLpatAllele = cs->MLpatAllele;

	for (k=0; k<4; k++)
		for (l=0; l<4; l++)
			{
			LGs[k][l]  = GLV (glp, k, l);
			NLGs[k][l] = GLN (glp, k, l);
			}
	if (hasDoublet == NO)
		{
		LG = LGs;  NLG = NLGs;  rc = cs->readCount;  numReads = cs->numReads;
		MLm = cs->MLmatAllele;  MLp = cs->MLpatAllele;
		}
	else
		{
		LG = ds->logGLdoublet;  NLG = ds->normLogGLdoublet;  rc = ds->readCountDoublet;  numReads = ds->numReadsDoublet;
		MLm = ds->MLmatAlleleDoublet;  MLp = ds->MLpatAlleleDoublet;
		}

	L[0] = LG;  L[1] = NLG;

	/* the fields chosen with --vcf-fields (by default all but AD), always in this order; the first one has no ':' before it */
#define VCF_SEP() do { if (nf++ > 0) *p++ = ':'; } while (0)
	*p++ = '\t';

	/* GT */
	if (VCFHAS(VCF_GT))
		{
		VCF_SEP ();
		p = VCF_PutGTAllele (p, MLmatAllele, referenceAllele, st);
		*p++ = '|';
		p = VCF_PutGTAllele (p, MLpatAllele, referenceAllele, st);
		}

	/* DP, RC, AD */
	if (VCFHAS(VCF_DP))
		{
		VCF_SEP ();
		p = VCF_PutInt (p, numReads);
		}
	if (VCFHAS(VCF_RC))
		{
		VCF_SEP ();
		p = VCF_PutInt (p, rc[A]);  *p++ = ',';
		p = VCF_PutInt (p, rc[C]);  *p++ = ',';
		p = VCF_PutInt (p, rc[G]);  *p++ = ',';
		p = VCF_PutInt (p, rc[T]);
		}
	if (VCFHAS(VCF_AD))		/* reads of the reference allele and of every alternate allele (the order of the REF and ALT columns) */
		{
		VCF_SEP ();
		p = VCF_PutInt (p, rc[referenceAllele]);
		for (k=0; k<st->numAltAlleles; k++)
			{
			*p++ = ',';
			p = VCF_PutInt (p, rc[st->alternateAlleles[k]]);
			}
		}

	/* the text of each of the 10 values of G10 (plain) and G10N (normalized) is kept, because GL and GLN repeat a subset of them */
	for (v=0; v<2; v++)
		if (VCFHAS(v == 0 ? (VCF_G10 | VCF_GL) : (VCF_G10N | VCF_GLN)))
			for (k=0; k<4; k++)
				for (l=k; l<4; l++)
					txtLen[v][k][l] = (int)(VCF_PutLL (txt[v][k][l], L[v][k][l]) - txt[v][k][l]);
	/* G10 and G10N */
	for (v=0; v<2; v++)
		if (VCFHAS(v == 0 ? VCF_G10 : VCF_G10N))
			{
			VCF_SEP ();
			for (k=0; k<4; k++)
				for (l=k; l<4; l++)
					{
					if (!(k == 0 && l == 0))
						*p++ = ',';
					memcpy (p, txt[v][k][l], (size_t)txtLen[v][k][l]);
					p += txtLen[v][k][l];
					VCF_ROOM (fp, buf, p);
					}
			}
	/* GL and GLN */
	for (v=0; v<2; v++)
		if (VCFHAS(v == 0 ? VCF_GL : VCF_GLN))
			{
			VCF_SEP ();
			for (k=0; k<npairs; k++)
			{
			if (k > 0)
				*p++ = ',';
			if (pa1[k] <= pa2[k])
				{
				memcpy (p, txt[v][pa1[k]][pa2[k]], (size_t)txtLen[v][pa1[k]][pa2[k]]);
				p += txtLen[v][pa1[k]][pa2[k]];
				}
			else
				p = VCF_PutLL (p, L[v][pa1[k]][pa2[k]]);
			VCF_ROOM (fp, buf, p);
			}
		}
	/* PL and PLN  (the non-doublet logGL is tested for infinity in both cases, as in the original) */
	for (v=0; v<2; v++)
		if (VCFHAS(v == 0 ? VCF_PL : VCF_PLN))
		{
		VCF_SEP ();
		for (k=0; k<npairs; k++)
			{
			a1 = pa1[k];  a2 = pa2[k];
			if (k > 0)
				*p++ = ',';
			if (!isfinite (LGs[a1][a2]) || !isfinite (L[v][a1][a2]))
				*p++ = '.';	/* infinite likelihood: PL cannot be represented as an integer, so use the VCF missing value */
			else
				p = VCF_PutInt (p, (int)round (-10 * L[v][a1][a2]));
			VCF_ROOM (fp, buf, p);
			}
		}
	/* ML */
	if (VCFHAS(VCF_ML))
		{
		VCF_SEP ();
		if (numReads > 0)
			{
			*p++ = WhichNuc (MLm);  *p++ = '/';  *p++ = WhichNuc (MLp);
			}
		else
			{
			*p++ = '.';  *p++ = '/';  *p++ = '.';
			}
		}
	/* NG */
	if (VCFHAS(VCF_NG))
		{
		VCF_SEP ();
		*p++ = WhichNuc (MLmatAllele);  *p++ = '|';  *p++ = WhichNuc (MLpatAllele);
		}
	/* DG */
	if (VCFHAS(VCF_DG))
		{
		VCF_SEP ();
		if (hasDoublet == NO)
			{
			*p++ = '.';  *p++ = '/';  *p++ = '.';
			}
		else
			{
			*p++ = WhichNuc (ds->maternalAlleleDoublet);  *p++ = '|';  *p++ = WhichNuc (ds->paternalAlleleDoublet);
			}
		}
	/* TG and CN */
	if (VCFHAS(VCF_TG | VCF_CN))
		{
	Geno	exM[MAX_COPIES], exP[MAX_COPIES];
	int		nM = 0, nP = 0, e;

	if (copyGainOn == YES && cellIdx >= 0)	/* cellIdx < 0: a bulk sample (-1 normal, -2 tumor), which has no copy-number events of its own */
		{
		if (cs->trueMaternalAllele != DELETION)
			nM = ExtraCopies (cellIdx, MATERNAL, siteIdx, exM);
		if (cs->truePaternalAllele != DELETION)
			nP = ExtraCopies (cellIdx, PATERNAL, siteIdx, exP);
		}
	if (VCFHAS(VCF_TG) && cellIdx == -2)		/* the tumor bulk is a mixture: it has no genotype */
		{
		VCF_SEP ();
		*p++ = '.';
		}
	else if (VCFHAS(VCF_TG))
		{
		VCF_SEP ();
		*p++ = WhichNuc (cs->trueMaternalAllele);
		for (e=0; e<nM; e++)
			{
			*p++ = '|';  *p++ = WhichNuc (exM[e]);
			}
		*p++ = '|';  *p++ = WhichNuc (cs->truePaternalAllele);
		for (e=0; e<nP; e++)
			{
			*p++ = '|';  *p++ = WhichNuc (exP[e]);
			}
		}
	if (CN_EVENTS && VCFHAS(VCF_CN))		/* CN: number of copies of the maternal and the paternal haplotype */
		{
		VCF_SEP ();
		if (cellIdx == -2)
			*p++ = '.';
		else
			p += sprintf (p, "%d|%d", (cs->trueMaternalAllele != DELETION) + nM, (cs->truePaternalAllele != DELETION) + nP);
		}
	}

	fwrite (buf, 1, (size_t)(p - buf), fp);
	}

/* writes the complete VCF line of one SNV site; it only reads shared data, so lines of different sites can be built concurrently */
static void VCFSiteLine (FILE *fp, int j)
	{
	if (VCFSitePasses (j) == NO)
		return;
	int		i, k, l, referenceAllele;

		
	/* VFC: CHROMOSOME */
	if (blocksOn)
		{
		long	pos = BlockSitePos (j);

		fprintf (fp,"\n%s\t%ld\t%s%09ld", BlocksChrom (), pos, (allSites[j].isSNV == NO) ? "inv" : "snv", pos);
		}
	else
		{
	fprintf (fp,"\n%d", 1);
	
	/* VFC: POSITION */
	fprintf (fp,"\t%d", j+1);
	
	/* VFC: ID */
	if (allSites[j].isSNV == NO)
		fprintf (fp,"\tinv%06d", j+1);
	else
		fprintf (fp,"\tsnv%06d", j+1);
		}

	/* VFC: REFERENCE allele(s) => healthy root alleles */
	referenceAllele = allSites[j].referenceAllele;
	fprintf (fp,"\t%c", WhichNuc(referenceAllele));
	
	/* VFC: ALTERNATE allele(s) seen in the reads (so not necessarily true) */
	fprintf (fp,"\t");
	if (allSites[j].numAltAlleles == 0)
		fprintf (fp,".");
	else
		{
		fprintf (fp,"%c", WhichNuc(allSites[j].alternateAlleles[0]));
		for (k=1; k<allSites[j].numAltAlleles; k++)
			fprintf (fp,",%c", WhichNuc(allSites[j].alternateAlleles[k]));
		}

	/* VFC: QUALITY */  /* Qphred probability that a SNV exists at this site; I will put missing info here */
	fprintf (fp, "\t.");

	/* VFC: FILTER */
	if (allSites[j].keptByTruth == YES)  /* --keep-true-sites: a true mutation that no cell calls */
		fprintf (fp, "\tnocall");
	else if (allSites[j].countACGT < allSites[j].countN)  /* if less than half of the samples have missing data */
		fprintf (fp, "\ts50");
	else
		fprintf (fp, "\tPASS");

	/* VFC: INFO: AA (ancestral allele) ; ancestral allele is the reference alleles in this case */
	fprintf (fp, "\tAA=%c", WhichNuc(referenceAllele));

	/* VFC: INFO: NS (number of samples with data) */
	fprintf (fp, ";NS=%d", allSites[j].countCellswithData);

	/* VFC: INFO: AF (true alternate allele frequencies) */
	if ((allSites[j].countA > 0 && referenceAllele != A) || (allSites[j].countC > 0 && referenceAllele != C) ||
		(allSites[j].countG > 0 && referenceAllele != G) || (allSites[j].countT > 0 && referenceAllele != T) || vcfAllSites == 0)
		fprintf (fp, ";AF");	/* with --vcf-all-sites a site without a called alternate allele has no AF */
	{
	const char *afSep = "=";
	if (allSites[j].countA > 0 && referenceAllele != A)
		{ fprintf (fp,"%s%4.3f", afSep, (double) allSites[j].countA / allSites[j].countACGT); afSep = ","; }
	if (allSites[j].countC > 0 && referenceAllele != C)
		{ fprintf (fp,"%s%4.3f", afSep, (double) allSites[j].countC / allSites[j].countACGT); afSep = ","; }
	if (allSites[j].countG > 0 && referenceAllele != G)
		{ fprintf (fp,"%s%4.3f", afSep, (double) allSites[j].countG / allSites[j].countACGT); afSep = ","; }
	if (allSites[j].countT > 0 && referenceAllele != T)
		{ fprintf (fp,"%s%4.3f", afSep, (double) allSites[j].countT / allSites[j].countACGT); afSep = ","; }
	}

	/* VFC: INFO : SOMATIC */
	fprintf (fp, ((germFlag != NULL && germFlag[j]) || allSites[j].isSNP == YES) ? ";GERMLINE" : ";SOMATIC");
	if (artifactRate > 0.0 && allSites[j].hasArtifact == YES)
		fprintf (fp, ";ARTIFACT");
	if (TBULK_COUNTS)	/* --tumor-bulk-depth: the expected fraction of the DNA of the tumor bulk with a non-reference allele */
		fprintf (fp, ";TBAF=%.4f", BULK_ALTFRAC (CS(TBULKI,j)));
	
	/* VFC: FORMAT */
	VCFFormatColumn (fp);
	
	{
	int npairs = 0, pa1[10], pa2[10];
	for (k=0; k<=allSites[j].numAltAlleles; k++)
		for (l=0; l<=k; l++)
			{
			pa1[npairs] = (k == 0) ? allSites[j].referenceAllele : allSites[j].alternateAlleles[k-1];
			pa2[npairs] = (l == 0) ? allSites[j].referenceAllele : allSites[j].alternateAlleles[l-1];
			npairs++;
			}
	for (i=0; i<NUM_TAXA; i++)
		{
		double glbuf[GL_NUM];
		const double *glp = GetSiteGL (i, j, glbuf);
		VCFCellFields (fp, &CS(i,j), glp, cell[i].doublet ? &CD(i,j) : NULL, cell[i].hasDoublet, &allSites[j], referenceAllele, npairs, pa1, pa2, i, j);
		}
	if (BULK_COUNTS)	/* --normal-bulk-depth: the normal bulk sample is the last column */
		{
		double glbuf[GL_NUM];

		BulkSiteGL (&CS(BULKI,j), glbuf);
		VCFCellFields (fp, &CS(BULKI,j), glbuf, NULL, NO, &allSites[j], referenceAllele, npairs, pa1, pa2, -1, j);
		}
	if (TBULK_COUNTS)	/* --tumor-bulk-depth: the tumor bulk sample, after the normal one */
		{
		double glbuf[GL_NUM];

		BulkSiteGL (&CS(TBULKI,j), glbuf);
		VCFCellFields (fp, &CS(TBULKI,j), glbuf, NULL, NO, &allSites[j], referenceAllele, npairs, pa1, pa2, -2, j);
		}
	}
	}


static void PrintVCFHeader (FILE *fp)
	{
	int		i;

	if (blocksOn && blockIndex > 0)
		return;	/* chromosome in blocks: one header */
	/* print file header */
	fprintf (fp,"##fileformat=VCFv4.3");
	fprintf (fp,"\n##filedate=");
	PrintDate (fp);
	fprintf (fp,"##source=CellCoal SNV simulation");
	/* the rule that selects the sites of the file */
	if (vcfAllSites != 0)
		fprintf (fp,"\n##siteRule=\"Every site of the genome is listed (--vcf-all-sites), also the sites that no cell calls as variable (ID inv); ALT is . when no read shows a base other than the reference; the true genotypes are in TG\"");
	else
		{
		fprintf (fp,"\n##siteRule=\"A site is listed when the called (maximum-likelihood) genotype of at least one cell%s has an allele different from the reference allele",
			(minAltReads > 0 || minAltVaf > 0.0) ? ", supported by the minimum number or fraction of reads of --min-alt-reads/--min-alt-vaf," : "");
	if (keepTrueSites != 0)
		fprintf (fp,", or when the site has a true variant that no cell calls (FILTER nocall)");
	if (minVAFvcf > 0.0)
		fprintf (fp,"; sites whose pooled VAF in reads is below %g (-M) are not listed", minVAFvcf);
	fprintf (fp,". Sites where every called genotype is homozygous reference are not listed, even if some read has a non-reference base.\"");
		}
	if (blocksOn)
		fprintf (fp,"\n##contig=<ID=%s,length=%ld>", BlocksChrom (), chromLength);
	else
		fprintf (fp,"\n##contig=<ID=1>");
	fprintf (fp,"\n##INFO=<ID=AA,Number=1,Type=String,Description=\"Ancestral allele\">");
	fprintf (fp,"\n##INFO=<ID=NS,Number=1,Type=Integer,Description=\"Number of samples with data\">");
	fprintf (fp,"\n##INFO=<ID=AF,Number=R,Type=Float,Description=\"True alternate/s allele frequency (ignores doublets)\">");
	fprintf (fp,"\n##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description=\"Somatic SNV flag\">");
	if (blocksOn && germFlag != NULL)
		fprintf (fp,"\n##INFO=<ID=GERMLINE,Number=0,Type=Flag,Description=\"Germline SNV of --germline-vcf or --germline-pop\">");
	else if (SNPrate > 0.0)
		fprintf (fp,"\n##INFO=<ID=GERMLINE,Number=0,Type=Flag,Description=\"Germline SNP of the healthy genome (-c): heterozygous in every cell before dropout\">");
	if (TBULK_COUNTS)
		fprintf (fp,"\n##INFO=<ID=TBAF,Number=1,Type=Float,Description=\"True fraction of the DNA of the tumor bulk sample (--tumor-bulk-depth) with a non-reference allele: the expected VAF of that sample\">");
	if (artifactRate > 0.0)
		fprintf (fp,"\n##INFO=<ID=ARTIFACT,Number=0,Type=Flag,Description=\"Some cell has an early amplification artifact on one haplotype at this site (--artifact-rate; the cells are in artifacts.tsv)\">");
	fprintf (fp,"\n##FILTER=<ID=s50,Description=\"Less than half of samples have data\">");
	if (keepTrueSites != 0)
		fprintf (fp,"\n##FILTER=<ID=nocall,Description=\"True variant (somatic or germline) that no cell calls (written by --keep-true-sites)\">");
	if (VCFHAS(VCF_GT))
		fprintf (fp,"\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Called ML genotype\">");
	if (VCFHAS(VCF_DP))
		fprintf (fp,"\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">");
	if (VCFHAS(VCF_RC))
		fprintf (fp,"\n##FORMAT=<ID=RC,Number=4,Type=Integer,Description=\"Read counts for ACGT\">");
	if (VCFHAS(VCF_AD))
		fprintf (fp,"\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Read counts of the reference allele and of the alternate alleles, in the order of REF and ALT\">");
	if (VCFHAS(VCF_G10))
		fprintf (fp,"\n##FORMAT=<ID=G10,Number=G,Type=Float,Description=\"Log10-scaled genotype likelihoods for all 10 genotypes (order is AA AC AG AT CC CG CT GG GT TT)\">");
	if (VCFHAS(VCF_G10N))
		fprintf (fp,"\n##FORMAT=<ID=G10N,Number=G,Type=Float,Description=\"Normalized log10-scaled genotype likelihoods for all 10 genotypes (order is AA AC AG AT CC CG CT GG GT TT)\">");
	if (VCFHAS(VCF_GL))
		fprintf (fp,"\n##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"Log10-scaled genotype likelihoods\">");
	if (VCFHAS(VCF_GLN))
		fprintf (fp,"\n##FORMAT=<ID=GLN,Number=G,Type=Float,Description=\"Normalized log10-scaled genotype likelihoods\">");
	if (VCFHAS(VCF_PL))
		fprintf (fp,"\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods\">");
	if (VCFHAS(VCF_PLN))
		fprintf (fp,"\n##FORMAT=<ID=PLN,Number=G,Type=Integer,Description=\"Normalized Phred-scaled genotype likelihoods\">");
	if (VCFHAS(VCF_ML))
		fprintf (fp,"\n##FORMAT=<ID=ML,Number=1,Type=String,Description=\"Maximum likelihood genotype\">");
	if (VCFHAS(VCF_NG))
		fprintf (fp,"\n##FORMAT=<ID=NG,Number=1,Type=String,Description=\"Genotype in the NGS library (considers ADO/DEL; ignores doublets)\">");
	if (VCFHAS(VCF_DG))
		fprintf (fp,"\n##FORMAT=<ID=DG,Number=1,Type=String,Description=\"Genotype in the NGS library for the second cell if there is a doublet\">");
	if (VCFHAS(VCF_TG))
		fprintf (fp,"\n##FORMAT=<ID=TG,Number=1,Type=String,Description=\"True genotype (considers DEL; ignores ADO/doublets%s\">", CN_EVENTS ? "); with copy-number events it lists the alleles of all the copies, the maternal ones first" : "");
	if (CN_EVENTS && VCFHAS(VCF_CN))
		fprintf (fp,"\n##FORMAT=<ID=CN,Number=1,Type=String,Description=\"True number of copies of the maternal and the paternal haplotype\">");
	if (BULK_COUNTS)
		fprintf (fp,"\n##SAMPLE=<ID=%s,Description=\"Normal bulk sample: germline genotype of the healthy genome%s, depth %g, sequencing error only (no amplification, no dropout); TG is the germline genotype\">", BULK_NAME, (SNPrate > 0.0) ? " (with the SNPs of -c)" : "", bulkDepth);
	if (BULK_COUNTS && bulkTumor > 0.0)
		fprintf (fp,"\n##SAMPLE=<ID=%s,TumorFraction=%g>", BULK_NAME, bulkTumor);
	if (TBULK_COUNTS)
		{
		fprintf (fp,"\n##SAMPLE=<ID=%s,Description=\"Tumor bulk sample: a mixture of the DNA of the tumor cells (purity %g) and of the healthy genome, depth %g, sequencing error only (no amplification, no dropout); TG is . (a mixture has no genotype); INFO/TBAF is the expected fraction of its DNA with a non-reference allele\">", TBULK_NAME, tumorBulkPurity, tumorBulkDepth);
		fprintf (fp,"\n##SAMPLE=<ID=%s,Purity=%g>", TBULK_NAME, tumorBulkPurity);
		}
	fprintf (fp,"\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
	
	if (doUserTree == NO)
		{
		for (i=0; i<numCells; i++)
			fprintf (fp,"\t%s", CellLabel (i));
		if (numOutgroup == 1) fprintf (fp,"\t%s", outCellName);
		}
	else
		{
		for (i=0; i<numCells; i++)
			fprintf (fp,"\t%s", cellNames[i]);
		if (numOutgroup == 1) fprintf (fp,"\t%s", outCellName);
		}
	if (BULK_COUNTS)
		fprintf (fp,"\t%s", BULK_NAME);
	if (TBULK_COUNTS)
		fprintf (fp,"\t%s", TBULK_NAME);
	}

/* Builds the lines of the given sites in memory (in parallel when there are several threads) and writes them to out in order */
typedef void (*SiteLineFn) (FILE *, int);

static void WriteSiteLines (FILE *out, SiteLineFn lineFn, const int *sites, int n, const char *what)
	{
	int		chunk = 1, i, q, m;
	char	**lineBuf;
	size_t	*lineLen;

#ifdef _OPENMP
	chunk = 4 * omp_get_max_threads();
#endif
	lineBuf = (char**) Checked (calloc (chunk, sizeof(char*)), "Could not allocate the line buffers\n");
	lineLen = (size_t*) Checked (calloc (chunk, sizeof(size_t)), "Could not allocate the line buffers\n");
	for (i=0; i<n; i+=chunk)
		{
		m = (n - i < chunk) ? n - i : chunk;
		#pragma omp parallel for schedule(dynamic,1)
		for (q=0; q<m; q++)
			{
			FILE *ms = MemStreamOpen (&lineBuf[q], &lineLen[q]);

			if (!ms)
				{
				fprintf (stderr, "Could not open a memory stream for the %s line\n", what);
				exit (-1);
				}
			lineFn (ms, sites[i+q]);
			MemStreamClose (ms, &lineBuf[q], &lineLen[q]);
			}
		for (q=0; q<m; q++)
			{
			fwrite (lineBuf[q], 1, lineLen[q], out);
			free (lineBuf[q]);
			}
		}
	free (lineBuf);
	free (lineLen);
	}

void PrintVCF (FILE *fp)
	{
	int		snv;

	PrintVCFHeader (fp);

	if (vcfAllSites != 0)
		{
		/* --vcf-all-sites: every site of the genome */
		int		*all = (int*) Checked (malloc ((size_t) numSites * sizeof(int)), "Could not allocate the list of sites\n"), jj;

		for (jj=0; jj<numSites; jj++)
			all[jj] = jj;
		WriteSiteLines (fp, VCFSiteLine, all, numSites, "VCF");
		free (all);
		if (blocksOn == 0 || blockIndex == numDataSets - 1)
			fprintf (fp, "\n");
		return;
		}

	/* print only apparent SNVs */
#ifdef _OPENMP
	if (omp_get_max_threads() > 1 && numSNVs > 1)
		{
		WriteSiteLines (fp, VCFSiteLine, SNVsites, numSNVs, "VCF");
		}
	else
#endif
		for (snv=0; snv<numSNVs; snv++)
			VCFSiteLine (fp, SNVsites[snv]);
	
	if (blocksOn == 0 || blockIndex == numDataSets - 1)	/* a chromosome in blocks: the lines of the blocks follow each other */
		fprintf (fp, "\n");
	}


/********************* BulkSite  ************************/
/* One line per site: reads of the four nucleotides pooled over the tumor cells, pooled depth, alternate reads and VAF
   (as in a bulk sample), and the true fraction of alternate alleles among the tumor cells. Only sites with alternate
   reads or with a true alternate allele are printed. */
static void BulkSite (FILE *fp, int j)
	{
	int		i, ref = allSites[j].referenceAllele;
	long	reads[4] = {0, 0, 0, 0}, depth, altReads, trueAlt = 0;
	double	vaf;

	for (i=0; i<numCells; i++)
		{
		if (cell[i].hasDoublet == YES)
			{
			reads[0] += CD(i,j).readCountDoublet[A];
			reads[1] += CD(i,j).readCountDoublet[C];
			reads[2] += CD(i,j).readCountDoublet[G];
			reads[3] += CD(i,j).readCountDoublet[T];
			}
		else
			{
			reads[0] += CS(i,j).readCount[A];
			reads[1] += CS(i,j).readCount[C];
			reads[2] += CS(i,j).readCount[G];
			reads[3] += CS(i,j).readCount[T];
			}
		trueAlt += (CS(i,j).trueMaternalAllele != ref) + (CS(i,j).truePaternalAllele != ref);
		}
	depth = reads[0] + reads[1] + reads[2] + reads[3];
	altReads = depth - reads[ref];
	if (altReads == 0 && trueAlt == 0)
		return;
	vaf = (depth > 0) ? (double) altReads / (double) depth : 0.0;
	fprintf (fp, "%d\t%c\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%.6f\t%ld\t%.6f\n", j+1, WhichNuc(ref), reads[0], reads[1], reads[2], reads[3],
			 depth, altReads, vaf, trueAlt, (double) trueAlt / (2.0 * numCells));
	}

void PrintBulk (FILE *fp)
	{
	int		j;

	for (j=0; j<numSites; j++)
		BulkSite (fp, j);
	}

/* inverse of the standard normal distribution function (Acklam's rational approximation, relative error < 1.2e-9) */
static double NormalQuantile (double p)
	{
	static const double a[] = {-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00};
	static const double b[] = {-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01};
	static const double c[] = {-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00};
	static const double d[] = {7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00};
	double q, r;

	if (p < 0.02425)
		{
		q = sqrt (-2.0 * log (p));
		return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1.0);
		}
	if (p > 1.0 - 0.02425)
		{
		q = sqrt (-2.0 * log (1.0 - p));
		return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1.0);
		}
	q = p - 0.5;
	r = q * q;
	return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1.0);
	}

static const double	*sortKey;
static int CmpByKey (const void *x, const void *y)
	{
	double a = sortKey[*(const int*)x], b = sortKey[*(const int*)y];

	if (a < b) return -1;
	if (a > b) return 1;
	return *(const int*)x - *(const int*)y;
	}

/* keeps the ADO rate of every cell (drawn with -P) for the correlation with the coverage (--cov-ado-corr) */
void KeepCellADO (const double *rate)
	{
	if (covAdoCorr == 0.0 && adoDoubletCorr == 0.0)
		return;
	free (cellAdoRate);
	cellAdoRate = (double*) Checked (malloc((numCells+1) * sizeof(double)), "Could not allocate the cell ADO rates\n");
	memcpy (cellAdoRate, rate, (numCells+1) * sizeof(double));
	}

/* Gaussian-copula style correlation between the ADO rate and the coverage multiplier of the cells (--cov-ado-corr rho).
   The coverage multipliers already drawn (gamma, -J) are reassigned to the cells so that their ranks follow
   s = rho z + sqrt(1-rho^2) e, where z are the normal scores of the ranks of the ADO rates (beta, -P) and e is standard
   normal noise. Only the assignment changes: the distributions of both quantities are exactly the requested ones.
   rho > 0: cells with more dropout have more coverage; rho < 0: cells with more dropout have less coverage. */
static void CorrelateCoverageWithADO (long int *seed)
	{
	int		i, n = numCells, *byAdo, *byScore;
	double	*z, *score, *cov, u1, u2, e;

	byAdo = (int*) malloc (n * sizeof(int));
	byScore = (int*) malloc (n * sizeof(int));
	z = (double*) malloc (n * sizeof(double));
	score = (double*) malloc (n * sizeof(double));
	cov = (double*) malloc (n * sizeof(double));
	if (!byAdo || !byScore || !z || !score || !cov)
		{
		fprintf (stderr, "Could not allocate the coverage-ADO correlation\n");
		exit (-1);
		}
	for (i=0; i<n; i++)
		byAdo[i] = byScore[i] = i;
	sortKey = cellAdoRate;
	qsort (byAdo, n, sizeof(int), CmpByKey);
	for (i=0; i<n; i++)
		z[byAdo[i]] = NormalQuantile ((i + 0.5) / n);
	for (i=0; i<n; i++)
		{
		u1 = RandomUniform (seed);
		u2 = RandomUniform (seed);
		e = sqrt (-2.0 * log (u1)) * cos (2.0 * M_PI * u2);
		score[i] = covAdoCorr * z[i] + sqrt (1.0 - covAdoCorr * covAdoCorr) * e;
		}
	sortKey = score;
	qsort (byScore, n, sizeof(int), CmpByKey);
	for (i=0; i<n; i++)
		cov[i] = cellCovMult[i];
	sortKey = cov;
	qsort (byAdo, n, sizeof(int), CmpByKey);	/* byAdo now holds the cells' coverage order (reused as scratch) */
	{
	/* k-th smallest coverage value goes to the cell with the k-th smallest score */
	double *sorted = (double*) malloc (n * sizeof(double));

	for (i=0; i<n; i++)
		sorted[i] = cov[byAdo[i]];
	for (i=0; i<n; i++)
		cellCovMult[byScore[i]] = sorted[i];
	free (sorted);
	}
	free (byAdo); free (byScore); free (z); free (score); free (cov);
	}

/********************* Doublets correlated with the coverage and the ADO of the cells ************************/
/* Normal scores of a variable: the cell of rank r (0..n-1) gets the normal quantile of (r+0.5)/n */
static void NormalScores (const double *key, int n, double *z)
	{
	int		i, *ord = (int*) malloc (n * sizeof(int));

	if (!ord)
		{
		fprintf (stderr, "Could not allocate the normal scores\n");
		exit (-1);
		}
	for (i=0; i<n; i++)
		ord[i] = i;
	sortKey = key;
	qsort (ord, n, sizeof(int), CmpByKey);
	for (i=0; i<n; i++)
		z[ord[i]] = NormalQuantile ((i + 0.5) / n);
	free (ord);
	}

/* Which cells are doublets (-B) is decided before the coverage and ADO of the cells are known; with --cov-doublet-corr and/or
   --ado-doublet-corr the same number of doublets is kept, but they are given to the cells with the highest score
   beta_a z_ado + beta_c z_cov + residual, where z are the normal scores of the ADO rate and of the coverage multiplier of the
   cells. The betas are those of a Gaussian copula with correlations (doublet, ADO) = adoDoubletCorr, (doublet, coverage) =
   covDoubletCorr and (coverage, ADO) = covAdoCorr, so the three pairwise correlations are those requested whenever the matrix
   is a valid correlation matrix. The doublet status, the window of reads and the donor are moved from the former doublet
   cells to the new ones; nothing else changes. */
void CorrelateDoublets (long int *seed)
	{
	int		i, n = numCells, k = 0, nIn, nOut, *newSet, *oldOnly, *newOnly;
	double	*zA = NULL, *zC = NULL, *score, *key, ra = adoDoubletCorr, rc = covDoubletCorr, rac = covAdoCorr;
	double	ba = 0.0, bc = 0.0, r2, resid, det, u1, u2;

	if ((ra == 0.0 && rc == 0.0) || meanDoubletRate <= 0 || doubletDonor == NULL || n < 2)
		return;
	for (i=0; i<n; i++)
		k += (cell[i].hasDoublet == YES);
	if (k == 0 || k == n)
		return;
	if (ra != 0.0)
		{
		zA = (double*) malloc (n * sizeof(double));
		NormalScores (cellAdoRate, n, zA);
		}
	if (rc != 0.0)
		{
		zC = (double*) malloc (n * sizeof(double));
		NormalScores (cellCovMult, n, zC);
		}
	if (ra != 0.0 && rc != 0.0)
		{
		det = 1.0 - rac * rac;
		ba = (ra - rac * rc) / det;
		bc = (rc - rac * ra) / det;
		}
	else if (ra != 0.0)
		ba = ra;
	else
		bc = rc;
	r2 = ba * ra + bc * rc;
	if (r2 > 1.0 - 1e-9)
		{
		fprintf (stderr, "\n!!! PARAMETER ERROR: the correlations --cov-ado-corr, --cov-doublet-corr and --ado-doublet-corr are not compatible (they do not form a valid correlation matrix)\n\n");
		exit (-1);
		}
	resid = sqrt (1.0 - r2);
	score = (double*) malloc (n * sizeof(double));
	key = (double*) malloc (n * sizeof(double));
	newSet = (int*) calloc (n, sizeof(int));
	oldOnly = (int*) malloc (n * sizeof(int));
	newOnly = (int*) malloc (n * sizeof(int));
	if (!score || !key || !newSet || !oldOnly || !newOnly)
		{
		fprintf (stderr, "Could not allocate the doublet correlation\n");
		exit (-1);
		}
	for (i=0; i<n; i++)
		{
		u1 = RandomUniform (seed);
		u2 = RandomUniform (seed);
		score[i] = resid * sqrt (-2.0 * log (u1)) * cos (2.0 * M_PI * u2);
		if (zA) score[i] += ba * zA[i];
		if (zC) score[i] += bc * zC[i];
		key[i] = -score[i];			/* ascending order of key = descending score */
		}
	{
	int *ord = (int*) malloc (n * sizeof(int));

	for (i=0; i<n; i++)
		ord[i] = i;
	sortKey = key;
	qsort (ord, n, sizeof(int), CmpByKey);
	for (i=0; i<k; i++)
		newSet[ord[i]] = 1;
	free (ord);
	}
	for (i=0, nIn=nOut=0; i<n; i++)
		{
		if (newSet[i] && cell[i].hasDoublet == NO)
			newOnly[nIn++] = i;
		else if (!newSet[i] && cell[i].hasDoublet == YES)
			oldOnly[nOut++] = i;
		}
	for (i=0; i<nIn && i<nOut; i++)		/* nIn == nOut: both sets have k cells */
		{
		int a = oldOnly[i], b = newOnly[i], d;
		DoubletSiteStr *w = cell[a].doublet;

		cell[b].doublet = w;
		cell[a].doublet = NULL;
		cell[b].hasDoublet = YES;
		cell[a].hasDoublet = NO;
		d = doubletDonor[a];
		doubletDonor[a] = 0;
		doubletDonor[b] = d;
		}
	free (zA); free (zC); free (score); free (key); free (newSet); free (oldOnly); free (newOnly);
	}

/* Writes the coverage multiplier, the ADO rate, the doublet status and the donor of every cell to the file cell_params (or
   cell_params_dir/cell_params.NNNN with -v); only when one of the correlations between cell parameters is used. */
void WriteCellParams (int replicate)
	{
	char	file[4*MAX_NAME];
	FILE	*fp;
	int		i;

	if (doPrintSeparateReplicates == YES)
		{
		snprintf (file, sizeof(file), "%s/cell_params_dir", resultsDir);
		MAKE_DIR (file);
		snprintf (file, sizeof(file), "%s/cell_params_dir/cell_params.%04d", resultsDir, replicate+1);
		fp = fopen (file, "w");
		}
	else
		{
		snprintf (file, sizeof(file), "%s/cell_params", resultsDir);
		fp = fopen (file, replicate == 0 ? "w" : "a");
		}
	if (!fp)
		{
		fprintf (stderr, "Can't open \"%s\"\n", file);
		exit (-1);
		}
	if (doPrintSeparateReplicates == NO)
		fprintf (fp, "[#%d]\n", replicate+1);
	fprintf (fp, "cell\tcoverage_multiplier\tado_rate\tdoublet\tdonor%s%s\n", cellAmpMean ? "\tamplification_error" : "", (cellArtRate && artifactCellVar > 0.0) ? "\tartifact_rate" : "");
	for (i=0; i<numCells; i++)
		{
		int dbl = (cell[i].hasDoublet == YES);

		if (doUserTree == NO)
			fprintf (fp, "%s", CellLabel (i));
		else
			fprintf (fp, "%s", cellNames[i]);
		fprintf (fp, "\t%.6f\t", cellCovMult ? cellCovMult[i] : 1.0);
		if (cellAdoRate)
			fprintf (fp, "%.6f", cellAdoRate[i]);
		else
			fprintf (fp, "NA");
		if (dbl && doubletDonor)
			fprintf (fp, "\t1\t%d", doubletDonor[i] + 1);
		else
			fprintf (fp, "\t%d\tNA", dbl);
		if (cellAmpMean)
			fprintf (fp, "\t%.6f", cellAmpMean[i]);
		if (cellArtRate && artifactCellVar > 0.0)
			fprintf (fp, "\t%.4g", cellArtRate[i]);
		fprintf (fp, "\n");
		}
	fclose (fp);
	}

/********************* SetupCellCoverage  ************************/
/* Coverage varies between cells (-J): the depth expected in every cell is multiplied by a gamma variate with mean 1,
   drawn once per cell and replicate from the main random stream (the same in stored and streamed reads). */
void SetupCellCoverage (long int *seed)
	{
	int	i;

	if (blocksOn && blockIndex > 0 && cellCovMult != NULL)
		return;		/* a chromosome in blocks: the parameters of a cell are the same in every block */

	free (cellCovMult);
	cellCovMult = (double*) Checked (malloc((numCells+1) * sizeof(double)), "Could not allocate the cell coverage multipliers\n");
	for (i=0; i<numCells+1; i++)
		cellCovMult[i] = (alphaCellCoverage > 0.0) ? RandomGamma (alphaCellCoverage, seed) / alphaCellCoverage : 1.0;
	SetupArtifacts (seed);		/* --artifact-rate: the rate of every cell (nothing is drawn without it) */
	if (covAdoCorr != 0.0 && cellAdoRate != NULL && numCells > 1)
		CorrelateCoverageWithADO (seed);
	CorrelateDoublets (seed);
	/* --amp-cell-var: the mean amplification error of every cell is drawn from a beta distribution with the mean of -A */
	free (cellAmpMean);
	cellAmpMean = NULL;
	if (ampCellVar > 0.0 && meanAmplificationError > 0.0)
		{
		cellAmpMean = (double*) Checked (malloc((numCells+1) * sizeof(double)), "Could not allocate the cell amplification errors\n");
		for (i=0; i<numCells+1; i++)
			cellAmpMean[i] = RandomBetaMeanVar (meanAmplificationError, ampCellVar, seed);
		}
	if (covAdoCorr != 0.0 || covDoubletCorr != 0.0 || adoDoubletCorr != 0.0 || cellAmpMean != NULL || (cellArtRate != NULL && artifactCellVar > 0.0) || (meanDoubletRate > 0.0 && (doBam || doFastq)))
		WriteCellParams (adoReplicate);
	}

/********************* WriteSamples  ************************/
/* samples.tsv: the type of every sample of the VCF with read counts (NAME<TAB>TYPE: tumor, healthy for the outgroup cell, bulk_normal for --normal-bulk-depth),
   the convention of CellPars and CellMAPLE (--samples, --cell-types). It is the same for all the replicates, so it is written once (with the first replicate). */
void WriteSamples (int replicate)
	{
	char	path[4*MAX_NAME];
	FILE	*fp;
	int		i;

	if (replicate != 0 || doNGS == NO || doBam == YES || doFastq == YES || doPrintVCF == NO)
		return;
	snprintf (path, sizeof(path), "%s/samples.tsv", resultsDir);
	if ((fp = fopen (path, "w")) == NULL)
		{
		fprintf (stderr, "Can't open \"%s\"\n", path);
		return;
		}
	fprintf (fp, "sample\ttype\n");
	for (i=0; i<numCells; i++)
		{
		if (doUserTree == NO)
			fprintf (fp, "%s\t%s\n", CellLabel (i), (i >= numCells - healthyCells) ? "healthy" : "tumor");
		else
			fprintf (fp, "%s\ttumor\n", cellNames[i]);
		}
	if (numOutgroup == 1)
		fprintf (fp, "%s\thealthy\n", outCellName);
	if (BULK_COUNTS)
		fprintf (fp, "%s\tbulk_normal\n", BULK_NAME);
	if (TBULK_COUNTS)
		fprintf (fp, "%s\tbulk_tumor\n", TBULK_NAME);
	fclose (fp);
	}

/********************* SetupDoublets  ************************/
/* Chooses which cells are doublets and their donor cells (from the main random stream), and allocates the window of sites
   of the doublet cells. The reads of the doublets are then simulated site by site, from the stream of each site. */
void SetupDoublets (long int *seed, long windowSites)
	{
	int		i;
	double	doubletRate;

	if (meanDoubletRate <= 0)
		return;
	doubletDonor = (int*) calloc (numCells, sizeof(int));
	for (i=0; i<numCells; i++)
		{
		doubletRate = RandomBetaMeanVar (meanDoubletRate, varDoubletRate, seed);
		if (RandomUniform (seed) < doubletRate)
			{
			cell[i].hasDoublet = YES;
			doubletDonor[i] = RandomUniformTo (numCells, seed);
			cell[i].doublet = (DoubletSiteStr*) calloc (windowSites, sizeof(DoubletSiteStr));
			if (!cell[i].doublet)
				{
				fprintf (stderr, "Could not allocate the doublet window of cell %d\n", i);
				exit (-1);
				}
			}
		}
	}

/********************* StreamReads  ************************/
/* Simulates the reads of very large data sets without storing them. Sites are processed in blocks: the reads and genotype
   likelihoods of all the cells are simulated (in parallel over the sites of the block, each site with its own random
   stream, as in GenerateReadCounts), the sites that look like SNVs are printed (VCF, PILEUP), and the block is discarded.
   The window of sites held in cell[].site starts at siteOff. */
void StreamReads (long int *seed, FILE *fpVCFout, FILE *fpPILEUPout, FILE *fpBulkOut, FILE *fpCATGbody)
	{
	int			i, j, j0, nb, q, nq, nSNVs = 0;
	double		**ngsEij;
	uint64_t	streamBase;
	long int	s1, s2;

	ngsEij = (double**) calloc (4, sizeof(double*));
	for (i=0; i<4; i++)
		ngsEij[i] = (double*) calloc (4, sizeof(double));
	SetupReadModel (ngsEij);

	SetupDoublets (seed, streamBlock);
	SetupCellCoverage (seed);

	RandomUniform (seed);
	s1 = *seed;
	RandomUniform (seed);
	s2 = *seed;
	streamBase = ((uint64_t) s1 << 32) ^ (uint64_t) s2;

	if (fpVCFout)
		PrintVCFHeader (fpVCFout);
	for (j0=0; j0<numSites; j0+=streamBlock)
		{
		int		*blockSNVs;

		nb = (numSites - j0 < streamBlock) ? numSites - j0 : streamBlock;
		siteOff = j0;
		glUsed = 0;

		#pragma omp parallel
			{
			ReadScratch	rs;
			int			jj;

			NewReadScratch (&rs);
			#pragma omp for schedule(dynamic,1)
			for (jj=j0; jj<j0+nb; jj++)
				SimulateSiteReads (jj, streamBase, ngsEij, &rs);
			FreeReadScratch (&rs);
			}

		blockSNVs = (int*) malloc (nb * sizeof(int));
		nq = 0;
		for (j=j0; j<j0+nb; j++)
			if (allSites[j].isSNV == YES)
				{
				SNVsites[nSNVs++] = j;
				blockSNVs[nq++] = j;
				}

		/* maximum likelihood alleles of the block's SNVs, kept for the genotype and haplotype files */
		if ((doPrintSNVgenotypes == YES || doPrintSNVhaplotypes == YES) && nq > 0)
			{
			long long need = (long long) nSNVs * (numCells+1);

			if (need > mlStoreCap)
				{
				long long newCap = need + need / 2 + (long long) (numCells+1) * 1024;
				unsigned char *t = (unsigned char*) realloc (mlStore, (size_t) newCap);

				if (!t)
					{
					fprintf (stderr, "Could not allocate the store of ML alleles\n");
					exit (-1);
					}
				mlStore = t;
				mlStoreCap = newCap;
				}
			#pragma omp parallel for schedule(dynamic,1)
			for (q=0; q<nq; q++)
				StoreMLAlleles (nSNVs - nq + q, blockSNVs[q]);
			}

		if (doPrintFullGenotypes == YES || doPrintFullHaplotypes == YES)
			StoreFullBlock (j0, nb);

		/* CATG and VCF lines of the block, built in parallel and written in order */
		if (fpCATGbody)
			WriteSiteLines (fpCATGbody, CATGSiteLine, blockSNVs, nq, "CATG");
		if (fpVCFout && vcfAllSites != 0)
			{
			int		*allBlock = (int*) Checked (malloc ((size_t) nb * sizeof(int)), "Could not allocate the list of sites\n");

			for (q=0; q<nb; q++)
				allBlock[q] = j0 + q;
			WriteSiteLines (fpVCFout, VCFSiteLine, allBlock, nb, "VCF");
			free (allBlock);
			}
		else if (fpVCFout)
			WriteSiteLines (fpVCFout, VCFSiteLine, blockSNVs, nq, "VCF");
		if (fpPILEUPout)
			for (q=0; q<nq; q++)
				PileupSite (fpPILEUPout, blockSNVs[q]);
		if (fpBulkOut)
			for (j=j0; j<j0+nb; j++)
				BulkSite (fpBulkOut, j);

		free (blockSNVs);
		for (j=j0; j<j0+nb; j++)
			{
			free (siteGL[j]);
			siteGL[j] = NULL;
			}
		}
	if (fpVCFout && (blocksOn == 0 || blockIndex == numDataSets - 1))
		fprintf (fpVCFout, "\n");

	siteOff = 0;
	numSNVs = nSNVs;
	free (doubletDonor);
	doubletDonor = NULL;
	for (i=0; i<4; i++)
		free (ngsEij[i]);
	free (ngsEij);
	}


/********************* VCF file (plain or gzip) ************************/
/* Opens the VCF file, compressing it with gzip when requested (-z): the data is piped to "gzip -c" */
static char		bcfTextPath[4*MAX_NAME];

FILE *OpenVCF (const char *path)
	{
	char	cmd[2*MAX_NAME+32];
	FILE	*fp;

	if (doBCF == YES)	/* the VCF is written as text next to the result and converted to BCF when it is closed */
		{
		snprintf (bcfTextPath, sizeof(bcfTextPath), "%s", path);
		return fopen (path, "w");
		}

	if (doZipVCF == NO)
		return fopen (path, "w");
	if (strchr (path, SHELL_QUOTE_CHAR) != NULL)
		{
		fprintf (stderr, "Cannot compress the VCF when the path has a quote: %s\n", path);
		exit (-1);
		}
	snprintf (cmd, sizeof(cmd), "gzip -c > %c%s.gz%c", SHELL_QUOTE_CHAR, path, SHELL_QUOTE_CHAR);
	fp = popen (cmd, "w");
	if (fp == NULL)
		fprintf (stderr, "Could not run gzip to write the compressed VCF\n");
	return fp;
	}

void CloseVCF (FILE *fp)
	{
	if (doBCF == YES)
		{
		char	bcfPath[4*MAX_NAME+8];

		fclose (fp);
		snprintf (bcfPath, sizeof(bcfPath), "%s.bcf", bcfTextPath);
		if (ConvertVCFtoBCF (bcfTextPath, bcfPath) != 0)
			{
			fprintf (stderr, "\n!!! Could not write the BCF file %s\n\n", bcfPath);
			exit (-1);
			}
		remove (bcfTextPath);
		return;
		}
	if (doZipVCF == YES)
		pclose (fp);
	else
		fclose (fp);
	}

/* The VCF lists the apparent SNVs whose pooled VAF in reads (alternate reads / reads) is at least minVAFvcf (-M) */
int VCFSitePasses (int j)
	{
	long	depth, alt;

	if (vcfAllSites != 0)
		return YES;
	if (minVAFvcf <= 0.0)
		return YES;
	depth = allSites[j].readCountACGT;
	if (depth <= 0)
		return NO;
	alt = depth - ((allSites[j].referenceAllele == A) ? allSites[j].readCountA : (allSites[j].referenceAllele == C) ? allSites[j].readCountC :
				   (allSites[j].referenceAllele == G) ? allSites[j].readCountG : allSites[j].readCountT);
	return ((double) alt / (double) depth >= minVAFvcf) ? YES : NO;
	}



/********************* ML alleles of all the sites (-3, -4 with reads) ************************/
/* The full genotype and haplotype files list the ML alleles of every site. When the reads are streamed the window of
   sites does not keep them, so StreamReads writes them by blocks into a temporary file (one byte per cell and site, the
   maternal allele in the low nibble, the paternal in the high nibble, 15 = missing) laid out by rows (cells), and the
   files are written row by row from it. */
static FILE			*fullStore = NULL;
static unsigned char	*fullRow = NULL;

void StoreFullBlock (int j0, int nb)
	{
	int		i, j, m, p;
	unsigned char *buf = (unsigned char*) malloc (nb);

	if (!buf)
		{
		fprintf (stderr, "Could not allocate the block of ML alleles\n");
		exit (-1);
		}
	if (fullStore == NULL)
		{
		fullStore = tmpfile ();
		if (!fullStore)
			{
			fprintf (stderr, "Could not open a temporary file for the full genotypes\n");
			exit (-1);
			}
		}
	for (i=0; i<numCells+1; i++)
		{
		for (j=0; j<nb; j++)
			{
			if (cell[i].hasDoublet == NO)
				{
				m = CS(i,j0+j).MLmatAllele;
				p = CS(i,j0+j).MLpatAllele;
				}
			else
				{
				m = CD(i,j0+j).MLmatAlleleDoublet;
				p = CD(i,j0+j).MLpatAlleleDoublet;
				}
			buf[j] = (unsigned char) (((m == MISSING) ? 15 : m) | (((p == MISSING) ? 15 : p) << 4));
			}
		if (fseeko (fullStore, (long long) i * (long long) numSites + (long long) j0, SEEK_SET) != 0 || fwrite (buf, 1, nb, fullStore) != (size_t) nb)
			{
			fprintf (stderr, "Could not write the temporary file of full genotypes\n");
			exit (-1);
			}
		}
	free (buf);
	}

/* when streaming, loads the ML alleles of the cell i (all the sites) */
void LoadFullRow (int i)
	{
	if (streamMode == NO || doNGS == NO)
		return;
	if (fullRow == NULL)
		fullRow = (unsigned char*) malloc (numSites);
	if (!fullRow || fseeko (fullStore, (long long) i * (long long) numSites, SEEK_SET) != 0 || fread (fullRow, 1, numSites, fullStore) != (size_t) numSites)
		{
		fprintf (stderr, "Could not read the temporary file of full genotypes\n");
		exit (-1);
		}
	}

void FullMLPair (int i, int j, int *m, int *p)
	{
	if (streamMode == YES)
		{
		unsigned char b = fullRow[j];

		*m = ((b & 15) == 15) ? MISSING : (int) (b & 15);
		*p = ((b >> 4) == 15) ? MISSING : (int) (b >> 4);
		}
	else if (cell[i].hasDoublet == NO)
		{
		*m = CS(i,j).MLmatAllele;
		*p = CS(i,j).MLpatAllele;
		}
	else
		{
		*m = CD(i,j).MLmatAlleleDoublet;
		*p = CD(i,j).MLpatAlleleDoublet;
		}
	}

void CloseFullStore (void)
	{
	if (fullStore)
		fclose (fullStore);
	fullStore = NULL;
	free (fullRow);
	fullRow = NULL;
	}
