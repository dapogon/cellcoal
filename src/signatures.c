//
//  signatures.c
//  CellCoal
//
//  Created by David Posada on 11/04/2018.
//  Copyright © 2018 David Posada. All rights reserved.
//

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "pta_signature.h"

#include "signatures.h"
#include "definitions.h"

extern char *signatureFile;
extern int  numSignatureProfiles, numUserSignatures, *signatureID;
extern int  ampSigOn;
extern double ampSigMult[4][4][4], ampSigRow[4][4][4][4];


/*************** CountSignatureColumns, ReadSignatureFile **********************/
/* A signature table in COSMIC format: a header line (Type, name of signature 1, 2, ...), then 96 lines "A[C>A]A v1 v2 ...".
   The profiles are normalized to sum 1. */
static int CountSignatureColumns (const char *path)
	{
	FILE *fp = fopen (path, "r");
	char line[65536], *tok;
	int  n = 0;

	if (fp == NULL)
		{
		fprintf (stderr, "\nERROR: Can't open the signature file \"%s\"\n", path);
		exit (-1);
		}
	if (fgets (line, sizeof(line), fp) == NULL)
		{
		fprintf (stderr, "\nERROR: The signature file \"%s\" is empty\n", path);
		exit (-1);
		}
	fclose (fp);
	for (tok = strtok (line, " \t\r\n"); tok != NULL; tok = strtok (NULL, " \t\r\n"))
		n++;
	if (n < 2)
		{
		fprintf (stderr, "\nERROR: The signature file \"%s\" needs a header with Type and at least one signature\n", path);
		exit (-1);
		}
	return n - 1;
	}

static int SigBase (char c)
	{
	return (c == 'A') ? A : (c == 'C') ? C : (c == 'G') ? G : (c == 'T') ? T : -1;
	}

static void ReadSignatureFile (const char *path)
	{
	FILE   *fp = fopen (path, "r");
	char   line[65536], *tok, *save;
	int    l, i, j, k, nrows = 0, seen[4][6][4];
	double v, *sum = (double*) calloc (numSignatureProfiles, sizeof(double));

	if (fp == NULL || sum == NULL)
		{
		fprintf (stderr, "\nERROR: Can't open the signature file \"%s\"\n", path);
		exit (-1);
		}
	memset (seen, 0, sizeof(seen));
	if (fgets (line, sizeof(line), fp) == NULL)	/* header */
		exit (-1);
	while (fgets (line, sizeof(line), fp) != NULL)
		{
		tok = strtok_r (line, " \t\r\n", &save);
		if (tok == NULL)
			continue;
		if (strlen (tok) != 7 || tok[1] != '[' || tok[3] != '>' || tok[5] != ']' || SigBase (tok[0]) < 0 || SigBase (tok[6]) < 0)
			{
			fprintf (stderr, "\nERROR: Bad context \"%s\" in the signature file (it has to look like A[C>T]G)\n", tok);
			exit (-1);
			}
		i = SigBase (tok[0]);
		k = SigBase (tok[6]);
		if (tok[2] == 'C' && tok[4] == 'A') j = CG_AT;
		else if (tok[2] == 'C' && tok[4] == 'G') j = CG_GC;
		else if (tok[2] == 'C' && tok[4] == 'T') j = CG_TA;
		else if (tok[2] == 'T' && tok[4] == 'A') j = TA_AT;
		else if (tok[2] == 'T' && tok[4] == 'C') j = TA_CG;
		else if (tok[2] == 'T' && tok[4] == 'G') j = TA_GC;
		else
			{
			fprintf (stderr, "\nERROR: Bad substitution in \"%s\": the reference base has to be a pyrimidine (C or T)\n", tok);
			exit (-1);
			}
		for (l=0; l<numSignatureProfiles; l++)
			{
			tok = strtok_r (NULL, " \t\r\n", &save);
			if (tok == NULL || sscanf (tok, "%lf", &v) != 1 || v < 0.0)
				{
				fprintf (stderr, "\nERROR: Bad or missing value in the signature file (signature %d)\n", l + 1);
				exit (-1);
				}
			geneticSignature[l][i][j][k] = v;
			sum[l] += v;
			}
		seen[i][j][k] = 1;
		nrows++;
		}
	fclose (fp);
	for (i=0; i<4; i++)
		for (j=0; j<6; j++)
			for (k=0; k<4; k++)
				if (!seen[i][j][k])
					{
					fprintf (stderr, "\nERROR: The signature file does not have all the 96 contexts (%d rows read)\n", nrows);
					exit (-1);
					}
	for (l=0; l<numSignatureProfiles; l++)
		{
		if (!(sum[l] > 0.0))
			{
			fprintf (stderr, "\nERROR: Signature %d of the signature file is all zeros\n", l + 1);
			exit (-1);
			}
		for (i=0; i<4; i++)
			for (j=0; j<6; j++)
				for (k=0; k<4; k++)
					geneticSignature[l][i][j][k] /= sum[l];
		}
	free (sum);
	}

static double ampS[4][4][4][4];	/* normalized profile [5'][base][3'][new base], pyrimidine reference */

/* Rates and substitution probabilities of the signature for a sequence: g (frequency of the context class) comes from the sequence itself
   (root[0..n-1], values 0-3) so that -A stays the mean amplification error of the sequence; with root == NULL, from the human genome. */
void AmpSignatureComposition (const signed char *root, long n)
	{
	double (*S)[4][4][4] = ampS, cnt[64], tot = 0.0;
	int    l, b, r, a, cmpl[4] = {T, G, C, A};
	long   p;

	for (l=0; l<64; l++)
		cnt[l] = 0.0;
	if (root != NULL)
		{
		for (p=1; p<n-1; p++)
			if (root[p-1] >= 0 && root[p-1] < 4 && root[p] >= 0 && root[p] < 4 && root[p+1] >= 0 && root[p+1] < 4)
				{
				cnt[trinuc(root[p-1],root[p],root[p+1])] += 1.0;
				tot += 1.0;
				}
		}
	if (root == NULL || tot < 1000.0)
		{
		for (l=0; l<64; l++)
			cnt[l] = triNucFreq[l];
		tot = 1.0;
		}
	for (l=0; l<4; l++)
		for (b=0; b<4; b++)
			for (r=0; r<4; r++)
				{
				int cl = l, cb = b, cr = r, flip = 0;
				double sub = 0.0, g;

				if (b == A || b == G)
					{
					cl = cmpl[r]; cb = cmpl[b]; cr = cmpl[l]; flip = 1;
					}
				for (a=0; a<4; a++)
					if (a != cb)
						sub += S[cl][cb][cr][a];
				g = (cnt[trinuc(cl,cb,cr)] + cnt[trinuc(cmpl[cr],cmpl[cb],cmpl[cl])]) / tot;
				ampSigMult[l][b][r] = (g > 0.0) ? sub / g : 1.0;
				for (a=0; a<4; a++)
					ampSigRow[l][b][r][a] = 0.0;
				for (a=0; a<4; a++)
					if (a != cb)
						ampSigRow[l][b][r][flip ? cmpl[a] : a] = (sub > 0.0) ? S[cl][cb][cr][a] / sub : 1.0 / 3.0;
				}
	}

/*************** SetupAmpSignature **********************/
/* Amplification errors with a trinucleotide profile (--amp-signature). The profile S (96 contexts, pyrimidine reference, first column of
   the file, normalized to sum 1) is the spectrum of the errors. A site with context (l, b, r) is given an error rate, relative to the
   mean rate -A, of R / 1 with R = sum over the three substitutions of S / g, where g is the frequency of that context class (both strands)
   in the human genome: averaged over the genome R is 1, so -A stays the mean amplification error. Given an error, the new base is drawn
   with probabilities proportional to the S entries of the context. Purine bases use the reverse complement context. */
/* next line of the file or, for the built-in profile (--amp-signature pta), of the text in memory */
static char *SigLine (char *buf, int size, FILE *fp, const char **mem)
	{
	int n = 0;

	if (fp != NULL)
		return fgets (buf, size, fp);
	if (**mem == '\0')
		return NULL;
	while (**mem != '\0' && n < size - 1)
		{
		buf[n++] = *(*mem)++;
		if (buf[n-1] == '\n')
			break;
		}
	buf[n] = '\0';
	return buf;
	}

void SetupAmpSignature (const char *path)
	{
	const char *mem = ptaSignatureText;
	int    builtin = (strcmp (path, "pta") == 0);
	FILE   *fp = builtin ? NULL : fopen (path, "r");
	char   line[65536], *tok, *save;
	double (*S)[4][4][4] = ampS, sum = 0.0, v;
	int    l, b, r, a, n = 0, seen = 0;

	if (fp == NULL && !builtin)
		{
		fprintf (stderr, "\nERROR: Can't open the amplification signature file \"%s\"\n", path);
		exit (-1);
		}
	memset (ampS, 0, sizeof(ampS));
	if (SigLine (line, sizeof(line), fp, &mem) == NULL)
		exit (-1);
	while (SigLine (line, sizeof(line), fp, &mem) != NULL)
		{
		tok = strtok_r (line, " \t\r\n", &save);
		if (tok == NULL)
			continue;
		if (strlen (tok) != 7 || tok[1] != '[' || tok[3] != '>' || tok[5] != ']' || SigBase (tok[0]) < 0 || SigBase (tok[6]) < 0 || SigBase (tok[2]) < 0 || SigBase (tok[4]) < 0 || (tok[2] != 'C' && tok[2] != 'T'))
			{
			fprintf (stderr, "\nERROR: Bad context \"%s\" in the amplification signature file (it has to look like A[C>T]G)\n", tok);
			exit (-1);
			}
		tok = strtok_r (NULL, " \t\r\n", &save);
		if (tok == NULL || sscanf (tok, "%lf", &v) != 1 || v < 0.0)
			{
			fprintf (stderr, "\nERROR: Bad or missing value in the amplification signature file\n");
			exit (-1);
			}
		S[SigBase(line[0])][SigBase(line[2])][SigBase(line[6])][SigBase(line[4])] = v;	/* line[] was tokenized in place: the first token is still at the start */
		sum += v;
		n++;
		}
	if (fp != NULL)
		fclose (fp);
	if (n != 96 || !(sum > 0.0))
		{
		fprintf (stderr, "\nERROR: The amplification signature file needs the 96 contexts (%d read) and a positive profile\n", n);
		exit (-1);
		}
	(void) seen;
	for (l=0; l<4; l++)
		for (b=0; b<4; b++)
			for (r=0; r<4; r++)
				for (a=0; a<4; a++)
					S[l][b][r][a] /= sum;
	if (triNucFreq == NULL)
		LoadTrinucleotideFrequencies ();
	AmpSignatureComposition (NULL, 0);
	ampSigOn = 1;
	}

/*************** PrepareGeneticSignatures **********************/
/*
 Define tumor genetic signatures. See LoadSignatures()
*/

void PrepareGeneticSignatures (void)
	{
	int 	i, j, k, l;
	char	*header, *token;

	/*  alloc memory */
	header = (char*) Checked (calloc(MAX_LINE, sizeof(char)), "Could not allocate the header string\n");

	token = (char*) Checked (calloc(MAX_NAME, sizeof(char)), "Could not allocate the token string\n");

	/* --signature-file: the number of profiles is the number of columns of the table */
	if (signatureFile != NULL)
		numSignatureProfiles = CountSignatureColumns (signatureFile);
	for (i=0; i<numUserSignatures; i++)
		if (signatureID[i] < 1 || signatureID[i] > numSignatureProfiles)
			{
			fprintf (stderr, "\n!!! PARAMETER ERROR: signature %d does not exist (there are %d signatures%s)\n\n", signatureID[i], numSignatureProfiles, signatureFile ? " in the --signature-file" : "");
			exit (-1);
			}

	/* allocate memory for signatures */
	geneticSignature = (double****) Checked (calloc(numSignatureProfiles, sizeof(double***)), "Could not allocate the geneticSignature array\n");
	for (l=0; l<numSignatureProfiles; l++)
		{
		geneticSignature[l] = (double***) calloc (4, sizeof(double**));
		if (!geneticSignature[l])
			{
			fprintf (stderr, "Could not allocate the geneticSignature[%d] array\n", l);
			exit (-1);
			}
		for (i=0; i<4; i++)
			{
			geneticSignature[l][i] = (double**) calloc (6, sizeof(double*));
			if (!geneticSignature[l][i])
				{
				fprintf (stderr, "Could not allocate the geneticSignature[%d][%d] array\n", l, i);
				exit (-1);
				}
			for (j=0; j<6; j++)
				{
				geneticSignature[l][i][j] = (double*) calloc (4, sizeof(double));
				if (!geneticSignature[l][i][j])
					{
					fprintf (stderr, "Could not allocate the geneticSignature[%d][%d][%d] array\n", l, i, j);
					exit (-1);
					}
				}
			}
		}

	/* allocate matrix to store the signatures in 2D */
	signatureProbs = (double**) Checked (calloc(numSignatureProfiles, sizeof(double)), "Could not allocate the signatureProbs array\n");
	for (i=0; i<numSignatureProfiles; i++)
		{
		signatureProbs[i] = (double*) calloc (96, sizeof(double));
		if (!signatureProbs[i])
			{
			fprintf (stderr, "Could not allocate the signatureProbs[%d] array\n", i);
			exit (-1);
			}
		}
	
	
	/*
	selectedSignature = (double***) Checked (calloc(4, sizeof(double**)), "Could not allocate the selectedSignature array\n");
	for (i=0; i<4; i++)
		{
		selectedSignature[i] = (double**) calloc (6, sizeof(double*));
		if (!selectedSignature[i])
			{
			fprintf (stderr, "Could not allocate the selectedSignature[%d] array\n", i);
			exit (-1);
			}
		for (j=0; j<6; j++)
			{
			selectedSignature[i][j] = (double*) calloc (4, sizeof(double));
			if (!selectedSignature[i][j])
				{
				fprintf (stderr, "Could not allocate the selectedSignature[%d][%d] array\n", i, j);
				exit (-1);
				}
			}
		}
	 */

	#ifdef LOAD_INTERNAL_SIGNATURES
	/* load internal signatures */
	if (signatureFile != NULL)
		ReadSignatureFile (signatureFile);
	else
		LoadSignatures();
	#else
	/* open signatures file */
	FILE 	*fpSign;
	if ((fpSign = fopen("stuff/signatures/signatures_probabilities.txt", "r")) == NULL)
		{
		fprintf (stderr, "\nERROR: Can't open file \"%s\"\n", "signatures_probabilities.txt");
		PrintUsage();
		}

	/* read the header string */
	fgets (header, MAX_LINE, fpSign);

	/* read in the probabilities */
	for (i=0; i<4; i++)
		for (j=0; j<6; j++)
			for (k=0; k<4; k++)
			 	{
			 	fscanf (fpSign, "%s %s %s", token, token, token);
				for (l=0; l<numSignatureProfiles; l++)
					fscanf (fpSign, "%lf", &geneticSignature[l][i][j][k]);
				}
	/* close signatures file */
	fclose(fpSign);
	#endif
		
	#undef PRINT_SIGNATURES
	#ifdef PRINT_SIGNATURES
	/* print all the signatures */
	fprintf (stderr, "\nSubstitution Type\tTrinucleotide\tSomatic Mutation Type");
	for (l=1; l<numSignatureProfiles; l++)
		fprintf (stderr, "\tSignature %d",l);
	for (i=0; i<4; i++)
		for (j=0; j<6; j++)
			{
			if (j == 0) strcpy(token,"C>A");
			else if (j == 1) strcpy(token,"C>G");
			else if (j == 2) strcpy(token,"C>T");
			else if (j == 3) strcpy(token,"T>A");
			else if (j == 4) strcpy(token,"T>C");
			else if (j == 5) strcpy(token,"T>G");
			for (k=0; k<4; k++)
				{
				fprintf (stderr, "\n%s %c%c%c %c[%s]%c",  token, WhichNuc(i), token[0], WhichNuc(k), WhichNuc(i), token, WhichNuc(k));
				for (l=0; l<numSignatureProfiles; l++)
					fprintf (stderr, "\t%14.12lf", geneticSignature[l][i][j][k]);
				}
			}
	fprintf (stderr, "\n\n");

	/* print the selected genetic signature */
	/*
	fprintf (stderr, "\nSelected signature %d", userSignature);
	for (i=0; i<4; i++)
		for (j=0; j<6; j++)
			{
			if (j == 0) strcpy(token,"C>A");
			else if (j == 1) strcpy(token,"C>G");
			else if (j == 2) strcpy(token,"C>T");
			else if (j == 3) strcpy(token,"T>A");
			else if (j == 4) strcpy(token,"T>C");
			else if (j == 5) strcpy(token,"T>G");
			for (k=0; k<4; k++)
				fprintf (stderr, "\n%c[%s]%c\t%14.12lf", WhichNuc(i), token, WhichNuc(k),  selectedSignature[i][j][k]);
			}
	fprintf (stderr, "\n\n");
	*/
	exit(-1);
	#endif

	/* print for hard coding */
	#undef PRINT_CODE
	#ifdef PRINT_CODE
	for (l=0; l<numSignatureProfiles; l++)
		{
		fprintf (stderr, "\n\n/* Signature %02d */", l+1);
		for (i=0; i<4; i++)
			for (j=0; j<6; j++)
				{
				if (j == 0) strcpy(token,"CG_AT");
				else if (j == 1) strcpy(token,"CG_GC");
				else if (j == 2) strcpy(token,"CG_TA");
				else if (j == 3) strcpy(token,"TA_AT");
				else if (j == 4) strcpy(token,"TA_CG");
				else if (j == 5) strcpy(token,"TA_GC");
				for (k=0; k<4; k++)
					fprintf (stderr, "\ngeneticSignature[%d][%c][%s][%c] = %14.12lf;", l, WhichNuc(i), token, WhichNuc(k), geneticSignature[l][i][j][k]);
				}
		}
	exit(-1);
	#endif
	
	/* copy in the selected genetic signature  */
	for (l=0; l<numSignatureProfiles; l++)
		for (i=0; i<4; i++)
			for (j=0; j<6; j++)
				for (k=0; k<4; k++)
					signatureProbs[l][trimut(i,j,k)] = geneticSignature[l][i][j][k];

	#undef PRINT_SIGNATURES2
	#ifdef PRINT_SIGNATURES2
	/* print in the selected genetic signature  */
	for (i=0; i<96; i++)
		{
		fprintf (stderr, "\n");
		for (l=0; l<numSignatureProfiles; l++)
			fprintf(stderr, "%14.12lf ", signatureProbs[l][i]);
		}
	exit(-1);
	#endif

	
	/* load the trinucleotide frequencies from the human genome */
	LoadTrinucleotideFrequencies();
	
	/*
	for (i=0; i<4; i++)
		for (j=0; j<4; j++)
			for (k=0; k<4; k++)
				fprintf (stderr, "\ntrinucfreq [%c][%c][%c] = %10.8lf;",  WhichNuc(i), WhichNuc(j), WhichNuc(k), triNucFreq[trinuc(i,j,k)]);
	 */


	/* free memopry */
	free(header);
	free(token);
	for (l=0; l<numSignatureProfiles; l++)
		{
		for (i=0; i<4; i++)
			{
			for (j=0; j<6; j++)
				free(geneticSignature[l][i][j]);
			free(geneticSignature[l][i]);
			}
		free(geneticSignature[l]);
		}
	free(geneticSignature);
	geneticSignature = NULL;
	}



/*************** LoadTrinucleotideFrequencies **********************/
/*
TrinucleotideFrequencies estimated from the human genome GRCh37

R code:
require(Biostrings)
library(BSgenome.Hsapiens.UCSC.hg19)
genome <- BSgenome.Hsapiens.UCSC.hg19
params <- new("BSParams", X = genome, FUN = trinucleotideFrequency,
              exclude = c("M", "_"), simplify = TRUE)
tricounts<-bsapply(params)
freq = prop.table(rowSums(tricounts))
write.csv(freq, file = "trinuc.freqs.hg19-GRCh37.csv")
*/

void LoadTrinucleotideFrequencies(void)
	{
	
	triNucFreq = (double *) Checked (calloc(64, sizeof(double)), "Could not allocate the triNucFreq array\n");

	/* fill trinucleotide frequencies */
	triNucFreq[trinuc(A,A,A)] = 0.03835604;
	triNucFreq[trinuc(A,A,C)] = 0.01454823;
	triNucFreq[trinuc(A,A,G)] = 0.01993278;
	triNucFreq[trinuc(A,A,T)] = 0.02491017;
	triNucFreq[trinuc(A,C,A)] = 0.02013135;
	triNucFreq[trinuc(A,C,C)] = 0.01162240;
	triNucFreq[trinuc(A,C,G)] = 0.00250992;
	triNucFreq[trinuc(A,C,T)] = 0.01607616;
	triNucFreq[trinuc(A,G,A)] = 0.02209986;
	triNucFreq[trinuc(A,G,C)] = 0.01397779;
	triNucFreq[trinuc(A,G,G)] = 0.01774931;
	triNucFreq[trinuc(A,G,T)] = 0.01609721;
	triNucFreq[trinuc(A,T,A)] = 0.02060545;
	triNucFreq[trinuc(A,T,C)] = 0.01334321;
	triNucFreq[trinuc(A,T,G)] = 0.01836492;
	triNucFreq[trinuc(A,T,T)] = 0.02494485;
	triNucFreq[trinuc(C,A,A)] = 0.01890549;
	triNucFreq[trinuc(C,A,C)] = 0.01501156;
	triNucFreq[trinuc(C,A,G)] = 0.02025410;
	triNucFreq[trinuc(C,A,T)] = 0.01836430;
	triNucFreq[trinuc(C,C,A)] = 0.01842563;
	triNucFreq[trinuc(C,C,C)] = 0.01314144;
	triNucFreq[trinuc(C,C,G)] = 0.00276114;
	triNucFreq[trinuc(C,C,T)] = 0.01776871;
	triNucFreq[trinuc(C,G,A)] = 0.00220504;
	triNucFreq[trinuc(C,G,C)] = 0.00237923;
	triNucFreq[trinuc(C,G,G)] = 0.00276115;
	triNucFreq[trinuc(C,G,T)] = 0.00251610;
	triNucFreq[trinuc(C,T,A)] = 0.01288594;
	triNucFreq[trinuc(C,T,C)] = 0.01683397;
	triNucFreq[trinuc(C,T,G)] = 0.02026915;
	triNucFreq[trinuc(C,T,T)] = 0.01997205;
	triNucFreq[trinuc(G,A,A)] = 0.01970346;
	triNucFreq[trinuc(G,A,C)] = 0.00943940;
	triNucFreq[trinuc(G,A,G)] = 0.01683413;
	triNucFreq[trinuc(G,A,T)] = 0.01335806;
	triNucFreq[trinuc(G,C,A)] = 0.01439512;
	triNucFreq[trinuc(G,C,C)] = 0.01190122;
	triNucFreq[trinuc(G,C,G)] = 0.00238124;
	triNucFreq[trinuc(G,C,T)] = 0.01398269;
	triNucFreq[trinuc(G,G,A)] = 0.01544074;
	triNucFreq[trinuc(G,G,C)] = 0.01189562;
	triNucFreq[trinuc(G,G,G)] = 0.01315353;
	triNucFreq[trinuc(G,G,T)] = 0.01163606;
	triNucFreq[trinuc(G,T,A)] = 0.01134657;
	triNucFreq[trinuc(G,T,C)] = 0.00945244;
	triNucFreq[trinuc(G,T,G)] = 0.01504877;
	triNucFreq[trinuc(G,T,T)] = 0.01460675;
	triNucFreq[trinuc(T,A,A)] = 0.02078222;
	triNucFreq[trinuc(T,A,C)] = 0.01134065;
	triNucFreq[trinuc(T,A,G)] = 0.01290316;
	triNucFreq[trinuc(T,A,T)] = 0.02062589;
	triNucFreq[trinuc(T,C,A)] = 0.01958334;
	triNucFreq[trinuc(T,C,C)] = 0.01543187;
	triNucFreq[trinuc(T,C,G)] = 0.00220921;
	triNucFreq[trinuc(T,C,T)] = 0.02213355;
	triNucFreq[trinuc(T,G,A)] = 0.01958935;
	triNucFreq[trinuc(T,G,C)] = 0.01440764;
	triNucFreq[trinuc(T,G,G)] = 0.01846198;
	triNucFreq[trinuc(T,G,T)] = 0.02020516;
	triNucFreq[trinuc(T,T,A)] = 0.02081396;
	triNucFreq[trinuc(T,T,C)] = 0.01972841;
	triNucFreq[trinuc(T,T,G)] = 0.01898128;
	triNucFreq[trinuc(T,T,T)] = 0.03850188;


/*
	triNucFreq[A][A][A]	= 0.03835604;
	triNucFreq[A][A][C]	= 0.01454823;
	triNucFreq[A][A][G]	= 0.01993278;
	triNucFreq[A][A][T]	= 0.02491017;
	triNucFreq[A][C][A]	= 0.02013135;
	triNucFreq[A][C][C]	= 0.01162240;
	triNucFreq[A][C][G]	= 0.00250992;
	triNucFreq[A][C][T]	= 0.01607616;
	triNucFreq[A][G][A]	= 0.02209986;
	triNucFreq[A][G][C]	= 0.01397779;
	triNucFreq[A][G][G]	= 0.01774931;
	triNucFreq[A][G][T]	= 0.01609721;
	triNucFreq[A][T][A]	= 0.02060545;
	triNucFreq[A][T][C]	= 0.01334321;
	triNucFreq[A][T][G]	= 0.01836492;
	triNucFreq[A][T][T]	= 0.02494485;
	triNucFreq[C][A][A]	= 0.01890549;
	triNucFreq[C][A][C]	= 0.01501156;
	triNucFreq[C][A][G]	= 0.02025410;
	triNucFreq[C][A][T]	= 0.01836430;
	triNucFreq[C][C][A]	= 0.01842563;
	triNucFreq[C][C][C]	= 0.01314144;
	triNucFreq[C][C][G]	= 0.00276114;
	triNucFreq[C][C][T]	= 0.01776871;
	triNucFreq[C][G][A]	= 0.00220504;
	triNucFreq[C][G][C]	= 0.00237923;
	triNucFreq[C][G][G]	= 0.00276115;
	triNucFreq[C][G][T]	= 0.00251610;
	triNucFreq[C][T][A]	= 0.01288594;
	triNucFreq[C][T][C]	= 0.01683397;
	triNucFreq[C][T][G]	= 0.02026915;
	triNucFreq[C][T][T]	= 0.01997205;
	triNucFreq[G][A][A]	= 0.01970346;
	triNucFreq[G][A][C]	= 0.00943940;
	triNucFreq[G][A][G]	= 0.01683413;
	triNucFreq[G][A][T]	= 0.01335806;
	triNucFreq[G][C][A]	= 0.01439512;
	triNucFreq[G][C][C]	= 0.01190122;
	triNucFreq[G][C][G]	= 0.00238124;
	triNucFreq[G][C][T]	= 0.01398269;
	triNucFreq[G][G][A]	= 0.01544074;
	triNucFreq[G][G][C]	= 0.01189562;
	triNucFreq[G][G][G]	= 0.01315353;
	triNucFreq[G][G][T]	= 0.01163606;
	triNucFreq[G][T][A]	= 0.01134657;
	triNucFreq[G][T][C]	= 0.00945244;
	triNucFreq[G][T][G]	= 0.01504877;
	triNucFreq[G][T][T]	= 0.01460675;
	triNucFreq[T][A][A]	= 0.02078222;
	triNucFreq[T][A][C]	= 0.01134065;
	triNucFreq[T][A][G]	= 0.01290316;
	triNucFreq[T][A][T]	= 0.02062589;
	triNucFreq[T][C][A]	= 0.01958334;
	triNucFreq[T][C][C]	= 0.01543187;
	triNucFreq[T][C][G]	= 0.00220921;
	triNucFreq[T][C][T]	= 0.02213355;
	triNucFreq[T][G][A]	= 0.01958935;
	triNucFreq[T][G][C]	= 0.01440764;
	triNucFreq[T][G][G]	= 0.01846198;
	triNucFreq[T][G][T]	= 0.02020516;
	triNucFreq[T][T][A]	= 0.02081396;
	triNucFreq[T][T][C]	= 0.01972841;
	triNucFreq[T][T][G]	= 0.01898128;
	triNucFreq[T][T][T]	= 0.03850188;
	*/
	}



/*************** LoadSignatures **********************/
/*
	Genetic signatures from https://cancer.sanger.ac.uk/cosmic/signatures

	"The profile of each signature is displayed using the six substitution subtypes: C>A, C>G, C>T, T>A, T>C, and T>G
	(all substitutions are referred to by the pyrimidine of the mutated Watson–Crick base pair).

	Further, each of the substitutions is examined by incorporating information on the bases immediately 5’ and 3’ to each
	mutated base generating 96 possible mutation types (6 types of substitution ∗ 4 types of 5’ base ∗ 4 types of 3’ base).

	Mutational signatures are displayed and reported based on the observed trinucleotide frequency of the human genome,
	i.e., representing the relative proportions of mutations generated by each signature based on the actual trinucleotide
	frequencies of the reference human genome version GRCh37.

	All the data used for deriving the 30 mutational signatures in COSMIC are publicly and freely available.
	Please note that most of these data were generated as part of studies performed by others.
	Information about the data sources containing these freely available data is provided in Supplementary Data 1 of
	“Clock-like mutational processes in human somatic cells” Nature Genetics, 2015, 47, 1402-1407.
	This information can be used to download any sample from its respective data source."

	P[C][A] = P[G][T]
	P[C][G] = P[G][C]
	P[C][T] = P[G][A]
	P[T][A] = P[A][T]
	P[T][C] = P[A][G]
	P[T][G] = P[A][C]
	P[A][A] = P[C][C] = P[G][G] = P[T][T] = 0
 
 NOTE: In COSMIC this signatures are simple counts of observed mutations, normalized to sum up to 1.
 Given the are referred by the pyrimidine of the mutated Watson–Crick base pair, counts for reverse complements
 trinucleotide changes are indistinguishable. For example:
 
	5-AGG-3 => 5-AAG-3 is indistinguishable from
	3-TCC-5 => 3-TTC-5 so is equivalent to
	5-CCT-3 => 5-CTT-3
	*/

void LoadSignatures(void)
	{
	/* Signature 01 */
	geneticSignature[0][A][CG_AT][A] = 0.011098326166;
	geneticSignature[0][A][CG_AT][C] = 0.009149340734;
	geneticSignature[0][A][CG_AT][G] = 0.001490070468;
	geneticSignature[0][A][CG_AT][T] = 0.006233885236;
	geneticSignature[0][A][CG_GC][A] = 0.001801068369;
	geneticSignature[0][A][CG_GC][C] = 0.002580908520;
	geneticSignature[0][A][CG_GC][G] = 0.000592548022;
	geneticSignature[0][A][CG_GC][T] = 0.002963986287;
	geneticSignature[0][A][CG_TA][A] = 0.029514532745;
	geneticSignature[0][A][CG_TA][C] = 0.014322747041;
	geneticSignature[0][A][CG_TA][G] = 0.171646931305;
	geneticSignature[0][A][CG_TA][T] = 0.012623763151;
	geneticSignature[0][A][TA_AT][A] = 0.004021520333;
	geneticSignature[0][A][TA_AT][C] = 0.002371144163;
	geneticSignature[0][A][TA_AT][G] = 0.002810909959;
	geneticSignature[0][A][TA_AT][T] = 0.008360909345;
	geneticSignature[0][A][TA_CG][A] = 0.013915773030;
	geneticSignature[0][A][TA_CG][C] = 0.006274960600;
	geneticSignature[0][A][TA_CG][G] = 0.010137636154;
	geneticSignature[0][A][TA_CG][T] = 0.009256316389;
	geneticSignature[0][A][TA_GC][A] = 0.001587636423;
	geneticSignature[0][A][TA_GC][C] = 0.001784091288;
	geneticSignature[0][A][TA_GC][G] = 0.001385830552;
	geneticSignature[0][A][TA_GC][T] = 0.003158539312;
	geneticSignature[0][C][CG_AT][A] = 0.006595870109;
	geneticSignature[0][C][CG_AT][C] = 0.007342367815;
	geneticSignature[0][C][CG_AT][G] = 0.000892840370;
	geneticSignature[0][C][CG_AT][T] = 0.007186581642;
	geneticSignature[0][C][CG_GC][A] = 0.001284983446;
	geneticSignature[0][C][CG_GC][C] = 0.000702134818;
	geneticSignature[0][C][CG_GC][G] = 0.000506289594;
	geneticSignature[0][C][CG_GC][T] = 0.001381542722;
	geneticSignature[0][C][CG_TA][A] = 0.020896446965;
	geneticSignature[0][C][CG_TA][C] = 0.018501704770;
	geneticSignature[0][C][CG_TA][G] = 0.095577217268;
	geneticSignature[0][C][CG_TA][T] = 0.017113307642;
	geneticSignature[0][C][TA_AT][A] = 0.001182587416;
	geneticSignature[0][C][TA_AT][C] = 0.001903166857;
	geneticSignature[0][C][TA_AT][G] = 0.001487960630;
	geneticSignature[0][C][TA_AT][T] = 0.002179344412;
	geneticSignature[0][C][TA_CG][A] = 0.004176674882;
	geneticSignature[0][C][TA_CG][C] = 0.005252593331;
	geneticSignature[0][C][TA_CG][G] = 0.007013225310;
	geneticSignature[0][C][TA_CG][T] = 0.006713813119;
	geneticSignature[0][C][TA_GC][A] = 0.000302691186;
	geneticSignature[0][C][TA_GC][C] = 0.002098502440;
	geneticSignature[0][C][TA_GC][G] = 0.001599548500;
	geneticSignature[0][C][TA_GC][T] = 0.002758537619;
	geneticSignature[0][G][CG_AT][A] = 0.008232603989;
	geneticSignature[0][G][CG_AT][C] = 0.005758021410;
	geneticSignature[0][G][CG_AT][G] = 0.000616335232;
	geneticSignature[0][G][CG_AT][T] = 0.004459080311;
	geneticSignature[0][G][CG_GC][A] = 0.000602122711;
	geneticSignature[0][G][CG_GC][C] = 0.002393352209;
	geneticSignature[0][G][CG_GC][G] = 0.000000248534;
	geneticSignature[0][G][CG_GC][T] = 0.000890080731;
	geneticSignature[0][G][CG_TA][A] = 0.024943814154;
	geneticSignature[0][G][CG_TA][C] = 0.027161494035;
	geneticSignature[0][G][CG_TA][G] = 0.103570762296;
	geneticSignature[0][G][CG_TA][T] = 0.017689854381;
	geneticSignature[0][G][TA_AT][A] = 0.000689289439;
	geneticSignature[0][G][TA_AT][C] = 0.000552409528;
	geneticSignature[0][G][TA_AT][G] = 0.001200228847;
	geneticSignature[0][G][TA_AT][T] = 0.002107136837;
	geneticSignature[0][G][TA_CG][A] = 0.011247835116;
	geneticSignature[0][G][TA_CG][C] = 0.006999724257;
	geneticSignature[0][G][TA_CG][G] = 0.004977592617;
	geneticSignature[0][G][TA_CG][T] = 0.010667406133;
	geneticSignature[0][G][TA_GC][A] = 0.000099045003;
	geneticSignature[0][G][TA_GC][C] = 0.000202365646;
	geneticSignature[0][G][TA_GC][G] = 0.001188353185;
	geneticSignature[0][G][TA_GC][T] = 0.000800723342;
	geneticSignature[0][T][CG_AT][A] = 0.012250063666;
	geneticSignature[0][T][CG_AT][C] = 0.011162229329;
	geneticSignature[0][T][CG_AT][G] = 0.002275495686;
	geneticSignature[0][T][CG_AT][T] = 0.015259102491;
	geneticSignature[0][T][CG_GC][A] = 0.001874853199;
	geneticSignature[0][T][CG_GC][C] = 0.002067418791;
	geneticSignature[0][T][CG_GC][G] = 0.000304897004;
	geneticSignature[0][T][CG_GC][T] = 0.003151574460;
	geneticSignature[0][T][CG_TA][A] = 0.014492099634;
	geneticSignature[0][T][CG_TA][C] = 0.017680775357;
	geneticSignature[0][T][CG_TA][G] = 0.076002221712;
	geneticSignature[0][T][CG_TA][T] = 0.013761704021;
	geneticSignature[0][T][TA_AT][A] = 0.005600155423;
	geneticSignature[0][T][TA_AT][C] = 0.001999079260;
	geneticSignature[0][T][TA_AT][G] = 0.001090065693;
	geneticSignature[0][T][TA_AT][T] = 0.003981022761;
	geneticSignature[0][T][TA_CG][A] = 0.008073616351;
	geneticSignature[0][T][TA_CG][C] = 0.004857381178;
	geneticSignature[0][T][TA_CG][G] = 0.008325454207;
	geneticSignature[0][T][TA_CG][T] = 0.006257105605;
	geneticSignature[0][T][TA_GC][A] = 0.001397553749;
	geneticSignature[0][T][TA_GC][C] = 0.001291736985;
	geneticSignature[0][T][TA_GC][G] = 0.002031076880;
	geneticSignature[0][T][TA_GC][T] = 0.004030128160;
	
	/* Signature 02 */
	geneticSignature[1][A][CG_AT][A] = 0.000682708227;
	geneticSignature[1][A][CG_AT][C] = 0.000619107232;
	geneticSignature[1][A][CG_AT][G] = 0.000099278956;
	geneticSignature[1][A][CG_AT][T] = 0.000323891363;
	geneticSignature[1][A][CG_GC][A] = 0.000263481044;
	geneticSignature[1][A][CG_GC][C] = 0.000269866049;
	geneticSignature[1][A][CG_GC][G] = 0.000219233911;
	geneticSignature[1][A][CG_GC][T] = 0.000610973492;
	geneticSignature[1][A][CG_TA][A] = 0.007441556817;
	geneticSignature[1][A][CG_TA][C] = 0.002726312428;
	geneticSignature[1][A][CG_TA][G] = 0.003322083281;
	geneticSignature[1][A][CG_TA][T] = 0.003326528417;
	geneticSignature[1][A][TA_AT][A] = 0.000000132377;
	geneticSignature[1][A][TA_AT][C] = 0.000113069562;
	geneticSignature[1][A][TA_AT][G] = 0.000532929416;
	geneticSignature[1][A][TA_AT][T] = 0.000149110959;
	geneticSignature[1][A][TA_CG][A] = 0.001303509558;
	geneticSignature[1][A][TA_CG][C] = 0.000425576677;
	geneticSignature[1][A][TA_CG][G] = 0.000575473007;
	geneticSignature[1][A][TA_CG][T] = 0.001488164093;
	geneticSignature[1][A][TA_GC][A] = 0.000033718411;
	geneticSignature[1][A][TA_GC][C] = 0.000024844826;
	geneticSignature[1][A][TA_GC][G] = 0.000273454078;
	geneticSignature[1][A][TA_GC][T] = 0.000217694872;
	geneticSignature[1][C][CG_AT][A] = 0.000677444988;
	geneticSignature[1][C][CG_AT][C] = 0.000213681013;
	geneticSignature[1][C][CG_AT][G] = 0.000006770460;
	geneticSignature[1][C][CG_AT][T] = 0.000416332906;
	geneticSignature[1][C][CG_GC][A] = 0.000027772077;
	geneticSignature[1][C][CG_GC][C] = 0.000279643862;
	geneticSignature[1][C][CG_GC][G] = 0.000019161576;
	geneticSignature[1][C][CG_GC][T] = 0.000312781573;
	geneticSignature[1][C][CG_TA][A] = 0.015019506931;
	geneticSignature[1][C][CG_TA][C] = 0.003516918098;
	geneticSignature[1][C][CG_TA][G] = 0.004979275715;
	geneticSignature[1][C][CG_TA][T] = 0.008956552775;
	geneticSignature[1][C][TA_AT][A] = 0.000154598981;
	geneticSignature[1][C][TA_AT][C] = 0.000464019028;
	geneticSignature[1][C][TA_AT][G] = 0.000230409809;
	geneticSignature[1][C][TA_AT][T] = 0.000574885587;
	geneticSignature[1][C][TA_CG][A] = 0.000546619204;
	geneticSignature[1][C][TA_CG][C] = 0.000392332573;
	geneticSignature[1][C][TA_CG][G] = 0.000362024508;
	geneticSignature[1][C][TA_CG][T] = 0.000560900126;
	geneticSignature[1][C][TA_GC][A] = 0.000113784603;
	geneticSignature[1][C][TA_GC][C] = 0.000022095087;
	geneticSignature[1][C][TA_GC][G] = 0.000228245948;
	geneticSignature[1][C][TA_GC][T] = 0.000067111340;
	geneticSignature[1][G][CG_AT][A] = 0.000352013353;
	geneticSignature[1][G][CG_AT][C] = 0.000133816879;
	geneticSignature[1][G][CG_AT][G] = 0.000178441660;
	geneticSignature[1][G][CG_AT][T] = 0.000122832046;
	geneticSignature[1][G][CG_GC][A] = 0.000044838514;
	geneticSignature[1][G][CG_GC][C] = 0.000014520103;
	geneticSignature[1][G][CG_GC][G] = 0.000040665889;
	geneticSignature[1][G][CG_GC][T] = 0.000268429459;
	geneticSignature[1][G][CG_TA][A] = 0.006390807876;
	geneticSignature[1][G][CG_TA][C] = 0.001995816784;
	geneticSignature[1][G][CG_TA][G] = 0.000303020977;
	geneticSignature[1][G][CG_TA][T] = 0.003265818188;
	geneticSignature[1][G][TA_AT][A] = 0.000114994210;
	geneticSignature[1][G][TA_AT][C] = 0.000293862060;
	geneticSignature[1][G][TA_AT][G] = 0.000088721344;
	geneticSignature[1][G][TA_AT][T] = 0.000215755466;
	geneticSignature[1][G][TA_CG][A] = 0.000004673852;
	geneticSignature[1][G][TA_CG][C] = 0.000186065927;
	geneticSignature[1][G][TA_CG][G] = 0.000000495044;
	geneticSignature[1][G][TA_CG][T] = 0.000578598104;
	geneticSignature[1][G][TA_GC][A] = 0.000095552392;
	geneticSignature[1][G][TA_GC][C] = 0.000047002381;
	geneticSignature[1][G][TA_GC][G] = 0.000109925703;
	geneticSignature[1][G][TA_GC][T] = 0.000086477180;
	geneticSignature[1][T][CG_AT][A] = 0.015127427519;
	geneticSignature[1][T][CG_AT][C] = 0.006532492454;
	geneticSignature[1][T][CG_AT][G] = 0.001656455398;
	geneticSignature[1][T][CG_AT][T] = 0.012394610714;
	geneticSignature[1][T][CG_GC][A] = 0.037241853149;
	geneticSignature[1][T][CG_GC][C] = 0.000019413411;
	geneticSignature[1][T][CG_GC][G] = 0.001625465457;
	geneticSignature[1][T][CG_GC][T] = 0.066879899684;
	geneticSignature[1][T][CG_TA][A] = 0.419941399594;
	geneticSignature[1][T][CG_TA][C] = 0.081972496144;
	geneticSignature[1][T][CG_TA][G] = 0.047720186368;
	geneticSignature[1][T][CG_TA][T] = 0.228674918306;
	geneticSignature[1][T][TA_AT][A] = 0.000080752486;
	geneticSignature[1][T][TA_AT][C] = 0.000004802898;
	geneticSignature[1][T][TA_AT][G] = 0.000066605043;
	geneticSignature[1][T][TA_AT][T] = 0.000276315891;
	geneticSignature[1][T][TA_CG][A] = 0.000101932352;
	geneticSignature[1][T][TA_CG][C] = 0.000470343659;
	geneticSignature[1][T][TA_CG][G] = 0.000192354203;
	geneticSignature[1][T][TA_CG][T] = 0.000585330275;
	geneticSignature[1][T][TA_GC][A] = 0.000071736950;
	geneticSignature[1][T][TA_GC][C] = 0.000014281456;
	geneticSignature[1][T][TA_GC][G] = 0.000206615168;
	geneticSignature[1][T][TA_GC][T] = 0.000023598204;
	
	/* Signature 03 */
	geneticSignature[2][A][CG_AT][A] = 0.022172306775;
	geneticSignature[2][A][CG_AT][C] = 0.017871675353;
	geneticSignature[2][A][CG_AT][G] = 0.002138339617;
	geneticSignature[2][A][CG_AT][T] = 0.016265145590;
	geneticSignature[2][A][CG_GC][A] = 0.024002615202;
	geneticSignature[2][A][CG_GC][C] = 0.012160303668;
	geneticSignature[2][A][CG_GC][G] = 0.005275419458;
	geneticSignature[2][A][CG_GC][T] = 0.023277656342;
	geneticSignature[2][A][CG_TA][A] = 0.017872170732;
	geneticSignature[2][A][CG_TA][C] = 0.008896034323;
	geneticSignature[2][A][CG_TA][G] = 0.003572708350;
	geneticSignature[2][A][CG_TA][T] = 0.014797612209;
	geneticSignature[2][A][TA_AT][A] = 0.008428563566;
	geneticSignature[2][A][TA_AT][C] = 0.007373096670;
	geneticSignature[2][A][TA_AT][G] = 0.007357300020;
	geneticSignature[2][A][TA_AT][T] = 0.008753938991;
	geneticSignature[2][A][TA_CG][A] = 0.013035709432;
	geneticSignature[2][A][TA_CG][C] = 0.009186289690;
	geneticSignature[2][A][TA_CG][G] = 0.011716920077;
	geneticSignature[2][A][TA_CG][T] = 0.016978870798;
	geneticSignature[2][A][TA_GC][A] = 0.002351368076;
	geneticSignature[2][A][TA_GC][C] = 0.001464231129;
	geneticSignature[2][A][TA_GC][G] = 0.009053777642;
	geneticSignature[2][A][TA_GC][T] = 0.007030976419;
	geneticSignature[2][C][CG_AT][A] = 0.018781725573;
	geneticSignature[2][C][CG_AT][C] = 0.015760457842;
	geneticSignature[2][C][CG_AT][G] = 0.001963389846;
	geneticSignature[2][C][CG_AT][T] = 0.014722861126;
	geneticSignature[2][C][CG_GC][A] = 0.016832571989;
	geneticSignature[2][C][CG_GC][C] = 0.013531441527;
	geneticSignature[2][C][CG_GC][G] = 0.004176457524;
	geneticSignature[2][C][CG_GC][T] = 0.024046390424;
	geneticSignature[2][C][CG_TA][A] = 0.014395059491;
	geneticSignature[2][C][CG_TA][C] = 0.008544781192;
	geneticSignature[2][C][CG_TA][G] = 0.003518465840;
	geneticSignature[2][C][CG_TA][T] = 0.016075545712;
	geneticSignature[2][C][TA_AT][A] = 0.007571320260;
	geneticSignature[2][C][TA_AT][C] = 0.012725463528;
	geneticSignature[2][C][TA_AT][G] = 0.011508561865;
	geneticSignature[2][C][TA_AT][T] = 0.016456177696;
	geneticSignature[2][C][TA_CG][A] = 0.007895012611;
	geneticSignature[2][C][TA_CG][C] = 0.014431170362;
	geneticSignature[2][C][TA_CG][G] = 0.008422972144;
	geneticSignature[2][C][TA_CG][T] = 0.011932430465;
	geneticSignature[2][C][TA_GC][A] = 0.001974181146;
	geneticSignature[2][C][TA_GC][C] = 0.005824295545;
	geneticSignature[2][C][TA_GC][G] = 0.010464654525;
	geneticSignature[2][C][TA_GC][T] = 0.008724387302;
	geneticSignature[2][G][CG_AT][A] = 0.009696539676;
	geneticSignature[2][G][CG_AT][C] = 0.010843341116;
	geneticSignature[2][G][CG_AT][G] = 0.000929140538;
	geneticSignature[2][G][CG_AT][T] = 0.012215382639;
	geneticSignature[2][G][CG_GC][A] = 0.011916844569;
	geneticSignature[2][G][CG_GC][C] = 0.009823653397;
	geneticSignature[2][G][CG_GC][G] = 0.001671054250;
	geneticSignature[2][G][CG_GC][T] = 0.017914334306;
	geneticSignature[2][G][CG_TA][A] = 0.016127273332;
	geneticSignature[2][G][CG_TA][C] = 0.008208632437;
	geneticSignature[2][G][CG_TA][G] = 0.001212922866;
	geneticSignature[2][G][CG_TA][T] = 0.010611649208;
	geneticSignature[2][G][TA_AT][A] = 0.004434782559;
	geneticSignature[2][G][TA_AT][C] = 0.005615432411;
	geneticSignature[2][G][TA_AT][G] = 0.008070136472;
	geneticSignature[2][G][TA_AT][T] = 0.008679121744;
	geneticSignature[2][G][TA_CG][A] = 0.006850055574;
	geneticSignature[2][G][TA_CG][C] = 0.006260749014;
	geneticSignature[2][G][TA_CG][G] = 0.006098762993;
	geneticSignature[2][G][TA_CG][T] = 0.007509343859;
	geneticSignature[2][G][TA_GC][A] = 0.004144488018;
	geneticSignature[2][G][TA_GC][C] = 0.004501985313;
	geneticSignature[2][G][TA_GC][G] = 0.016391452608;
	geneticSignature[2][G][TA_GC][T] = 0.007067236643;
	geneticSignature[2][T][CG_AT][A] = 0.011653224909;
	geneticSignature[2][T][CG_AT][C] = 0.016606775011;
	geneticSignature[2][T][CG_AT][G] = 0.001357239439;
	geneticSignature[2][T][CG_AT][T] = 0.016328075975;
	geneticSignature[2][T][CG_GC][A] = 0.016041405438;
	geneticSignature[2][T][CG_GC][C] = 0.020149920428;
	geneticSignature[2][T][CG_GC][G] = 0.002527910936;
	geneticSignature[2][T][CG_GC][T] = 0.032673640762;
	geneticSignature[2][T][CG_TA][A] = 0.008880209061;
	geneticSignature[2][T][CG_TA][C] = 0.013529572798;
	geneticSignature[2][T][CG_TA][G] = 0.001705408858;
	geneticSignature[2][T][CG_TA][T] = 0.010304416928;
	geneticSignature[2][T][TA_AT][A] = 0.007132681354;
	geneticSignature[2][T][TA_AT][C] = 0.009102797827;
	geneticSignature[2][T][TA_AT][G] = 0.006565863041;
	geneticSignature[2][T][TA_AT][T] = 0.014712135403;
	geneticSignature[2][T][TA_CG][A] = 0.009115495077;
	geneticSignature[2][T][TA_CG][C] = 0.010953790932;
	geneticSignature[2][T][TA_CG][G] = 0.006113033219;
	geneticSignature[2][T][TA_CG][T] = 0.010774336259;
	geneticSignature[2][T][TA_GC][A] = 0.005427184241;
	geneticSignature[2][T][TA_GC][C] = 0.006160250423;
	geneticSignature[2][T][TA_GC][G] = 0.011076526261;
	geneticSignature[2][T][TA_GC][T] = 0.013000984209;
	
	/* Signature 04 */
	geneticSignature[3][A][CG_AT][A] = 0.036500000000;
	geneticSignature[3][A][CG_AT][C] = 0.030900000000;
	geneticSignature[3][A][CG_AT][G] = 0.018300000000;
	geneticSignature[3][A][CG_AT][T] = 0.024300000000;
	geneticSignature[3][A][CG_GC][A] = 0.009700000000;
	geneticSignature[3][A][CG_GC][C] = 0.005400000000;
	geneticSignature[3][A][CG_GC][G] = 0.003100000000;
	geneticSignature[3][A][CG_GC][T] = 0.005400000000;
	geneticSignature[3][A][CG_TA][A] = 0.012000000000;
	geneticSignature[3][A][CG_TA][C] = 0.007500000000;
	geneticSignature[3][A][CG_TA][G] = 0.002800000000;
	geneticSignature[3][A][CG_TA][T] = 0.005900000000;
	geneticSignature[3][A][TA_AT][A] = 0.004800000000;
	geneticSignature[3][A][TA_AT][C] = 0.003900000000;
	geneticSignature[3][A][TA_AT][G] = 0.010000000000;
	geneticSignature[3][A][TA_AT][T] = 0.003000000000;
	geneticSignature[3][A][TA_CG][A] = 0.008400000000;
	geneticSignature[3][A][TA_CG][C] = 0.002000000000;
	geneticSignature[3][A][TA_CG][G] = 0.008100000000;
	geneticSignature[3][A][TA_CG][T] = 0.003600000000;
	geneticSignature[3][A][TA_GC][A] = 0.000000000000;
	geneticSignature[3][A][TA_GC][C] = 0.000200000000;
	geneticSignature[3][A][TA_GC][G] = 0.001500000000;
	geneticSignature[3][A][TA_GC][T] = 0.000200000000;
	geneticSignature[3][C][CG_AT][A] = 0.046100000000;
	geneticSignature[3][C][CG_AT][C] = 0.061400000000;
	geneticSignature[3][C][CG_AT][G] = 0.008800000000;
	geneticSignature[3][C][CG_AT][T] = 0.043200000000;
	geneticSignature[3][C][CG_GC][A] = 0.010500000000;
	geneticSignature[3][C][CG_GC][C] = 0.009700000000;
	geneticSignature[3][C][CG_GC][G] = 0.006300000000;
	geneticSignature[3][C][CG_GC][T] = 0.009400000000;
	geneticSignature[3][C][CG_TA][A] = 0.021000000000;
	geneticSignature[3][C][CG_TA][C] = 0.014400000000;
	geneticSignature[3][C][CG_TA][G] = 0.007600000000;
	geneticSignature[3][C][CG_TA][T] = 0.020100000000;
	geneticSignature[3][C][TA_AT][A] = 0.007500000000;
	geneticSignature[3][C][TA_AT][C] = 0.011100000000;
	geneticSignature[3][C][TA_AT][G] = 0.034200000000;
	geneticSignature[3][C][TA_AT][T] = 0.011500000000;
	geneticSignature[3][C][TA_CG][A] = 0.005200000000;
	geneticSignature[3][C][TA_CG][C] = 0.002600000000;
	geneticSignature[3][C][TA_CG][G] = 0.010000000000;
	geneticSignature[3][C][TA_CG][T] = 0.005400000000;
	geneticSignature[3][C][TA_GC][A] = 0.000000000000;
	geneticSignature[3][C][TA_GC][C] = 0.001300000000;
	geneticSignature[3][C][TA_GC][G] = 0.004600000000;
	geneticSignature[3][C][TA_GC][T] = 0.001200000000;
	geneticSignature[3][G][CG_AT][A] = 0.037600000000;
	geneticSignature[3][G][CG_AT][C] = 0.039900000000;
	geneticSignature[3][G][CG_AT][G] = 0.022700000000;
	geneticSignature[3][G][CG_AT][T] = 0.025800000000;
	geneticSignature[3][G][CG_GC][A] = 0.007000000000;
	geneticSignature[3][G][CG_GC][C] = 0.009100000000;
	geneticSignature[3][G][CG_GC][G] = 0.006200000000;
	geneticSignature[3][G][CG_GC][T] = 0.006000000000;
	geneticSignature[3][G][CG_TA][A] = 0.008700000000;
	geneticSignature[3][G][CG_TA][C] = 0.008000000000;
	geneticSignature[3][G][CG_TA][G] = 0.002300000000;
	geneticSignature[3][G][CG_TA][T] = 0.008200000000;
	geneticSignature[3][G][TA_AT][A] = 0.006900000000;
	geneticSignature[3][G][TA_AT][C] = 0.005200000000;
	geneticSignature[3][G][TA_AT][G] = 0.013300000000;
	geneticSignature[3][G][TA_AT][T] = 0.004500000000;
	geneticSignature[3][G][TA_CG][A] = 0.006100000000;
	geneticSignature[3][G][TA_CG][C] = 0.001600000000;
	geneticSignature[3][G][TA_CG][G] = 0.004200000000;
	geneticSignature[3][G][TA_CG][T] = 0.002400000000;
	geneticSignature[3][G][TA_GC][A] = 0.000000000000;
	geneticSignature[3][G][TA_GC][C] = 0.000000000000;
	geneticSignature[3][G][TA_GC][G] = 0.001800000000;
	geneticSignature[3][G][TA_GC][T] = 0.000200000000;
	geneticSignature[3][T][CG_AT][A] = 0.033000000000;
	geneticSignature[3][T][CG_AT][C] = 0.053800000000;
	geneticSignature[3][T][CG_AT][G] = 0.010400000000;
	geneticSignature[3][T][CG_AT][T] = 0.037000000000;
	geneticSignature[3][T][CG_GC][A] = 0.003200000000;
	geneticSignature[3][T][CG_GC][C] = 0.010500000000;
	geneticSignature[3][T][CG_GC][G] = 0.003100000000;
	geneticSignature[3][T][CG_GC][T] = 0.005000000000;
	geneticSignature[3][T][CG_TA][A] = 0.003500000000;
	geneticSignature[3][T][CG_TA][C] = 0.007000000000;
	geneticSignature[3][T][CG_TA][G] = 0.001100000000;
	geneticSignature[3][T][CG_TA][T] = 0.007700000000;
	geneticSignature[3][T][TA_AT][A] = 0.004500000000;
	geneticSignature[3][T][TA_AT][C] = 0.004600000000;
	geneticSignature[3][T][TA_AT][G] = 0.008200000000;
	geneticSignature[3][T][TA_AT][T] = 0.004500000000;
	geneticSignature[3][T][TA_CG][A] = 0.002800000000;
	geneticSignature[3][T][TA_CG][C] = 0.001600000000;
	geneticSignature[3][T][TA_CG][G] = 0.003600000000;
	geneticSignature[3][T][TA_CG][T] = 0.002200000000;
	geneticSignature[3][T][TA_GC][A] = 0.000000000000;
	geneticSignature[3][T][TA_GC][C] = 0.000300000000;
	geneticSignature[3][T][TA_GC][G] = 0.003000000000;
	geneticSignature[3][T][TA_GC][T] = 0.001100000000;
	
	/* Signature 05 */
	geneticSignature[4][A][CG_AT][A] = 0.014941547714;
	geneticSignature[4][A][CG_AT][C] = 0.008960917997;
	geneticSignature[4][A][CG_AT][G] = 0.002207846012;
	geneticSignature[4][A][CG_AT][T] = 0.009206905292;
	geneticSignature[4][A][CG_GC][A] = 0.011671021651;
	geneticSignature[4][A][CG_GC][C] = 0.007292088583;
	geneticSignature[4][A][CG_GC][G] = 0.002303839151;
	geneticSignature[4][A][CG_GC][T] = 0.011696245747;
	geneticSignature[4][A][CG_TA][A] = 0.021839187574;
	geneticSignature[4][A][CG_TA][C] = 0.012756105638;
	geneticSignature[4][A][CG_TA][G] = 0.016760177116;
	geneticSignature[4][A][CG_TA][T] = 0.016477954692;
	geneticSignature[4][A][TA_AT][A] = 0.008902904323;
	geneticSignature[4][A][TA_AT][C] = 0.007399202496;
	geneticSignature[4][A][TA_AT][G] = 0.011508051457;
	geneticSignature[4][A][TA_AT][T] = 0.011193623195;
	geneticSignature[4][A][TA_CG][A] = 0.035366735114;
	geneticSignature[4][A][TA_CG][C] = 0.013771102129;
	geneticSignature[4][A][TA_CG][G] = 0.028449051657;
	geneticSignature[4][A][TA_CG][T] = 0.027302974158;
	geneticSignature[4][A][TA_GC][A] = 0.003462151975;
	geneticSignature[4][A][TA_GC][C] = 0.002246592659;
	geneticSignature[4][A][TA_GC][G] = 0.005490216837;
	geneticSignature[4][A][TA_GC][T] = 0.003821226712;
	geneticSignature[4][C][CG_AT][A] = 0.009674904330;
	geneticSignature[4][C][CG_AT][C] = 0.004952300642;
	geneticSignature[4][C][CG_AT][G] = 0.002800627307;
	geneticSignature[4][C][CG_AT][T] = 0.011013465824;
	geneticSignature[4][C][CG_GC][A] = 0.007537523174;
	geneticSignature[4][C][CG_GC][C] = 0.007633226665;
	geneticSignature[4][C][CG_GC][G] = 0.002613760399;
	geneticSignature[4][C][CG_GC][T] = 0.009417097876;
	geneticSignature[4][C][CG_TA][A] = 0.022769209355;
	geneticSignature[4][C][CG_TA][C] = 0.017509476305;
	geneticSignature[4][C][CG_TA][G] = 0.012862237589;
	geneticSignature[4][C][CG_TA][T] = 0.020429513385;
	geneticSignature[4][C][TA_AT][A] = 0.005043163511;
	geneticSignature[4][C][TA_AT][C] = 0.006208843676;
	geneticSignature[4][C][TA_AT][G] = 0.010507568970;
	geneticSignature[4][C][TA_AT][T] = 0.009784640746;
	geneticSignature[4][C][TA_CG][A] = 0.014238629786;
	geneticSignature[4][C][TA_CG][C] = 0.012489500440;
	geneticSignature[4][C][TA_CG][G] = 0.018741631229;
	geneticSignature[4][C][TA_CG][T] = 0.019054082944;
	geneticSignature[4][C][TA_GC][A] = 0.002041648941;
	geneticSignature[4][C][TA_GC][C] = 0.003478502118;
	geneticSignature[4][C][TA_GC][G] = 0.007147456226;
	geneticSignature[4][C][TA_GC][T] = 0.011486811509;
	geneticSignature[4][G][CG_AT][A] = 0.011892168979;
	geneticSignature[4][G][CG_AT][C] = 0.009247857495;
	geneticSignature[4][G][CG_AT][G] = 0.002809188466;
	geneticSignature[4][G][CG_AT][T] = 0.010301267456;
	geneticSignature[4][G][CG_GC][A] = 0.005559423089;
	geneticSignature[4][G][CG_GC][C] = 0.005388801221;
	geneticSignature[4][G][CG_GC][G] = 0.001100589633;
	geneticSignature[4][G][CG_GC][T] = 0.006041247837;
	geneticSignature[4][G][CG_TA][A] = 0.020038258645;
	geneticSignature[4][G][CG_TA][C] = 0.018022312238;
	geneticSignature[4][G][CG_TA][G] = 0.013193817648;
	geneticSignature[4][G][CG_TA][T] = 0.019502915335;
	geneticSignature[4][G][TA_AT][A] = 0.006740387717;
	geneticSignature[4][G][TA_AT][C] = 0.004021596480;
	geneticSignature[4][G][TA_AT][G] = 0.006814352288;
	geneticSignature[4][G][TA_AT][T] = 0.005101032909;
	geneticSignature[4][G][TA_CG][A] = 0.016294982792;
	geneticSignature[4][G][TA_CG][C] = 0.009574560593;
	geneticSignature[4][G][TA_CG][G] = 0.014103929348;
	geneticSignature[4][G][TA_CG][T] = 0.015666874692;
	geneticSignature[4][G][TA_GC][A] = 0.001627664547;
	geneticSignature[4][G][TA_GC][C] = 0.000327734937;
	geneticSignature[4][G][TA_GC][G] = 0.005948879802;
	geneticSignature[4][G][TA_GC][T] = 0.003307466591;
	geneticSignature[4][T][CG_AT][A] = 0.014774016248;
	geneticSignature[4][T][CG_AT][C] = 0.012043464964;
	geneticSignature[4][T][CG_AT][G] = 0.003902362388;
	geneticSignature[4][T][CG_AT][T] = 0.018243395705;
	geneticSignature[4][T][CG_GC][A] = 0.002681056961;
	geneticSignature[4][T][CG_GC][C] = 0.007924048307;
	geneticSignature[4][T][CG_GC][G] = 0.001319075649;
	geneticSignature[4][T][CG_GC][T] = 0.006644595708;
	geneticSignature[4][T][CG_TA][A] = 0.010997560324;
	geneticSignature[4][T][CG_TA][C] = 0.020644964803;
	geneticSignature[4][T][CG_TA][G] = 0.007534489574;
	geneticSignature[4][T][CG_TA][T] = 0.011787461775;
	geneticSignature[4][T][TA_AT][A] = 0.009205637343;
	geneticSignature[4][T][TA_AT][C] = 0.006835344247;
	geneticSignature[4][T][TA_AT][G] = 0.007144208769;
	geneticSignature[4][T][TA_AT][T] = 0.010240850413;
	geneticSignature[4][T][TA_CG][A] = 0.017059640976;
	geneticSignature[4][T][TA_CG][C] = 0.014195709147;
	geneticSignature[4][T][TA_CG][G] = 0.012596501722;
	geneticSignature[4][T][TA_CG][T] = 0.017375139145;
	geneticSignature[4][T][TA_GC][A] = 0.005202874420;
	geneticSignature[4][T][TA_GC][C] = 0.005131607914;
	geneticSignature[4][T][TA_GC][G] = 0.006055254100;
	geneticSignature[4][T][TA_GC][T] = 0.013369935834;
	
	/* Signature 06 */
	geneticSignature[5][A][CG_AT][A] = 0.001700000000;
	geneticSignature[5][A][CG_AT][C] = 0.002800000000;
	geneticSignature[5][A][CG_AT][G] = 0.000500000000;
	geneticSignature[5][A][CG_AT][T] = 0.001900000000;
	geneticSignature[5][A][CG_GC][A] = 0.001300000000;
	geneticSignature[5][A][CG_GC][C] = 0.001200000000;
	geneticSignature[5][A][CG_GC][G] = 0.000000000000;
	geneticSignature[5][A][CG_GC][T] = 0.001800000000;
	geneticSignature[5][A][CG_TA][A] = 0.031200000000;
	geneticSignature[5][A][CG_TA][C] = 0.016300000000;
	geneticSignature[5][A][CG_TA][G] = 0.090800000000;
	geneticSignature[5][A][CG_TA][T] = 0.014900000000;
	geneticSignature[5][A][TA_AT][A] = 0.000600000000;
	geneticSignature[5][A][TA_AT][C] = 0.003300000000;
	geneticSignature[5][A][TA_AT][G] = 0.000000000000;
	geneticSignature[5][A][TA_AT][T] = 0.005300000000;
	geneticSignature[5][A][TA_CG][A] = 0.007500000000;
	geneticSignature[5][A][TA_CG][C] = 0.005600000000;
	geneticSignature[5][A][TA_CG][G] = 0.021700000000;
	geneticSignature[5][A][TA_CG][T] = 0.002300000000;
	geneticSignature[5][A][TA_GC][A] = 0.000000000000;
	geneticSignature[5][A][TA_GC][C] = 0.001700000000;
	geneticSignature[5][A][TA_GC][G] = 0.000700000000;
	geneticSignature[5][A][TA_GC][T] = 0.002900000000;
	geneticSignature[5][C][CG_AT][A] = 0.010100000000;
	geneticSignature[5][C][CG_AT][C] = 0.024100000000;
	geneticSignature[5][C][CG_AT][G] = 0.009100000000;
	geneticSignature[5][C][CG_AT][T] = 0.057100000000;
	geneticSignature[5][C][CG_GC][A] = 0.000000000000;
	geneticSignature[5][C][CG_GC][C] = 0.000000000000;
	geneticSignature[5][C][CG_GC][G] = 0.000000000000;
	geneticSignature[5][C][CG_GC][T] = 0.000200000000;
	geneticSignature[5][C][CG_TA][A] = 0.008500000000;
	geneticSignature[5][C][CG_TA][C] = 0.009900000000;
	geneticSignature[5][C][CG_TA][G] = 0.090100000000;
	geneticSignature[5][C][CG_TA][T] = 0.008700000000;
	geneticSignature[5][C][TA_AT][A] = 0.000100000000;
	geneticSignature[5][C][TA_AT][C] = 0.002600000000;
	geneticSignature[5][C][TA_AT][G] = 0.000800000000;
	geneticSignature[5][C][TA_AT][T] = 0.001100000000;
	geneticSignature[5][C][TA_CG][A] = 0.006200000000;
	geneticSignature[5][C][TA_CG][C] = 0.004000000000;
	geneticSignature[5][C][TA_CG][G] = 0.027000000000;
	geneticSignature[5][C][TA_CG][T] = 0.003300000000;
	geneticSignature[5][C][TA_GC][A] = 0.000100000000;
	geneticSignature[5][C][TA_GC][C] = 0.004000000000;
	geneticSignature[5][C][TA_GC][G] = 0.005000000000;
	geneticSignature[5][C][TA_GC][T] = 0.008600000000;
	geneticSignature[5][G][CG_AT][A] = 0.002400000000;
	geneticSignature[5][G][CG_AT][C] = 0.005800000000;
	geneticSignature[5][G][CG_AT][G] = 0.002100000000;
	geneticSignature[5][G][CG_AT][T] = 0.008700000000;
	geneticSignature[5][G][CG_GC][A] = 0.000000000000;
	geneticSignature[5][G][CG_GC][C] = 0.003000000000;
	geneticSignature[5][G][CG_GC][G] = 0.000000000000;
	geneticSignature[5][G][CG_GC][T] = 0.001700000000;
	geneticSignature[5][G][CG_TA][A] = 0.065300000000;
	geneticSignature[5][G][CG_TA][C] = 0.077300000000;
	geneticSignature[5][G][CG_TA][G] = 0.133900000000;
	geneticSignature[5][G][CG_TA][T] = 0.052400000000;
	geneticSignature[5][G][TA_AT][A] = 0.000000000000;
	geneticSignature[5][G][TA_AT][C] = 0.002800000000;
	geneticSignature[5][G][TA_AT][G] = 0.000600000000;
	geneticSignature[5][G][TA_AT][T] = 0.002100000000;
	geneticSignature[5][G][TA_CG][A] = 0.012200000000;
	geneticSignature[5][G][TA_CG][C] = 0.005900000000;
	geneticSignature[5][G][TA_CG][G] = 0.011500000000;
	geneticSignature[5][G][TA_CG][T] = 0.004200000000;
	geneticSignature[5][G][TA_GC][A] = 0.000000000000;
	geneticSignature[5][G][TA_GC][C] = 0.001600000000;
	geneticSignature[5][G][TA_GC][G] = 0.001000000000;
	geneticSignature[5][G][TA_GC][T] = 0.003500000000;
	geneticSignature[5][T][CG_AT][A] = 0.001700000000;
	geneticSignature[5][T][CG_AT][C] = 0.002900000000;
	geneticSignature[5][T][CG_AT][G] = 0.001100000000;
	geneticSignature[5][T][CG_AT][T] = 0.005800000000;
	geneticSignature[5][T][CG_GC][A] = 0.000000000000;
	geneticSignature[5][T][CG_GC][C] = 0.000200000000;
	geneticSignature[5][T][CG_GC][G] = 0.000000000000;
	geneticSignature[5][T][CG_GC][T] = 0.000100000000;
	geneticSignature[5][T][CG_TA][A] = 0.007400000000;
	geneticSignature[5][T][CG_TA][C] = 0.006700000000;
	geneticSignature[5][T][CG_TA][G] = 0.039100000000;
	geneticSignature[5][T][CG_TA][T] = 0.004700000000;
	geneticSignature[5][T][TA_AT][A] = 0.000200000000;
	geneticSignature[5][T][TA_AT][C] = 0.000800000000;
	geneticSignature[5][T][TA_AT][G] = 0.000000000000;
	geneticSignature[5][T][TA_AT][T] = 0.000700000000;
	geneticSignature[5][T][TA_CG][A] = 0.005900000000;
	geneticSignature[5][T][TA_CG][C] = 0.003500000000;
	geneticSignature[5][T][TA_CG][G] = 0.010600000000;
	geneticSignature[5][T][TA_CG][T] = 0.002900000000;
	geneticSignature[5][T][TA_GC][A] = 0.000900000000;
	geneticSignature[5][T][TA_GC][C] = 0.001900000000;
	geneticSignature[5][T][TA_GC][G] = 0.001100000000;
	geneticSignature[5][T][TA_GC][T] = 0.007200000000;
	
	/* Signature 07 */
	geneticSignature[6][A][CG_AT][A] = 0.000400000000;
	geneticSignature[6][A][CG_AT][C] = 0.000500000000;
	geneticSignature[6][A][CG_AT][G] = 0.000000000000;
	geneticSignature[6][A][CG_AT][T] = 0.000400000000;
	geneticSignature[6][A][CG_GC][A] = 0.000000000000;
	geneticSignature[6][A][CG_GC][C] = 0.000000000000;
	geneticSignature[6][A][CG_GC][G] = 0.000000000000;
	geneticSignature[6][A][CG_GC][T] = 0.000100000000;
	geneticSignature[6][A][CG_TA][A] = 0.000000000000;
	geneticSignature[6][A][CG_TA][C] = 0.019700000000;
	geneticSignature[6][A][CG_TA][G] = 0.000100000000;
	geneticSignature[6][A][CG_TA][T] = 0.004300000000;
	geneticSignature[6][A][TA_AT][A] = 0.001000000000;
	geneticSignature[6][A][TA_AT][C] = 0.000800000000;
	geneticSignature[6][A][TA_AT][G] = 0.000900000000;
	geneticSignature[6][A][TA_AT][T] = 0.003500000000;
	geneticSignature[6][A][TA_CG][A] = 0.000500000000;
	geneticSignature[6][A][TA_CG][C] = 0.000100000000;
	geneticSignature[6][A][TA_CG][G] = 0.000700000000;
	geneticSignature[6][A][TA_CG][T] = 0.001100000000;
	geneticSignature[6][A][TA_GC][A] = 0.000000000000;
	geneticSignature[6][A][TA_GC][C] = 0.000000000000;
	geneticSignature[6][A][TA_GC][G] = 0.000900000000;
	geneticSignature[6][A][TA_GC][T] = 0.000000000000;
	geneticSignature[6][C][CG_AT][A] = 0.001200000000;
	geneticSignature[6][C][CG_AT][C] = 0.000600000000;
	geneticSignature[6][C][CG_AT][G] = 0.000000000000;
	geneticSignature[6][C][CG_AT][T] = 0.001300000000;
	geneticSignature[6][C][CG_GC][A] = 0.000100000000;
	geneticSignature[6][C][CG_GC][C] = 0.000400000000;
	geneticSignature[6][C][CG_GC][G] = 0.000600000000;
	geneticSignature[6][C][CG_GC][T] = 0.000300000000;
	geneticSignature[6][C][CG_TA][A] = 0.075400000000;
	geneticSignature[6][C][CG_TA][C] = 0.100700000000;
	geneticSignature[6][C][CG_TA][G] = 0.020800000000;
	geneticSignature[6][C][CG_TA][T] = 0.078800000000;
	geneticSignature[6][C][TA_AT][A] = 0.000000000000;
	geneticSignature[6][C][TA_AT][C] = 0.001400000000;
	geneticSignature[6][C][TA_AT][G] = 0.000700000000;
	geneticSignature[6][C][TA_AT][T] = 0.001800000000;
	geneticSignature[6][C][TA_CG][A] = 0.001000000000;
	geneticSignature[6][C][TA_CG][C] = 0.000800000000;
	geneticSignature[6][C][TA_CG][G] = 0.001000000000;
	geneticSignature[6][C][TA_CG][T] = 0.004500000000;
	geneticSignature[6][C][TA_GC][A] = 0.000000000000;
	geneticSignature[6][C][TA_GC][C] = 0.000800000000;
	geneticSignature[6][C][TA_GC][G] = 0.000900000000;
	geneticSignature[6][C][TA_GC][T] = 0.001300000000;
	geneticSignature[6][G][CG_AT][A] = 0.000300000000;
	geneticSignature[6][G][CG_AT][C] = 0.000100000000;
	geneticSignature[6][G][CG_AT][G] = 0.000000000000;
	geneticSignature[6][G][CG_AT][T] = 0.000100000000;
	geneticSignature[6][G][CG_GC][A] = 0.000000000000;
	geneticSignature[6][G][CG_GC][C] = 0.000400000000;
	geneticSignature[6][G][CG_GC][G] = 0.000000000000;
	geneticSignature[6][G][CG_GC][T] = 0.000000000000;
	geneticSignature[6][G][CG_TA][A] = 0.000000000000;
	geneticSignature[6][G][CG_TA][C] = 0.021000000000;
	geneticSignature[6][G][CG_TA][G] = 0.000200000000;
	geneticSignature[6][G][CG_TA][T] = 0.016100000000;
	geneticSignature[6][G][TA_AT][A] = 0.000000000000;
	geneticSignature[6][G][TA_AT][C] = 0.000000000000;
	geneticSignature[6][G][TA_AT][G] = 0.000600000000;
	geneticSignature[6][G][TA_AT][T] = 0.001000000000;
	geneticSignature[6][G][TA_CG][A] = 0.000200000000;
	geneticSignature[6][G][TA_CG][C] = 0.000100000000;
	geneticSignature[6][G][TA_CG][G] = 0.000300000000;
	geneticSignature[6][G][TA_CG][T] = 0.008100000000;
	geneticSignature[6][G][TA_GC][A] = 0.000000000000;
	geneticSignature[6][G][TA_GC][C] = 0.000000000000;
	geneticSignature[6][G][TA_GC][G] = 0.001700000000;
	geneticSignature[6][G][TA_GC][T] = 0.000900000000;
	geneticSignature[6][T][CG_AT][A] = 0.001000000000;
	geneticSignature[6][T][CG_AT][C] = 0.002000000000;
	geneticSignature[6][T][CG_AT][G] = 0.000200000000;
	geneticSignature[6][T][CG_AT][T] = 0.001300000000;
	geneticSignature[6][T][CG_GC][A] = 0.000200000000;
	geneticSignature[6][T][CG_GC][C] = 0.001000000000;
	geneticSignature[6][T][CG_GC][G] = 0.000300000000;
	geneticSignature[6][T][CG_GC][T] = 0.000700000000;
	geneticSignature[6][T][CG_TA][A] = 0.120200000000;
	geneticSignature[6][T][CG_TA][C] = 0.288700000000;
	geneticSignature[6][T][CG_TA][G] = 0.099200000000;
	geneticSignature[6][T][CG_TA][T] = 0.084400000000;
	geneticSignature[6][T][TA_AT][A] = 0.001000000000;
	geneticSignature[6][T][TA_AT][C] = 0.001500000000;
	geneticSignature[6][T][TA_AT][G] = 0.001000000000;
	geneticSignature[6][T][TA_AT][T] = 0.005000000000;
	geneticSignature[6][T][TA_CG][A] = 0.002300000000;
	geneticSignature[6][T][TA_CG][C] = 0.001800000000;
	geneticSignature[6][T][TA_CG][G] = 0.001900000000;
	geneticSignature[6][T][TA_CG][T] = 0.002400000000;
	geneticSignature[6][T][TA_GC][A] = 0.000000000000;
	geneticSignature[6][T][TA_GC][C] = 0.001000000000;
	geneticSignature[6][T][TA_GC][G] = 0.001000000000;
	geneticSignature[6][T][TA_GC][T] = 0.001400000000;
	
	/* Signature 08 */
	geneticSignature[7][A][CG_AT][A] = 0.036718003777;
	geneticSignature[7][A][CG_AT][C] = 0.033245722246;
	geneticSignature[7][A][CG_AT][G] = 0.002525311256;
	geneticSignature[7][A][CG_AT][T] = 0.033598549516;
	geneticSignature[7][A][CG_GC][A] = 0.008356844806;
	geneticSignature[7][A][CG_GC][C] = 0.004306380304;
	geneticSignature[7][A][CG_GC][G] = 0.000584415303;
	geneticSignature[7][A][CG_GC][T] = 0.008634906912;
	geneticSignature[7][A][CG_TA][A] = 0.018066687156;
	geneticSignature[7][A][CG_TA][C] = 0.005650015029;
	geneticSignature[7][A][CG_TA][G] = 0.019265105465;
	geneticSignature[7][A][CG_TA][T] = 0.020805967497;
	geneticSignature[7][A][TA_AT][A] = 0.013365082811;
	geneticSignature[7][A][TA_AT][C] = 0.012431202077;
	geneticSignature[7][A][TA_AT][G] = 0.014036657067;
	geneticSignature[7][A][TA_AT][T] = 0.024109916596;
	geneticSignature[7][A][TA_CG][A] = 0.016206510101;
	geneticSignature[7][A][TA_CG][C] = 0.007787802820;
	geneticSignature[7][A][TA_CG][G] = 0.009852583553;
	geneticSignature[7][A][TA_CG][T] = 0.021829463826;
	geneticSignature[7][A][TA_GC][A] = 0.004219719284;
	geneticSignature[7][A][TA_GC][C] = 0.000793671329;
	geneticSignature[7][A][TA_GC][G] = 0.006865800374;
	geneticSignature[7][A][TA_GC][T] = 0.002939922259;
	geneticSignature[7][C][CG_AT][A] = 0.031723756590;
	geneticSignature[7][C][CG_AT][C] = 0.025505407135;
	geneticSignature[7][C][CG_AT][G] = 0.001159624303;
	geneticSignature[7][C][CG_AT][T] = 0.028791172971;
	geneticSignature[7][C][CG_GC][A] = 0.006619077216;
	geneticSignature[7][C][CG_GC][C] = 0.006077702895;
	geneticSignature[7][C][CG_GC][G] = 0.000656033433;
	geneticSignature[7][C][CG_GC][T] = 0.007805026957;
	geneticSignature[7][C][CG_TA][A] = 0.004865810021;
	geneticSignature[7][C][CG_TA][C] = 0.003980150431;
	geneticSignature[7][C][CG_TA][G] = 0.008338639182;
	geneticSignature[7][C][CG_TA][T] = 0.018843627434;
	geneticSignature[7][C][TA_AT][A] = 0.012024217522;
	geneticSignature[7][C][TA_AT][C] = 0.017881092423;
	geneticSignature[7][C][TA_AT][G] = 0.016356774533;
	geneticSignature[7][C][TA_AT][T] = 0.026247801917;
	geneticSignature[7][C][TA_CG][A] = 0.005173842417;
	geneticSignature[7][C][TA_CG][C] = 0.010936893768;
	geneticSignature[7][C][TA_CG][G] = 0.005657773602;
	geneticSignature[7][C][TA_CG][T] = 0.011120389322;
	geneticSignature[7][C][TA_GC][A] = 0.002424050552;
	geneticSignature[7][C][TA_GC][C] = 0.002096210616;
	geneticSignature[7][C][TA_GC][G] = 0.006604046294;
	geneticSignature[7][C][TA_GC][T] = 0.004866713859;
	geneticSignature[7][G][CG_AT][A] = 0.023682328869;
	geneticSignature[7][G][CG_AT][C] = 0.015821896445;
	geneticSignature[7][G][CG_AT][G] = 0.000850913754;
	geneticSignature[7][G][CG_AT][T] = 0.021061235802;
	geneticSignature[7][G][CG_GC][A] = 0.003724567946;
	geneticSignature[7][G][CG_GC][C] = 0.003046596953;
	geneticSignature[7][G][CG_GC][G] = 0.000321212793;
	geneticSignature[7][G][CG_GC][T] = 0.005775663598;
	geneticSignature[7][G][CG_TA][A] = 0.002261262686;
	geneticSignature[7][G][CG_TA][C] = 0.001616649187;
	geneticSignature[7][G][CG_TA][G] = 0.011606711600;
	geneticSignature[7][G][CG_TA][T] = 0.006284928996;
	geneticSignature[7][G][TA_AT][A] = 0.008139178608;
	geneticSignature[7][G][TA_AT][C] = 0.007910080318;
	geneticSignature[7][G][TA_AT][G] = 0.009057263056;
	geneticSignature[7][G][TA_AT][T] = 0.017812238647;
	geneticSignature[7][G][TA_CG][A] = 0.005720778549;
	geneticSignature[7][G][TA_CG][C] = 0.005181051502;
	geneticSignature[7][G][TA_CG][G] = 0.005040707471;
	geneticSignature[7][G][TA_CG][T] = 0.008488220258;
	geneticSignature[7][G][TA_GC][A] = 0.000974578665;
	geneticSignature[7][G][TA_GC][C] = 0.000524821555;
	geneticSignature[7][G][TA_GC][G] = 0.006087753467;
	geneticSignature[7][G][TA_GC][T] = 0.005427433785;
	geneticSignature[7][T][CG_AT][A] = 0.027032383039;
	geneticSignature[7][T][CG_AT][C] = 0.018089773290;
	geneticSignature[7][T][CG_AT][G] = 0.001694875197;
	geneticSignature[7][T][CG_AT][T] = 0.038141330868;
	geneticSignature[7][T][CG_GC][A] = 0.004117878837;
	geneticSignature[7][T][CG_GC][C] = 0.003799649592;
	geneticSignature[7][T][CG_GC][G] = 0.000025653018;
	geneticSignature[7][T][CG_GC][T] = 0.006247553738;
	geneticSignature[7][T][CG_TA][A] = 0.007180668540;
	geneticSignature[7][T][CG_TA][C] = 0.004061032938;
	geneticSignature[7][T][CG_TA][G] = 0.005535121520;
	geneticSignature[7][T][CG_TA][T] = 0.012209070497;
	geneticSignature[7][T][TA_AT][A] = 0.015139996236;
	geneticSignature[7][T][TA_AT][C] = 0.012093554606;
	geneticSignature[7][T][TA_AT][G] = 0.008362546590;
	geneticSignature[7][T][TA_AT][T] = 0.027653296254;
	geneticSignature[7][T][TA_CG][A] = 0.004901072379;
	geneticSignature[7][T][TA_CG][C] = 0.006081011299;
	geneticSignature[7][T][TA_CG][G] = 0.001712484699;
	geneticSignature[7][T][TA_CG][T] = 0.010003441830;
	geneticSignature[7][T][TA_GC][A] = 0.001743221362;
	geneticSignature[7][T][TA_GC][C] = 0.002549838329;
	geneticSignature[7][T][TA_GC][G] = 0.006030395185;
	geneticSignature[7][T][TA_GC][T] = 0.007223998893;
	
	/* Signature 09 */
	geneticSignature[8][A][CG_AT][A] = 0.012000000000;
	geneticSignature[8][A][CG_AT][C] = 0.006700000000;
	geneticSignature[8][A][CG_AT][G] = 0.000500000000;
	geneticSignature[8][A][CG_AT][T] = 0.006800000000;
	geneticSignature[8][A][CG_GC][A] = 0.004800000000;
	geneticSignature[8][A][CG_GC][C] = 0.002300000000;
	geneticSignature[8][A][CG_GC][G] = 0.000000000000;
	geneticSignature[8][A][CG_GC][T] = 0.003800000000;
	geneticSignature[8][A][CG_TA][A] = 0.009300000000;
	geneticSignature[8][A][CG_TA][C] = 0.005600000000;
	geneticSignature[8][A][CG_TA][G] = 0.012500000000;
	geneticSignature[8][A][CG_TA][T] = 0.007600000000;
	geneticSignature[8][A][TA_AT][A] = 0.012100000000;
	geneticSignature[8][A][TA_AT][C] = 0.004200000000;
	geneticSignature[8][A][TA_AT][G] = 0.006800000000;
	geneticSignature[8][A][TA_AT][T] = 0.018500000000;
	geneticSignature[8][A][TA_CG][A] = 0.025200000000;
	geneticSignature[8][A][TA_CG][C] = 0.010500000000;
	geneticSignature[8][A][TA_CG][G] = 0.017600000000;
	geneticSignature[8][A][TA_CG][T] = 0.024700000000;
	geneticSignature[8][A][TA_GC][A] = 0.033500000000;
	geneticSignature[8][A][TA_GC][C] = 0.005100000000;
	geneticSignature[8][A][TA_GC][G] = 0.005200000000;
	geneticSignature[8][A][TA_GC][T] = 0.019300000000;
	geneticSignature[8][C][CG_AT][A] = 0.009800000000;
	geneticSignature[8][C][CG_AT][C] = 0.005700000000;
	geneticSignature[8][C][CG_AT][G] = 0.000000000000;
	geneticSignature[8][C][CG_AT][T] = 0.009100000000;
	geneticSignature[8][C][CG_GC][A] = 0.001800000000;
	geneticSignature[8][C][CG_GC][C] = 0.002000000000;
	geneticSignature[8][C][CG_GC][G] = 0.000000000000;
	geneticSignature[8][C][CG_GC][T] = 0.003900000000;
	geneticSignature[8][C][CG_TA][A] = 0.009800000000;
	geneticSignature[8][C][CG_TA][C] = 0.006900000000;
	geneticSignature[8][C][CG_TA][G] = 0.007600000000;
	geneticSignature[8][C][CG_TA][T] = 0.009700000000;
	geneticSignature[8][C][TA_AT][A] = 0.005500000000;
	geneticSignature[8][C][TA_AT][C] = 0.004900000000;
	geneticSignature[8][C][TA_AT][G] = 0.005100000000;
	geneticSignature[8][C][TA_AT][T] = 0.006900000000;
	geneticSignature[8][C][TA_CG][A] = 0.015400000000;
	geneticSignature[8][C][TA_CG][C] = 0.011800000000;
	geneticSignature[8][C][TA_CG][G] = 0.015400000000;
	geneticSignature[8][C][TA_CG][T] = 0.027500000000;
	geneticSignature[8][C][TA_GC][A] = 0.021600000000;
	geneticSignature[8][C][TA_GC][C] = 0.006400000000;
	geneticSignature[8][C][TA_GC][G] = 0.012600000000;
	geneticSignature[8][C][TA_GC][T] = 0.050900000000;
	geneticSignature[8][G][CG_AT][A] = 0.011800000000;
	geneticSignature[8][G][CG_AT][C] = 0.009200000000;
	geneticSignature[8][G][CG_AT][G] = 0.000000000000;
	geneticSignature[8][G][CG_AT][T] = 0.008500000000;
	geneticSignature[8][G][CG_GC][A] = 0.001100000000;
	geneticSignature[8][G][CG_GC][C] = 0.002900000000;
	geneticSignature[8][G][CG_GC][G] = 0.000000000000;
	geneticSignature[8][G][CG_GC][T] = 0.004400000000;
	geneticSignature[8][G][CG_TA][A] = 0.006200000000;
	geneticSignature[8][G][CG_TA][C] = 0.006900000000;
	geneticSignature[8][G][CG_TA][G] = 0.008800000000;
	geneticSignature[8][G][CG_TA][T] = 0.010100000000;
	geneticSignature[8][G][TA_AT][A] = 0.003000000000;
	geneticSignature[8][G][TA_AT][C] = 0.002900000000;
	geneticSignature[8][G][TA_AT][G] = 0.002800000000;
	geneticSignature[8][G][TA_AT][T] = 0.003600000000;
	geneticSignature[8][G][TA_CG][A] = 0.009100000000;
	geneticSignature[8][G][TA_CG][C] = 0.009700000000;
	geneticSignature[8][G][TA_CG][G] = 0.009400000000;
	geneticSignature[8][G][TA_CG][T] = 0.012600000000;
	geneticSignature[8][G][TA_GC][A] = 0.007200000000;
	geneticSignature[8][G][TA_GC][C] = 0.000600000000;
	geneticSignature[8][G][TA_GC][G] = 0.005000000000;
	geneticSignature[8][G][TA_GC][T] = 0.018500000000;
	geneticSignature[8][T][CG_AT][A] = 0.022200000000;
	geneticSignature[8][T][CG_AT][C] = 0.004300000000;
	geneticSignature[8][T][CG_AT][G] = 0.000000000000;
	geneticSignature[8][T][CG_AT][T] = 0.032200000000;
	geneticSignature[8][T][CG_GC][A] = 0.003300000000;
	geneticSignature[8][T][CG_GC][C] = 0.002500000000;
	geneticSignature[8][T][CG_GC][G] = 0.000000000000;
	geneticSignature[8][T][CG_GC][T] = 0.004900000000;
	geneticSignature[8][T][CG_TA][A] = 0.005000000000;
	geneticSignature[8][T][CG_TA][C] = 0.008400000000;
	geneticSignature[8][T][CG_TA][G] = 0.004700000000;
	geneticSignature[8][T][CG_TA][T] = 0.009600000000;
	geneticSignature[8][T][TA_AT][A] = 0.021500000000;
	geneticSignature[8][T][TA_AT][C] = 0.002700000000;
	geneticSignature[8][T][TA_AT][G] = 0.014000000000;
	geneticSignature[8][T][TA_AT][T] = 0.013900000000;
	geneticSignature[8][T][TA_CG][A] = 0.015600000000;
	geneticSignature[8][T][TA_CG][C] = 0.013700000000;
	geneticSignature[8][T][TA_CG][G] = 0.009800000000;
	geneticSignature[8][T][TA_CG][T] = 0.030900000000;
	geneticSignature[8][T][TA_GC][A] = 0.050200000000;
	geneticSignature[8][T][TA_GC][C] = 0.008100000000;
	geneticSignature[8][T][TA_GC][G] = 0.008800000000;
	geneticSignature[8][T][TA_GC][T] = 0.054500000000;
	
	/* Signature 10 */
	geneticSignature[9][A][CG_AT][A] = 0.000700000000;
	geneticSignature[9][A][CG_AT][C] = 0.001000000000;
	geneticSignature[9][A][CG_AT][G] = 0.000300000000;
	geneticSignature[9][A][CG_AT][T] = 0.009200000000;
	geneticSignature[9][A][CG_GC][A] = 0.000500000000;
	geneticSignature[9][A][CG_GC][C] = 0.000300000000;
	geneticSignature[9][A][CG_GC][G] = 0.000000000000;
	geneticSignature[9][A][CG_GC][T] = 0.000200000000;
	geneticSignature[9][A][CG_TA][A] = 0.000000000000;
	geneticSignature[9][A][CG_TA][C] = 0.003200000000;
	geneticSignature[9][A][CG_TA][G] = 0.012600000000;
	geneticSignature[9][A][CG_TA][T] = 0.004700000000;
	geneticSignature[9][A][TA_AT][A] = 0.000000000000;
	geneticSignature[9][A][TA_AT][C] = 0.000200000000;
	geneticSignature[9][A][TA_AT][G] = 0.000000000000;
	geneticSignature[9][A][TA_AT][T] = 0.001200000000;
	geneticSignature[9][A][TA_CG][A] = 0.003100000000;
	geneticSignature[9][A][TA_CG][C] = 0.005200000000;
	geneticSignature[9][A][TA_CG][G] = 0.002600000000;
	geneticSignature[9][A][TA_CG][T] = 0.004000000000;
	geneticSignature[9][A][TA_GC][A] = 0.000000000000;
	geneticSignature[9][A][TA_GC][C] = 0.004000000000;
	geneticSignature[9][A][TA_GC][G] = 0.001500000000;
	geneticSignature[9][A][TA_GC][T] = 0.013700000000;
	geneticSignature[9][C][CG_AT][A] = 0.003100000000;
	geneticSignature[9][C][CG_AT][C] = 0.000900000000;
	geneticSignature[9][C][CG_AT][G] = 0.000700000000;
	geneticSignature[9][C][CG_AT][T] = 0.016000000000;
	geneticSignature[9][C][CG_GC][A] = 0.000000000000;
	geneticSignature[9][C][CG_GC][C] = 0.000000000000;
	geneticSignature[9][C][CG_GC][G] = 0.000000000000;
	geneticSignature[9][C][CG_GC][T] = 0.000000000000;
	geneticSignature[9][C][CG_TA][A] = 0.001200000000;
	geneticSignature[9][C][CG_TA][C] = 0.002400000000;
	geneticSignature[9][C][CG_TA][G] = 0.010900000000;
	geneticSignature[9][C][CG_TA][T] = 0.004300000000;
	geneticSignature[9][C][TA_AT][A] = 0.000000000000;
	geneticSignature[9][C][TA_AT][C] = 0.000100000000;
	geneticSignature[9][C][TA_AT][G] = 0.000300000000;
	geneticSignature[9][C][TA_AT][T] = 0.000900000000;
	geneticSignature[9][C][TA_CG][A] = 0.000500000000;
	geneticSignature[9][C][TA_CG][C] = 0.001900000000;
	geneticSignature[9][C][TA_CG][G] = 0.001500000000;
	geneticSignature[9][C][TA_CG][T] = 0.002000000000;
	geneticSignature[9][C][TA_GC][A] = 0.002200000000;
	geneticSignature[9][C][TA_GC][C] = 0.001800000000;
	geneticSignature[9][C][TA_GC][G] = 0.003700000000;
	geneticSignature[9][C][TA_GC][T] = 0.018200000000;
	geneticSignature[9][G][CG_AT][A] = 0.001400000000;
	geneticSignature[9][G][CG_AT][C] = 0.002200000000;
	geneticSignature[9][G][CG_AT][G] = 0.000200000000;
	geneticSignature[9][G][CG_AT][T] = 0.008800000000;
	geneticSignature[9][G][CG_GC][A] = 0.000000000000;
	geneticSignature[9][G][CG_GC][C] = 0.000200000000;
	geneticSignature[9][G][CG_GC][G] = 0.000000000000;
	geneticSignature[9][G][CG_GC][T] = 0.000400000000;
	geneticSignature[9][G][CG_TA][A] = 0.000000000000;
	geneticSignature[9][G][CG_TA][C] = 0.013400000000;
	geneticSignature[9][G][CG_TA][G] = 0.027000000000;
	geneticSignature[9][G][CG_TA][T] = 0.015200000000;
	geneticSignature[9][G][TA_AT][A] = 0.000000000000;
	geneticSignature[9][G][TA_AT][C] = 0.000100000000;
	geneticSignature[9][G][TA_AT][G] = 0.000000000000;
	geneticSignature[9][G][TA_AT][T] = 0.000400000000;
	geneticSignature[9][G][TA_CG][A] = 0.006400000000;
	geneticSignature[9][G][TA_CG][C] = 0.010100000000;
	geneticSignature[9][G][TA_CG][G] = 0.005400000000;
	geneticSignature[9][G][TA_CG][T] = 0.012400000000;
	geneticSignature[9][G][TA_GC][A] = 0.000000000000;
	geneticSignature[9][G][TA_GC][C] = 0.002000000000;
	geneticSignature[9][G][TA_GC][G] = 0.000900000000;
	geneticSignature[9][G][TA_GC][T] = 0.003000000000;
	geneticSignature[9][T][CG_AT][A] = 0.037400000000;
	geneticSignature[9][T][CG_AT][C] = 0.010300000000;
	geneticSignature[9][T][CG_AT][G] = 0.003100000000;
	geneticSignature[9][T][CG_AT][T] = 0.308300000000;
	geneticSignature[9][T][CG_GC][A] = 0.000000000000;
	geneticSignature[9][T][CG_GC][C] = 0.000000000000;
	geneticSignature[9][T][CG_GC][G] = 0.000000000000;
	geneticSignature[9][T][CG_GC][T] = 0.000100000000;
	geneticSignature[9][T][CG_TA][A] = 0.003700000000;
	geneticSignature[9][T][CG_TA][C] = 0.021100000000;
	geneticSignature[9][T][CG_TA][G] = 0.214100000000;
	geneticSignature[9][T][CG_TA][T] = 0.039200000000;
	geneticSignature[9][T][TA_AT][A] = 0.000000000000;
	geneticSignature[9][T][TA_AT][C] = 0.000800000000;
	geneticSignature[9][T][TA_AT][G] = 0.000000000000;
	geneticSignature[9][T][TA_AT][T] = 0.002800000000;
	geneticSignature[9][T][TA_CG][A] = 0.003000000000;
	geneticSignature[9][T][TA_CG][C] = 0.009700000000;
	geneticSignature[9][T][TA_CG][G] = 0.006500000000;
	geneticSignature[9][T][TA_CG][T] = 0.009900000000;
	geneticSignature[9][T][TA_GC][A] = 0.005000000000;
	geneticSignature[9][T][TA_GC][C] = 0.009200000000;
	geneticSignature[9][T][TA_GC][G] = 0.002200000000;
	geneticSignature[9][T][TA_GC][T] = 0.063300000000;
	
	/* Signature 11 */
	geneticSignature[10][A][CG_AT][A] = 0.000200000000;
	geneticSignature[10][A][CG_AT][C] = 0.001000000000;
	geneticSignature[10][A][CG_AT][G] = 0.000000000000;
	geneticSignature[10][A][CG_AT][T] = 0.000200000000;
	geneticSignature[10][A][CG_GC][A] = 0.000700000000;
	geneticSignature[10][A][CG_GC][C] = 0.000300000000;
	geneticSignature[10][A][CG_GC][G] = 0.000000000000;
	geneticSignature[10][A][CG_GC][T] = 0.000900000000;
	geneticSignature[10][A][CG_TA][A] = 0.022500000000;
	geneticSignature[10][A][CG_TA][C] = 0.109900000000;
	geneticSignature[10][A][CG_TA][G] = 0.007200000000;
	geneticSignature[10][A][CG_TA][T] = 0.063900000000;
	geneticSignature[10][A][TA_AT][A] = 0.000200000000;
	geneticSignature[10][A][TA_AT][C] = 0.000100000000;
	geneticSignature[10][A][TA_AT][G] = 0.000700000000;
	geneticSignature[10][A][TA_AT][T] = 0.000300000000;
	geneticSignature[10][A][TA_CG][A] = 0.000600000000;
	geneticSignature[10][A][TA_CG][C] = 0.001500000000;
	geneticSignature[10][A][TA_CG][G] = 0.000800000000;
	geneticSignature[10][A][TA_CG][T] = 0.000300000000;
	geneticSignature[10][A][TA_GC][A] = 0.000000000000;
	geneticSignature[10][A][TA_GC][C] = 0.000000000000;
	geneticSignature[10][A][TA_GC][G] = 0.000100000000;
	geneticSignature[10][A][TA_GC][T] = 0.000000000000;
	geneticSignature[10][C][CG_AT][A] = 0.000700000000;
	geneticSignature[10][C][CG_AT][C] = 0.001700000000;
	geneticSignature[10][C][CG_AT][G] = 0.001000000000;
	geneticSignature[10][C][CG_AT][T] = 0.001400000000;
	geneticSignature[10][C][CG_GC][A] = 0.000000000000;
	geneticSignature[10][C][CG_GC][C] = 0.000200000000;
	geneticSignature[10][C][CG_GC][G] = 0.000800000000;
	geneticSignature[10][C][CG_GC][T] = 0.000200000000;
	geneticSignature[10][C][CG_TA][A] = 0.031000000000;
	geneticSignature[10][C][CG_TA][C] = 0.151800000000;
	geneticSignature[10][C][CG_TA][G] = 0.013500000000;
	geneticSignature[10][C][CG_TA][T] = 0.081600000000;
	geneticSignature[10][C][TA_AT][A] = 0.000400000000;
	geneticSignature[10][C][TA_AT][C] = 0.001100000000;
	geneticSignature[10][C][TA_AT][G] = 0.000600000000;
	geneticSignature[10][C][TA_AT][T] = 0.000400000000;
	geneticSignature[10][C][TA_CG][A] = 0.000100000000;
	geneticSignature[10][C][TA_CG][C] = 0.000400000000;
	geneticSignature[10][C][TA_CG][G] = 0.000100000000;
	geneticSignature[10][C][TA_CG][T] = 0.000900000000;
	geneticSignature[10][C][TA_GC][A] = 0.000000000000;
	geneticSignature[10][C][TA_GC][C] = 0.000100000000;
	geneticSignature[10][C][TA_GC][G] = 0.001100000000;
	geneticSignature[10][C][TA_GC][T] = 0.000900000000;
	geneticSignature[10][G][CG_AT][A] = 0.000400000000;
	geneticSignature[10][G][CG_AT][C] = 0.001000000000;
	geneticSignature[10][G][CG_AT][G] = 0.000000000000;
	geneticSignature[10][G][CG_AT][T] = 0.000600000000;
	geneticSignature[10][G][CG_GC][A] = 0.000000000000;
	geneticSignature[10][G][CG_GC][C] = 0.000200000000;
	geneticSignature[10][G][CG_GC][G] = 0.000000000000;
	geneticSignature[10][G][CG_GC][T] = 0.000000000000;
	geneticSignature[10][G][CG_TA][A] = 0.026100000000;
	geneticSignature[10][G][CG_TA][C] = 0.097500000000;
	geneticSignature[10][G][CG_TA][G] = 0.009000000000;
	geneticSignature[10][G][CG_TA][T] = 0.052200000000;
	geneticSignature[10][G][TA_AT][A] = 0.000300000000;
	geneticSignature[10][G][TA_AT][C] = 0.000300000000;
	geneticSignature[10][G][TA_AT][G] = 0.000400000000;
	geneticSignature[10][G][TA_AT][T] = 0.000100000000;
	geneticSignature[10][G][TA_CG][A] = 0.001000000000;
	geneticSignature[10][G][TA_CG][C] = 0.001600000000;
	geneticSignature[10][G][TA_CG][G] = 0.001900000000;
	geneticSignature[10][G][TA_CG][T] = 0.002300000000;
	geneticSignature[10][G][TA_GC][A] = 0.000000000000;
	geneticSignature[10][G][TA_GC][C] = 0.000000000000;
	geneticSignature[10][G][TA_GC][G] = 0.001000000000;
	geneticSignature[10][G][TA_GC][T] = 0.000000000000;
	geneticSignature[10][T][CG_AT][A] = 0.000900000000;
	geneticSignature[10][T][CG_AT][C] = 0.002500000000;
	geneticSignature[10][T][CG_AT][G] = 0.000100000000;
	geneticSignature[10][T][CG_AT][T] = 0.000400000000;
	geneticSignature[10][T][CG_GC][A] = 0.000100000000;
	geneticSignature[10][T][CG_GC][C] = 0.001100000000;
	geneticSignature[10][T][CG_GC][G] = 0.000300000000;
	geneticSignature[10][T][CG_GC][T] = 0.000800000000;
	geneticSignature[10][T][CG_TA][A] = 0.030200000000;
	geneticSignature[10][T][CG_TA][C] = 0.158900000000;
	geneticSignature[10][T][CG_TA][G] = 0.008000000000;
	geneticSignature[10][T][CG_TA][T] = 0.095400000000;
	geneticSignature[10][T][TA_AT][A] = 0.000300000000;
	geneticSignature[10][T][TA_AT][C] = 0.000000000000;
	geneticSignature[10][T][TA_AT][G] = 0.000000000000;
	geneticSignature[10][T][TA_AT][T] = 0.000800000000;
	geneticSignature[10][T][TA_CG][A] = 0.000200000000;
	geneticSignature[10][T][TA_CG][C] = 0.000900000000;
	geneticSignature[10][T][TA_CG][G] = 0.000700000000;
	geneticSignature[10][T][TA_CG][T] = 0.000500000000;
	geneticSignature[10][T][TA_GC][A] = 0.000000000000;
	geneticSignature[10][T][TA_GC][C] = 0.000000000000;
	geneticSignature[10][T][TA_GC][G] = 0.000300000000;
	geneticSignature[10][T][TA_GC][T] = 0.000300000000;
	
	/* Signature 12 */
	geneticSignature[11][A][CG_AT][A] = 0.007700000000;
	geneticSignature[11][A][CG_AT][C] = 0.004700000000;
	geneticSignature[11][A][CG_AT][G] = 0.001700000000;
	geneticSignature[11][A][CG_AT][T] = 0.004600000000;
	geneticSignature[11][A][CG_GC][A] = 0.003100000000;
	geneticSignature[11][A][CG_GC][C] = 0.001500000000;
	geneticSignature[11][A][CG_GC][G] = 0.000000000000;
	geneticSignature[11][A][CG_GC][T] = 0.002500000000;
	geneticSignature[11][A][CG_TA][A] = 0.012100000000;
	geneticSignature[11][A][CG_TA][C] = 0.005400000000;
	geneticSignature[11][A][CG_TA][G] = 0.001900000000;
	geneticSignature[11][A][CG_TA][T] = 0.006700000000;
	geneticSignature[11][A][TA_AT][A] = 0.005800000000;
	geneticSignature[11][A][TA_AT][C] = 0.006500000000;
	geneticSignature[11][A][TA_AT][G] = 0.004600000000;
	geneticSignature[11][A][TA_AT][T] = 0.006000000000;
	geneticSignature[11][A][TA_CG][A] = 0.046600000000;
	geneticSignature[11][A][TA_CG][C] = 0.031700000000;
	geneticSignature[11][A][TA_CG][G] = 0.048700000000;
	geneticSignature[11][A][TA_CG][T] = 0.025000000000;
	geneticSignature[11][A][TA_GC][A] = 0.001200000000;
	geneticSignature[11][A][TA_GC][C] = 0.001000000000;
	geneticSignature[11][A][TA_GC][G] = 0.001800000000;
	geneticSignature[11][A][TA_GC][T] = 0.003000000000;
	geneticSignature[11][C][CG_AT][A] = 0.013500000000;
	geneticSignature[11][C][CG_AT][C] = 0.011200000000;
	geneticSignature[11][C][CG_AT][G] = 0.002800000000;
	geneticSignature[11][C][CG_AT][T] = 0.007100000000;
	geneticSignature[11][C][CG_GC][A] = 0.001900000000;
	geneticSignature[11][C][CG_GC][C] = 0.001900000000;
	geneticSignature[11][C][CG_GC][G] = 0.000000000000;
	geneticSignature[11][C][CG_GC][T] = 0.001900000000;
	geneticSignature[11][C][CG_TA][A] = 0.018700000000;
	geneticSignature[11][C][CG_TA][C] = 0.009400000000;
	geneticSignature[11][C][CG_TA][G] = 0.004600000000;
	geneticSignature[11][C][CG_TA][T] = 0.020500000000;
	geneticSignature[11][C][TA_AT][A] = 0.001700000000;
	geneticSignature[11][C][TA_AT][C] = 0.008600000000;
	geneticSignature[11][C][TA_AT][G] = 0.003100000000;
	geneticSignature[11][C][TA_AT][T] = 0.005400000000;
	geneticSignature[11][C][TA_CG][A] = 0.031200000000;
	geneticSignature[11][C][TA_CG][C] = 0.038500000000;
	geneticSignature[11][C][TA_CG][G] = 0.041500000000;
	geneticSignature[11][C][TA_CG][T] = 0.032400000000;
	geneticSignature[11][C][TA_GC][A] = 0.001300000000;
	geneticSignature[11][C][TA_GC][C] = 0.004900000000;
	geneticSignature[11][C][TA_GC][G] = 0.004500000000;
	geneticSignature[11][C][TA_GC][T] = 0.006300000000;
	geneticSignature[11][G][CG_AT][A] = 0.006200000000;
	geneticSignature[11][G][CG_AT][C] = 0.005600000000;
	geneticSignature[11][G][CG_AT][G] = 0.001500000000;
	geneticSignature[11][G][CG_AT][T] = 0.002700000000;
	geneticSignature[11][G][CG_GC][A] = 0.001200000000;
	geneticSignature[11][G][CG_GC][C] = 0.001100000000;
	geneticSignature[11][G][CG_GC][G] = 0.000000000000;
	geneticSignature[11][G][CG_GC][T] = 0.000900000000;
	geneticSignature[11][G][CG_TA][A] = 0.012400000000;
	geneticSignature[11][G][CG_TA][C] = 0.009200000000;
	geneticSignature[11][G][CG_TA][G] = 0.002300000000;
	geneticSignature[11][G][CG_TA][T] = 0.011500000000;
	geneticSignature[11][G][TA_AT][A] = 0.001500000000;
	geneticSignature[11][G][TA_AT][C] = 0.003900000000;
	geneticSignature[11][G][TA_AT][G] = 0.001900000000;
	geneticSignature[11][G][TA_AT][T] = 0.003100000000;
	geneticSignature[11][G][TA_CG][A] = 0.057300000000;
	geneticSignature[11][G][TA_CG][C] = 0.027400000000;
	geneticSignature[11][G][TA_CG][G] = 0.041000000000;
	geneticSignature[11][G][TA_CG][T] = 0.040500000000;
	geneticSignature[11][G][TA_GC][A] = 0.000000000000;
	geneticSignature[11][G][TA_GC][C] = 0.000400000000;
	geneticSignature[11][G][TA_GC][G] = 0.001100000000;
	geneticSignature[11][G][TA_GC][T] = 0.003200000000;
	geneticSignature[11][T][CG_AT][A] = 0.006600000000;
	geneticSignature[11][T][CG_AT][C] = 0.009900000000;
	geneticSignature[11][T][CG_AT][G] = 0.001900000000;
	geneticSignature[11][T][CG_AT][T] = 0.004900000000;
	geneticSignature[11][T][CG_GC][A] = 0.002400000000;
	geneticSignature[11][T][CG_GC][C] = 0.002700000000;
	geneticSignature[11][T][CG_GC][G] = 0.000000000000;
	geneticSignature[11][T][CG_GC][T] = 0.001500000000;
	geneticSignature[11][T][CG_TA][A] = 0.013800000000;
	geneticSignature[11][T][CG_TA][C] = 0.009500000000;
	geneticSignature[11][T][CG_TA][G] = 0.001000000000;
	geneticSignature[11][T][CG_TA][T] = 0.009000000000;
	geneticSignature[11][T][TA_AT][A] = 0.005700000000;
	geneticSignature[11][T][TA_AT][C] = 0.013200000000;
	geneticSignature[11][T][TA_AT][G] = 0.003700000000;
	geneticSignature[11][T][TA_AT][T] = 0.009400000000;
	geneticSignature[11][T][TA_CG][A] = 0.050000000000;
	geneticSignature[11][T][TA_CG][C] = 0.034200000000;
	geneticSignature[11][T][TA_CG][G] = 0.032000000000;
	geneticSignature[11][T][TA_CG][T] = 0.037100000000;
	geneticSignature[11][T][TA_GC][A] = 0.001900000000;
	geneticSignature[11][T][TA_GC][C] = 0.002700000000;
	geneticSignature[11][T][TA_GC][G] = 0.001100000000;
	geneticSignature[11][T][TA_GC][T] = 0.003200000000;
	
	/* Signature 13 */
	geneticSignature[12][A][CG_AT][A] = 0.000334757187;
	geneticSignature[12][A][CG_AT][C] = 0.000648736139;
	geneticSignature[12][A][CG_AT][G] = 0.000038144594;
	geneticSignature[12][A][CG_AT][T] = 0.000846658460;
	geneticSignature[12][A][CG_GC][A] = 0.003775165298;
	geneticSignature[12][A][CG_GC][C] = 0.000920824828;
	geneticSignature[12][A][CG_GC][G] = 0.000019890489;
	geneticSignature[12][A][CG_GC][T] = 0.003860632488;
	geneticSignature[12][A][CG_TA][A] = 0.001480180764;
	geneticSignature[12][A][CG_TA][C] = 0.000040508707;
	geneticSignature[12][A][CG_TA][G] = 0.000316594671;
	geneticSignature[12][A][CG_TA][T] = 0.000000000000;
	geneticSignature[12][A][TA_AT][A] = 0.001243618346;
	geneticSignature[12][A][TA_AT][C] = 0.001060001878;
	geneticSignature[12][A][TA_AT][G] = 0.000102554360;
	geneticSignature[12][A][TA_AT][T] = 0.000971812099;
	geneticSignature[12][A][TA_CG][A] = 0.000549454166;
	geneticSignature[12][A][TA_CG][C] = 0.000145506661;
	geneticSignature[12][A][TA_CG][G] = 0.000279178024;
	geneticSignature[12][A][TA_CG][T] = 0.000267461432;
	geneticSignature[12][A][TA_GC][A] = 0.000386199790;
	geneticSignature[12][A][TA_GC][C] = 0.000112383214;
	geneticSignature[12][A][TA_GC][G] = 0.000036000696;
	geneticSignature[12][A][TA_GC][T] = 0.000192493754;
	geneticSignature[12][C][CG_AT][A] = 0.001710089561;
	geneticSignature[12][C][CG_AT][C] = 0.001159256581;
	geneticSignature[12][C][CG_AT][G] = 0.000244166533;
	geneticSignature[12][C][CG_AT][T] = 0.001256768244;
	geneticSignature[12][C][CG_GC][A] = 0.005333651375;
	geneticSignature[12][C][CG_GC][C] = 0.000912303471;
	geneticSignature[12][C][CG_GC][G] = 0.000285467331;
	geneticSignature[12][C][CG_GC][T] = 0.006383097568;
	geneticSignature[12][C][CG_TA][A] = 0.003647278451;
	geneticSignature[12][C][CG_TA][C] = 0.001004229295;
	geneticSignature[12][C][CG_TA][G] = 0.000129202148;
	geneticSignature[12][C][CG_TA][T] = 0.000611769970;
	geneticSignature[12][C][TA_AT][A] = 0.000285158991;
	geneticSignature[12][C][TA_AT][C] = 0.000222287328;
	geneticSignature[12][C][TA_AT][G] = 0.000286951828;
	geneticSignature[12][C][TA_AT][T] = 0.000000800446;
	geneticSignature[12][C][TA_CG][A] = 0.000042751466;
	geneticSignature[12][C][TA_CG][C] = 0.000043307542;
	geneticSignature[12][C][TA_CG][G] = 0.000054272534;
	geneticSignature[12][C][TA_CG][T] = 0.000000763944;
	geneticSignature[12][C][TA_GC][A] = 0.000015094208;
	geneticSignature[12][C][TA_GC][C] = 0.000147624840;
	geneticSignature[12][C][TA_GC][G] = 0.000045987300;
	geneticSignature[12][C][TA_GC][T] = 0.000463714722;
	geneticSignature[12][G][CG_AT][A] = 0.000132109643;
	geneticSignature[12][G][CG_AT][C] = 0.000754244011;
	geneticSignature[12][G][CG_AT][G] = 0.000096820775;
	geneticSignature[12][G][CG_AT][T] = 0.000551103672;
	geneticSignature[12][G][CG_GC][A] = 0.001349419584;
	geneticSignature[12][G][CG_GC][C] = 0.000788807743;
	geneticSignature[12][G][CG_GC][G] = 0.000081791214;
	geneticSignature[12][G][CG_GC][T] = 0.002680123244;
	geneticSignature[12][G][CG_TA][A] = 0.002934137577;
	geneticSignature[12][G][CG_TA][C] = 0.002515171146;
	geneticSignature[12][G][CG_TA][G] = 0.003205264550;
	geneticSignature[12][G][CG_TA][T] = 0.001687730545;
	geneticSignature[12][G][TA_AT][A] = 0.000137960405;
	geneticSignature[12][G][TA_AT][C] = 0.000252867405;
	geneticSignature[12][G][TA_AT][G] = 0.000153517461;
	geneticSignature[12][G][TA_AT][T] = 0.000122745552;
	geneticSignature[12][G][TA_CG][A] = 0.001054081222;
	geneticSignature[12][G][TA_CG][C] = 0.000529899747;
	geneticSignature[12][G][TA_CG][G] = 0.000630095718;
	geneticSignature[12][G][TA_CG][T] = 0.000676187888;
	geneticSignature[12][G][TA_GC][A] = 0.000018489857;
	geneticSignature[12][G][TA_GC][C] = 0.000093373513;
	geneticSignature[12][G][TA_GC][G] = 0.000010579194;
	geneticSignature[12][G][TA_GC][T] = 0.000053741207;
	geneticSignature[12][T][CG_AT][A] = 0.048166047937;
	geneticSignature[12][T][CG_AT][C] = 0.017329557089;
	geneticSignature[12][T][CG_AT][G] = 0.002293157306;
	geneticSignature[12][T][CG_AT][T] = 0.018634581512;
	geneticSignature[12][T][CG_GC][A] = 0.280234946548;
	geneticSignature[12][T][CG_GC][C] = 0.063885286587;
	geneticSignature[12][T][CG_GC][G] = 0.009528486008;
	geneticSignature[12][T][CG_GC][T] = 0.330225481745;
	geneticSignature[12][T][CG_TA][A] = 0.113842093163;
	geneticSignature[12][T][CG_TA][C] = 0.015024839001;
	geneticSignature[12][T][CG_TA][G] = 0.006102097956;
	geneticSignature[12][T][CG_TA][T] = 0.028140661233;
	geneticSignature[12][T][TA_AT][A] = 0.000403261316;
	geneticSignature[12][T][TA_AT][C] = 0.000771813274;
	geneticSignature[12][T][TA_AT][G] = 0.000245194218;
	geneticSignature[12][T][TA_AT][T] = 0.000160345975;
	geneticSignature[12][T][TA_CG][A] = 0.000784056118;
	geneticSignature[12][T][TA_CG][C] = 0.000132974888;
	geneticSignature[12][T][TA_CG][G] = 0.000037402404;
	geneticSignature[12][T][TA_CG][T] = 0.000179702846;
	geneticSignature[12][T][TA_GC][A] = 0.000546581847;
	geneticSignature[12][T][TA_GC][C] = 0.000235347085;
	geneticSignature[12][T][TA_GC][G] = 0.000000479022;
	geneticSignature[12][T][TA_GC][T] = 0.000670588327;
	
	/* Signature 14 */
	geneticSignature[13][A][CG_AT][A] = 0.000100000000;
	geneticSignature[13][A][CG_AT][C] = 0.004200000000;
	geneticSignature[13][A][CG_AT][G] = 0.000500000000;
	geneticSignature[13][A][CG_AT][T] = 0.029600000000;
	geneticSignature[13][A][CG_GC][A] = 0.000100000000;
	geneticSignature[13][A][CG_GC][C] = 0.000000000000;
	geneticSignature[13][A][CG_GC][G] = 0.000000000000;
	geneticSignature[13][A][CG_GC][T] = 0.000100000000;
	geneticSignature[13][A][CG_TA][A] = 0.029300000000;
	geneticSignature[13][A][CG_TA][C] = 0.032100000000;
	geneticSignature[13][A][CG_TA][G] = 0.049600000000;
	geneticSignature[13][A][CG_TA][T] = 0.027700000000;
	geneticSignature[13][A][TA_AT][A] = 0.000000000000;
	geneticSignature[13][A][TA_AT][C] = 0.000800000000;
	geneticSignature[13][A][TA_AT][G] = 0.000000000000;
	geneticSignature[13][A][TA_AT][T] = 0.000900000000;
	geneticSignature[13][A][TA_CG][A] = 0.002600000000;
	geneticSignature[13][A][TA_CG][C] = 0.004600000000;
	geneticSignature[13][A][TA_CG][G] = 0.003500000000;
	geneticSignature[13][A][TA_CG][T] = 0.002500000000;
	geneticSignature[13][A][TA_GC][A] = 0.000000000000;
	geneticSignature[13][A][TA_GC][C] = 0.002000000000;
	geneticSignature[13][A][TA_GC][G] = 0.000700000000;
	geneticSignature[13][A][TA_GC][T] = 0.005600000000;
	geneticSignature[13][C][CG_AT][A] = 0.005600000000;
	geneticSignature[13][C][CG_AT][C] = 0.010200000000;
	geneticSignature[13][C][CG_AT][G] = 0.000900000000;
	geneticSignature[13][C][CG_AT][T] = 0.125700000000;
	geneticSignature[13][C][CG_GC][A] = 0.000000000000;
	geneticSignature[13][C][CG_GC][C] = 0.000000000000;
	geneticSignature[13][C][CG_GC][G] = 0.000000000000;
	geneticSignature[13][C][CG_GC][T] = 0.000000000000;
	geneticSignature[13][C][CG_TA][A] = 0.006000000000;
	geneticSignature[13][C][CG_TA][C] = 0.016700000000;
	geneticSignature[13][C][CG_TA][G] = 0.029300000000;
	geneticSignature[13][C][CG_TA][T] = 0.018600000000;
	geneticSignature[13][C][TA_AT][A] = 0.000000000000;
	geneticSignature[13][C][TA_AT][C] = 0.003400000000;
	geneticSignature[13][C][TA_AT][G] = 0.000200000000;
	geneticSignature[13][C][TA_AT][T] = 0.002000000000;
	geneticSignature[13][C][TA_CG][A] = 0.000600000000;
	geneticSignature[13][C][TA_CG][C] = 0.005300000000;
	geneticSignature[13][C][TA_CG][G] = 0.001600000000;
	geneticSignature[13][C][TA_CG][T] = 0.002700000000;
	geneticSignature[13][C][TA_GC][A] = 0.000000000000;
	geneticSignature[13][C][TA_GC][C] = 0.002000000000;
	geneticSignature[13][C][TA_GC][G] = 0.000500000000;
	geneticSignature[13][C][TA_GC][T] = 0.006300000000;
	geneticSignature[13][G][CG_AT][A] = 0.001800000000;
	geneticSignature[13][G][CG_AT][C] = 0.011400000000;
	geneticSignature[13][G][CG_AT][G] = 0.001100000000;
	geneticSignature[13][G][CG_AT][T] = 0.073600000000;
	geneticSignature[13][G][CG_GC][A] = 0.000200000000;
	geneticSignature[13][G][CG_GC][C] = 0.000100000000;
	geneticSignature[13][G][CG_GC][G] = 0.000000000000;
	geneticSignature[13][G][CG_GC][T] = 0.000300000000;
	geneticSignature[13][G][CG_TA][A] = 0.055700000000;
	geneticSignature[13][G][CG_TA][C] = 0.061800000000;
	geneticSignature[13][G][CG_TA][G] = 0.097800000000;
	geneticSignature[13][G][CG_TA][T] = 0.055500000000;
	geneticSignature[13][G][TA_AT][A] = 0.000000000000;
	geneticSignature[13][G][TA_AT][C] = 0.002500000000;
	geneticSignature[13][G][TA_AT][G] = 0.000000000000;
	geneticSignature[13][G][TA_AT][T] = 0.000900000000;
	geneticSignature[13][G][TA_CG][A] = 0.007800000000;
	geneticSignature[13][G][TA_CG][C] = 0.012700000000;
	geneticSignature[13][G][TA_CG][G] = 0.008200000000;
	geneticSignature[13][G][TA_CG][T] = 0.008600000000;
	geneticSignature[13][G][TA_GC][A] = 0.000000000000;
	geneticSignature[13][G][TA_GC][C] = 0.001900000000;
	geneticSignature[13][G][TA_GC][G] = 0.001200000000;
	geneticSignature[13][G][TA_GC][T] = 0.003800000000;
	geneticSignature[13][T][CG_AT][A] = 0.000500000000;
	geneticSignature[13][T][CG_AT][C] = 0.016600000000;
	geneticSignature[13][T][CG_AT][G] = 0.000000000000;
	geneticSignature[13][T][CG_AT][T] = 0.051600000000;
	geneticSignature[13][T][CG_GC][A] = 0.000000000000;
	geneticSignature[13][T][CG_GC][C] = 0.000000000000;
	geneticSignature[13][T][CG_GC][G] = 0.000000000000;
	geneticSignature[13][T][CG_GC][T] = 0.000100000000;
	geneticSignature[13][T][CG_TA][A] = 0.009200000000;
	geneticSignature[13][T][CG_TA][C] = 0.028300000000;
	geneticSignature[13][T][CG_TA][G] = 0.009400000000;
	geneticSignature[13][T][CG_TA][T] = 0.022900000000;
	geneticSignature[13][T][TA_AT][A] = 0.000000000000;
	geneticSignature[13][T][TA_AT][C] = 0.001600000000;
	geneticSignature[13][T][TA_AT][G] = 0.000000000000;
	geneticSignature[13][T][TA_AT][T] = 0.001200000000;
	geneticSignature[13][T][TA_CG][A] = 0.001800000000;
	geneticSignature[13][T][TA_CG][C] = 0.005600000000;
	geneticSignature[13][T][TA_CG][G] = 0.003400000000;
	geneticSignature[13][T][TA_CG][T] = 0.002600000000;
	geneticSignature[13][T][TA_GC][A] = 0.000000000000;
	geneticSignature[13][T][TA_GC][C] = 0.001500000000;
	geneticSignature[13][T][TA_GC][G] = 0.000200000000;
	geneticSignature[13][T][TA_GC][T] = 0.002500000000;
	
	/* Signature 15 */
	geneticSignature[14][A][CG_AT][A] = 0.001300000000;
	geneticSignature[14][A][CG_AT][C] = 0.004000000000;
	geneticSignature[14][A][CG_AT][G] = 0.000000000000;
	geneticSignature[14][A][CG_AT][T] = 0.005700000000;
	geneticSignature[14][A][CG_GC][A] = 0.001100000000;
	geneticSignature[14][A][CG_GC][C] = 0.000100000000;
	geneticSignature[14][A][CG_GC][G] = 0.000600000000;
	geneticSignature[14][A][CG_GC][T] = 0.001000000000;
	geneticSignature[14][A][CG_TA][A] = 0.011700000000;
	geneticSignature[14][A][CG_TA][C] = 0.016900000000;
	geneticSignature[14][A][CG_TA][G] = 0.030900000000;
	geneticSignature[14][A][CG_TA][T] = 0.006600000000;
	geneticSignature[14][A][TA_AT][A] = 0.002100000000;
	geneticSignature[14][A][TA_AT][C] = 0.009000000000;
	geneticSignature[14][A][TA_AT][G] = 0.000900000000;
	geneticSignature[14][A][TA_AT][T] = 0.007900000000;
	geneticSignature[14][A][TA_CG][A] = 0.011500000000;
	geneticSignature[14][A][TA_CG][C] = 0.007300000000;
	geneticSignature[14][A][TA_CG][G] = 0.007300000000;
	geneticSignature[14][A][TA_CG][T] = 0.006300000000;
	geneticSignature[14][A][TA_GC][A] = 0.000000000000;
	geneticSignature[14][A][TA_GC][C] = 0.000600000000;
	geneticSignature[14][A][TA_GC][G] = 0.001200000000;
	geneticSignature[14][A][TA_GC][T] = 0.002900000000;
	geneticSignature[14][C][CG_AT][A] = 0.010600000000;
	geneticSignature[14][C][CG_AT][C] = 0.008400000000;
	geneticSignature[14][C][CG_AT][G] = 0.001500000000;
	geneticSignature[14][C][CG_AT][T] = 0.022800000000;
	geneticSignature[14][C][CG_GC][A] = 0.000900000000;
	geneticSignature[14][C][CG_GC][C] = 0.000300000000;
	geneticSignature[14][C][CG_GC][G] = 0.000400000000;
	geneticSignature[14][C][CG_GC][T] = 0.001700000000;
	geneticSignature[14][C][CG_TA][A] = 0.005100000000;
	geneticSignature[14][C][CG_TA][C] = 0.008800000000;
	geneticSignature[14][C][CG_TA][G] = 0.015500000000;
	geneticSignature[14][C][CG_TA][T] = 0.009600000000;
	geneticSignature[14][C][TA_AT][A] = 0.001600000000;
	geneticSignature[14][C][TA_AT][C] = 0.004300000000;
	geneticSignature[14][C][TA_AT][G] = 0.002700000000;
	geneticSignature[14][C][TA_AT][T] = 0.000700000000;
	geneticSignature[14][C][TA_CG][A] = 0.003200000000;
	geneticSignature[14][C][TA_CG][C] = 0.005000000000;
	geneticSignature[14][C][TA_CG][G] = 0.012800000000;
	geneticSignature[14][C][TA_CG][T] = 0.003500000000;
	geneticSignature[14][C][TA_GC][A] = 0.000000000000;
	geneticSignature[14][C][TA_GC][C] = 0.001900000000;
	geneticSignature[14][C][TA_GC][G] = 0.000700000000;
	geneticSignature[14][C][TA_GC][T] = 0.004500000000;
	geneticSignature[14][G][CG_AT][A] = 0.002400000000;
	geneticSignature[14][G][CG_AT][C] = 0.009900000000;
	geneticSignature[14][G][CG_AT][G] = 0.001300000000;
	geneticSignature[14][G][CG_AT][T] = 0.030900000000;
	geneticSignature[14][G][CG_GC][A] = 0.002200000000;
	geneticSignature[14][G][CG_GC][C] = 0.000500000000;
	geneticSignature[14][G][CG_GC][G] = 0.000600000000;
	geneticSignature[14][G][CG_GC][T] = 0.001800000000;
	geneticSignature[14][G][CG_TA][A] = 0.047600000000;
	geneticSignature[14][G][CG_TA][C] = 0.134500000000;
	geneticSignature[14][G][CG_TA][G] = 0.182900000000;
	geneticSignature[14][G][CG_TA][T] = 0.080000000000;
	geneticSignature[14][G][TA_AT][A] = 0.000000000000;
	geneticSignature[14][G][TA_AT][C] = 0.003800000000;
	geneticSignature[14][G][TA_AT][G] = 0.002600000000;
	geneticSignature[14][G][TA_AT][T] = 0.004300000000;
	geneticSignature[14][G][TA_CG][A] = 0.019500000000;
	geneticSignature[14][G][TA_CG][C] = 0.049900000000;
	geneticSignature[14][G][TA_CG][G] = 0.015400000000;
	geneticSignature[14][G][TA_CG][T] = 0.009400000000;
	geneticSignature[14][G][TA_GC][A] = 0.000000000000;
	geneticSignature[14][G][TA_GC][C] = 0.002200000000;
	geneticSignature[14][G][TA_GC][G] = 0.003700000000;
	geneticSignature[14][G][TA_GC][T] = 0.019000000000;
	geneticSignature[14][T][CG_AT][A] = 0.005700000000;
	geneticSignature[14][T][CG_AT][C] = 0.006200000000;
	geneticSignature[14][T][CG_AT][G] = 0.002500000000;
	geneticSignature[14][T][CG_AT][T] = 0.014500000000;
	geneticSignature[14][T][CG_GC][A] = 0.000900000000;
	geneticSignature[14][T][CG_GC][C] = 0.002600000000;
	geneticSignature[14][T][CG_GC][G] = 0.000000000000;
	geneticSignature[14][T][CG_GC][T] = 0.001500000000;
	geneticSignature[14][T][CG_TA][A] = 0.011200000000;
	geneticSignature[14][T][CG_TA][C] = 0.015600000000;
	geneticSignature[14][T][CG_TA][G] = 0.010400000000;
	geneticSignature[14][T][CG_TA][T] = 0.007600000000;
	geneticSignature[14][T][TA_AT][A] = 0.000800000000;
	geneticSignature[14][T][TA_AT][C] = 0.001900000000;
	geneticSignature[14][T][TA_AT][G] = 0.000600000000;
	geneticSignature[14][T][TA_AT][T] = 0.000300000000;
	geneticSignature[14][T][TA_CG][A] = 0.006800000000;
	geneticSignature[14][T][TA_CG][C] = 0.009900000000;
	geneticSignature[14][T][TA_CG][G] = 0.003900000000;
	geneticSignature[14][T][TA_CG][T] = 0.004700000000;
	geneticSignature[14][T][TA_GC][A] = 0.000000000000;
	geneticSignature[14][T][TA_GC][C] = 0.000400000000;
	geneticSignature[14][T][TA_GC][G] = 0.000900000000;
	geneticSignature[14][T][TA_GC][T] = 0.003300000000;
	
	/* Signature 16 */
	geneticSignature[15][A][CG_AT][A] = 0.016100000000;
	geneticSignature[15][A][CG_AT][C] = 0.009700000000;
	geneticSignature[15][A][CG_AT][G] = 0.002200000000;
	geneticSignature[15][A][CG_AT][T] = 0.008800000000;
	geneticSignature[15][A][CG_GC][A] = 0.004800000000;
	geneticSignature[15][A][CG_GC][C] = 0.002400000000;
	geneticSignature[15][A][CG_GC][G] = 0.000000000000;
	geneticSignature[15][A][CG_GC][T] = 0.007300000000;
	geneticSignature[15][A][CG_TA][A] = 0.013500000000;
	geneticSignature[15][A][CG_TA][C] = 0.007600000000;
	geneticSignature[15][A][CG_TA][G] = 0.003500000000;
	geneticSignature[15][A][CG_TA][T] = 0.010100000000;
	geneticSignature[15][A][TA_AT][A] = 0.008100000000;
	geneticSignature[15][A][TA_AT][C] = 0.007300000000;
	geneticSignature[15][A][TA_AT][G] = 0.008000000000;
	geneticSignature[15][A][TA_AT][T] = 0.008400000000;
	geneticSignature[15][A][TA_CG][A] = 0.071700000000;
	geneticSignature[15][A][TA_CG][C] = 0.017100000000;
	geneticSignature[15][A][TA_CG][G] = 0.034800000000;
	geneticSignature[15][A][TA_CG][T] = 0.049700000000;
	geneticSignature[15][A][TA_GC][A] = 0.005200000000;
	geneticSignature[15][A][TA_GC][C] = 0.004200000000;
	geneticSignature[15][A][TA_GC][G] = 0.006100000000;
	geneticSignature[15][A][TA_GC][T] = 0.007600000000;
	geneticSignature[15][C][CG_AT][A] = 0.015900000000;
	geneticSignature[15][C][CG_AT][C] = 0.010000000000;
	geneticSignature[15][C][CG_AT][G] = 0.002200000000;
	geneticSignature[15][C][CG_AT][T] = 0.008400000000;
	geneticSignature[15][C][CG_GC][A] = 0.004000000000;
	geneticSignature[15][C][CG_GC][C] = 0.005000000000;
	geneticSignature[15][C][CG_GC][G] = 0.002800000000;
	geneticSignature[15][C][CG_GC][T] = 0.008000000000;
	geneticSignature[15][C][CG_TA][A] = 0.021000000000;
	geneticSignature[15][C][CG_TA][C] = 0.009800000000;
	geneticSignature[15][C][CG_TA][G] = 0.001600000000;
	geneticSignature[15][C][CG_TA][T] = 0.021100000000;
	geneticSignature[15][C][TA_AT][A] = 0.005400000000;
	geneticSignature[15][C][TA_AT][C] = 0.012800000000;
	geneticSignature[15][C][TA_AT][G] = 0.013000000000;
	geneticSignature[15][C][TA_AT][T] = 0.009600000000;
	geneticSignature[15][C][TA_CG][A] = 0.014600000000;
	geneticSignature[15][C][TA_CG][C] = 0.019400000000;
	geneticSignature[15][C][TA_CG][G] = 0.019000000000;
	geneticSignature[15][C][TA_CG][T] = 0.026300000000;
	geneticSignature[15][C][TA_GC][A] = 0.000200000000;
	geneticSignature[15][C][TA_GC][C] = 0.008200000000;
	geneticSignature[15][C][TA_GC][G] = 0.006700000000;
	geneticSignature[15][C][TA_GC][T] = 0.018600000000;
	geneticSignature[15][G][CG_AT][A] = 0.009600000000;
	geneticSignature[15][G][CG_AT][C] = 0.009400000000;
	geneticSignature[15][G][CG_AT][G] = 0.003600000000;
	geneticSignature[15][G][CG_AT][T] = 0.006300000000;
	geneticSignature[15][G][CG_GC][A] = 0.003100000000;
	geneticSignature[15][G][CG_GC][C] = 0.003200000000;
	geneticSignature[15][G][CG_GC][G] = 0.000000000000;
	geneticSignature[15][G][CG_GC][T] = 0.002900000000;
	geneticSignature[15][G][CG_TA][A] = 0.012500000000;
	geneticSignature[15][G][CG_TA][C] = 0.009200000000;
	geneticSignature[15][G][CG_TA][G] = 0.000900000000;
	geneticSignature[15][G][CG_TA][T] = 0.011600000000;
	geneticSignature[15][G][TA_AT][A] = 0.003000000000;
	geneticSignature[15][G][TA_AT][C] = 0.004000000000;
	geneticSignature[15][G][TA_AT][G] = 0.005100000000;
	geneticSignature[15][G][TA_AT][T] = 0.003300000000;
	geneticSignature[15][G][TA_CG][A] = 0.016100000000;
	geneticSignature[15][G][TA_CG][C] = 0.009900000000;
	geneticSignature[15][G][TA_CG][G] = 0.014800000000;
	geneticSignature[15][G][TA_CG][T] = 0.014200000000;
	geneticSignature[15][G][TA_GC][A] = 0.000000000000;
	geneticSignature[15][G][TA_GC][C] = 0.003200000000;
	geneticSignature[15][G][TA_GC][G] = 0.000800000000;
	geneticSignature[15][G][TA_GC][T] = 0.004400000000;
	geneticSignature[15][T][CG_AT][A] = 0.012200000000;
	geneticSignature[15][T][CG_AT][C] = 0.014500000000;
	geneticSignature[15][T][CG_AT][G] = 0.004000000000;
	geneticSignature[15][T][CG_AT][T] = 0.015700000000;
	geneticSignature[15][T][CG_GC][A] = 0.005000000000;
	geneticSignature[15][T][CG_GC][C] = 0.006400000000;
	geneticSignature[15][T][CG_GC][G] = 0.000000000000;
	geneticSignature[15][T][CG_GC][T] = 0.016900000000;
	geneticSignature[15][T][CG_TA][A] = 0.017200000000;
	geneticSignature[15][T][CG_TA][C] = 0.013100000000;
	geneticSignature[15][T][CG_TA][G] = 0.003600000000;
	geneticSignature[15][T][CG_TA][T] = 0.019300000000;
	geneticSignature[15][T][TA_AT][A] = 0.008500000000;
	geneticSignature[15][T][TA_AT][C] = 0.008700000000;
	geneticSignature[15][T][TA_AT][G] = 0.006300000000;
	geneticSignature[15][T][TA_AT][T] = 0.008000000000;
	geneticSignature[15][T][TA_CG][A] = 0.024600000000;
	geneticSignature[15][T][TA_CG][C] = 0.018300000000;
	geneticSignature[15][T][TA_CG][G] = 0.016500000000;
	geneticSignature[15][T][TA_CG][T] = 0.017400000000;
	geneticSignature[15][T][TA_GC][A] = 0.006800000000;
	geneticSignature[15][T][TA_GC][C] = 0.006900000000;
	geneticSignature[15][T][TA_GC][G] = 0.004900000000;
	geneticSignature[15][T][TA_GC][T] = 0.016300000000;
	
	/* Signature 17 */
	geneticSignature[16][A][CG_AT][A] = 0.001832019172;
	geneticSignature[16][A][CG_AT][C] = 0.000342235622;
	geneticSignature[16][A][CG_AT][G] = 0.000001576225;
	geneticSignature[16][A][CG_AT][T] = 0.003179664772;
	geneticSignature[16][A][CG_GC][A] = 0.001661704195;
	geneticSignature[16][A][CG_GC][C] = 0.001626898399;
	geneticSignature[16][A][CG_GC][G] = 0.000025801897;
	geneticSignature[16][A][CG_GC][T] = 0.001328507581;
	geneticSignature[16][A][CG_TA][A] = 0.009350488403;
	geneticSignature[16][A][CG_TA][C] = 0.004224289013;
	geneticSignature[16][A][CG_TA][G] = 0.009229213313;
	geneticSignature[16][A][CG_TA][T] = 0.005735961173;
	geneticSignature[16][A][TA_AT][A] = 0.000613002450;
	geneticSignature[16][A][TA_AT][C] = 0.001878587472;
	geneticSignature[16][A][TA_AT][G] = 0.001087349685;
	geneticSignature[16][A][TA_AT][T] = 0.002045493651;
	geneticSignature[16][A][TA_CG][A] = 0.002697314025;
	geneticSignature[16][A][TA_CG][C] = 0.008078150072;
	geneticSignature[16][A][TA_CG][G] = 0.004432870698;
	geneticSignature[16][A][TA_CG][T] = 0.003140370209;
	geneticSignature[16][A][TA_GC][A] = 0.000053139249;
	geneticSignature[16][A][TA_GC][C] = 0.006468661271;
	geneticSignature[16][A][TA_GC][G] = 0.003481549012;
	geneticSignature[16][A][TA_GC][T] = 0.030926375169;
	geneticSignature[16][C][CG_AT][A] = 0.001032430218;
	geneticSignature[16][C][CG_AT][C] = 0.000421880127;
	geneticSignature[16][C][CG_AT][G] = 0.000297462769;
	geneticSignature[16][C][CG_AT][T] = 0.000031479429;
	geneticSignature[16][C][CG_GC][A] = 0.001924978751;
	geneticSignature[16][C][CG_GC][C] = 0.000709367774;
	geneticSignature[16][C][CG_GC][G] = 0.000003517869;
	geneticSignature[16][C][CG_GC][T] = 0.000953776334;
	geneticSignature[16][C][CG_TA][A] = 0.021265205902;
	geneticSignature[16][C][CG_TA][C] = 0.003847235312;
	geneticSignature[16][C][CG_TA][G] = 0.013176112314;
	geneticSignature[16][C][CG_TA][T] = 0.009648025316;
	geneticSignature[16][C][TA_AT][A] = 0.000030079241;
	geneticSignature[16][C][TA_AT][C] = 0.010223747696;
	geneticSignature[16][C][TA_AT][G] = 0.004467036232;
	geneticSignature[16][C][TA_AT][T] = 0.031244883388;
	geneticSignature[16][C][TA_CG][A] = 0.007426999646;
	geneticSignature[16][C][TA_CG][C] = 0.039657001207;
	geneticSignature[16][C][TA_CG][G] = 0.028609696263;
	geneticSignature[16][C][TA_CG][T] = 0.101869657701;
	geneticSignature[16][C][TA_GC][A] = 0.000091469787;
	geneticSignature[16][C][TA_GC][C] = 0.019814293551;
	geneticSignature[16][C][TA_GC][G] = 0.013449837633;
	geneticSignature[16][C][TA_GC][T] = 0.261456614079;
	geneticSignature[16][G][CG_AT][A] = 0.006535404875;
	geneticSignature[16][G][CG_AT][C] = 0.001293803953;
	geneticSignature[16][G][CG_AT][G] = 0.001283663378;
	geneticSignature[16][G][CG_AT][T] = 0.003103766672;
	geneticSignature[16][G][CG_GC][A] = 0.001296324191;
	geneticSignature[16][G][CG_GC][C] = 0.000260760911;
	geneticSignature[16][G][CG_GC][G] = 0.000004377552;
	geneticSignature[16][G][CG_GC][T] = 0.001820392786;
	geneticSignature[16][G][CG_TA][A] = 0.002068754725;
	geneticSignature[16][G][CG_TA][C] = 0.000325483399;
	geneticSignature[16][G][CG_TA][G] = 0.007511101358;
	geneticSignature[16][G][CG_TA][T] = 0.000925697167;
	geneticSignature[16][G][TA_AT][A] = 0.000008545689;
	geneticSignature[16][G][TA_AT][C] = 0.002573466959;
	geneticSignature[16][G][TA_AT][G] = 0.003538822593;
	geneticSignature[16][G][TA_AT][T] = 0.003879009961;
	geneticSignature[16][G][TA_CG][A] = 0.000011401335;
	geneticSignature[16][G][TA_CG][C] = 0.009657713318;
	geneticSignature[16][G][TA_CG][G] = 0.004654129131;
	geneticSignature[16][G][TA_CG][T] = 0.008149234601;
	geneticSignature[16][G][TA_GC][A] = 0.000039193821;
	geneticSignature[16][G][TA_GC][C] = 0.009078461515;
	geneticSignature[16][G][TA_GC][G] = 0.004782775461;
	geneticSignature[16][G][TA_GC][T] = 0.063497756582;
	geneticSignature[16][T][CG_AT][A] = 0.001824558257;
	geneticSignature[16][T][CG_AT][C] = 0.001286518338;
	geneticSignature[16][T][CG_AT][G] = 0.002172941968;
	geneticSignature[16][T][CG_AT][T] = 0.005012316394;
	geneticSignature[16][T][CG_GC][A] = 0.000392684657;
	geneticSignature[16][T][CG_GC][C] = 0.000655602418;
	geneticSignature[16][T][CG_GC][G] = 0.000013641541;
	geneticSignature[16][T][CG_GC][T] = 0.002852380395;
	geneticSignature[16][T][CG_TA][A] = 0.016100784572;
	geneticSignature[16][T][CG_TA][C] = 0.016779984064;
	geneticSignature[16][T][CG_TA][G] = 0.016272095596;
	geneticSignature[16][T][CG_TA][T] = 0.019827417550;
	geneticSignature[16][T][TA_AT][A] = 0.000698812311;
	geneticSignature[16][T][TA_AT][C] = 0.002579358604;
	geneticSignature[16][T][TA_AT][G] = 0.000021133639;
	geneticSignature[16][T][TA_AT][T] = 0.003883130589;
	geneticSignature[16][T][TA_CG][A] = 0.001708586711;
	geneticSignature[16][T][TA_CG][C] = 0.011074152072;
	geneticSignature[16][T][TA_CG][G] = 0.005932002763;
	geneticSignature[16][T][TA_CG][T] = 0.007208218396;
	geneticSignature[16][T][TA_GC][A] = 0.000133410642;
	geneticSignature[16][T][TA_GC][C] = 0.009613345245;
	geneticSignature[16][T][TA_GC][G] = 0.004522462318;
	geneticSignature[16][T][TA_GC][T] = 0.058040407760;
	
	/* Signature 18 */
	geneticSignature[17][A][CG_AT][A] = 0.050536418625;
	geneticSignature[17][A][CG_AT][C] = 0.010939824789;
	geneticSignature[17][A][CG_AT][G] = 0.002288072697;
	geneticSignature[17][A][CG_AT][T] = 0.019424091364;
	geneticSignature[17][A][CG_GC][A] = 0.001516887580;
	geneticSignature[17][A][CG_GC][C] = 0.002498784527;
	geneticSignature[17][A][CG_GC][G] = 0.002614508983;
	geneticSignature[17][A][CG_GC][T] = 0.003983011170;
	geneticSignature[17][A][CG_TA][A] = 0.003825623912;
	geneticSignature[17][A][CG_TA][C] = 0.002465214261;
	geneticSignature[17][A][CG_TA][G] = 0.008463956886;
	geneticSignature[17][A][CG_TA][T] = 0.005605739927;
	geneticSignature[17][A][TA_AT][A] = 0.003037210804;
	geneticSignature[17][A][TA_AT][C] = 0.000811167214;
	geneticSignature[17][A][TA_AT][G] = 0.004503207138;
	geneticSignature[17][A][TA_AT][T] = 0.002736523185;
	geneticSignature[17][A][TA_CG][A] = 0.002933053644;
	geneticSignature[17][A][TA_CG][C] = 0.001513284763;
	geneticSignature[17][A][TA_CG][G] = 0.003329668955;
	geneticSignature[17][A][TA_CG][T] = 0.005491317771;
	geneticSignature[17][A][TA_GC][A] = 0.000386138197;
	geneticSignature[17][A][TA_GC][C] = 0.001254982080;
	geneticSignature[17][A][TA_GC][G] = 0.002369216073;
	geneticSignature[17][A][TA_GC][T] = 0.000338602881;
	geneticSignature[17][C][CG_AT][A] = 0.088768108819;
	geneticSignature[17][C][CG_AT][C] = 0.020641390557;
	geneticSignature[17][C][CG_AT][G] = 0.017178402480;
	geneticSignature[17][C][CG_AT][T] = 0.037676958929;
	geneticSignature[17][C][CG_GC][A] = 0.000458463822;
	geneticSignature[17][C][CG_GC][C] = 0.003654228330;
	geneticSignature[17][C][CG_GC][G] = 0.005405774245;
	geneticSignature[17][C][CG_GC][T] = 0.005519604820;
	geneticSignature[17][C][CG_TA][A] = 0.009767511475;
	geneticSignature[17][C][CG_TA][C] = 0.005654828462;
	geneticSignature[17][C][CG_TA][G] = 0.016183222964;
	geneticSignature[17][C][CG_TA][T] = 0.005153318613;
	geneticSignature[17][C][TA_AT][A] = 0.000412346353;
	geneticSignature[17][C][TA_AT][C] = 0.002491411310;
	geneticSignature[17][C][TA_AT][G] = 0.005523045713;
	geneticSignature[17][C][TA_AT][T] = 0.003313713273;
	geneticSignature[17][C][TA_CG][A] = 0.000192169320;
	geneticSignature[17][C][TA_CG][C] = 0.003050192581;
	geneticSignature[17][C][TA_CG][G] = 0.002596464193;
	geneticSignature[17][C][TA_CG][T] = 0.001310028744;
	geneticSignature[17][C][TA_GC][A] = 0.000061002548;
	geneticSignature[17][C][TA_GC][C] = 0.002015696913;
	geneticSignature[17][C][TA_GC][G] = 0.005311967254;
	geneticSignature[17][C][TA_GC][T] = 0.002341629178;
	geneticSignature[17][G][CG_AT][A] = 0.128724158080;
	geneticSignature[17][G][CG_AT][C] = 0.016092878663;
	geneticSignature[17][G][CG_AT][G] = 0.009271416762;
	geneticSignature[17][G][CG_AT][T] = 0.072017070126;
	geneticSignature[17][G][CG_GC][A] = 0.000923879703;
	geneticSignature[17][G][CG_GC][C] = 0.000648647922;
	geneticSignature[17][G][CG_GC][G] = 0.000542839968;
	geneticSignature[17][G][CG_GC][T] = 0.001376724888;
	geneticSignature[17][G][CG_TA][A] = 0.002703068727;
	geneticSignature[17][G][CG_TA][C] = 0.004199307536;
	geneticSignature[17][G][CG_TA][G] = 0.011897360825;
	geneticSignature[17][G][CG_TA][T] = 0.001913380905;
	geneticSignature[17][G][TA_AT][A] = 0.001875434081;
	geneticSignature[17][G][TA_AT][C] = 0.001510309757;
	geneticSignature[17][G][TA_AT][G] = 0.001505368776;
	geneticSignature[17][G][TA_AT][T] = 0.003611025202;
	geneticSignature[17][G][TA_CG][A] = 0.000529126468;
	geneticSignature[17][G][TA_CG][C] = 0.002279130829;
	geneticSignature[17][G][TA_CG][G] = 0.005871056581;
	geneticSignature[17][G][TA_CG][T] = 0.004771565739;
	geneticSignature[17][G][TA_GC][A] = 0.001341532464;
	geneticSignature[17][G][TA_GC][C] = 0.000000920431;
	geneticSignature[17][G][TA_GC][G] = 0.009694999981;
	geneticSignature[17][G][TA_GC][T] = 0.002890553519;
	geneticSignature[17][T][CG_AT][A] = 0.067080643529;
	geneticSignature[17][T][CG_AT][C] = 0.041869009693;
	geneticSignature[17][T][CG_AT][G] = 0.015162379290;
	geneticSignature[17][T][CG_AT][T] = 0.117877846666;
	geneticSignature[17][T][CG_GC][A] = 0.001802969051;
	geneticSignature[17][T][CG_GC][C] = 0.007863006794;
	geneticSignature[17][T][CG_GC][G] = 0.001513223334;
	geneticSignature[17][T][CG_GC][T] = 0.003567102065;
	geneticSignature[17][T][CG_TA][A] = 0.014923391701;
	geneticSignature[17][T][CG_TA][C] = 0.009962744310;
	geneticSignature[17][T][CG_TA][G] = 0.011549715126;
	geneticSignature[17][T][CG_TA][T] = 0.005398013994;
	geneticSignature[17][T][TA_AT][A] = 0.004663278043;
	geneticSignature[17][T][TA_AT][C] = 0.002578155543;
	geneticSignature[17][T][TA_AT][G] = 0.002016738361;
	geneticSignature[17][T][TA_AT][T] = 0.002818679447;
	geneticSignature[17][T][TA_CG][A] = 0.000302303565;
	geneticSignature[17][T][TA_CG][C] = 0.006260791115;
	geneticSignature[17][T][TA_CG][G] = 0.001541265329;
	geneticSignature[17][T][TA_CG][T] = 0.001357797089;
	geneticSignature[17][T][TA_GC][A] = 0.000036318404;
	geneticSignature[17][T][TA_GC][C] = 0.003233837990;
	geneticSignature[17][T][TA_GC][G] = 0.000754601773;
	geneticSignature[17][T][TA_GC][T] = 0.002126441532;
	
	/* Signature 19 */
	geneticSignature[18][A][CG_AT][A] = 0.010700000000;
	geneticSignature[18][A][CG_AT][C] = 0.007400000000;
	geneticSignature[18][A][CG_AT][G] = 0.000500000000;
	geneticSignature[18][A][CG_AT][T] = 0.007400000000;
	geneticSignature[18][A][CG_GC][A] = 0.005800000000;
	geneticSignature[18][A][CG_GC][C] = 0.001900000000;
	geneticSignature[18][A][CG_GC][G] = 0.000000000000;
	geneticSignature[18][A][CG_GC][T] = 0.007200000000;
	geneticSignature[18][A][CG_TA][A] = 0.022100000000;
	geneticSignature[18][A][CG_TA][C] = 0.020300000000;
	geneticSignature[18][A][CG_TA][G] = 0.036800000000;
	geneticSignature[18][A][CG_TA][T] = 0.026600000000;
	geneticSignature[18][A][TA_AT][A] = 0.001100000000;
	geneticSignature[18][A][TA_AT][C] = 0.005300000000;
	geneticSignature[18][A][TA_AT][G] = 0.004500000000;
	geneticSignature[18][A][TA_AT][T] = 0.003300000000;
	geneticSignature[18][A][TA_CG][A] = 0.014500000000;
	geneticSignature[18][A][TA_CG][C] = 0.004800000000;
	geneticSignature[18][A][TA_CG][G] = 0.013500000000;
	geneticSignature[18][A][TA_CG][T] = 0.016000000000;
	geneticSignature[18][A][TA_GC][A] = 0.001400000000;
	geneticSignature[18][A][TA_GC][C] = 0.000000000000;
	geneticSignature[18][A][TA_GC][G] = 0.001000000000;
	geneticSignature[18][A][TA_GC][T] = 0.001700000000;
	geneticSignature[18][C][CG_AT][A] = 0.011200000000;
	geneticSignature[18][C][CG_AT][C] = 0.015900000000;
	geneticSignature[18][C][CG_AT][G] = 0.001800000000;
	geneticSignature[18][C][CG_AT][T] = 0.009600000000;
	geneticSignature[18][C][CG_GC][A] = 0.000200000000;
	geneticSignature[18][C][CG_GC][C] = 0.002800000000;
	geneticSignature[18][C][CG_GC][G] = 0.000200000000;
	geneticSignature[18][C][CG_GC][T] = 0.000800000000;
	geneticSignature[18][C][CG_TA][A] = 0.043800000000;
	geneticSignature[18][C][CG_TA][C] = 0.075300000000;
	geneticSignature[18][C][CG_TA][G] = 0.023800000000;
	geneticSignature[18][C][CG_TA][T] = 0.115900000000;
	geneticSignature[18][C][TA_AT][A] = 0.004300000000;
	geneticSignature[18][C][TA_AT][C] = 0.005300000000;
	geneticSignature[18][C][TA_AT][G] = 0.002100000000;
	geneticSignature[18][C][TA_AT][T] = 0.002200000000;
	geneticSignature[18][C][TA_CG][A] = 0.006600000000;
	geneticSignature[18][C][TA_CG][C] = 0.007000000000;
	geneticSignature[18][C][TA_CG][G] = 0.004000000000;
	geneticSignature[18][C][TA_CG][T] = 0.005300000000;
	geneticSignature[18][C][TA_GC][A] = 0.000000000000;
	geneticSignature[18][C][TA_GC][C] = 0.001100000000;
	geneticSignature[18][C][TA_GC][G] = 0.001300000000;
	geneticSignature[18][C][TA_GC][T] = 0.001900000000;
	geneticSignature[18][G][CG_AT][A] = 0.003200000000;
	geneticSignature[18][G][CG_AT][C] = 0.003100000000;
	geneticSignature[18][G][CG_AT][G] = 0.000000000000;
	geneticSignature[18][G][CG_AT][T] = 0.007200000000;
	geneticSignature[18][G][CG_GC][A] = 0.002000000000;
	geneticSignature[18][G][CG_GC][C] = 0.000000000000;
	geneticSignature[18][G][CG_GC][G] = 0.000000000000;
	geneticSignature[18][G][CG_GC][T] = 0.000000000000;
	geneticSignature[18][G][CG_TA][A] = 0.037400000000;
	geneticSignature[18][G][CG_TA][C] = 0.061400000000;
	geneticSignature[18][G][CG_TA][G] = 0.027800000000;
	geneticSignature[18][G][CG_TA][T] = 0.091700000000;
	geneticSignature[18][G][TA_AT][A] = 0.002600000000;
	geneticSignature[18][G][TA_AT][C] = 0.000000000000;
	geneticSignature[18][G][TA_AT][G] = 0.001600000000;
	geneticSignature[18][G][TA_AT][T] = 0.005200000000;
	geneticSignature[18][G][TA_CG][A] = 0.003900000000;
	geneticSignature[18][G][TA_CG][C] = 0.003000000000;
	geneticSignature[18][G][TA_CG][G] = 0.006000000000;
	geneticSignature[18][G][TA_CG][T] = 0.009900000000;
	geneticSignature[18][G][TA_GC][A] = 0.000000000000;
	geneticSignature[18][G][TA_GC][C] = 0.000000000000;
	geneticSignature[18][G][TA_GC][G] = 0.004300000000;
	geneticSignature[18][G][TA_GC][T] = 0.002500000000;
	geneticSignature[18][T][CG_AT][A] = 0.005100000000;
	geneticSignature[18][T][CG_AT][C] = 0.006300000000;
	geneticSignature[18][T][CG_AT][G] = 0.001800000000;
	geneticSignature[18][T][CG_AT][T] = 0.008700000000;
	geneticSignature[18][T][CG_GC][A] = 0.000500000000;
	geneticSignature[18][T][CG_GC][C] = 0.001100000000;
	geneticSignature[18][T][CG_GC][G] = 0.000000000000;
	geneticSignature[18][T][CG_GC][T] = 0.010500000000;
	geneticSignature[18][T][CG_TA][A] = 0.021800000000;
	geneticSignature[18][T][CG_TA][C] = 0.033000000000;
	geneticSignature[18][T][CG_TA][G] = 0.009000000000;
	geneticSignature[18][T][CG_TA][T] = 0.026700000000;
	geneticSignature[18][T][TA_AT][A] = 0.003900000000;
	geneticSignature[18][T][TA_AT][C] = 0.004800000000;
	geneticSignature[18][T][TA_AT][G] = 0.005200000000;
	geneticSignature[18][T][TA_AT][T] = 0.008500000000;
	geneticSignature[18][T][TA_CG][A] = 0.005200000000;
	geneticSignature[18][T][TA_CG][C] = 0.002000000000;
	geneticSignature[18][T][TA_CG][G] = 0.005700000000;
	geneticSignature[18][T][TA_CG][T] = 0.003800000000;
	geneticSignature[18][T][TA_GC][A] = 0.003200000000;
	geneticSignature[18][T][TA_GC][C] = 0.001800000000;
	geneticSignature[18][T][TA_GC][G] = 0.001100000000;
	geneticSignature[18][T][TA_GC][T] = 0.001300000000;
	
	/* Signature 20 */
	geneticSignature[19][A][CG_AT][A] = 0.001179961596;
	geneticSignature[19][A][CG_AT][C] = 0.002211505148;
	geneticSignature[19][A][CG_AT][G] = 0.000000161691;
	geneticSignature[19][A][CG_AT][T] = 0.003008009987;
	geneticSignature[19][A][CG_GC][A] = 0.000697041070;
	geneticSignature[19][A][CG_GC][C] = 0.002059310006;
	geneticSignature[19][A][CG_GC][G] = 0.000012734958;
	geneticSignature[19][A][CG_GC][T] = 0.000848587116;
	geneticSignature[19][A][CG_TA][A] = 0.032858047272;
	geneticSignature[19][A][CG_TA][C] = 0.022196046913;
	geneticSignature[19][A][CG_TA][G] = 0.034572014703;
	geneticSignature[19][A][CG_TA][T] = 0.018819559611;
	geneticSignature[19][A][TA_AT][A] = 0.000574401358;
	geneticSignature[19][A][TA_AT][C] = 0.001971462059;
	geneticSignature[19][A][TA_AT][G] = 0.000190586616;
	geneticSignature[19][A][TA_AT][T] = 0.007421103528;
	geneticSignature[19][A][TA_CG][A] = 0.016395062964;
	geneticSignature[19][A][TA_CG][C] = 0.019251793639;
	geneticSignature[19][A][TA_CG][G] = 0.054784918009;
	geneticSignature[19][A][TA_CG][T] = 0.007341269916;
	geneticSignature[19][A][TA_GC][A] = 0.000001765291;
	geneticSignature[19][A][TA_GC][C] = 0.000381387913;
	geneticSignature[19][A][TA_GC][G] = 0.000658758087;
	geneticSignature[19][A][TA_GC][T] = 0.000532125222;
	geneticSignature[19][C][CG_AT][A] = 0.017377110647;
	geneticSignature[19][C][CG_AT][C] = 0.036502462984;
	geneticSignature[19][C][CG_AT][G] = 0.012482587542;
	geneticSignature[19][C][CG_AT][T] = 0.103401226249;
	geneticSignature[19][C][CG_GC][A] = 0.000013316260;
	geneticSignature[19][C][CG_GC][C] = 0.000548144708;
	geneticSignature[19][C][CG_GC][G] = 0.000000000000;
	geneticSignature[19][C][CG_GC][T] = 0.000120730556;
	geneticSignature[19][C][CG_TA][A] = 0.011145185306;
	geneticSignature[19][C][CG_TA][C] = 0.018152746866;
	geneticSignature[19][C][CG_TA][G] = 0.044384942487;
	geneticSignature[19][C][CG_TA][T] = 0.013847136214;
	geneticSignature[19][C][TA_AT][A] = 0.000045042364;
	geneticSignature[19][C][TA_AT][C] = 0.004389055645;
	geneticSignature[19][C][TA_AT][G] = 0.001127835842;
	geneticSignature[19][C][TA_AT][T] = 0.002385541321;
	geneticSignature[19][C][TA_CG][A] = 0.014867696528;
	geneticSignature[19][C][TA_CG][C] = 0.018356161025;
	geneticSignature[19][C][TA_CG][G] = 0.074150562563;
	geneticSignature[19][C][TA_CG][T] = 0.011001118253;
	geneticSignature[19][C][TA_GC][A] = 0.000023264084;
	geneticSignature[19][C][TA_GC][C] = 0.008476494525;
	geneticSignature[19][C][TA_GC][G] = 0.015383776115;
	geneticSignature[19][C][TA_GC][T] = 0.002185394659;
	geneticSignature[19][G][CG_AT][A] = 0.001116123789;
	geneticSignature[19][G][CG_AT][C] = 0.003271428605;
	geneticSignature[19][G][CG_AT][G] = 0.003751612508;
	geneticSignature[19][G][CG_AT][T] = 0.012937194450;
	geneticSignature[19][G][CG_GC][A] = 0.001339769321;
	geneticSignature[19][G][CG_GC][C] = 0.001811151475;
	geneticSignature[19][G][CG_GC][G] = 0.000000637538;
	geneticSignature[19][G][CG_GC][T] = 0.001238264182;
	geneticSignature[19][G][CG_TA][A] = 0.056793947985;
	geneticSignature[19][G][CG_TA][C] = 0.054429857270;
	geneticSignature[19][G][CG_TA][G] = 0.004592688609;
	geneticSignature[19][G][CG_TA][T] = 0.049580863753;
	geneticSignature[19][G][TA_AT][A] = 0.000163129836;
	geneticSignature[19][G][TA_AT][C] = 0.003799179503;
	geneticSignature[19][G][TA_AT][G] = 0.000828333700;
	geneticSignature[19][G][TA_AT][T] = 0.001900746587;
	geneticSignature[19][G][TA_CG][A] = 0.002469317074;
	geneticSignature[19][G][TA_CG][C] = 0.001565632906;
	geneticSignature[19][G][TA_CG][G] = 0.027341755021;
	geneticSignature[19][G][TA_CG][T] = 0.001498264796;
	geneticSignature[19][G][TA_GC][A] = 0.000003579149;
	geneticSignature[19][G][TA_GC][C] = 0.002830575073;
	geneticSignature[19][G][TA_GC][G] = 0.002733219405;
	geneticSignature[19][G][TA_GC][T] = 0.003558558565;
	geneticSignature[19][T][CG_AT][A] = 0.000688299692;
	geneticSignature[19][T][CG_AT][C] = 0.004058229060;
	geneticSignature[19][T][CG_AT][G] = 0.001001102231;
	geneticSignature[19][T][CG_AT][T] = 0.012229104507;
	geneticSignature[19][T][CG_GC][A] = 0.000024298469;
	geneticSignature[19][T][CG_GC][C] = 0.000151998550;
	geneticSignature[19][T][CG_GC][G] = 0.000000000000;
	geneticSignature[19][T][CG_GC][T] = 0.000683059976;
	geneticSignature[19][T][CG_TA][A] = 0.010710322070;
	geneticSignature[19][T][CG_TA][C] = 0.008175509770;
	geneticSignature[19][T][CG_TA][G] = 0.023163899202;
	geneticSignature[19][T][CG_TA][T] = 0.009540087238;
	geneticSignature[19][T][TA_AT][A] = 0.000924547968;
	geneticSignature[19][T][TA_AT][C] = 0.000708206814;
	geneticSignature[19][T][TA_AT][G] = 0.000097003127;
	geneticSignature[19][T][TA_AT][T] = 0.002313489060;
	geneticSignature[19][T][TA_CG][A] = 0.005734229562;
	geneticSignature[19][T][TA_CG][C] = 0.011234254668;
	geneticSignature[19][T][TA_CG][G] = 0.023767611345;
	geneticSignature[19][T][TA_CG][T] = 0.005395186301;
	geneticSignature[19][T][TA_GC][A] = 0.000000269147;
	geneticSignature[19][T][TA_GC][C] = 0.000377234437;
	geneticSignature[19][T][TA_GC][G] = 0.000515421599;
	geneticSignature[19][T][TA_GC][T] = 0.000615656691;
	
	/* Signature 21 */
	geneticSignature[20][A][CG_AT][A] = 0.000100000000;
	geneticSignature[20][A][CG_AT][C] = 0.000700000000;
	geneticSignature[20][A][CG_AT][G] = 0.000000000000;
	geneticSignature[20][A][CG_AT][T] = 0.000600000000;
	geneticSignature[20][A][CG_GC][A] = 0.000500000000;
	geneticSignature[20][A][CG_GC][C] = 0.000800000000;
	geneticSignature[20][A][CG_GC][G] = 0.000000000000;
	geneticSignature[20][A][CG_GC][T] = 0.001800000000;
	geneticSignature[20][A][CG_TA][A] = 0.005100000000;
	geneticSignature[20][A][CG_TA][C] = 0.006200000000;
	geneticSignature[20][A][CG_TA][G] = 0.025600000000;
	geneticSignature[20][A][CG_TA][T] = 0.003000000000;
	geneticSignature[20][A][TA_AT][A] = 0.008300000000;
	geneticSignature[20][A][TA_AT][C] = 0.029200000000;
	geneticSignature[20][A][TA_AT][G] = 0.002700000000;
	geneticSignature[20][A][TA_AT][T] = 0.004300000000;
	geneticSignature[20][A][TA_CG][A] = 0.026500000000;
	geneticSignature[20][A][TA_CG][C] = 0.016500000000;
	geneticSignature[20][A][TA_CG][G] = 0.022400000000;
	geneticSignature[20][A][TA_CG][T] = 0.018900000000;
	geneticSignature[20][A][TA_GC][A] = 0.000000000000;
	geneticSignature[20][A][TA_GC][C] = 0.003100000000;
	geneticSignature[20][A][TA_GC][G] = 0.001600000000;
	geneticSignature[20][A][TA_GC][T] = 0.001800000000;
	geneticSignature[20][C][CG_AT][A] = 0.002000000000;
	geneticSignature[20][C][CG_AT][C] = 0.001400000000;
	geneticSignature[20][C][CG_AT][G] = 0.002700000000;
	geneticSignature[20][C][CG_AT][T] = 0.005600000000;
	geneticSignature[20][C][CG_GC][A] = 0.000100000000;
	geneticSignature[20][C][CG_GC][C] = 0.000000000000;
	geneticSignature[20][C][CG_GC][G] = 0.000000000000;
	geneticSignature[20][C][CG_GC][T] = 0.000300000000;
	geneticSignature[20][C][CG_TA][A] = 0.003400000000;
	geneticSignature[20][C][CG_TA][C] = 0.009100000000;
	geneticSignature[20][C][CG_TA][G] = 0.031800000000;
	geneticSignature[20][C][CG_TA][T] = 0.004000000000;
	geneticSignature[20][C][TA_AT][A] = 0.000000000000;
	geneticSignature[20][C][TA_AT][C] = 0.003700000000;
	geneticSignature[20][C][TA_AT][G] = 0.002500000000;
	geneticSignature[20][C][TA_AT][T] = 0.001000000000;
	geneticSignature[20][C][TA_CG][A] = 0.021900000000;
	geneticSignature[20][C][TA_CG][C] = 0.010000000000;
	geneticSignature[20][C][TA_CG][G] = 0.021100000000;
	geneticSignature[20][C][TA_CG][T] = 0.020400000000;
	geneticSignature[20][C][TA_GC][A] = 0.000000000000;
	geneticSignature[20][C][TA_GC][C] = 0.000500000000;
	geneticSignature[20][C][TA_GC][G] = 0.000400000000;
	geneticSignature[20][C][TA_GC][T] = 0.003200000000;
	geneticSignature[20][G][CG_AT][A] = 0.000100000000;
	geneticSignature[20][G][CG_AT][C] = 0.003800000000;
	geneticSignature[20][G][CG_AT][G] = 0.000300000000;
	geneticSignature[20][G][CG_AT][T] = 0.002300000000;
	geneticSignature[20][G][CG_GC][A] = 0.000400000000;
	geneticSignature[20][G][CG_GC][C] = 0.004200000000;
	geneticSignature[20][G][CG_GC][G] = 0.000000000000;
	geneticSignature[20][G][CG_GC][T] = 0.000400000000;
	geneticSignature[20][G][CG_TA][A] = 0.016300000000;
	geneticSignature[20][G][CG_TA][C] = 0.039200000000;
	geneticSignature[20][G][CG_TA][G] = 0.001900000000;
	geneticSignature[20][G][CG_TA][T] = 0.016600000000;
	geneticSignature[20][G][TA_AT][A] = 0.000000000000;
	geneticSignature[20][G][TA_AT][C] = 0.014200000000;
	geneticSignature[20][G][TA_AT][G] = 0.003100000000;
	geneticSignature[20][G][TA_AT][T] = 0.004100000000;
	geneticSignature[20][G][TA_CG][A] = 0.142600000000;
	geneticSignature[20][G][TA_CG][C] = 0.066500000000;
	geneticSignature[20][G][TA_CG][G] = 0.088400000000;
	geneticSignature[20][G][TA_CG][T] = 0.100300000000;
	geneticSignature[20][G][TA_GC][A] = 0.000000000000;
	geneticSignature[20][G][TA_GC][C] = 0.000600000000;
	geneticSignature[20][G][TA_GC][G] = 0.000400000000;
	geneticSignature[20][G][TA_GC][T] = 0.000800000000;
	geneticSignature[20][T][CG_AT][A] = 0.000100000000;
	geneticSignature[20][T][CG_AT][C] = 0.000500000000;
	geneticSignature[20][T][CG_AT][G] = 0.000000000000;
	geneticSignature[20][T][CG_AT][T] = 0.000400000000;
	geneticSignature[20][T][CG_GC][A] = 0.000200000000;
	geneticSignature[20][T][CG_GC][C] = 0.000300000000;
	geneticSignature[20][T][CG_GC][G] = 0.000000000000;
	geneticSignature[20][T][CG_GC][T] = 0.000300000000;
	geneticSignature[20][T][CG_TA][A] = 0.006400000000;
	geneticSignature[20][T][CG_TA][C] = 0.008600000000;
	geneticSignature[20][T][CG_TA][G] = 0.012600000000;
	geneticSignature[20][T][CG_TA][T] = 0.006400000000;
	geneticSignature[20][T][TA_AT][A] = 0.002700000000;
	geneticSignature[20][T][TA_AT][C] = 0.004500000000;
	geneticSignature[20][T][TA_AT][G] = 0.000000000000;
	geneticSignature[20][T][TA_AT][T] = 0.000800000000;
	geneticSignature[20][T][TA_CG][A] = 0.038900000000;
	geneticSignature[20][T][TA_CG][C] = 0.031300000000;
	geneticSignature[20][T][TA_CG][G] = 0.024900000000;
	geneticSignature[20][T][TA_CG][T] = 0.027400000000;
	geneticSignature[20][T][TA_GC][A] = 0.000000000000;
	geneticSignature[20][T][TA_GC][C] = 0.001800000000;
	geneticSignature[20][T][TA_GC][G] = 0.000300000000;
	geneticSignature[20][T][TA_GC][T] = 0.000300000000;
	
	/* Signature 22 */
	geneticSignature[21][A][CG_AT][A] = 0.001504070375;
	geneticSignature[21][A][CG_AT][C] = 0.002451011015;
	geneticSignature[21][A][CG_AT][G] = 0.000000000000;
	geneticSignature[21][A][CG_AT][T] = 0.000922452518;
	geneticSignature[21][A][CG_GC][A] = 0.000527644040;
	geneticSignature[21][A][CG_GC][C] = 0.000000000000;
	geneticSignature[21][A][CG_GC][G] = 0.000000000000;
	geneticSignature[21][A][CG_GC][T] = 0.000299454735;
	geneticSignature[21][A][CG_TA][A] = 0.003113389695;
	geneticSignature[21][A][CG_TA][C] = 0.001524860290;
	geneticSignature[21][A][CG_TA][G] = 0.003625641201;
	geneticSignature[21][A][CG_TA][T] = 0.000000000000;
	geneticSignature[21][A][TA_AT][A] = 0.049619229712;
	geneticSignature[21][A][TA_AT][C] = 0.011666740464;
	geneticSignature[21][A][TA_AT][G] = 0.067915454213;
	geneticSignature[21][A][TA_AT][T] = 0.014599917580;
	geneticSignature[21][A][TA_CG][A] = 0.016839930949;
	geneticSignature[21][A][TA_CG][C] = 0.001108262382;
	geneticSignature[21][A][TA_CG][G] = 0.004913616405;
	geneticSignature[21][A][TA_CG][T] = 0.002630523933;
	geneticSignature[21][A][TA_GC][A] = 0.001651998615;
	geneticSignature[21][A][TA_GC][C] = 0.000000000000;
	geneticSignature[21][A][TA_GC][G] = 0.001086872758;
	geneticSignature[21][A][TA_GC][T] = 0.000000000000;
	geneticSignature[21][C][CG_AT][A] = 0.004549692944;
	geneticSignature[21][C][CG_AT][C] = 0.003764473854;
	geneticSignature[21][C][CG_AT][G] = 0.000900163331;
	geneticSignature[21][C][CG_AT][T] = 0.004439846231;
	geneticSignature[21][C][CG_GC][A] = 0.000582017663;
	geneticSignature[21][C][CG_GC][C] = 0.000825299647;
	geneticSignature[21][C][CG_GC][G] = 0.000382114636;
	geneticSignature[21][C][CG_GC][T] = 0.001760645911;
	geneticSignature[21][C][CG_TA][A] = 0.007731349522;
	geneticSignature[21][C][CG_TA][C] = 0.007110850526;
	geneticSignature[21][C][CG_TA][G] = 0.005502030965;
	geneticSignature[21][C][CG_TA][T] = 0.004169777241;
	geneticSignature[21][C][TA_AT][A] = 0.086898545516;
	geneticSignature[21][C][TA_AT][C] = 0.053706846809;
	geneticSignature[21][C][TA_AT][G] = 0.213220866558;
	geneticSignature[21][C][TA_AT][T] = 0.061827507476;
	geneticSignature[21][C][TA_CG][A] = 0.004027346334;
	geneticSignature[21][C][TA_CG][C] = 0.001352443929;
	geneticSignature[21][C][TA_CG][G] = 0.002749666137;
	geneticSignature[21][C][TA_CG][T] = 0.002363353537;
	geneticSignature[21][C][TA_GC][A] = 0.001120356515;
	geneticSignature[21][C][TA_GC][C] = 0.001064583571;
	geneticSignature[21][C][TA_GC][G] = 0.004188568126;
	geneticSignature[21][C][TA_GC][T] = 0.001629409573;
	geneticSignature[21][G][CG_AT][A] = 0.001298370161;
	geneticSignature[21][G][CG_AT][C] = 0.001809622152;
	geneticSignature[21][G][CG_AT][G] = 0.000333838055;
	geneticSignature[21][G][CG_AT][T] = 0.000519148161;
	geneticSignature[21][G][CG_GC][A] = 0.000000000000;
	geneticSignature[21][G][CG_GC][C] = 0.000000000000;
	geneticSignature[21][G][CG_GC][G] = 0.000214695851;
	geneticSignature[21][G][CG_GC][T] = 0.000538438803;
	geneticSignature[21][G][CG_TA][A] = 0.001915370854;
	geneticSignature[21][G][CG_TA][C] = 0.003229133547;
	geneticSignature[21][G][CG_TA][G] = 0.003300598879;
	geneticSignature[21][G][CG_TA][T] = 0.001114059570;
	geneticSignature[21][G][TA_AT][A] = 0.053709145693;
	geneticSignature[21][G][TA_AT][C] = 0.009489396694;
	geneticSignature[21][G][TA_AT][G] = 0.050293902428;
	geneticSignature[21][G][TA_AT][T] = 0.010601457233;
	geneticSignature[21][G][TA_CG][A] = 0.004217454113;
	geneticSignature[21][G][TA_CG][C] = 0.000000000000;
	geneticSignature[21][G][TA_CG][G] = 0.001474884534;
	geneticSignature[21][G][TA_CG][T] = 0.001561042738;
	geneticSignature[21][G][TA_GC][A] = 0.000000000000;
	geneticSignature[21][G][TA_GC][C] = 0.000000000000;
	geneticSignature[21][G][TA_GC][G] = 0.001877589181;
	geneticSignature[21][G][TA_GC][T] = 0.000000000000;
	geneticSignature[21][T][CG_AT][A] = 0.004051634552;
	geneticSignature[21][T][CG_AT][C] = 0.002739770937;
	geneticSignature[21][T][CG_AT][G] = 0.000513151070;
	geneticSignature[21][T][CG_AT][T] = 0.003605650899;
	geneticSignature[21][T][CG_GC][A] = 0.000225490615;
	geneticSignature[21][T][CG_GC][C] = 0.000628695020;
	geneticSignature[21][T][CG_GC][G] = 0.000395807994;
	geneticSignature[21][T][CG_GC][T] = 0.000257375147;
	geneticSignature[21][T][CG_TA][A] = 0.002016721688;
	geneticSignature[21][T][CG_TA][C] = 0.001990834246;
	geneticSignature[21][T][CG_TA][G] = 0.001498473091;
	geneticSignature[21][T][CG_TA][T] = 0.001182226502;
	geneticSignature[21][T][TA_AT][A] = 0.040810502825;
	geneticSignature[21][T][TA_AT][C] = 0.025570395801;
	geneticSignature[21][T][TA_AT][G] = 0.069845218085;
	geneticSignature[21][T][TA_AT][T] = 0.023579061797;
	geneticSignature[21][T][TA_CG][A] = 0.004803669740;
	geneticSignature[21][T][TA_CG][C] = 0.000912157512;
	geneticSignature[21][T][TA_CG][G] = 0.001781735680;
	geneticSignature[21][T][TA_CG][T] = 0.000000000000;
	geneticSignature[21][T][TA_GC][A] = 0.001651698761;
	geneticSignature[21][T][TA_GC][C] = 0.000000000000;
	geneticSignature[21][T][TA_GC][G] = 0.002572751958;
	geneticSignature[21][T][TA_GC][T] = 0.000000000000;
	
	/* Signature 23 */
	geneticSignature[22][A][CG_AT][A] = 0.000453360683;
	geneticSignature[22][A][CG_AT][C] = 0.000366800484;
	geneticSignature[22][A][CG_AT][G] = 0.000000000000;
	geneticSignature[22][A][CG_AT][T] = 0.000000000000;
	geneticSignature[22][A][CG_GC][A] = 0.000000000000;
	geneticSignature[22][A][CG_GC][C] = 0.000000000000;
	geneticSignature[22][A][CG_GC][G] = 0.000000000000;
	geneticSignature[22][A][CG_GC][T] = 0.000000000000;
	geneticSignature[22][A][CG_TA][A] = 0.019767154372;
	geneticSignature[22][A][CG_TA][C] = 0.081880579925;
	geneticSignature[22][A][CG_TA][G] = 0.009248715085;
	geneticSignature[22][A][CG_TA][T] = 0.033209652209;
	geneticSignature[22][A][TA_AT][A] = 0.000000000000;
	geneticSignature[22][A][TA_AT][C] = 0.000000000000;
	geneticSignature[22][A][TA_AT][G] = 0.000237418521;
	geneticSignature[22][A][TA_AT][T] = 0.000000000000;
	geneticSignature[22][A][TA_CG][A] = 0.001068448820;
	geneticSignature[22][A][TA_CG][C] = 0.000221573159;
	geneticSignature[22][A][TA_CG][G] = 0.000498801514;
	geneticSignature[22][A][TA_CG][T] = 0.000313240541;
	geneticSignature[22][A][TA_GC][A] = 0.000000000000;
	geneticSignature[22][A][TA_GC][C] = 0.000000000000;
	geneticSignature[22][A][TA_GC][G] = 0.000000000000;
	geneticSignature[22][A][TA_GC][T] = 0.000000000000;
	geneticSignature[22][C][CG_AT][A] = 0.000164739382;
	geneticSignature[22][C][CG_AT][C] = 0.000736874802;
	geneticSignature[22][C][CG_AT][G] = 0.000163953661;
	geneticSignature[22][C][CG_AT][T] = 0.000722731835;
	geneticSignature[22][C][CG_GC][A] = 0.000199049174;
	geneticSignature[22][C][CG_GC][C] = 0.000283776026;
	geneticSignature[22][C][CG_GC][G] = 0.000000000000;
	geneticSignature[22][C][CG_GC][T] = 0.000195775338;
	geneticSignature[22][C][CG_TA][A] = 0.060572627805;
	geneticSignature[22][C][CG_TA][C] = 0.186375634076;
	geneticSignature[22][C][CG_TA][G] = 0.015149082593;
	geneticSignature[22][C][CG_TA][T] = 0.156015396977;
	geneticSignature[22][C][TA_AT][A] = 0.000594528453;
	geneticSignature[22][C][TA_AT][C] = 0.000000000000;
	geneticSignature[22][C][TA_AT][G] = 0.000173120400;
	geneticSignature[22][C][TA_AT][T] = 0.000457813099;
	geneticSignature[22][C][TA_CG][A] = 0.000000000000;
	geneticSignature[22][C][TA_CG][C] = 0.000000000000;
	geneticSignature[22][C][TA_CG][G] = 0.000320704886;
	geneticSignature[22][C][TA_CG][T] = 0.000000000000;
	geneticSignature[22][C][TA_GC][A] = 0.000000000000;
	geneticSignature[22][C][TA_GC][C] = 0.000190144342;
	geneticSignature[22][C][TA_GC][G] = 0.000000000000;
	geneticSignature[22][C][TA_GC][T] = 0.000210834980;
	geneticSignature[22][G][CG_AT][A] = 0.000349907495;
	geneticSignature[22][G][CG_AT][C] = 0.000568337772;
	geneticSignature[22][G][CG_AT][G] = 0.000149417834;
	geneticSignature[22][G][CG_AT][T] = 0.000000000000;
	geneticSignature[22][G][CG_GC][A] = 0.000000000000;
	geneticSignature[22][G][CG_GC][C] = 0.000137501074;
	geneticSignature[22][G][CG_GC][G] = 0.000000000000;
	geneticSignature[22][G][CG_GC][T] = 0.000000000000;
	geneticSignature[22][G][CG_TA][A] = 0.053282058965;
	geneticSignature[22][G][CG_TA][C] = 0.162918343743;
	geneticSignature[22][G][CG_TA][G] = 0.013046494744;
	geneticSignature[22][G][CG_TA][T] = 0.107590399754;
	geneticSignature[22][G][TA_AT][A] = 0.000000000000;
	geneticSignature[22][G][TA_AT][C] = 0.000183203812;
	geneticSignature[22][G][TA_AT][G] = 0.000000000000;
	geneticSignature[22][G][TA_AT][T] = 0.000000000000;
	geneticSignature[22][G][TA_CG][A] = 0.000251168628;
	geneticSignature[22][G][TA_CG][C] = 0.000538218489;
	geneticSignature[22][G][TA_CG][G] = 0.000000000000;
	geneticSignature[22][G][TA_CG][T] = 0.000995769681;
	geneticSignature[22][G][TA_GC][A] = 0.000000000000;
	geneticSignature[22][G][TA_GC][C] = 0.000000000000;
	geneticSignature[22][G][TA_GC][G] = 0.000187132414;
	geneticSignature[22][G][TA_GC][T] = 0.000000000000;
	geneticSignature[22][T][CG_AT][A] = 0.002071289985;
	geneticSignature[22][T][CG_AT][C] = 0.000696410201;
	geneticSignature[22][T][CG_AT][G] = 0.000099393633;
	geneticSignature[22][T][CG_AT][T] = 0.000207430191;
	geneticSignature[22][T][CG_GC][A] = 0.000230608944;
	geneticSignature[22][T][CG_GC][C] = 0.000165787009;
	geneticSignature[22][T][CG_GC][G] = 0.000000000000;
	geneticSignature[22][T][CG_GC][T] = 0.000438955809;
	geneticSignature[22][T][CG_TA][A] = 0.014558613696;
	geneticSignature[22][T][CG_TA][C] = 0.043510446939;
	geneticSignature[22][T][CG_TA][G] = 0.002752640544;
	geneticSignature[22][T][CG_TA][T] = 0.024328785234;
	geneticSignature[22][T][TA_AT][A] = 0.000000000000;
	geneticSignature[22][T][TA_AT][C] = 0.000000000000;
	geneticSignature[22][T][TA_AT][G] = 0.000231525618;
	geneticSignature[22][T][TA_AT][T] = 0.000000000000;
	geneticSignature[22][T][TA_CG][A] = 0.000000000000;
	geneticSignature[22][T][TA_CG][C] = 0.000230608944;
	geneticSignature[22][T][TA_CG][G] = 0.000239513775;
	geneticSignature[22][T][TA_CG][T] = 0.000000000000;
	geneticSignature[22][T][TA_GC][A] = 0.000000000000;
	geneticSignature[22][T][TA_GC][C] = 0.000000000000;
	geneticSignature[22][T][TA_GC][G] = 0.000247501933;
	geneticSignature[22][T][TA_GC][T] = 0.000000000000;
	
	/* Signature 24 */
	geneticSignature[23][A][CG_AT][A] = 0.028645992536;
	geneticSignature[23][A][CG_AT][C] = 0.020214638433;
	geneticSignature[23][A][CG_AT][G] = 0.020478996485;
	geneticSignature[23][A][CG_AT][T] = 0.024600145425;
	geneticSignature[23][A][CG_GC][A] = 0.011993038821;
	geneticSignature[23][A][CG_GC][C] = 0.008425119792;
	geneticSignature[23][A][CG_GC][G] = 0.000000000000;
	geneticSignature[23][A][CG_GC][T] = 0.003881383185;
	geneticSignature[23][A][CG_TA][A] = 0.006315518136;
	geneticSignature[23][A][CG_TA][C] = 0.003844326917;
	geneticSignature[23][A][CG_TA][G] = 0.003110664425;
	geneticSignature[23][A][CG_TA][T] = 0.003420418673;
	geneticSignature[23][A][TA_AT][A] = 0.001166747126;
	geneticSignature[23][A][TA_AT][C] = 0.000015173057;
	geneticSignature[23][A][TA_AT][G] = 0.006332455573;
	geneticSignature[23][A][TA_AT][T] = 0.000004967216;
	geneticSignature[23][A][TA_CG][A] = 0.004726009142;
	geneticSignature[23][A][TA_CG][C] = 0.000627949341;
	geneticSignature[23][A][TA_CG][G] = 0.002723758627;
	geneticSignature[23][A][TA_CG][T] = 0.007122368470;
	geneticSignature[23][A][TA_GC][A] = 0.000000000000;
	geneticSignature[23][A][TA_GC][C] = 0.001463950688;
	geneticSignature[23][A][TA_GC][G] = 0.000847612530;
	geneticSignature[23][A][TA_GC][T] = 0.001075455294;
	geneticSignature[23][C][CG_AT][A] = 0.063559283793;
	geneticSignature[23][C][CG_AT][C] = 0.033757004716;
	geneticSignature[23][C][CG_AT][G] = 0.022428985806;
	geneticSignature[23][C][CG_AT][T] = 0.020086515438;
	geneticSignature[23][C][CG_GC][A] = 0.013476821609;
	geneticSignature[23][C][CG_GC][C] = 0.016105687737;
	geneticSignature[23][C][CG_GC][G] = 0.000797471998;
	geneticSignature[23][C][CG_GC][T] = 0.010388665882;
	geneticSignature[23][C][CG_TA][A] = 0.006035447394;
	geneticSignature[23][C][CG_TA][C] = 0.000000000000;
	geneticSignature[23][C][CG_TA][G] = 0.002924419074;
	geneticSignature[23][C][CG_TA][T] = 0.003971201575;
	geneticSignature[23][C][TA_AT][A] = 0.002766634838;
	geneticSignature[23][C][TA_AT][C] = 0.002694462454;
	geneticSignature[23][C][TA_AT][G] = 0.006911164721;
	geneticSignature[23][C][TA_AT][T] = 0.002915200165;
	geneticSignature[23][C][TA_CG][A] = 0.001848876535;
	geneticSignature[23][C][TA_CG][C] = 0.004453689857;
	geneticSignature[23][C][TA_CG][G] = 0.000000000000;
	geneticSignature[23][C][TA_CG][T] = 0.001597389007;
	geneticSignature[23][C][TA_GC][A] = 0.000000000000;
	geneticSignature[23][C][TA_GC][C] = 0.002185437348;
	geneticSignature[23][C][TA_GC][G] = 0.000113909674;
	geneticSignature[23][C][TA_GC][T] = 0.002533718333;
	geneticSignature[23][G][CG_AT][A] = 0.054676448679;
	geneticSignature[23][G][CG_AT][C] = 0.109945988997;
	geneticSignature[23][G][CG_AT][G] = 0.046524869010;
	geneticSignature[23][G][CG_AT][T] = 0.050428709482;
	geneticSignature[23][G][CG_GC][A] = 0.004945060708;
	geneticSignature[23][G][CG_GC][C] = 0.009369875774;
	geneticSignature[23][G][CG_GC][G] = 0.005625726540;
	geneticSignature[23][G][CG_GC][T] = 0.003055770064;
	geneticSignature[23][G][CG_TA][A] = 0.023679051295;
	geneticSignature[23][G][CG_TA][C] = 0.015919201840;
	geneticSignature[23][G][CG_TA][G] = 0.012648077606;
	geneticSignature[23][G][CG_TA][T] = 0.018129778378;
	geneticSignature[23][G][TA_AT][A] = 0.002225127336;
	geneticSignature[23][G][TA_AT][C] = 0.004853149157;
	geneticSignature[23][G][TA_AT][G] = 0.000195758628;
	geneticSignature[23][G][TA_AT][T] = 0.000000000000;
	geneticSignature[23][G][TA_CG][A] = 0.001269749840;
	geneticSignature[23][G][TA_CG][C] = 0.006710339996;
	geneticSignature[23][G][TA_CG][G] = 0.000277684976;
	geneticSignature[23][G][TA_CG][T] = 0.004238477669;
	geneticSignature[23][G][TA_GC][A] = 0.000000000000;
	geneticSignature[23][G][TA_GC][C] = 0.001073632302;
	geneticSignature[23][G][TA_GC][G] = 0.002924696996;
	geneticSignature[23][G][TA_GC][T] = 0.000825098263;
	geneticSignature[23][T][CG_AT][A] = 0.031451263182;
	geneticSignature[23][T][CG_AT][C] = 0.062538293699;
	geneticSignature[23][T][CG_AT][G] = 0.012802590728;
	geneticSignature[23][T][CG_AT][T] = 0.030297679613;
	geneticSignature[23][T][CG_GC][A] = 0.010220857436;
	geneticSignature[23][T][CG_GC][C] = 0.007578365252;
	geneticSignature[23][T][CG_GC][G] = 0.001592714217;
	geneticSignature[23][T][CG_GC][T] = 0.006100727190;
	geneticSignature[23][T][CG_TA][A] = 0.026571894346;
	geneticSignature[23][T][CG_TA][C] = 0.012055691082;
	geneticSignature[23][T][CG_TA][G] = 0.005363359680;
	geneticSignature[23][T][CG_TA][T] = 0.005532499180;
	geneticSignature[23][T][TA_AT][A] = 0.000000000000;
	geneticSignature[23][T][TA_AT][C] = 0.007994129155;
	geneticSignature[23][T][TA_AT][G] = 0.011202143591;
	geneticSignature[23][T][TA_AT][T] = 0.000270578768;
	geneticSignature[23][T][TA_CG][A] = 0.001682291048;
	geneticSignature[23][T][TA_CG][C] = 0.002344527656;
	geneticSignature[23][T][TA_CG][G] = 0.000481274164;
	geneticSignature[23][T][TA_CG][T] = 0.000358148002;
	geneticSignature[23][T][TA_GC][A] = 0.000000000000;
	geneticSignature[23][T][TA_GC][C] = 0.000000000000;
	geneticSignature[23][T][TA_GC][G] = 0.001360504850;
	geneticSignature[23][T][TA_GC][T] = 0.000069515778;
	
	/* Signature 25 */
	geneticSignature[24][A][CG_AT][A] = 0.009896768001;
	geneticSignature[24][A][CG_AT][C] = 0.006998928770;
	geneticSignature[24][A][CG_AT][G] = 0.001448442998;
	geneticSignature[24][A][CG_AT][T] = 0.004966565004;
	geneticSignature[24][A][CG_GC][A] = 0.008032567646;
	geneticSignature[24][A][CG_GC][C] = 0.001635970413;
	geneticSignature[24][A][CG_GC][G] = 0.000000000000;
	geneticSignature[24][A][CG_GC][T] = 0.003428449701;
	geneticSignature[24][A][CG_TA][A] = 0.020987618053;
	geneticSignature[24][A][CG_TA][C] = 0.013141283697;
	geneticSignature[24][A][CG_TA][G] = 0.019659894285;
	geneticSignature[24][A][CG_TA][T] = 0.005728519312;
	geneticSignature[24][A][TA_AT][A] = 0.020430527125;
	geneticSignature[24][A][TA_AT][C] = 0.008892560661;
	geneticSignature[24][A][TA_AT][G] = 0.006241948480;
	geneticSignature[24][A][TA_AT][T] = 0.014850877622;
	geneticSignature[24][A][TA_CG][A] = 0.020663282773;
	geneticSignature[24][A][TA_CG][C] = 0.009502478424;
	geneticSignature[24][A][TA_CG][G] = 0.019911492456;
	geneticSignature[24][A][TA_CG][T] = 0.014488390255;
	geneticSignature[24][A][TA_GC][A] = 0.005281679682;
	geneticSignature[24][A][TA_GC][C] = 0.000000000000;
	geneticSignature[24][A][TA_GC][G] = 0.007136421644;
	geneticSignature[24][A][TA_GC][T] = 0.000000000000;
	geneticSignature[24][C][CG_AT][A] = 0.014832947875;
	geneticSignature[24][C][CG_AT][C] = 0.007822175302;
	geneticSignature[24][C][CG_AT][G] = 0.001276976732;
	geneticSignature[24][C][CG_AT][T] = 0.012563654719;
	geneticSignature[24][C][CG_GC][A] = 0.007200790410;
	geneticSignature[24][C][CG_GC][C] = 0.004598473117;
	geneticSignature[24][C][CG_GC][G] = 0.000823709283;
	geneticSignature[24][C][CG_GC][T] = 0.000196360325;
	geneticSignature[24][C][CG_TA][A] = 0.014333994691;
	geneticSignature[24][C][CG_TA][C] = 0.005936643659;
	geneticSignature[24][C][CG_TA][G] = 0.011559391627;
	geneticSignature[24][C][CG_TA][T] = 0.013632596885;
	geneticSignature[24][C][TA_AT][A] = 0.026296323089;
	geneticSignature[24][C][TA_AT][C] = 0.015799883085;
	geneticSignature[24][C][TA_AT][G] = 0.062860606381;
	geneticSignature[24][C][TA_AT][T] = 0.036622351112;
	geneticSignature[24][C][TA_CG][A] = 0.009028014894;
	geneticSignature[24][C][TA_CG][C] = 0.010771632420;
	geneticSignature[24][C][TA_CG][G] = 0.013350661310;
	geneticSignature[24][C][TA_CG][T] = 0.008961029966;
	geneticSignature[24][C][TA_GC][A] = 0.000000000000;
	geneticSignature[24][C][TA_GC][C] = 0.002886454337;
	geneticSignature[24][C][TA_GC][G] = 0.011769492499;
	geneticSignature[24][C][TA_GC][T] = 0.008550807482;
	geneticSignature[24][G][CG_AT][A] = 0.013465295053;
	geneticSignature[24][G][CG_AT][C] = 0.006468298058;
	geneticSignature[24][G][CG_AT][G] = 0.000658103089;
	geneticSignature[24][G][CG_AT][T] = 0.010473080347;
	geneticSignature[24][G][CG_GC][A] = 0.004169655524;
	geneticSignature[24][G][CG_GC][C] = 0.002392804944;
	geneticSignature[24][G][CG_GC][G] = 0.000418193916;
	geneticSignature[24][G][CG_GC][T] = 0.001994012217;
	geneticSignature[24][G][CG_TA][A] = 0.010038112013;
	geneticSignature[24][G][CG_TA][C] = 0.006953875155;
	geneticSignature[24][G][CG_TA][G] = 0.010468363027;
	geneticSignature[24][G][CG_TA][T] = 0.009823820735;
	geneticSignature[24][G][TA_AT][A] = 0.036217800837;
	geneticSignature[24][G][TA_AT][C] = 0.005847109647;
	geneticSignature[24][G][TA_AT][G] = 0.038241179315;
	geneticSignature[24][G][TA_AT][T] = 0.020167954419;
	geneticSignature[24][G][TA_CG][A] = 0.017489823879;
	geneticSignature[24][G][TA_CG][C] = 0.004045612446;
	geneticSignature[24][G][TA_CG][G] = 0.013402246274;
	geneticSignature[24][G][TA_CG][T] = 0.014159693736;
	geneticSignature[24][G][TA_GC][A] = 0.005546226924;
	geneticSignature[24][G][TA_GC][C] = 0.000000000000;
	geneticSignature[24][G][TA_GC][G] = 0.008685244444;
	geneticSignature[24][G][TA_GC][T] = 0.002768571683;
	geneticSignature[24][T][CG_AT][A] = 0.006938146585;
	geneticSignature[24][T][CG_AT][C] = 0.010246607400;
	geneticSignature[24][T][CG_AT][G] = 0.000000000000;
	geneticSignature[24][T][CG_AT][T] = 0.024625787226;
	geneticSignature[24][T][CG_GC][A] = 0.009798724567;
	geneticSignature[24][T][CG_GC][C] = 0.003266507150;
	geneticSignature[24][T][CG_GC][G] = 0.002057436753;
	geneticSignature[24][T][CG_GC][T] = 0.016400916850;
	geneticSignature[24][T][CG_TA][A] = 0.011077520800;
	geneticSignature[24][T][CG_TA][C] = 0.006448787540;
	geneticSignature[24][T][CG_TA][G] = 0.014083416181;
	geneticSignature[24][T][CG_TA][T] = 0.012418585885;
	geneticSignature[24][T][TA_AT][A] = 0.021830329049;
	geneticSignature[24][T][TA_AT][C] = 0.003405686728;
	geneticSignature[24][T][TA_AT][G] = 0.010191520401;
	geneticSignature[24][T][TA_AT][T] = 0.014527539313;
	geneticSignature[24][T][TA_CG][A] = 0.014515050090;
	geneticSignature[24][T][TA_CG][C] = 0.007406083457;
	geneticSignature[24][T][TA_CG][G] = 0.004892531217;
	geneticSignature[24][T][TA_CG][T] = 0.017014780759;
	geneticSignature[24][T][TA_GC][A] = 0.002081479927;
	geneticSignature[24][T][TA_GC][C] = 0.000578978775;
	geneticSignature[24][T][TA_GC][G] = 0.009429195885;
	geneticSignature[24][T][TA_GC][T] = 0.007869671577;
	
	/* Signature 26 */
	geneticSignature[25][A][CG_AT][A] = 0.002039772910;
	geneticSignature[25][A][CG_AT][C] = 0.001487162284;
	geneticSignature[25][A][CG_AT][G] = 0.000283945614;
	geneticSignature[25][A][CG_AT][T] = 0.000597865638;
	geneticSignature[25][A][CG_GC][A] = 0.001272881297;
	geneticSignature[25][A][CG_GC][C] = 0.001528194862;
	geneticSignature[25][A][CG_GC][G] = 0.000307246308;
	geneticSignature[25][A][CG_GC][T] = 0.002498251826;
	geneticSignature[25][A][CG_TA][A] = 0.005907232039;
	geneticSignature[25][A][CG_TA][C] = 0.010626457816;
	geneticSignature[25][A][CG_TA][G] = 0.019930323239;
	geneticSignature[25][A][CG_TA][T] = 0.011334530552;
	geneticSignature[25][A][TA_AT][A] = 0.004459339879;
	geneticSignature[25][A][TA_AT][C] = 0.012822242916;
	geneticSignature[25][A][TA_AT][G] = 0.001172344272;
	geneticSignature[25][A][TA_AT][T] = 0.003993137549;
	geneticSignature[25][A][TA_CG][A] = 0.055028652133;
	geneticSignature[25][A][TA_CG][C] = 0.027594604208;
	geneticSignature[25][A][TA_CG][G] = 0.051791044050;
	geneticSignature[25][A][TA_CG][T] = 0.039072244419;
	geneticSignature[25][A][TA_GC][A] = 0.000080653426;
	geneticSignature[25][A][TA_GC][C] = 0.000163171210;
	geneticSignature[25][A][TA_GC][G] = 0.001255079507;
	geneticSignature[25][A][TA_GC][T] = 0.001850383492;
	geneticSignature[25][C][CG_AT][A] = 0.003705850083;
	geneticSignature[25][C][CG_AT][C] = 0.003980723373;
	geneticSignature[25][C][CG_AT][G] = 0.000811741970;
	geneticSignature[25][C][CG_AT][T] = 0.019038431345;
	geneticSignature[25][C][CG_GC][A] = 0.001279106069;
	geneticSignature[25][C][CG_GC][C] = 0.001214977303;
	geneticSignature[25][C][CG_GC][G] = 0.000207832588;
	geneticSignature[25][C][CG_GC][T] = 0.002297026211;
	geneticSignature[25][C][CG_TA][A] = 0.006594444885;
	geneticSignature[25][C][CG_TA][C] = 0.006510631971;
	geneticSignature[25][C][CG_TA][G] = 0.011904935324;
	geneticSignature[25][C][CG_TA][T] = 0.006238556327;
	geneticSignature[25][C][TA_AT][A] = 0.003561422681;
	geneticSignature[25][C][TA_AT][C] = 0.003901610981;
	geneticSignature[25][C][TA_AT][G] = 0.002390304180;
	geneticSignature[25][C][TA_AT][T] = 0.001635922667;
	geneticSignature[25][C][TA_CG][A] = 0.037889377691;
	geneticSignature[25][C][TA_CG][C] = 0.021740734953;
	geneticSignature[25][C][TA_CG][G] = 0.047240103343;
	geneticSignature[25][C][TA_CG][T] = 0.020740621431;
	geneticSignature[25][C][TA_GC][A] = 0.000095396260;
	geneticSignature[25][C][TA_GC][C] = 0.003919455100;
	geneticSignature[25][C][TA_GC][G] = 0.005497357314;
	geneticSignature[25][C][TA_GC][T] = 0.006788718691;
	geneticSignature[25][G][CG_AT][A] = 0.001375311846;
	geneticSignature[25][G][CG_AT][C] = 0.001961639088;
	geneticSignature[25][G][CG_AT][G] = 0.000013229664;
	geneticSignature[25][G][CG_AT][T] = 0.001934996293;
	geneticSignature[25][G][CG_GC][A] = 0.001320607475;
	geneticSignature[25][G][CG_GC][C] = 0.001845501071;
	geneticSignature[25][G][CG_GC][G] = 0.000205060777;
	geneticSignature[25][G][CG_GC][T] = 0.001225532856;
	geneticSignature[25][G][CG_TA][A] = 0.009606515027;
	geneticSignature[25][G][CG_TA][C] = 0.019507426720;
	geneticSignature[25][G][CG_TA][G] = 0.022502717383;
	geneticSignature[25][G][CG_TA][T] = 0.017307472184;
	geneticSignature[25][G][TA_AT][A] = 0.002242886513;
	geneticSignature[25][G][TA_AT][C] = 0.005207287095;
	geneticSignature[25][G][TA_AT][G] = 0.001358121778;
	geneticSignature[25][G][TA_AT][T] = 0.002513112942;
	geneticSignature[25][G][TA_CG][A] = 0.098052824719;
	geneticSignature[25][G][TA_CG][C] = 0.040226363963;
	geneticSignature[25][G][TA_CG][G] = 0.044620700983;
	geneticSignature[25][G][TA_CG][T] = 0.055528068280;
	geneticSignature[25][G][TA_GC][A] = 0.000037393232;
	geneticSignature[25][G][TA_GC][C] = 0.002460704995;
	geneticSignature[25][G][TA_GC][G] = 0.000817201563;
	geneticSignature[25][G][TA_GC][T] = 0.007833561271;
	geneticSignature[25][T][CG_AT][A] = 0.002680062424;
	geneticSignature[25][T][CG_AT][C] = 0.002031643866;
	geneticSignature[25][T][CG_AT][G] = 0.000265071700;
	geneticSignature[25][T][CG_AT][T] = 0.003017187457;
	geneticSignature[25][T][CG_GC][A] = 0.004201896751;
	geneticSignature[25][T][CG_GC][C] = 0.002807761534;
	geneticSignature[25][T][CG_GC][G] = 0.000000006197;
	geneticSignature[25][T][CG_GC][T] = 0.008019382986;
	geneticSignature[25][T][CG_TA][A] = 0.011303288768;
	geneticSignature[25][T][CG_TA][C] = 0.010807526975;
	geneticSignature[25][T][CG_TA][G] = 0.010364329328;
	geneticSignature[25][T][CG_TA][T] = 0.007249145360;
	geneticSignature[25][T][TA_AT][A] = 0.000628145256;
	geneticSignature[25][T][TA_AT][C] = 0.005073753861;
	geneticSignature[25][T][TA_AT][G] = 0.000020138391;
	geneticSignature[25][T][TA_AT][T] = 0.001235538470;
	geneticSignature[25][T][TA_CG][A] = 0.028789680542;
	geneticSignature[25][T][TA_CG][C] = 0.036639492442;
	geneticSignature[25][T][TA_CG][G] = 0.019143694280;
	geneticSignature[25][T][TA_CG][T] = 0.023071688831;
	geneticSignature[25][T][TA_GC][A] = 0.000008534935;
	geneticSignature[25][T][TA_GC][C] = 0.002718509845;
	geneticSignature[25][T][TA_GC][G] = 0.001369161173;
	geneticSignature[25][T][TA_GC][T] = 0.002568076726;
	
	/* Signature 27 */
	geneticSignature[26][A][CG_AT][A] = 0.005205626909;
	geneticSignature[26][A][CG_AT][C] = 0.004738227415;
	geneticSignature[26][A][CG_AT][G] = 0.000782697937;
	geneticSignature[26][A][CG_AT][T] = 0.002718242455;
	geneticSignature[26][A][CG_GC][A] = 0.001324163246;
	geneticSignature[26][A][CG_GC][C] = 0.001771084129;
	geneticSignature[26][A][CG_GC][G] = 0.000000000000;
	geneticSignature[26][A][CG_GC][T] = 0.001322719819;
	geneticSignature[26][A][CG_TA][A] = 0.013723285787;
	geneticSignature[26][A][CG_TA][C] = 0.005424306001;
	geneticSignature[26][A][CG_TA][G] = 0.006706429454;
	geneticSignature[26][A][CG_TA][T] = 0.004475614034;
	geneticSignature[26][A][TA_AT][A] = 0.143076389009;
	geneticSignature[26][A][TA_AT][C] = 0.001464085387;
	geneticSignature[26][A][TA_AT][G] = 0.001226280897;
	geneticSignature[26][A][TA_AT][T] = 0.002535197951;
	geneticSignature[26][A][TA_CG][A] = 0.005047301081;
	geneticSignature[26][A][TA_CG][C] = 0.001845691228;
	geneticSignature[26][A][TA_CG][G] = 0.005688813879;
	geneticSignature[26][A][TA_CG][T] = 0.002592754577;
	geneticSignature[26][A][TA_GC][A] = 0.001136337392;
	geneticSignature[26][A][TA_GC][C] = 0.000958976380;
	geneticSignature[26][A][TA_GC][G] = 0.000067660610;
	geneticSignature[26][A][TA_GC][T] = 0.000256027748;
	geneticSignature[26][C][CG_AT][A] = 0.005065073268;
	geneticSignature[26][C][CG_AT][C] = 0.002234153344;
	geneticSignature[26][C][CG_AT][G] = 0.000266312161;
	geneticSignature[26][C][CG_AT][T] = 0.003100570009;
	geneticSignature[26][C][CG_GC][A] = 0.004730649426;
	geneticSignature[26][C][CG_GC][C] = 0.001261644842;
	geneticSignature[26][C][CG_GC][G] = 0.000360856587;
	geneticSignature[26][C][CG_GC][T] = 0.000268026230;
	geneticSignature[26][C][CG_TA][A] = 0.017438484778;
	geneticSignature[26][C][CG_TA][C] = 0.007144870207;
	geneticSignature[26][C][CG_TA][G] = 0.007503561655;
	geneticSignature[26][C][CG_TA][T] = 0.007148027702;
	geneticSignature[26][C][TA_AT][A] = 0.330601017471;
	geneticSignature[26][C][TA_AT][C] = 0.002813598808;
	geneticSignature[26][C][TA_AT][G] = 0.004396857083;
	geneticSignature[26][C][TA_AT][T] = 0.005430891633;
	geneticSignature[26][C][TA_CG][A] = 0.004899079238;
	geneticSignature[26][C][TA_CG][C] = 0.005724448467;
	geneticSignature[26][C][TA_CG][G] = 0.005661478992;
	geneticSignature[26][C][TA_CG][T] = 0.003900589062;
	geneticSignature[26][C][TA_GC][A] = 0.000000000000;
	geneticSignature[26][C][TA_GC][C] = 0.000381244984;
	geneticSignature[26][C][TA_GC][G] = 0.000403257236;
	geneticSignature[26][C][TA_GC][T] = 0.001439096069;
	geneticSignature[26][G][CG_AT][A] = 0.010755871858;
	geneticSignature[26][G][CG_AT][C] = 0.012442335117;
	geneticSignature[26][G][CG_AT][G] = 0.001629628347;
	geneticSignature[26][G][CG_AT][T] = 0.007412355152;
	geneticSignature[26][G][CG_GC][A] = 0.001418166387;
	geneticSignature[26][G][CG_GC][C] = 0.001346716782;
	geneticSignature[26][G][CG_GC][G] = 0.000000000000;
	geneticSignature[26][G][CG_GC][T] = 0.004560685974;
	geneticSignature[26][G][CG_TA][A] = 0.014215313743;
	geneticSignature[26][G][CG_TA][C] = 0.020143646182;
	geneticSignature[26][G][CG_TA][G] = 0.009368468496;
	geneticSignature[26][G][CG_TA][T] = 0.007589625950;
	geneticSignature[26][G][TA_AT][A] = 0.109851871980;
	geneticSignature[26][G][TA_AT][C] = 0.000023455678;
	geneticSignature[26][G][TA_AT][G] = 0.001565937159;
	geneticSignature[26][G][TA_AT][T] = 0.000000000000;
	geneticSignature[26][G][TA_CG][A] = 0.004777380354;
	geneticSignature[26][G][TA_CG][C] = 0.001964954330;
	geneticSignature[26][G][TA_CG][G] = 0.001229167749;
	geneticSignature[26][G][TA_CG][T] = 0.003747225013;
	geneticSignature[26][G][TA_GC][A] = 0.000000000000;
	geneticSignature[26][G][TA_GC][C] = 0.000050790565;
	geneticSignature[26][G][TA_GC][G] = 0.004742918550;
	geneticSignature[26][G][TA_GC][T] = 0.002298476030;
	geneticSignature[26][T][CG_AT][A] = 0.007079284522;
	geneticSignature[26][T][CG_AT][C] = 0.006268800628;
	geneticSignature[26][T][CG_AT][G] = 0.001446403415;
	geneticSignature[26][T][CG_AT][T] = 0.009806277750;
	geneticSignature[26][T][CG_GC][A] = 0.002870433721;
	geneticSignature[26][T][CG_GC][C] = 0.003107967569;
	geneticSignature[26][T][CG_GC][G] = 0.000012810409;
	geneticSignature[26][T][CG_GC][T] = 0.002130587503;
	geneticSignature[26][T][CG_TA][A] = 0.018757776459;
	geneticSignature[26][T][CG_TA][C] = 0.007989184406;
	geneticSignature[26][T][CG_TA][G] = 0.004609130971;
	geneticSignature[26][T][CG_TA][T] = 0.011880932482;
	geneticSignature[26][T][TA_AT][A] = 0.052813887494;
	geneticSignature[26][T][TA_AT][C] = 0.000047091785;
	geneticSignature[26][T][TA_AT][G] = 0.000000000000;
	geneticSignature[26][T][TA_AT][T] = 0.001929770813;
	geneticSignature[26][T][TA_CG][A] = 0.001721015277;
	geneticSignature[26][T][TA_CG][C] = 0.003489212553;
	geneticSignature[26][T][TA_CG][G] = 0.001152846581;
	geneticSignature[26][T][TA_CG][T] = 0.001527957003;
	geneticSignature[26][T][TA_GC][A] = 0.001189022454;
	geneticSignature[26][T][TA_GC][C] = 0.000280295354;
	geneticSignature[26][T][TA_GC][G] = 0.002353055589;
	geneticSignature[26][T][TA_GC][T] = 0.000139561285;
	
	/* Signature 28 */
	geneticSignature[27][A][CG_AT][A] = 0.001397438842;
	geneticSignature[27][A][CG_AT][C] = 0.000917187665;
	geneticSignature[27][A][CG_AT][G] = 0.000000000000;
	geneticSignature[27][A][CG_AT][T] = 0.000513409971;
	geneticSignature[27][A][CG_GC][A] = 0.000255194996;
	geneticSignature[27][A][CG_GC][C] = 0.000268898964;
	geneticSignature[27][A][CG_GC][G] = 0.000000000000;
	geneticSignature[27][A][CG_GC][T] = 0.000307698016;
	geneticSignature[27][A][CG_TA][A] = 0.005433792471;
	geneticSignature[27][A][CG_TA][C] = 0.001815415488;
	geneticSignature[27][A][CG_TA][G] = 0.005432039331;
	geneticSignature[27][A][CG_TA][T] = 0.001629213189;
	geneticSignature[27][A][TA_AT][A] = 0.000964030891;
	geneticSignature[27][A][TA_AT][C] = 0.003365667809;
	geneticSignature[27][A][TA_AT][G] = 0.001785753650;
	geneticSignature[27][A][TA_AT][T] = 0.005653089100;
	geneticSignature[27][A][TA_CG][A] = 0.004092746888;
	geneticSignature[27][A][TA_CG][C] = 0.007880729211;
	geneticSignature[27][A][TA_CG][G] = 0.005520833604;
	geneticSignature[27][A][TA_CG][T] = 0.003232484000;
	geneticSignature[27][A][TA_GC][A] = 0.006364675555;
	geneticSignature[27][A][TA_GC][C] = 0.016610905647;
	geneticSignature[27][A][TA_GC][G] = 0.006592842245;
	geneticSignature[27][A][TA_GC][T] = 0.086392897435;
	geneticSignature[27][C][CG_AT][A] = 0.001168515637;
	geneticSignature[27][C][CG_AT][C] = 0.000334291811;
	geneticSignature[27][C][CG_AT][G] = 0.000053651998;
	geneticSignature[27][C][CG_AT][T] = 0.000186671902;
	geneticSignature[27][C][CG_GC][A] = 0.000103366092;
	geneticSignature[27][C][CG_GC][C] = 0.000144310792;
	geneticSignature[27][C][CG_GC][G] = 0.000000000000;
	geneticSignature[27][C][CG_GC][T] = 0.000290999509;
	geneticSignature[27][C][CG_TA][A] = 0.004391532554;
	geneticSignature[27][C][CG_TA][C] = 0.002647660966;
	geneticSignature[27][C][CG_TA][G] = 0.002284563551;
	geneticSignature[27][C][CG_TA][T] = 0.002423984267;
	geneticSignature[27][C][TA_AT][A] = 0.002566579967;
	geneticSignature[27][C][TA_AT][C] = 0.019610897429;
	geneticSignature[27][C][TA_AT][G] = 0.008833600032;
	geneticSignature[27][C][TA_AT][T] = 0.010942609820;
	geneticSignature[27][C][TA_CG][A] = 0.020738003352;
	geneticSignature[27][C][TA_CG][C] = 0.043283797246;
	geneticSignature[27][C][TA_CG][G] = 0.037088261728;
	geneticSignature[27][C][TA_CG][T] = 0.005052716018;
	geneticSignature[27][C][TA_GC][A] = 0.009589841941;
	geneticSignature[27][C][TA_GC][C] = 0.033913223722;
	geneticSignature[27][C][TA_GC][G] = 0.018516481606;
	geneticSignature[27][C][TA_GC][T] = 0.118967102954;
	geneticSignature[27][G][CG_AT][A] = 0.002136629077;
	geneticSignature[27][G][CG_AT][C] = 0.000429208379;
	geneticSignature[27][G][CG_AT][G] = 0.000000000000;
	geneticSignature[27][G][CG_AT][T] = 0.001318507256;
	geneticSignature[27][G][CG_GC][A] = 0.000081591411;
	geneticSignature[27][G][CG_GC][C] = 0.000105219031;
	geneticSignature[27][G][CG_GC][G] = 0.000000000000;
	geneticSignature[27][G][CG_GC][T] = 0.000159679354;
	geneticSignature[27][G][CG_TA][A] = 0.003384240869;
	geneticSignature[27][G][CG_TA][C] = 0.001687414029;
	geneticSignature[27][G][CG_TA][G] = 0.002189308960;
	geneticSignature[27][G][CG_TA][T] = 0.001043993631;
	geneticSignature[27][G][TA_AT][A] = 0.000551460783;
	geneticSignature[27][G][TA_AT][C] = 0.003163987597;
	geneticSignature[27][G][TA_AT][G] = 0.002152847013;
	geneticSignature[27][G][TA_AT][T] = 0.002007733244;
	geneticSignature[27][G][TA_CG][A] = 0.003655048127;
	geneticSignature[27][G][TA_CG][C] = 0.007071175327;
	geneticSignature[27][G][TA_CG][G] = 0.008232238440;
	geneticSignature[27][G][TA_CG][T] = 0.000407884510;
	geneticSignature[27][G][TA_GC][A] = 0.000000000000;
	geneticSignature[27][G][TA_GC][C] = 0.000000000000;
	geneticSignature[27][G][TA_GC][G] = 0.004217808299;
	geneticSignature[27][G][TA_GC][T] = 0.031648997321;
	geneticSignature[27][T][CG_AT][A] = 0.000775902768;
	geneticSignature[27][T][CG_AT][C] = 0.000829292467;
	geneticSignature[27][T][CG_AT][G] = 0.000000000000;
	geneticSignature[27][T][CG_AT][T] = 0.001998073667;
	geneticSignature[27][T][CG_GC][A] = 0.000521370368;
	geneticSignature[27][T][CG_GC][C] = 0.000667325890;
	geneticSignature[27][T][CG_GC][G] = 0.000000000000;
	geneticSignature[27][T][CG_GC][T] = 0.001245779535;
	geneticSignature[27][T][CG_TA][A] = 0.007622257672;
	geneticSignature[27][T][CG_TA][C] = 0.005116619241;
	geneticSignature[27][T][CG_TA][G] = 0.001918028110;
	geneticSignature[27][T][CG_TA][T] = 0.006193158626;
	geneticSignature[27][T][TA_AT][A] = 0.000203237563;
	geneticSignature[27][T][TA_AT][C] = 0.010180964868;
	geneticSignature[27][T][TA_AT][G] = 0.003250427227;
	geneticSignature[27][T][TA_AT][T] = 0.016492812256;
	geneticSignature[27][T][TA_CG][A] = 0.009929552068;
	geneticSignature[27][T][TA_CG][C] = 0.029010563206;
	geneticSignature[27][T][TA_CG][G] = 0.015683218557;
	geneticSignature[27][T][TA_CG][T] = 0.017291563618;
	geneticSignature[27][T][TA_GC][A] = 0.009389658706;
	geneticSignature[27][T][TA_GC][C] = 0.030117076984;
	geneticSignature[27][T][TA_GC][G] = 0.012698750811;
	geneticSignature[27][T][TA_GC][T] = 0.233659783276;
	
	/* Signature 29 */
	geneticSignature[28][A][CG_AT][A] = 0.069981987280;
	geneticSignature[28][A][CG_AT][C] = 0.055152357207;
	geneticSignature[28][A][CG_AT][G] = 0.017846984044;
	geneticSignature[28][A][CG_AT][T] = 0.026804715973;
	geneticSignature[28][A][CG_GC][A] = 0.009301971097;
	geneticSignature[28][A][CG_GC][C] = 0.003479048871;
	geneticSignature[28][A][CG_GC][G] = 0.000154433523;
	geneticSignature[28][A][CG_GC][T] = 0.003976789927;
	geneticSignature[28][A][CG_TA][A] = 0.005197221326;
	geneticSignature[28][A][CG_TA][C] = 0.008976469990;
	geneticSignature[28][A][CG_TA][G] = 0.031638996360;
	geneticSignature[28][A][CG_TA][T] = 0.004769666594;
	geneticSignature[28][A][TA_AT][A] = 0.000000000000;
	geneticSignature[28][A][TA_AT][C] = 0.003049595749;
	geneticSignature[28][A][TA_AT][G] = 0.003909981984;
	geneticSignature[28][A][TA_AT][T] = 0.005105527437;
	geneticSignature[28][A][TA_CG][A] = 0.010119181163;
	geneticSignature[28][A][TA_CG][C] = 0.006349682655;
	geneticSignature[28][A][TA_CG][G] = 0.014659610308;
	geneticSignature[28][A][TA_CG][T] = 0.007892413403;
	geneticSignature[28][A][TA_GC][A] = 0.000000000000;
	geneticSignature[28][A][TA_GC][C] = 0.000000000000;
	geneticSignature[28][A][TA_GC][G] = 0.002925171448;
	geneticSignature[28][A][TA_GC][T] = 0.000000000000;
	geneticSignature[28][C][CG_AT][A] = 0.051410211701;
	geneticSignature[28][C][CG_AT][C] = 0.025825650831;
	geneticSignature[28][C][CG_AT][G] = 0.014496183324;
	geneticSignature[28][C][CG_AT][T] = 0.040355074099;
	geneticSignature[28][C][CG_GC][A] = 0.002618863169;
	geneticSignature[28][C][CG_GC][C] = 0.001111512270;
	geneticSignature[28][C][CG_GC][G] = 0.001520046950;
	geneticSignature[28][C][CG_GC][T] = 0.000139750691;
	geneticSignature[28][C][CG_TA][A] = 0.009126471767;
	geneticSignature[28][C][CG_TA][C] = 0.007067603037;
	geneticSignature[28][C][CG_TA][G] = 0.019875180409;
	geneticSignature[28][C][CG_TA][T] = 0.001634058687;
	geneticSignature[28][C][TA_AT][A] = 0.001765447503;
	geneticSignature[28][C][TA_AT][C] = 0.000383359117;
	geneticSignature[28][C][TA_AT][G] = 0.003556845215;
	geneticSignature[28][C][TA_AT][T] = 0.002232755492;
	geneticSignature[28][C][TA_CG][A] = 0.000000000000;
	geneticSignature[28][C][TA_CG][C] = 0.002774953681;
	geneticSignature[28][C][TA_CG][G] = 0.006902414709;
	geneticSignature[28][C][TA_CG][T] = 0.003041424895;
	geneticSignature[28][C][TA_GC][A] = 0.001116854814;
	geneticSignature[28][C][TA_GC][C] = 0.000000000000;
	geneticSignature[28][C][TA_GC][G] = 0.002169693346;
	geneticSignature[28][C][TA_GC][T] = 0.001143663251;
	geneticSignature[28][G][CG_AT][A] = 0.078046610108;
	geneticSignature[28][G][CG_AT][C] = 0.073460914669;
	geneticSignature[28][G][CG_AT][G] = 0.017383296915;
	geneticSignature[28][G][CG_AT][T] = 0.059602472118;
	geneticSignature[28][G][CG_GC][A] = 0.000265759858;
	geneticSignature[28][G][CG_GC][C] = 0.000945012884;
	geneticSignature[28][G][CG_GC][G] = 0.000000000000;
	geneticSignature[28][G][CG_GC][T] = 0.004796744744;
	geneticSignature[28][G][CG_TA][A] = 0.011638793032;
	geneticSignature[28][G][CG_TA][C] = 0.003781751661;
	geneticSignature[28][G][CG_TA][G] = 0.019684388045;
	geneticSignature[28][G][CG_TA][T] = 0.005761336823;
	geneticSignature[28][G][TA_AT][A] = 0.002930098053;
	geneticSignature[28][G][TA_AT][C] = 0.000000000000;
	geneticSignature[28][G][TA_AT][G] = 0.000533632401;
	geneticSignature[28][G][TA_AT][T] = 0.000000000000;
	geneticSignature[28][G][TA_CG][A] = 0.007090803763;
	geneticSignature[28][G][TA_CG][C] = 0.007111327534;
	geneticSignature[28][G][TA_CG][G] = 0.005643063554;
	geneticSignature[28][G][TA_CG][T] = 0.011237674345;
	geneticSignature[28][G][TA_GC][A] = 0.000000000000;
	geneticSignature[28][G][TA_GC][C] = 0.000000000000;
	geneticSignature[28][G][TA_GC][G] = 0.003640593813;
	geneticSignature[28][G][TA_GC][T] = 0.006181023776;
	geneticSignature[28][T][CG_AT][A] = 0.026894406511;
	geneticSignature[28][T][CG_AT][C] = 0.031608136996;
	geneticSignature[28][T][CG_AT][G] = 0.012500468152;
	geneticSignature[28][T][CG_AT][T] = 0.041207176390;
	geneticSignature[28][T][CG_GC][A] = 0.000820444889;
	geneticSignature[28][T][CG_GC][C] = 0.000444119287;
	geneticSignature[28][T][CG_GC][G] = 0.000143297155;
	geneticSignature[28][T][CG_GC][T] = 0.001369869047;
	geneticSignature[28][T][CG_TA][A] = 0.012076583098;
	geneticSignature[28][T][CG_TA][C] = 0.000000000000;
	geneticSignature[28][T][CG_TA][G] = 0.015830196802;
	geneticSignature[28][T][CG_TA][T] = 0.013462137300;
	geneticSignature[28][T][TA_AT][A] = 0.001191207434;
	geneticSignature[28][T][TA_AT][C] = 0.001682664015;
	geneticSignature[28][T][TA_AT][G] = 0.002438756000;
	geneticSignature[28][T][TA_AT][T] = 0.000000000000;
	geneticSignature[28][T][TA_CG][A] = 0.011498665964;
	geneticSignature[28][T][TA_CG][C] = 0.003584215038;
	geneticSignature[28][T][TA_CG][G] = 0.001694296670;
	geneticSignature[28][T][TA_CG][T] = 0.003799705772;
	geneticSignature[28][T][TA_GC][A] = 0.000000000000;
	geneticSignature[28][T][TA_GC][C] = 0.000000000000;
	geneticSignature[28][T][TA_GC][G] = 0.000353695951;
	geneticSignature[28][T][TA_GC][T] = 0.006104834136;
	
	/* Signature 30 */
	geneticSignature[29][A][CG_AT][A] = 0.000000000000;
	geneticSignature[29][A][CG_AT][C] = 0.000000000000;
	geneticSignature[29][A][CG_AT][G] = 0.001967300000;
	geneticSignature[29][A][CG_AT][T] = 0.000000000000;
	geneticSignature[29][A][CG_GC][A] = 0.000000000000;
	geneticSignature[29][A][CG_GC][C] = 0.000000000000;
	geneticSignature[29][A][CG_GC][G] = 0.004820000000;
	geneticSignature[29][A][CG_GC][T] = 0.000000000000;
	geneticSignature[29][A][CG_TA][A] = 0.065119000000;
	geneticSignature[29][A][CG_TA][C] = 0.054397000000;
	geneticSignature[29][A][CG_TA][G] = 0.020460400000;
	geneticSignature[29][A][CG_TA][T] = 0.021935900000;
	geneticSignature[29][A][TA_AT][A] = 0.007574300000;
	geneticSignature[29][A][TA_AT][C] = 0.003738000000;
	geneticSignature[29][A][TA_AT][G] = 0.006590600000;
	geneticSignature[29][A][TA_AT][T] = 0.009344700000;
	geneticSignature[29][A][TA_CG][A] = 0.000000000000;
	geneticSignature[29][A][TA_CG][C] = 0.008754700000;
	geneticSignature[29][A][TA_CG][G] = 0.009049800000;
	geneticSignature[29][A][TA_CG][T] = 0.000000000000;
	geneticSignature[29][A][TA_GC][A] = 0.005311800000;
	geneticSignature[29][A][TA_GC][C] = 0.002459200000;
	geneticSignature[29][A][TA_GC][G] = 0.006295500000;
	geneticSignature[29][A][TA_GC][T] = 0.009541600000;
	geneticSignature[29][C][CG_AT][A] = 0.000000000000;
	geneticSignature[29][C][CG_AT][C] = 0.000000000000;
	geneticSignature[29][C][CG_AT][G] = 0.002262400000;
	geneticSignature[29][C][CG_AT][T] = 0.000000000000;
	geneticSignature[29][C][CG_GC][A] = 0.000000000000;
	geneticSignature[29][C][CG_GC][C] = 0.000000000000;
	geneticSignature[29][C][CG_GC][G] = 0.003246100000;
	geneticSignature[29][C][CG_GC][T] = 0.000000000000;
	geneticSignature[29][C][CG_TA][A] = 0.069447200000;
	geneticSignature[29][C][CG_TA][C] = 0.063840300000;
	geneticSignature[29][C][CG_TA][G] = 0.017312600000;
	geneticSignature[29][C][CG_TA][T] = 0.034231800000;
	geneticSignature[29][C][TA_AT][A] = 0.005311800000;
	geneticSignature[29][C][TA_AT][C] = 0.006787300000;
	geneticSignature[29][C][TA_AT][G] = 0.008262800000;
	geneticSignature[29][C][TA_AT][T] = 0.000000000000;
	geneticSignature[29][C][TA_CG][A] = 0.000000000000;
	geneticSignature[29][C][TA_CG][C] = 0.000000000000;
	geneticSignature[29][C][TA_CG][G] = 0.000000000000;
	geneticSignature[29][C][TA_CG][T] = 0.000000000000;
	geneticSignature[29][C][TA_GC][A] = 0.004623300000;
	geneticSignature[29][C][TA_GC][C] = 0.006000400000;
	geneticSignature[29][C][TA_GC][G] = 0.007377500000;
	geneticSignature[29][C][TA_GC][T] = 0.009148100000;
	geneticSignature[29][G][CG_AT][A] = 0.008853000000;
	geneticSignature[29][G][CG_AT][C] = 0.009344900000;
	geneticSignature[29][G][CG_AT][G] = 0.000885300000;
	geneticSignature[29][G][CG_AT][T] = 0.008164500000;
	geneticSignature[29][G][CG_GC][A] = 0.007377500000;
	geneticSignature[29][G][CG_GC][C] = 0.006590600000;
	geneticSignature[29][G][CG_GC][G] = 0.001573900000;
	geneticSignature[29][G][CG_GC][T] = 0.000000000000;
	geneticSignature[29][G][CG_TA][A] = 0.048593400000;
	geneticSignature[29][G][CG_TA][C] = 0.049478700000;
	geneticSignature[29][G][CG_TA][G] = 0.015738700000;
	geneticSignature[29][G][CG_TA][T] = 0.018886500000;
	geneticSignature[29][G][TA_AT][A] = 0.003738000000;
	geneticSignature[29][G][TA_AT][C] = 0.003344500000;
	geneticSignature[29][G][TA_AT][G] = 0.005016700000;
	geneticSignature[29][G][TA_AT][T] = 0.006393900000;
	geneticSignature[29][G][TA_CG][A] = 0.000000000000;
	geneticSignature[29][G][TA_CG][C] = 0.006590600000;
	geneticSignature[29][G][TA_CG][G] = 0.007869400000;
	geneticSignature[29][G][TA_CG][T] = 0.008459600000;
	geneticSignature[29][G][TA_GC][A] = 0.003246100000;
	geneticSignature[29][G][TA_GC][C] = 0.001869000000;
	geneticSignature[29][G][TA_GC][G] = 0.003344500000;
	geneticSignature[29][G][TA_GC][T] = 0.005606900000;
	geneticSignature[29][T][CG_AT][A] = 0.000000000000;
	geneticSignature[29][T][CG_AT][C] = 0.000000000000;
	geneticSignature[29][T][CG_AT][G] = 0.001672200000;
	geneticSignature[29][T][CG_AT][T] = 0.000000000000;
	geneticSignature[29][T][CG_GC][A] = 0.000000000000;
	geneticSignature[29][T][CG_GC][C] = 0.000000000000;
	geneticSignature[29][T][CG_GC][G] = 0.001967300000;
	geneticSignature[29][T][CG_GC][T] = 0.000000000000;
	geneticSignature[29][T][CG_TA][A] = 0.084989200000;
	geneticSignature[29][T][CG_TA][C] = 0.090301000000;
	geneticSignature[29][T][CG_TA][G] = 0.015148500000;
	geneticSignature[29][T][CG_TA][T] = 0.045544000000;
	geneticSignature[29][T][TA_AT][A] = 0.007672600000;
	geneticSignature[29][T][TA_AT][C] = 0.006492200000;
	geneticSignature[29][T][TA_AT][G] = 0.003639600000;
	geneticSignature[29][T][TA_AT][T] = 0.000000000000;
	geneticSignature[29][T][TA_CG][A] = 0.000000000000;
	geneticSignature[29][T][TA_CG][C] = 0.009148100000;
	geneticSignature[29][T][TA_CG][G] = 0.006000400000;
	geneticSignature[29][T][TA_CG][T] = 0.000000000000;
	geneticSignature[29][T][TA_GC][A] = 0.008656300000;
	geneticSignature[29][T][TA_GC][C] = 0.004328200000;
	geneticSignature[29][T][TA_GC][G] = 0.008262800000;
	geneticSignature[29][T][TA_GC][T] = 0.000000000000;
	}
