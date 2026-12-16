/*
	CellCoal - coalescent tree: simulation, user trees, rate variation
	See cellcoal.h for the shared declarations. This file was split from cellcoal.c.
*/
#include "cellcoal.h"
#ifdef _OPENMP
#include <omp.h>
#endif
#include "definitions.h"

/* Structured coalescent with colonizations (--deme-n, --deme-size, --deme-source, --deme-time, --deme-founders; group --demes). The sampled cells
   belong to regions (demes) of a tumor: the primary tumor (deme 1) and its metastases. There is no exchange of cells between the demes: a deme is
   founded once, at a time (in N generations before the present), by a number of cells of its source deme, and after that it grows apart. Looking
   back in time, two lineages of the same deme coalesce at the rate 1/size (size relative to N), until the time of the colonization of the deme; then
   its lineages go through the bottleneck of the founders (they coalesce until at most F remain) and continue in the source deme. */
char	*demeN = "", *demeSize = "", *demeSource = "", *demeTime = "", *demeFounders = "";
int		popSizeGiven = 0, numDemes = 0, *cellDeme = NULL;
static double	*demeSz = NULL, *demeT = NULL;		/* relative sizes and times of colonization (the first deme, the primary, has no time) */
static int		*demeSrc = NULL, *demeFnd = NULL;	/* source deme (0-based) and number of founders */

/* Clones of different fitness (group --clones: --clone-n, --clone-time, --clone-parent, --clone-fitness, --clone-founders, --clone-growth, --clone-birth,
   --clone-death). The tumor is one mixed population of clones; -e is the effective size of the whole tumor today. The clone 1 (the root) grows at the rate
   of the neutral tumor (growth, or birth - death) and has the cells that are left when the other clones are taken out of -e; the clone k is born at a time
   (N generations before the present) from one cell of its parent clone and grows at the rate fitness_k times the growth of the clone 1. Without extinction
   its size today is founders * exp(growth * generations since its birth). The clones do not exchange cells and do not compete: they grow on their own, and
   the fitness only sets how large every clone is today. The -s cells are sampled at random from the tumor, so the number of cells of every clone is random
   (multinomial with the sizes of the clones) and changes among replicates. The genealogy is the structured coalescent of the demes with a size that grows
   in every clone: looking back in time, two cells of the clone k coalesce at the rate c_k / N_k(t), N_k(t) = N_k(0) exp(-g_k t), until the birth of the clone,
   and then its lineages go through the bottleneck of the founders and continue in the parent clone. The mutation rate is the same in all the clones.
   With the exponential growth of Slatkin and Hudson (1991) (growth) c_k = 1; with the model of Ohtsuki and Innan (2017) (birth, death; g = b - d) the cells
   divide at the rate b_k = g_k + death, the same death in all the clones, and c_k = 2 b_k. */
int		cloneN = 0;
double	cloneCells0 = 0.0, cloneBirth = 0.0, cloneDeath = 0.0;
char	*cloneTime = "", *cloneParent = "", *cloneFitness = "", *cloneFounders = "", *cloneSizes = "", *cloneFreq = "";
static double	*demeGr = NULL, *demeFac = NULL;		/* growth rate of every deme or clone (per generation); NULL when the sizes are constant */
static int		demeGrowth = 0, cloneMode = 0;
static double	*cloneCells = NULL, *cloneMean = NULL;	/* cells of every clone today in this replicate, and their mean (real numbers) */
static int		cloneRandom = 1;
static long		cloneRep = 0;
static FILE		*fpClones = NULL;

static int ParseNumbers (const char *s, double *v, int max)
	{
	int		n = 0;
	char	*copy = strdup (s), *tok, *save = NULL;

	for (tok = strtok_r (copy, ":", &save); tok; tok = strtok_r (NULL, ":", &save))
		{
		char *e;

		if (n >= max)
			{
			free (copy);
			return -1;
			}
		v[n] = strtod (tok, &e);
		if (e == tok || *e != '\0')
			{
			free (copy);
			return -1;
			}
		n++;
		}
	free (copy);
	return n;
	}

static void ClonesSetup (void)
	{
	double	v[256], freqv[64], g1, death = 0.0, others = 0.0;
	int		haveFreq = 0;
	int		k, n, K = cloneN;

	if (strlen (demeN) > 0 || strlen (demeSize) > 0 || strlen (demeSource) > 0 || strlen (demeTime) > 0 || strlen (demeFounders) > 0)
		{
		fprintf (stderr, "\nERROR: --clones (clones of different fitness) cannot be combined with --demes (tumor regions)\n");
		exit (-1);
		}
	if (doUserTree == YES || doDemographics == YES)
		{
		fprintf (stderr, "\nERROR: --clones cannot be combined with a user tree or demographic periods\n");
		exit (-1);
		}
	if (doExponential == YES || doOthsukiInnanCoal == YES)
		{
		fprintf (stderr, "\nERROR: with --clones the growth of the tumor goes inside --clones (birth= and death=), not as -g, -K or -L\n");
		exit (-1);
		}
	if (popSizeGiven)
		{
		fprintf (stderr, "\nERROR: -e is not used with --clones: the number of cells of the whole tumor is cells= inside --clones\n");
		exit (-1);
		}
	if (!(cloneCells0 >= 2.0) || cloneCells0 > 2.0e9)
		{
		fprintf (stderr, "\nERROR: --clones needs the number of cells of the whole tumor today (cells=, at least 2)\n");
		exit (-1);
		}
	N = (int) cloneCells0;			/* number of cells of the whole tumor; the time of the engine is in units of N generations */
	if (!(cloneBirth > 0.0))
		{
		fprintf (stderr, "\nERROR: --clones needs the birth rate of the clone 1 (birth=, per generation; death= is 0 by default)\n");
		exit (-1);
		}
	g1 = cloneBirth - cloneDeath;			/* growth rate of the clone 1 */
	death = cloneDeath;
	if (!(g1 > 0.0))
		{
		fprintf (stderr, "\nERROR: --clones needs a growth rate greater than 0 in the clone 1 (birth= greater than death=); the fitness of the other clones is relative to it\n");
		exit (-1);
		}
	if (numCells < 2)
		{
		fprintf (stderr, "\nERROR: --clones needs at least 2 cells (-s)\n");
		exit (-1);
		}
	cellDeme = (int*) Checked (calloc (numCells, sizeof(int)), "Could not allocate the clones\n");
	demeSz = (double*) Checked (calloc (K, sizeof(double)), "Could not allocate the clones\n");
	demeT = (double*) Checked (calloc (K, sizeof(double)), "Could not allocate the clones\n");
	demeSrc = (int*) Checked (calloc (K, sizeof(int)), "Could not allocate the clones\n");
	demeFnd = (int*) Checked (calloc (K, sizeof(int)), "Could not allocate the clones\n");
	demeGr = (double*) Checked (calloc (K, sizeof(double)), "Could not allocate the clones\n");
	demeFac = (double*) Checked (calloc (K, sizeof(double)), "Could not allocate the clones\n");
	cloneCells = (double*) Checked (calloc (K, sizeof(double)), "Could not allocate the clones\n");
	cloneMean = (double*) Checked (calloc (K, sizeof(double)), "Could not allocate the clones\n");
	if (strlen (cloneSizes) == 0 || strcmp (cloneSizes, "random") == 0)
		cloneRandom = 1;
	else if (strcmp (cloneSizes, "fixed") == 0)
		cloneRandom = 0;
	else
		{
		fprintf (stderr, "\nERROR: --clones sizes= is random (the default) or fixed\n");
		exit (-1);
		}
	for (k=0; k<K; k++)
		demeFnd[k] = 1;
	if (strlen (cloneFreq) > 0)			/* the frequencies of the clones are given: the time or the fitness is derived */
		{
		double	sum = 0.0;

		n = ParseNumbers (cloneFreq, freqv, 64);
		if (n != K - 1)
			{
			fprintf (stderr, "\nERROR: --clone-freq needs %d frequencies (clones 2 to %d), separated by :\n", K - 1, K);
			exit (-1);
			}
		for (k=1; k<K; k++)
			{
			if (!(freqv[k-1] > 0.0 && freqv[k-1] < 1.0))
				{
				fprintf (stderr, "\nERROR: --clone-freq: the frequency of a clone is between 0 and 1\n");
				exit (-1);
				}
			sum += freqv[k-1];
			}
		if (sum >= 0.999)
			{
			fprintf (stderr, "\nERROR: --clone-freq: the clones 2 to %d have a frequency of %g in total, nothing is left for the clone 1\n", K, sum);
			exit (-1);
			}
		if ((strlen (cloneTime) > 0) == (strlen (cloneFitness) > 0))
			{
			fprintf (stderr, "\nERROR: with --clone-freq give --clone-time or --clone-fitness, one of them: the other is derived from the frequencies\n");
			exit (-1);
			}
		haveFreq = 1;
		}
	demeGr[0] = g1;
	if (strlen (cloneTime) == 0 && !haveFreq)
		{
		fprintf (stderr, "\nERROR: --clone-time is needed: the birth time of the clones 2 to %d, in generations before the present, separated by : (for example 500:200)\n", K);
		exit (-1);
		}
	if (strlen (cloneTime) > 0)
		{
		n = ParseNumbers (cloneTime, v, 64);
		if (n != K - 1)
			{
			fprintf (stderr, "\nERROR: --clone-time needs %d times (clones 2 to %d), separated by :\n", K - 1, K);
			exit (-1);
			}
		for (k=1; k<K; k++)
			{
			if (!(v[k-1] > 0.0))
				{
				fprintf (stderr, "\nERROR: --clone-time: the times have to be greater than 0\n");
				exit (-1);
				}
			demeT[k] = v[k-1] / (double) N;		/* the engine counts the time in N generations */
			}
		}
	if (strlen (cloneFitness) == 0 && !haveFreq)
		{
		fprintf (stderr, "\nERROR: --clone-fitness is needed: the growth rate of the clones 2 to %d relative to the growth rate -g of the clone 1 (for example 1.5:2), separated by :\n", K);
		exit (-1);
		}
	if (strlen (cloneFitness) > 0)
		{
		n = ParseNumbers (cloneFitness, v, 64);
		if (n != K - 1)
			{
			fprintf (stderr, "\nERROR: --clone-fitness needs %d numbers (clones 2 to %d), separated by :\n", K - 1, K);
			exit (-1);
			}
		for (k=1; k<K; k++)
			{
			if (!(v[k-1] > 0.0))
				{
				fprintf (stderr, "\nERROR: --clone-fitness: the fitness (growth rate relative to the clone 1) has to be greater than 0\n");
				exit (-1);
				}
			demeGr[k] = v[k-1] * g1;
			}
		}
	if (strlen (cloneParent) > 0)
		{
		n = ParseNumbers (cloneParent, v, 64);
		if (n != K - 1)
			{
			fprintf (stderr, "\nERROR: --clone-parent needs %d clones (the parent of the clones 2 to %d), separated by :\n", K - 1, K);
			exit (-1);
			}
		for (k=1; k<K; k++)
			{
			int pc = (int) v[k-1];

			if (v[k-1] != pc || pc < 1 || pc > K || pc == k + 1)
				{
				fprintf (stderr, "\nERROR: --clone-parent: the parent of the clone %d has to be another clone, 1 to %d\n", k + 1, K);
				exit (-1);
				}
			demeSrc[k] = pc - 1;
			}
		}
	if (strlen (cloneFounders) > 0)
		{
		n = ParseNumbers (cloneFounders, v, 64);
		if (n != K - 1)
			{
			fprintf (stderr, "\nERROR: --clone-founders needs %d numbers (the founder cells of the clones 2 to %d), separated by :\n", K - 1, K);
			exit (-1);
			}
		for (k=1; k<K; k++)
			{
			if (v[k-1] != floor (v[k-1]) || v[k-1] < 1.0)
				{
				fprintf (stderr, "\nERROR: --clone-founders: a clone is founded by a whole number of cells, at least 1\n");
				exit (-1);
				}
			demeFnd[k] = (int) v[k-1];
			}
		}
	if (haveFreq)				/* the size of a clone is freq * cells; with it, the time gives the growth (fitness) or the growth gives the time */
		for (k=1; k<K; k++)
			{
			double size = freqv[k-1] * (double) N;

			if (!(size > (double) demeFnd[k]))
				{
				fprintf (stderr, "\nERROR: --clone-freq: the clone %d has %.2f cells today (frequency %g of %d), no more than its %d founders: raise its frequency or cells=\n", k + 1, size, freqv[k-1], N, demeFnd[k]);
				exit (-1);
				}
			if (strlen (cloneTime) > 0)
				demeGr[k] = log (size / (double) demeFnd[k]) / (demeT[k] * (double) N);
			else
				demeT[k] = log (size / (double) demeFnd[k]) / (demeGr[k] * (double) N);
			}
	/* a clone can only be born from a clone that exists then: the parent is older (and the chain of parents reaches the clone 1) */
	for (k=1; k<K; k++)
		if (demeSrc[k] != 0 && !(demeT[demeSrc[k]] > demeT[k]))
			{
			fprintf (stderr, "\nERROR: the clone %d is born (time %g) from the clone %d, which is born later (time %g): the parent has to be older\n", k + 1, demeT[k] * N, demeSrc[k] + 1, demeT[demeSrc[k]] * N);
			exit (-1);
			}
	for (k=0; k<K; k++)		/* coalescence rate of two cells of a clone: 1 / N_k(t) (Slatkin and Hudson) or 2 b / N_k(t), b = growth + death (Ohtsuki and Innan) */
		demeFac[k] = 2.0 * (demeGr[k] + death);
	/* sizes today: without death a clone has founders * exp(growth * generations since its birth); the clone 1 has what is left of the tumor (-e) */
	for (k=1; k<K; k++)
		{
		double ex = demeGr[k] * demeT[k] * (double) N;

		if (ex > 600.0)
			{
			fprintf (stderr, "\nERROR: the clone %d would have exp(%.0f) cells today: lower its fitness or its age (time=), or the growth\n", k + 1, ex);
			exit (-1);
			}
		cloneCells[k] = demeFnd[k] * exp (ex);
		others += cloneCells[k];
		}
	if (others >= 0.999 * (double) N)
		{
		fprintf (stderr, "\nERROR: the clones 2 to %d would have %.0f cells today, as many as the whole tumor (cells=%d): lower their fitness, age or founders, or raise cells=\n", K, others, N);
		exit (-1);
		}
	cloneCells[0] = (double) N - others;
	demeSz[0] = cloneCells[0] / (double) N;
	for (k=1; k<K; k++)
		demeSz[k] = cloneCells[k] / (double) N;
	for (k=1; k<K; k++)		/* the parent has to have enough cells to found the clone */
		{
		int		pc = demeSrc[k];
		double	cells = cloneCells[pc] * exp (-demeGr[pc] * demeT[k] * (double) N);

		if (cells < demeFnd[k])
			{
			fprintf (stderr, "\nERROR: when the clone %d is born the clone %d has only %.2f cells, fewer than its %d founders: lower --clone-founders or make the birth more recent\n", k + 1, pc + 1, cells, demeFnd[k]);
			exit (-1);
			}
		}
	for (k=0; k<K; k++)
		cloneMean[k] = cloneCells[k];
	demeGrowth = 1;
	cloneMode = 1;
	numDemes = K;
	}

/* sizes of the clones in one replicate. A clone that grows from F founders at the rate g without dying is a pure birth process: its size at the time t
   is F exp(g t) W, with W a gamma variable of shape F and mean 1 (the limit of a Yule process), so the size changes among tumors. The clones 2, 3, ...
   are drawn like this and the clone 1 has what is left of the tumor; a draw in which the clones are as large as the tumor, or in which a parent has fewer
   cells than founders when the clone is born, is drawn again. With death greater than 0 the same law is used as an approximation (it keeps the mean). */
static void DrawCloneSizes (long int *seed)
	{
	int		k, tries, ok = 0;
	double	others;

	for (tries=0; tries<10000 && !ok; tries++)
		{
		others = 0.0;
		for (k=1; k<numDemes; k++)
			{
			cloneCells[k] = cloneMean[k] * RandomGamma ((double) demeFnd[k], seed) / (double) demeFnd[k];
			others += cloneCells[k];
			}
		cloneCells[0] = (double) N - others;
		ok = (others < 0.999 * (double) N);
		for (k=1; k<numDemes && ok; k++)
			if (cloneCells[demeSrc[k]] * exp (-demeGr[demeSrc[k]] * demeT[k] * (double) N) < demeFnd[k])
				ok = 0;
		}
	if (!ok)
		{
		fprintf (stderr, "\nERROR: --clones: the sizes of the clones drawn are always larger than the tumor or leave too few cells in a parent clone; lower the fitness, the age or the founders\n");
		exit (-1);
		}
	for (k=0; k<numDemes; k++)
		demeSz[k] = cloneCells[k] / (double) N;
	}

/* the cells are a random sample of the tumor: the clone of every cell is drawn with the probability of its frequency today, and the cells are
   numbered by clone */
static void AssignClones (int nCells, long int *seed)
	{
	int		K = numDemes, i, k, n = 0, *count;
	double	tot = 0.0, u, acc;

	count = (int*) Checked (calloc (K, sizeof(int)), "Could not allocate the clones\n");
	if (cloneRandom)
		DrawCloneSizes (seed);
	for (k=0; k<K; k++)
		tot += cloneCells[k];
	for (i=0; i<nCells; i++)
		{
		u = RandomUniform (seed) * tot;
		for (k=0, acc = cloneCells[0]; k<K-1 && u >= acc; k++)
			acc += cloneCells[k+1];
		count[k]++;
		}
	for (k=0; k<K; k++)
		for (i=0; i<count[k]; i++)
			cellDeme[n++] = k;
	free (count);
	/* clones.tsv: replicate, cell and clone */
	if (fpClones == NULL)
		{
		char	file[2*MAX_NAME+16];

		snprintf (file, sizeof(file), "%s/clones.tsv", resultsDir);
		if ((fpClones = fopen (file, "w")) != NULL)
			fprintf (fpClones, "replicate\tcell\tclone\n");
		}
	cloneRep++;
	if (fpClones != NULL)
		for (i=0; i<nCells; i++)
			fprintf (fpClones, "%ld\t%s%04d\t%d\n", cloneRep, inCellName, i + 1, cellDeme[i] + 1);
	}

/* the clones in the log: age, growth, size today and frequency */
void PrintCloneInfo (FILE *fp)
	{
	int		k;
	double	tot = 0.0;

	if (!cloneMode)
		return;
	for (k=0; k<numDemes; k++)
		tot += cloneMean[k];
	fprintf (fp, "\n Clones (differential growth, --clones)       =   %d clones; the %d cells are a random sample of the tumor; %s", numDemes, numCells,
			 "model of Ohtsuki and Innan (birth, death)");
	for (k=0; k<numDemes; k++)
		{
		if (k == 0)
			fprintf (fp, "\n  Clone 1 (root): growth %2.1e, %.0f cells%s, frequency %.4f", demeGr[0], cloneMean[0], cloneRandom ? " (mean)" : "", cloneMean[0] / tot);
		else
			fprintf (fp, "\n  Clone %d: born %g generations ago from clone %d, %d founder(s), fitness %.4g (growth %2.1e), %.0f cells%s, frequency %.4f",
					 k + 1, demeT[k] * N, demeSrc[k] + 1, demeFnd[k], demeGr[k] / demeGr[0], demeGr[k], cloneMean[k], cloneRandom ? " (mean)" : "", cloneMean[k] / tot);
		}
	}

/* cumulative coalescence hazard of the clones that exist (cnt lineages each) between t0 and t0 + tau, in generations (every clone has its own growth rate) */
static double CloneHazard (double t0, double tau, const int *cnt, const int *done, int popN)
	{
	double	H = 0.0;
	int		k;

	for (k=0; k<numDemes; k++)
		{
		double	pairs, I;

		if (done[k] || cnt[k] < 2)
			continue;
		pairs = demeFac[k] * cnt[k] * (cnt[k] - 1) / 2.0 / (demeSz[k] * (double) popN);
		I = (demeGr[k] == 0.0) ? tau : exp (demeGr[k] * t0) * expm1 (demeGr[k] * tau) / demeGr[k];
		H += pairs * I;
		}
	return H;
	}

/* time to the next coalescence given the lineages now, or -1 when a colonization (birth of a clone) comes first, at tNext (< 0: none) */
static double CloneWait (double t0, double tNext, const int *cnt, const int *done, int popN, long int *seed)
	{
	double	E = RandomExponential (1.0, seed), lo = 0.0, hi;
	int		it;

	if (tNext >= 0.0)
		{
		hi = tNext - t0;
		if (CloneHazard (t0, hi, cnt, done, popN) < E)
			return -1.0;
		}
	else
		{
		hi = (double) popN;
		for (it=0; it<2000 && CloneHazard (t0, hi, cnt, done, popN) < E; it++)
			hi *= 2.0;
		if (CloneHazard (t0, hi, cnt, done, popN) < E)
			{
			fprintf (stderr, "\n\nERROR: the clones' coalescent cannot finish (check --clone-time and --clone-parent)\n");
			exit (-1);
			}
		}
	for (it=0; it<200; it++)
		{
		double mid = 0.5 * (lo + hi);

		if (CloneHazard (t0, mid, cnt, done, popN) < E)
			lo = mid;
		else
			hi = mid;
		if (hi - lo <= 1e-13 * hi)
			break;
		}
	return 0.5 * (lo + hi);
	}

void DemesSetup (void)
	{
	double	v[256];
	int		k, n, K, total = 0;

	if (cloneN > 0)
		{
		ClonesSetup ();
		return;
		}
	if (strlen (cloneTime) > 0 || strlen (cloneParent) > 0 || strlen (cloneFitness) > 0 || strlen (cloneFounders) > 0 || strlen (cloneFreq) > 0)
		{
		fprintf (stderr, "\nERROR: --clone-time, --clone-parent, --clone-fitness, --clone-founders and --clone-freq need --clone-n (the number of clones)\n");
		exit (-1);
		}
	if (strlen (demeN) == 0)
		{
		if (strlen (demeSize) > 0 || strlen (demeSource) > 0 || strlen (demeTime) > 0 || strlen (demeFounders) > 0)
			{
			fprintf (stderr, "\nERROR: --deme-size, --deme-source, --deme-time and --deme-founders need --deme-n (the number of cells of every deme)\n");
			exit (-1);
			}
		return;
		}
	if (doUserTree == YES || doDemographics == YES || doExponential == YES || doOthsukiInnanCoal == YES)
		{
		fprintf (stderr, "\nERROR: the structured coalescent (--demes) cannot be combined with a user tree, growth or demographic periods\n");
		exit (-1);
		}
	K = ParseNumbers (demeN, v, 64);
	if (K < 2)
		{
		fprintf (stderr, "\nERROR: --deme-n needs the number of cells of at least two demes, separated by : (for example 20:10:10)\n");
		exit (-1);
		}
	for (k=0; k<K; k++)
		{
		if (v[k] < 0.0 || v[k] != floor (v[k]) || (v[k] < 1.0 && k > 0))
			{
			fprintf (stderr, "\nERROR: --deme-n: the number of cells of a deme has to be a whole number of at least 1 (0 is allowed only for the first deme, a primary tumor that is not sampled)\n");
			exit (-1);
			}
		total += (int) v[k];
		}
	if (total < 2)
		{
		fprintf (stderr, "\nERROR: --deme-n: at least two cells are needed\n");
		exit (-1);
		}
	cellDeme = (int*) Checked (calloc (total, sizeof(int)), "Could not allocate the demes\n");
	for (k=0, n=0; k<K; k++)
		{
		int c, m = (int) v[k];

		for (c=0; c<m; c++)
			cellDeme[n++] = k;
		}
	demeSz = (double*) Checked (calloc (K, sizeof(double)), "Could not allocate the demes\n");
	demeT = (double*) Checked (calloc (K, sizeof(double)), "Could not allocate the demes\n");
	demeSrc = (int*) Checked (calloc (K, sizeof(int)), "Could not allocate the demes\n");
	demeFnd = (int*) Checked (calloc (K, sizeof(int)), "Could not allocate the demes\n");
	for (k=0; k<K; k++)
		{
		demeSz[k] = 1.0;
		demeFnd[k] = 1;
		}
	if (strlen (demeSize) > 0)
		{
		n = ParseNumbers (demeSize, v, 64);
		if (n != K)
			{
			fprintf (stderr, "\nERROR: --deme-size needs %d sizes (one per deme), separated by :\n", K);
			exit (-1);
			}
		for (k=0; k<K; k++)
			{
			if (v[k] <= 0.0)
				{
				fprintf (stderr, "\nERROR: --deme-size: the sizes have to be greater than 0\n");
				exit (-1);
				}
			demeSz[k] = v[k];
			}
		}
	if (strlen (demeTime) == 0)
		{
		fprintf (stderr, "\nERROR: --deme-time is needed: the time of colonization of the demes 2 to %d, in N generations before the present (%d numbers separated by :)\n", K, K - 1);
		exit (-1);
		}
	n = ParseNumbers (demeTime, v, 64);
	if (n != K - 1)
		{
		fprintf (stderr, "\nERROR: --deme-time needs %d times (demes 2 to %d), separated by :\n", K - 1, K);
		exit (-1);
		}
	for (k=1; k<K; k++)
		{
		if (v[k-1] <= 0.0)
			{
			fprintf (stderr, "\nERROR: --deme-time: the times have to be greater than 0\n");
			exit (-1);
			}
		demeT[k] = v[k-1];
		demeSrc[k] = 0;
		}
	if (strlen (demeSource) > 0)
		{
		n = ParseNumbers (demeSource, v, 64);
		if (n != K - 1)
			{
			fprintf (stderr, "\nERROR: --deme-source needs %d demes (the source of the demes 2 to %d), separated by :\n", K - 1, K);
			exit (-1);
			}
		for (k=1; k<K; k++)
			{
			int sdeme = (int) v[k-1];

			if (v[k-1] != sdeme || sdeme < 1 || sdeme > K || sdeme == k + 1)
				{
				fprintf (stderr, "\nERROR: --deme-source: the source of the deme %d has to be another deme, 1 to %d\n", k + 1, K);
				exit (-1);
				}
			demeSrc[k] = sdeme - 1;
			}
		}
	if (strlen (demeFounders) > 0)
		{
		n = ParseNumbers (demeFounders, v, 64);
		if (n != K - 1)
			{
			fprintf (stderr, "\nERROR: --deme-founders needs %d numbers (the founder cells of the demes 2 to %d), separated by :\n", K - 1, K);
			exit (-1);
			}
		for (k=1; k<K; k++)
			{
			if (v[k-1] < 1.0 || v[k-1] != floor (v[k-1]))
				{
				fprintf (stderr, "\nERROR: --deme-founders: a deme is founded by a whole number of cells, at least 1\n");
				exit (-1);
				}
			demeFnd[k] = (int) v[k-1];
			}
		}
	/* a deme can only be colonized from a deme that exists then: the source is older (and the chain of sources reaches the first deme) */
	for (k=1; k<K; k++)
		if (demeSrc[k] != 0 && !(demeT[demeSrc[k]] > demeT[k]))
			{
			fprintf (stderr, "\nERROR: the deme %d is colonized (time %g) from the deme %d, which is colonized later (time %g): the source has to be older\n", k + 1, demeT[k], demeSrc[k] + 1, demeT[demeSrc[k]]);
			exit (-1);
			}
	numDemes = K;
	numCells = total;			/* -s is ignored */
	}

/* demes.tsv: the deme of every cell */
void WriteDemes (void)
	{
	char	file[2*MAX_NAME+16];
	FILE	*fp;
	int		i;

	if (fpClones != NULL)
		{
		fclose (fpClones);
		fpClones = NULL;
		}
	if (numDemes == 0 || cloneMode)
		return;
	snprintf (file, sizeof(file), "%s/demes.tsv", resultsDir);
	if ((fp = fopen (file, "w")) == NULL)
		return;
	fprintf (fp, "cell\tdeme\n");
	for (i=0; i<numCells; i++)
		fprintf (fp, "%s%04d\t%d\n", inCellName, i + 1, cellDeme[i] + 1);
	fclose (fp);
	}

/************************* MakeCoalescenceTree  ************************/
/*	Builds a genealogy  under the coalescent with exponential growth without recombination */

/* the coalescent time is infinite when the growth rate is too negative */
static void FatalInfiniteCoalescentTime (double t)
	{
	fprintf (stderr, "\nERROR: Coalescent time (%f) is infinite ", t);
	fprintf (stderr, "\n       This might suggest that the exponential growth rate is too negative");
	fprintf (stderr, "\n       and the coalescent time is therefore infinite.");
	fprintf (stderr, "\n       Try a smaller value");
	exit (-1);
	}

void MakeCoalescenceTree(int nCells, int popN, long int *seed)
	{
    int			i, *activeNodes, numActiveNodes,nextAvailableNode,
				firstNode, secondNode, newNode, eventNum,period;
    double		rateCA, timeCA, currentTime, eventTime, rootTime;
    TreeNode	*p, *q, *r, *topLineage;
	
    p = q = r = NULL;
	
    /* allocate space for tree */
    treeNodes = (TreeNode *) calloc(numNodes, sizeof(TreeNode));
    if (!treeNodes)
        {
        fprintf (stderr, "Could not allocate nodes (%zu)\n", numNodes * sizeof(TreeNode));
        exit (-1);
        }
    activeNodes = (int *) calloc(numNodes, sizeof(int));
    if (!activeNodes)
        {
        fprintf (stderr, "Could not allocate activeNodes (%zu)\n", numNodes * sizeof(int));
        exit (-1);
        }
	
    /* the nodes come zeroed (calloc): only the names need space */
    for (i=0; i<numNodes; i++)
        {
		treeNodes[i].name = (char*) Checked (calloc(MAX_NAME, sizeof(char)), "Could not allocate the treeNodes[i].name structure\n");
		}
	
    /* set up initial nodes */
    numActiveNodes = 0;
    for (i=0; i<nCells; i++)
        {
        p = treeNodes + i;
        p->index = i;
        if (i < nCells - healthyCells)		/* the last healthyCells tips are the healthy cells (--healthy) and do not coalesce here */
            {
            activeNodes[numActiveNodes] = i;
            numActiveNodes++;
            }
        }
    nextAvailableNode = nCells;
	
    /* structured coalescent with colonizations: coalescences inside the demes that exist, and the colonization events */
    if (numDemes > 0)
        {
        int		K = numDemes, **lin, *cnt, *done, total = nCells, k, j, a, b;
        double	*coal, h, u, tNext, wait;
        int		kNext;

        if (cloneMode)
            AssignClones (nCells, seed);
        lin = (int**) Checked (calloc (K, sizeof(int*)), "Could not allocate the demes\n");
        cnt = (int*) Checked (calloc (2 * K, sizeof(int)), "Could not allocate the demes\n");
        done = cnt + K;
        coal = (double*) Checked (calloc (K, sizeof(double)), "Could not allocate the demes\n");
        for (k=0; k<K; k++)
            lin[k] = (int*) Checked (calloc (nCells, sizeof(int)), "Could not allocate the demes\n");
        for (i=0; i<nCells; i++)
            lin[cellDeme[i]][cnt[cellDeme[i]]++] = i;
        currentTime = 0.0;
        while (total > 1)
            {
            h = 0.0;
            tNext = -1.0;
            kNext = -1;
            for (k=0; k<K; k++)		/* the demes that exist now: the ones not yet colonized (looking back) */
                {
                coal[k] = done[k] ? 0.0 : cnt[k] * (cnt[k] - 1) / 2.0 / demeSz[k];
                h += coal[k];
                if (k > 0 && !done[k] && (kNext < 0 || demeT[k] * popN < tNext))
                    {
                    kNext = k;
                    tNext = demeT[k] * popN;
                    }
                }
            if (demeGrowth)
                {
                wait = CloneWait (currentTime, (kNext >= 0) ? tNext : -1.0, cnt, done, popN, seed);
                if (wait >= 0.0)		/* the rates of the clones at the time of the event decide which clone coalesces */
                    {
                    h = 0.0;
                    for (k=0; k<K; k++)
                        {
                        coal[k] = (done[k] || cnt[k] < 2) ? 0.0 : demeFac[k] * cnt[k] * (cnt[k] - 1) / 2.0 / (demeSz[k] * (double) popN) * exp (demeGr[k] * (currentTime + wait));
                        h += coal[k];
                        }
                    }
                }
            else
                wait = (h > 0.0) ? RandomExponential (h, seed) * popN : -1.0;
            if (kNext >= 0 && (wait < 0.0 || currentTime + wait >= tNext))
                {
                /* colonization of the deme kNext: its lineages go through the bottleneck of the founders and continue in the source deme */
                int		F = demeFnd[kNext], m = cnt[kNext], *slot, c, src = demeSrc[kNext];
                int		ncoal = 0;

                currentTime = tNext;
                slot = (int*) malloc ((m > 0 ? m : 1) * sizeof(int));
                for (c=0; c<m; c++)
                    slot[c] = (int) RandomUniformTo (F, seed);	/* every lineage descends from one of the F founders, at random */
                for (c=0; c<m; c++)					/* the lineages of the same founder coalesce at the time of the colonization */
                    {
                    int d, first = -1;

                    for (d=0; d<c; d++)
                        if (slot[d] == slot[c])
                            {
                            first = d;
                            break;
                            }
                    if (first >= 0 || slot[c] < 0)
                        continue;
                    /* c is the first lineage of its founder: coalesce the following ones into it */
                    for (d=c+1; d<m; d++)
                        if (slot[d] == slot[c])
                            {
                            double t = currentTime * (1.0 + 1e-9 * (++ncoal));
                            TreeNode *pp = treeNodes + lin[kNext][c], *qq = treeNodes + lin[kNext][d], *rr = treeNodes + nextAvailableNode;

                            numCA++;
                            rr->index = nextAvailableNode;
                            rr->left = pp;
                            rr->right = qq;
                            pp->anc = rr;
                            qq->anc = rr;
                            rr->time = t;
                            pp->length = rr->time - pp->time;
                            qq->length = rr->time - qq->time;
                            pp->branchLength = pp->length * mutationRate;
                            qq->branchLength = qq->length * mutationRate;
                            lin[kNext][c] = nextAvailableNode;
                            r = rr;
                            nextAvailableNode++;
                            total--;
                            slot[d] = -1;		/* absorbed */
                            if (nextAvailableNode >= numNodes)
                                {
                                fprintf (stderr, "\n\nERROR: Too many nodes!\n");
                                exit (-1);
                                }
                            }
                    }
                for (c=0; c<m; c++)
                    if (slot[c] >= 0)
                        lin[src][cnt[src]++] = lin[kNext][c];
                free (slot);
                cnt[kNext] = 0;
                done[kNext] = 1;
                continue;
                }
            if (h <= 0.0)
                {
                fprintf (stderr, "\n\nERROR: the structured coalescent cannot finish (check --deme-source and --deme-time)\n");
                exit (-1);
                }
            currentTime += wait;
            u = RandomUniform (seed) * h;
            for (k=0; k<K-1; k++)
                {
                if (u < coal[k])
                    break;
                u -= coal[k];
                }
            while (coal[k] <= 0.0 && k > 0)
                k--;
            a = (int) (cnt[k] * RandomUniform (seed));
            if (a >= cnt[k]) a = cnt[k] - 1;
            do
                {
                b = (int) (cnt[k] * RandomUniform (seed));
                } while (a == b || b >= cnt[k]);
            numCA++;
            p = treeNodes + lin[k][a];
            q = treeNodes + lin[k][b];
            r = treeNodes + nextAvailableNode;
            r->index = nextAvailableNode;
            r->left = p;
            r->right = q;
            p->anc = r;
            q->anc = r;
            r->time = currentTime;
            p->length = r->time - p->time;
            q->length = r->time - q->time;
            p->branchLength = p->length * mutationRate;
            q->branchLength = q->length * mutationRate;
            lin[k][a] = nextAvailableNode;
            lin[k][b] = lin[k][cnt[k] - 1];
            cnt[k]--;
            total--;
            nextAvailableNode++;
            if (nextAvailableNode >= numNodes)
                {
                fprintf (stderr, "\n\nERROR: Too many nodes!\n");
                exit (-1);
                }
            }
        (void) j;
        for (k=0; k<K; k++)
            free (lin[k]);
        free (lin);
        free (cnt);
        free (coal);
        }

    /* make coalescence tree */
    eventNum = 0;
    period = 1;
    currentTime = 0.0;
    eventTime = 0.0;
    while (numDemes == 0 && numActiveNodes > 1)
        {
        rateCA = numActiveNodes * (numActiveNodes - 1) / 2.0;
			
        if (doDemographics == YES)
            {
            periodGrowth[period] = -log (Nend[period] / (double) Nbegin[period]) / (double) (cumDuration[period] - cumDuration[period-1]);
            if (isnan(periodGrowth[period]) == YES)
                {
                fprintf (stderr, "\nERROR: period growth (%f) is NaN", periodGrowth[period]);
                fprintf (stderr, "\n       This might suggest that the growth rate is too negative");
                fprintf (stderr, "\n       and the coalescent time is therefore infinite.");
                fprintf (stderr, "\n       Try a smaller value");
                exit (-1);
                }
				
            timeCA =  log (1 + RandomExponential (rateCA, seed) * periodGrowth[period] * 2.0 * Nbegin[period] *
                           exp (-periodGrowth[period] * (currentTime - cumDuration[period-1]))) / periodGrowth[period]; /* time is kept in generations (scaled by 2N)  */
				
            /*	When growth rate is very negative, coalescent time may be infinite
             this results in log (-x) => timCA = NaN. If this not the last period
             just jump to the next. If this is the last period, we have to exit
             the program
             */
            if (isnan(timeCA) == YES)
                {
                if (period < numPeriods)
                    {
                    currentTime = cumDuration[period];
                    period++;
                    periodGrowth[period] = -log (Nend[period] / (double) Nbegin[period]) / (double) cumDuration[period];
                    continue;
                    }
                else
                    {
                    FatalInfiniteCoalescentTime (timeCA);
                    }
                }
            }
        else
            {
            timeCA = RandomExponential (rateCA, seed) * popN; /* time is kept in popN generations */
            if (doExponential == YES)
                {
                timeCA = log (exp(growthRate*currentTime) + growthRate * timeCA) / growthRate - currentTime;
					
                /*	When growth rate is very negative, coalescent time may be infinite
                 this results in log (-x) => timCA = NaN. We have to exit
                 the program
                 */
                if (isnan(timeCA) == YES)
                    {
                    FatalInfiniteCoalescentTime (timeCA);
                    }
                }
			else if (doOthsukiInnanCoal == YES)
				{
				timeCA = RandomExponential (rateCA * 2.0 * birthRate, seed) * popN;
				timeCA = log (exp(growthRate*currentTime) + growthRate * timeCA) / growthRate - currentTime;

				/*	When growth rate is very negative, coalescent time may be infinite
				 this results in log (-x) => timCA = NaN. We have to exit
				 the program
				 */
				if (isnan(timeCA) == YES)
					{
					FatalInfiniteCoalescentTime (timeCA);
					}
				}
}
			
        eventTime = timeCA;
			
        /*	if this period is not the last one and if the event time is outside the current interval,
            update period and start again */
        if (doDemographics == YES && period < numPeriods  &&  (currentTime + eventTime) > cumDuration [period])
            {
            currentTime = cumDuration[period];
            period++;
            periodGrowth[period] = -log (Nend[period] - Nbegin[period]) / (double) cumDuration[period];
            continue;
            }
        numCA++;
			
        /* set time */
        currentTime += eventTime;
			
        if (noisy > 2)
            fprintf (stderr, "\nEvent %3d :  rateCA = %lf, currentTime = %lf\n", ++eventNum, rateCA, currentTime);
			
        /* figure out which two nodes will coalesce */
        firstNode = numActiveNodes * RandomUniform(seed);
        if (firstNode >= numActiveNodes)
            {
            fprintf (stderr, "\n\nERROR: firstNode out of range!\n");
            exit (-1);
            }
        do
            {
            secondNode = numActiveNodes * RandomUniform(seed);
            } while (firstNode == secondNode);
			
        newNode = nextAvailableNode;
        if (noisy > 2)
            fprintf (stderr, "  Coalescence involving %d and %d to create node %d\n",
                     activeNodes[firstNode]+1, activeNodes[secondNode]+1, newNode+1);
			
        /* readjust MRCA, pointers and active sites */
        p = treeNodes + activeNodes[firstNode];
        q = treeNodes + activeNodes[secondNode];
        r = treeNodes + newNode;
        r->index = nextAvailableNode;
        r->left = p;
        r->right = q;
        p->anc = r;
        q->anc = r;
        r->time = currentTime;
        p->length = r->time - p->time;
        q->length = r->time - q->time;
        p->branchLength = p->length * mutationRate;
        q->branchLength = q->length * mutationRate;
			
        /* readjust active nodes */
        activeNodes[firstNode] = newNode;
        activeNodes[secondNode] = activeNodes[numActiveNodes-1];
        numActiveNodes--;
        nextAvailableNode++;
        if (nextAvailableNode >= numNodes)
            {
            fprintf (stderr, "\n\nERROR: Too many nodes!\n");
            exit (-1);
            }
    } /* coalescent cell tree finished */
	
  	TMRCA = (cloneMode) ? r->time : currentTime / popN ;  /* TMRCA is now is back in popN coalescent generations (in generations with --clones) */
	coalTreeMRCA = r;
	
    /* Healthy cells (--healthy): crypts, each a small clone of one stem cell, that split off the lineage between the
       germline root and the tumor founder very early in development (the branches that join them are old and long) */
    topLineage = coalTreeMRCA;
    rootTime = currentTime + (currentTime * transformingBranchLengthRatio);
    if (healthyCells > 0)
        {
        int		nCrypts = (healthyCrypts > 0) ? healthyCrypts : healthyCells, c, m, k, tipNext = nCells - healthyCells, nAct, i1, i2, *act;
        double	*u, *tt, tj, tc, tmp, tM = coalTreeMRCA->time;
        TreeNode	*att, *cr, *a, *b, *n;
		
        u = (double *) Checked (calloc (nCrypts, sizeof(double)), "Could not allocate the crypt times\n");
        for (c=0; c<nCrypts; c++)
            u[c] = healthyEarly * RandomUniform (seed);
        for (c=1; c<nCrypts; c++)			/* from the youngest to the oldest join */
            for (k=c; k>0 && u[k] > u[k-1]; k--)
                { tmp = u[k]; u[k] = u[k-1]; u[k-1] = tmp; }
        for (c=0; c<nCrypts; c++)
            {
            m = healthyCells / nCrypts + (c < healthyCells % nCrypts ? 1 : 0);
            tj = rootTime - u[c] * (rootTime - tM);		/* time of the join, measured back from the present */
            tc = healthyDepth * tj;						/* time of the common ancestor of the cells of the crypt */
            act = (int *) Checked (calloc (m, sizeof(int)), "Could not allocate the crypt cells\n");
            tt = (double *) Checked (calloc (m, sizeof(double)), "Could not allocate the crypt times\n");
            for (k=0; k<m; k++)
                act[k] = tipNext + k;
            tipNext += m;
            for (k=0; k<m-1; k++)
                tt[k] = RandomUniform (seed);
            for (i1=1; i1<m-1; i1++)
                for (k=i1; k>0 && tt[k] < tt[k-1]; k--)
                    { tmp = tt[k]; tt[k] = tt[k-1]; tt[k-1] = tmp; }
            for (k=0; k<m-1; k++)
                tt[k] = (tt[m-2] > 0.0) ? tc * tt[k] / tt[m-2] : tc;		/* the last event is the ancestor of the crypt */
            nAct = m;
            for (k=0; k<m-1; k++)
                {
                i1 = nAct * RandomUniform (seed);
                if (i1 >= nAct)
                    i1 = nAct - 1;
                do
                    {
                    i2 = nAct * RandomUniform (seed);
                    } while (i1 == i2 || i2 >= nAct);
                a = treeNodes + act[i1];
                b = treeNodes + act[i2];
                n = treeNodes + nextAvailableNode;
                n->index = nextAvailableNode;
                n->left = a;
                n->right = b;
                a->anc = n;
                b->anc = n;
                n->time = tt[k];
                a->length = n->time - a->time;
                b->length = n->time - b->time;
                a->branchLength = a->length * mutationRate;
                b->branchLength = b->length * mutationRate;
                act[i1] = nextAvailableNode;
                act[i2] = act[nAct-1];
                nAct--;
                nextAvailableNode++;
                }
            cr = treeNodes + act[0];
            att = treeNodes + nextAvailableNode;		/* the node where the crypt leaves the lineage of the tumor founder */
            att->index = nextAvailableNode;
            att->time = tj;
            att->left = topLineage;
            att->right = cr;
            topLineage->anc = att;
            cr->anc = att;
            topLineage->length = att->time - topLineage->time;
            cr->length = att->time - cr->time;
            topLineage->branchLength = topLineage->length * mutationRate;
            cr->branchLength = cr->length * mutationRate;
            topLineage = att;
            nextAvailableNode++;
            free (act);
            free (tt);
            }
        free (u);
        if (nextAvailableNode + 2 > numNodes)
            {
            fprintf (stderr, "\n\nERROR: Too many nodes (healthy cells)!\n");
            exit (-1);
            }
        }
	
    /* Connect the coalescent cell MRCA node (or the oldest crypt) with the healthy ancestral cell */
    if (noisy > 2)
        fprintf (stderr, "\n>> Adding healthy root ... ");
    healthyRoot = treeNodes + nextAvailableNode;
    healthyRoot->index = nextAvailableNode;
    healthyRoot->left = topLineage;
    topLineage->anc = healthyRoot;
    healthyRoot->time = rootTime;
    healthyRoot->length = 0;
    healthyRoot->isHealthyRoot = YES;
	topLineage->length = healthyRoot->time - topLineage->time;
	topLineage->branchLength = topLineage->length * mutationRate;
   if (noisy > 2)
        fprintf (stderr, "DONE");

    nextAvailableNode++;
	
    /* Connect the healthy ancestral cell with the tip healthy cell*/
    if (noisy > 2)
        fprintf (stderr, "\n>> Adding healthy tip ... ");
    healthyTip = treeNodes + nextAvailableNode;
	healthyTip->index = nextAvailableNode;
  	healthyTip->left = NULL;
    healthyTip->right = NULL;
    healthyTip->anc = healthyRoot;
    healthyRoot->right = healthyTip;
    healthyTip->time = 0;
    healthyTip->length = (healthyRoot->time - healthyTip->time) * healthyTipBranchLengthRatio;
	healthyTipBranchLength = healthyTip->branchLength = healthyTip->length * mutationRate;
	healthyTip->isHealthyTip = YES;
    if (noisy > 2)
        fprintf (stderr, "DONE");

    /* Relabel nodes on tree (label tips with indexes) */
    if (noisy > 2)
        fprintf (stderr, "\n>> Relabeling nodes on tree ... ");
    tipLabel = nCells;
    intLabel = nCells+1;
    RelabelNodes(healthyRoot);
    if (noisy > 2)
        fprintf (stderr, "DONE");
	
    free (activeNodes);
	}

/********************************** ReadUserGenome ***********************************/
/* Reads a FASTA with a diploid reference genome */

void ReadUserGenome (void)
	{
	char	*header, *newGenome;
	

	/* allocate space for reading */
	header = (char*) Checked (calloc(MAX_LINE, sizeof(char)), "Could not allocate the header string\n");

	maternalUserGenome = (char*) Checked (calloc(MAX_GENOME, sizeof(char)), "Could not allocate the maternalUserGenome structure\n");

	paternalUserGenome = (char*) Checked (calloc(MAX_GENOME, sizeof(char)), "Could not allocate the paternalUserGenome structure\n");
	
	/* open user genome */
	if ((fpUserGenome = fopen(userGenomeFile, "r")) == NULL)
		{
		fprintf (stderr, "\nERROR: Can't open user genome file \"%s\"\n", userGenomeFile);
		PrintUsage(stderr);
		}

	/* read the FASTA file */
	if (fgets (header, MAX_LINE, fpUserGenome) == NULL || fgets (maternalUserGenome, MAX_GENOME, fpUserGenome) == NULL)
		{
		fprintf (stderr, "\nERROR: Can't read the user maternal genome");
		PrintUsage(stderr);
		}
	
	if (fgets (header, MAX_LINE, fpUserGenome) == NULL || fgets (paternalUserGenome, MAX_GENOME, fpUserGenome) == NULL)
		{
		fprintf (stderr, "\nERROR: Can't read the user paternal genome");
		PrintUsage(stderr);
		}

	/* remove the end-of-line characters (the last line may not have one) */
	maternalUserGenome[strcspn (maternalUserGenome, "\r\n")] = '\0';
	paternalUserGenome[strcspn (paternalUserGenome, "\r\n")] = '\0';

	/* check lengths */
	if (strlen(maternalUserGenome) != strlen(paternalUserGenome))
		{
		fprintf (stderr, "\nERROR: maternal and paternal user genomes have different lengths");
		PrintUsage(stderr);
		}

	numSites = (int) strlen(maternalUserGenome);
	
	/* realloc memory (keep room for the string terminator) */
	newGenome = (char *)realloc(maternalUserGenome, (numSites + 1) * sizeof(char));
	if (newGenome == NULL)
		{
		fprintf (stderr, "\nERROR: Could not reallocate the user genomes\n");
		exit (-1);
		}
	maternalUserGenome = newGenome;
	newGenome = (char *)realloc(paternalUserGenome, (numSites + 1) * sizeof(char));
	if (newGenome == NULL)
		{
		fprintf (stderr, "\nERROR: Could not reallocate the user genomes\n");
		exit (-1);
		}
	paternalUserGenome = newGenome;


	fprintf (stderr, "\nnumsites = %d", numSites);
	fprintf (stderr, "\nuser maternal genome = %s", maternalUserGenome);
	fprintf (stderr, "\nuser paternal genome = %s", paternalUserGenome);

	free (header);
	fclose(fpUserGenome);
	}


/* sizes of the arrays allocated by ReadUserTree, needed to free them at the end of the run
   (numNodes and numCells change while the tree is read) */
static int	userTreeAllocNodes = 0, userTreeAllocCells = 0;

void FreeUserTree (void)
	{
	int		i;

	if (treeNodes)
		{
		for (i=0; i<userTreeAllocNodes; i++)
			free (treeNodes[i].name);
		free (treeNodes);
		treeNodes = NULL;
		}
	if (cellNames)
		{
		for (i=0; i<userTreeAllocCells; i++)
			free (cellNames[i]);
		}
	}

/* A tree file can have several trees (one per line): the replicate i uses the tree i. With a single tree, all the replicates use it. */
static int	userTreeIndex = 0, userTreeTotal = 0, userTreeFirst = 1;

/* number of trees (lines with a tree, ending in ;) of the file */
static int CountUserTrees (const char *fileName)
	{
	FILE	*fp;
	char	*line;
	int		n = 0;

	if ((fp = fopen (fileName, "r")) == NULL)
		return 0;
	line = (char*) calloc (MAX_LINE, sizeof(char));
	while (line && fgets (line, MAX_LINE, fp) != NULL)
		if (strchr (line, ';') != NULL)
			n++;
	free (line);
	fclose (fp);
	return n;
	}

/* the next tree of the file for the next replicate (nothing changes when the file has a single tree) */
void NextUserTree (void)
	{
	int		cells = numCells;

	if (userTreeTotal < 2)
		return;
	FreeUserTree ();
	free (cellNames);
	cellNames = NULL;
	userTreeIndex++;
	ReadUserTree ();
	if (numCells != cells)
		{
		fprintf (stderr, "\nERROR: the tree %d of the user tree file has %d leaves, and the first one has %d: all the trees need the same number of cells\n", userTreeIndex + 1, numCells, cells);
		exit (-1);
		}
	}

/********************************** CountUserTreeLeaves ***********************************/
/* Counts the leaves (cells) of the user tree: number of commas + 1 in its first line.
   It is called before any array is allocated, so that -s does not need to match the tree. */
int CountUserTreeLeaves (const char *fileName)
	{
	FILE	*fp;
	char	*line;
	int		i, n = 0;

	if ((fp = fopen (fileName, "r")) == NULL)
		return 0;	/* ReadUserTree will report the error */
	line = (char*) calloc (MAX_LINE, sizeof(char));
	if (line && fgets (line, MAX_LINE, fp) != NULL)
		{
		for (i=0; line[i] != '\0' && line[i] != ';'; i++)
			if (line[i] == ',')
				n++;
		n++;
		}
	free (line);
	fclose (fp);
	return n;
	}


/********************************** ReadUserTree ***********************************/
/* Reads a rooted phyogenetic tree with branch lengths in Newick format */
/* Hangs q below p as its first free child */
static void AttachChild (TreeNode *p, TreeNode *q)
	{
	if (p->left == NULL)
		p->left = q;
	else
		p->right = q;
	q->anc = p;
	}

/* Descendant counts and mean depth of an internal node whose children are complete */
static void SummarizeDescendants (TreeNode *p)
	{
	p->numLeftDescendants  += p->left->numLeftDescendants  + p->left->numRightDescendants;
	p->numRightDescendants += p->right->numLeftDescendants + p->right->numRightDescendants;
	p->meanDepth = ((p->left->branchLength  + p->left->meanDepth)  * p->numLeftDescendants
				  + (p->right->branchLength + p->right->meanDepth) * p->numRightDescendants)
				  / (p->numLeftDescendants + p->numRightDescendants);
	}

/* Copies the characters of treeString from position *i up to (not including) a
   delimiter into buf, leaving *i on the last character read */
static void ReadToken (char *buf, int *i, const char *delims, const char *what)
	{
	int		j = 0;

	memset (buf, 0, MAX_NAME);
	while (strchr (delims, treeString[*i]) == NULL)
		{
		if (j >= MAX_NAME-1)
			{
			fprintf (stderr, "\nERROR: %s in the user tree is too long\n", what);
			exit (-1);
			}
		buf[j++] = treeString[(*i)++];
		}
	(*i)--;
	}

void ReadUserTree (void)
	{
	int			nextAvailableNode, i;
	char		*tempString;
	TreeNode	*p, *q;
	
	p = q = NULL;
	
	free (treeString);
	treeString = (char*) Checked (calloc(MAX_LINE, sizeof(char)), "Could not allocate the treeString structure\n");
	tempString = (char*) Checked (calloc(MAX_NAME, sizeof(char)), "Could not allocate the tempString structure\n");
	treeNodes  = (TreeNode *) Checked (calloc(numNodes, sizeof(TreeNode)), "Could not allocate the tree nodes\n");
	cellNames  = (char **) Checked (calloc(numCells, sizeof(char *)), "Could not allocate cellNames\n");
	userTreeAllocNodes = numNodes;
	userTreeAllocCells = numCells;
	for (i=0; i<numCells; i++)
		cellNames[i] = (char *) Checked (calloc(MAX_NAME, sizeof(char)), "Could not allocate cellNames[i]\n");
	
	/* initialize tree nodes */
	for (i=0; i<numNodes; i++)
		{
		treeNodes[i].index = -1;
		treeNodes[i].label = -1;
		treeNodes[i].isHealthyRoot = NO;
		treeNodes[i].isHealthyTip = NO;
		treeNodes[i].name = (char*) Checked (calloc (MAX_NAME, sizeof(char)), "Could not allocate the treeNodes[i].name structure\n");
		}

	/* read the tree string */
	if ((fpUserTree = fopen(userTreeFile, "r")) == NULL)
		{
		fprintf (stderr, "\nERROR: Can't open user treefile \"%s\"\n", userTreeFile);
		PrintUsage(stderr);
		}
	if (userTreeFirst)			/* the trees of the file: one per replicate when there are several */
		{
		userTreeTotal = CountUserTrees (userTreeFile);
		if (userTreeTotal > 1 && userTreeTotal < numDataSets)
			{
			fprintf (stderr, "\nERROR: the user tree file has %d trees and there are %d replicates: a file with several trees needs one tree per replicate (or a single tree for all)\n", userTreeTotal, numDataSets);
			exit (-1);
			}
		}
	for (i=0; i<=userTreeIndex; i++)	/* skips the trees before the one of this replicate */
		{
		do
			{
			if (fgets (treeString, MAX_LINE, fpUserTree) == NULL)
				{
				fprintf (stderr, "\nERROR: Can't read tree string");
				PrintUsage(stderr);
				}
			} while (strchr (treeString, ';') == NULL);
		}
	fclose(fpUserTree);
	if (!userTreeFirst)			/* the arrays of the first tree are reused: the trees of a file have the same number of cells */
		{
		int		leaves = 1;

		for (i=0; treeString[i] != '\0' && treeString[i] != ';'; i++)
			if (treeString[i] == ',')
				leaves++;
		if (leaves != numCells)
			{
			fprintf (stderr, "\nERROR: the tree %d of the user tree file has %d leaves, and the first one has %d: all the trees need the same number of cells\n", userTreeIndex + 1, leaves, numCells);
			exit (-1);
			}
		}
	
	CheckTree(treeString);

	/* build the tree linked list */
	numCells = 0;
	nextAvailableNode = 0;
	i = 0;
	do
		{
		if (treeString[i] == '(')
			{
			q = treeNodes + nextAvailableNode;
			if (nextAvailableNode == 0)
				coalTreeMRCA = q;
			else
				AttachChild (p, q);
			p = q;
			p->index = nextAvailableNode++;
			}
		else if (treeString[i] == ')' || treeString[i] == ',')
			{
			if (p == NULL || p->anc == NULL)
				{
				fprintf (stderr, "\nERROR: The user tree is not correctly formed (unbalanced parentheses or misplaced '%c')\n", treeString[i]);
				exit (-1);
				}
			p = p->anc;
			}
		else if (treeString[i] == ':')
			{
			i++;
			ReadToken (tempString, &i, ",):;(", "A branch length");
			sscanf (tempString, "%lf", &p->branchLength);
			if (p->left == NULL)
				p->numLeftDescendants = 1;
			if (p->right == NULL)
				p->numRightDescendants = 1;
			if (p->left != NULL && p->right != NULL)
				SummarizeDescendants (p);
			}
		else
			{
			/* a taxon name: every name is read as a word */
			ReadToken (tempString, &i, ",):", "A taxon name");
			taxonNamesAreChars = YES;
			q = treeNodes + nextAvailableNode;
			AttachChild (p, q);
			strcpy (q->name, tempString);
			strcpy (cellNames[numCells], tempString);
			p = q;
			p->index = nextAvailableNode++;
			numCells++;
			}
		i++;
		} while (treeString[i] != ';');
	
	/* Connect the coalescent cell MRCA node with the outgroup ancestral cell */
	p = coalTreeMRCA;
	if (p->left != NULL && p->right != NULL)
		SummarizeDescendants (p);
	
	if (noisy > 2)
		fprintf (stderr, "\n>> Adding healthy root to user tree... ");
	healthyRoot = treeNodes + nextAvailableNode;
	healthyRoot->index = nextAvailableNode;
	healthyRoot->left = coalTreeMRCA;
	healthyRoot->length = 0;
	healthyRoot->isHealthyRoot = YES;
	strcpy (healthyRoot->name, "healthyroot");
	coalTreeMRCA->anc = healthyRoot;
	coalTreeMRCA->branchLength = coalTreeMRCA->meanDepth * transformingBranchLengthRatio;
	if (noisy > 2)
		fprintf (stderr, "DONE");
	nextAvailableNode++;
	
	/* Connect the healthy ancestral cell with the tip healthy cell*/
	if (noisy > 2)
		fprintf (stderr, "\n>> Adding healthy tip to user tree... ");
	healthyTip = treeNodes + nextAvailableNode;
	healthyTip->anc = healthyRoot;
	healthyRoot->right = healthyTip;
	healthyTip->time = 0;
	healthyTip->branchLength = (coalTreeMRCA->meanDepth + coalTreeMRCA->branchLength) * healthyTipBranchLengthRatio;
	healthyTip->isHealthyTip = YES;
	strcpy (healthyTip->name, "healthy");
	healthyTip->index = nextAvailableNode;
	if (noisy > 2)
		fprintf (stderr, "DONE");

	/* Relabel nodes on tree (label tips with consecutive indexes) */
	if (noisy > 2)
		fprintf (stderr, "\n>> Relabeling nodes on tree ... ");
	TipNodeNum = 0;
	IntNodeNum = numCells+1;
	RelabelUserTree (healthyRoot);
	if (noisy > 2)
		fprintf (stderr, "DONE");

	numNodes = nextAvailableNode+1;

	/* Note: treeNodes is NOT shrunk here. The tree nodes point to each other (and healthyRoot
	   points into this array), so a realloc that moved the block would leave all of them
	   dangling (use-after-free). The unused tail of the array is harmless. */

	if (userTreeFirst)
		{
		fprintf (fpLog, "\n\nUser-defined tree: ");
		PrintTree (healthyRoot, fpLog);
		}
	userTreeFirst = 0;

	free (tempString);
	}


/***************** CheckTree *******************/
/*  Checks for an error in the input tree string
	Prints message when there is an error in the
	tree and prints the correct part of the tree */
void		CheckTree (char *treeStr)
	{
	int		i, k;
	int		thereIsError, numLeftPar, numRightPar;
	
	thereIsError = NO;
    numLeftPar = 1;
    numRightPar = 0;
	i = 1;

	do
		{
		if (treeStr[i] == '(')
			{
			if (treeStr[i-1] != '(' && treeStr[i-1] != ',')
				thereIsError = YES;
			if (treeStr[i+1] != '(' && isalnum(treeStr[i+1]) == NO)
				thereIsError = YES;
			numLeftPar++;
			}
		else if (treeStr[i] == ')')
			{
			if (treeStr[i-1] != ')' && isalnum(treeStr[i-1]) == NO)
				thereIsError = YES;
			if (treeStr[i+1] != ')' && treeStr[i+1] != ',' && treeStr[i+1] != ':')
				thereIsError = YES;
			if (treeStr[i+1] == ';' && (size_t) i == strlen(treeStr)-3)
				thereIsError = NO;
			numRightPar++;
			}
		else if (treeStr[i] == ',')
			{
			if (treeStr[i-1] != ')' && isalnum(treeStr[i-1]) == NO)
				thereIsError = YES;
			if (treeStr[i+1] != '(' && isalnum(treeStr[i+1]) == NO)
				thereIsError = YES;
			}
		else if (treeStr[i] == ':')
			{
			if (treeStr[i-1] != ')' && isalnum(treeStr[i-1]) == NO)
				thereIsError = YES;
			if (isdigit(treeStr[i+1]) == NO)
				thereIsError = YES;
			}

		if (thereIsError == YES)
			{
			fprintf (stderr,"\nERROR: There is something wrong in the tree\n");
			for (k=0; k<=i; k++)
				fprintf (stderr,"%c", treeStr[k]);
			fprintf (stderr," <- HERE");
			PrintUsage(stderr);
			}
		
		i++;
	
		} while (treeStr[i] != ';');

	/* every internal node needs at least two children: a pair of parentheses with no comma inside is a node with one child */
		{
		int		depth = 0, *commas = (int*) Checked (calloc (strlen (treeStr) + 2, sizeof(int)), "Could not allocate the tree check\n");

		for (i=0; treeStr[i] != ';' && treeStr[i] != '\0'; i++)
			{
			if (treeStr[i] == '(')
				commas[++depth] = 0;
			else if (treeStr[i] == ',' && depth > 0)
				commas[depth]++;
			else if (treeStr[i] == ')' && depth > 0)
				{
				if (commas[depth] == 0)
					{
					fprintf (stderr, "\nERROR: the tree has an internal node with a single child (extra parentheses): ");
					for (k=0; k<=i; k++)
						fprintf (stderr, "%c", treeStr[k]);
					fprintf (stderr, " <- HERE\nEvery internal node of a user tree needs at least two children; remove the extra pair of parentheses\n");
					free (commas);
					exit (-1);
					}
				depth--;
				}
			}
		free (commas);
		}
	if (numLeftPar != numRightPar)
		{
		fprintf (stderr, "Tree seems unbalanced (%d left and %d right parentheses)", numLeftPar, numRightPar);
		PrintUsage(stderr);
		}
	if (strrchr(treeString, ':') == NULL)
		{
		fprintf (stderr, "Tree does not have branch lengths");
		PrintUsage(stderr);
		}
	}

/****************** RelabelUserTree **************************/
/*	Reindex nodes, count nodes to tips,
	and initialize components in the user tree */

void RelabelUserTree (TreeNode *p)
	{
    if (p != NULL)
        {
		RelabelUserTree (p->left);
		RelabelUserTree (p->right);
		if (p->left == NULL && p->right == NULL)
			p->index = TipNodeNum++;
		else
			p->index = IntNodeNum++;
		p->label = p->index;
		}
	}


/**************** RelabelNodes **************/
/*	Relabel nodes so all tips are consecutive */

void RelabelNodes (TreeNode *p)
    {
    if (p != NULL)
        {
        RelabelNodes (p->left);
        RelabelNodes (p->right);
        if (p->left == NULL && p->right == NULL && p->isHealthyTip == NO) /* is cell tip */
            p->label = p->index;
        else if (p->left == NULL && p->right == NULL && p->isHealthyTip == YES) /* is outgroup tip */
                p->label = tipLabel++;
        else
            p->label = intLabel++; /* is internal */
        }
    }



/*************************** SumTreeHeights **********************************/
/* Returns the total height (sum of all paths from root to tips)
	and the number of tips for for a given tree/subtree
*/
/*
 double SumTreeHeights (TreeNode *p, double total, int *numTips)
	{
	if (p == NULL)
		return 0;

	if (p->left == NULL)
		{
		(*numTips)++;
		return total;
		}
	else return SumTreeHeights(p->left, total + p->left->branchLength, numTips) +
				SumTreeHeights(p->right, total + p->right->branchLength, numTips);
	}
*/

/*************************** SumBranchlengths **********************************/
/* Returns the sum of the branch lengths for a given tree/subtree */
//because we have a static sum, we only want to call this function once
/*
 double SumBranchesOnce (TreeNode *p)
	 {
	 static double sum;
		 
	 if (p != NULL)
		 {
		 if (p->anc == NULL)
			 sum = 0;
		 else
			 sum += p->branchLength;
		 SumBranchesOnce (p->left);
		 SumBranchesOnce (p->right);
		 }
		 
	 return sum;
	 }
*/


/************************** SumBranchlengths **********************************/
/* Returns the sum of the branch lengths for a given tree/subtree */
double SumBranches (TreeNode *p)
   {
	double totalSum, leftSum, rightSum;
	totalSum = leftSum = rightSum = 0;
	
	if (p == NULL)
	   return 0;
	else
		{
		leftSum  = SumBranches(p->left);
		rightSum = SumBranches(p->right);
		totalSum =  p->branchLength + leftSum + rightSum;
		return totalSum;
		}
   }


/**************** MakeTreeNonClock **************/
/*	Introduce rate variation among lineages using a gamma multiplier  */

void MakeTreeNonClock (TreeNode *p, long int *seed)
    {
    if (p != NULL)
        {
        p->branchLength *=  RandomGamma (alphaBranches, seed) / alphaBranches;
        MakeTreeNonClock (p->left, seed);
        MakeTreeNonClock (p->right, seed);
        }
    }


/**************** TreeRateSwitch **************/
/*	Introduce rate switches on subtrees
Chooses a random branch and from there on multiplies
the branch lengths of descendants
*/

void TreeRateSwitch (TreeNode *p, long int *seed)
	{
	double		uniform, inTreeLength, cumBranchLength;
	int			i, j, numTipsSwitched, equal;
	TreeNode	**switchNodes;
	char		*concat;
	
	concat = (char *) calloc(300, sizeof(char));
	
	switchNodes = (TreeNode **) calloc(numTreeRateSwitches, sizeof(TreeNode*));
	if (!switchNodes)
		{
		fprintf (stderr, "Could not allocate switchNode (%zu)\n", numTreeRateSwitches * sizeof(TreeNode*));
		exit (-1);
		}
	
	inTreeLength = SumBranches(p) - p->branchLength;
	//fprintf(stderr,"\ninTreeBL = %6.4f;  pBL = %6.4f ; htBL = %6.4f;  total = %6.4f\n", inTreeLength, p->branchLength, healthyTipBranchLength, inTreeLength + p->branchLength + healthyTipBranchLength);
	
	// choose all switches
	for (i=0; i<numTreeRateSwitches; i++)
		{
		uniform = RandomUniform(seed) * inTreeLength;
		cumBranchLength = 0;

		for (j=0; j<numNodes; j++)
			{
			p = treeNodes + j;
			cumBranchLength += p->branchLength;
			if (cumBranchLength >= uniform)
				break;
			}
		
		// avoid switches in the same branch
		equal = NO;
		if (i>0)
			{
			for (j=i; j>=0; j--)
				if (p == switchNodes[j])
					equal = YES;
			}

		if (equal == NO)
			switchNodes[i] = p;
		else
			i--;
		}

	// do all switches
	for (i=0; i<numTreeRateSwitches; i++)
		{
		p = switchNodes[i];
		sprintf (concat, "\n  node %d  *%4.2f  ( ", p->label+1, treeRateSwitchMultiplier[i]);
		if (strlen (treeRateInfo) + strlen (concat) < MAX_LINE)
			strcat (treeRateInfo, concat);
		numTipsSwitched = 0;
		BranchRateSwitch (p, treeRateSwitchMultiplier[i], &numTipsSwitched, seed);
		if (strlen (treeRateInfo) + 2 < MAX_LINE)
			strcat (treeRateInfo, ")");
		p->rateSwitch = treeRateSwitchMultiplier[i];
		}
	free (switchNodes);
	free (concat);
	}


/**************** BranchRateSwitch **************/
/* multiplies branch lengths of the given tree/subtree */

void BranchRateSwitch (TreeNode *p, float multiplier, int *numTips, long int *seed)
	{
	if (p != NULL)
		{
		p->branchLength *= multiplier;
		if (p->left == NULL && p->right == NULL)
			{
			(*numTips)++;
			char *concat;
			concat = (char *) calloc(20, sizeof(char));
			sprintf (concat, "%d ", p->label+1);
			if (strlen (treeRateInfo) + strlen (concat) < MAX_LINE)
				strcat (treeRateInfo, concat);
			free (concat);
			}
		BranchRateSwitch (p->left, multiplier, numTips, seed);
		BranchRateSwitch (p->right, multiplier, numTips, seed);
		}
	}


