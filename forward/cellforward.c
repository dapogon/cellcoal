/*
 * cellforward: simulation of a growing tumor forward in time, one cell division at a time
 * (the companion of CellCoal, which simulates the genealogy of a tumor backward in time).
 *
 * The tumor starts from one cell and grows as a birth-death process; mutations of the "driver" kind appear at random in the daughters of a
 * division and raise the birth rate of the cell and of all its descendants, so the fitness of a clone is the result of its drivers and
 * not an input. When the tumor reaches the size (--size) or the time (--time) asked, a random sample of cells is taken and the tree of
 * the sample is written in Newick format, one tree per replicate, ready for CellCoal (-T / --tree file=), which simulates the mutations,
 * copy number changes and reads on it.
 *
 * Time is in generations. The time between events comes from a thinning of the total rate: a cell is chosen at random, and it divides, dies
 * or does nothing with the probabilities birth / (bmax + death), death / (bmax + death) and the rest, where bmax is the largest birth
 * rate of the clones. The cost is proportional to the number of events.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#define MAX_CELLS 5.0e7
#define MAX_PRESET 64
#define PROGRAM  "cellforward"
#define VERSION  "0.1.0"

/* ------------------------------ random numbers (xoshiro256**, seeded with splitmix64) ------------------------------ */

static uint64_t rngState[4];

static uint64_t SplitMix (uint64_t *x)
	{
	uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);

	z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
	z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
	return z ^ (z >> 31);
	}

static void SeedRandom (uint64_t seed)
	{
	int		i;

	for (i=0; i<4; i++)
		rngState[i] = SplitMix (&seed);
	}

static uint64_t Rotl (uint64_t x, int k)
	{
	return (x << k) | (x >> (64 - k));
	}

static uint64_t NextRandom (void)
	{
	uint64_t result = Rotl (rngState[1] * 5, 7) * 9, t = rngState[1] << 17;

	rngState[2] ^= rngState[0];
	rngState[3] ^= rngState[1];
	rngState[1] ^= rngState[2];
	rngState[0] ^= rngState[3];
	rngState[2] ^= t;
	rngState[3] = Rotl (rngState[3], 45);
	return result;
	}

/* uniform in [0,1) */
static double Uniform (void)
	{
	return (NextRandom () >> 11) * (1.0 / 9007199254740992.0);
	}

static double Exponential (double rate)
	{
	return -log (1.0 - Uniform ()) / rate;
	}

static double Normal (void)
	{
	return sqrt (-2.0 * log (1.0 - Uniform ())) * cos (6.283185307179586 * Uniform ());
	}

/* gamma with shape k and scale 1 (Marsaglia and Tsang) */
static double Gamma (double k)
	{
	double	d, c, x, v, u;

	if (k < 1.0)
		return Gamma (k + 1.0) * pow (1.0 - Uniform (), 1.0 / k);
	d = k - 1.0 / 3.0;
	c = 1.0 / sqrt (9.0 * d);
	for (;;)
		{
		do
			{
			x = Normal ();
			v = 1.0 + c * x;
			}
		while (v <= 0.0);
		v = v * v * v;
		u = Uniform ();
		if (u < 1.0 - 0.0331 * x * x * x * x || log (1.0 - u) < 0.5 * x * x + d * (1.0 - v + log (v)))
			return d * v;
		}
	}

/* ------------------------------ parameters ------------------------------ */

static int		replicates = 1, sampleSize = 20;
static double	birthRate = -1.0, deathRate = 0.0, stopSize = 0.0, stopTime = 0.0;
static double	driverRate = 0.0, driverEffect = -1.0, mutationRate = 1.0, divisionMutationRate = 0.0;
static int		driverExponential = 1, driverOnGrowth = 1;
static int		driverRateGiven = 0, driverOnDeath = 0, jobs = 1;
static int		treeMethod = 0;				/* 0 auto, 1 forward, 2 reconstructed */
#define MAX_SCHED 64
static double	carryK = 0.0, plateauAfter = -1.0, plateauTime = -1.0;	/* logistic growth: carrying capacity; generations of sampling after 0.9 of the plateau; time of that */
static double	schedSize[MAX_SCHED], schedDeath[MAX_SCHED];			/* death rate by steps of the size of the tumor */
static int		schedN = 0, deathGiven = 0;
static double	windowFraction = 1.0;						/* sample in a window of contiguous leaves with this fraction of the tumor */
static int		windowCount = 1;
static char		scenarioText[2048] = "exponential";
static double	cycleShape = 1.0;						/* shape k of the gamma waiting time between divisions (1: exponential) */
static double	driverTarget = 3.5;						/* expected number of clones with a driver per tumor when --driver-rate is not given */
static long		maxClones = 0, driverClones = 0;		/* limit of the clones with a random driver per tumor (0 = no limit) */
static double	mutatorRate = 0.0, mutatorFactor = -1.0, presetMutation[MAX_PRESET];	/* hypermutators */
static int		mutatorsOn = 0;
static int		neutralNotice = 0, presetN = 0, presetParent[MAX_PRESET];			/* clones that the user starts at a given time (clone 1, 2, ...; the first clone, without drivers, is 0) */
static double	presetTime[MAX_PRESET], presetFitness[MAX_PRESET];
static uint64_t	seed = 0;
static const char *outDir = "cellforward_out";

static void Fail (const char *fmt, const char *a)
	{
	fprintf (stderr, "\nERROR: ");
	fprintf (stderr, fmt, a);
	fprintf (stderr, "\n");
	exit (-1);
	}

static void *Checked (void *p)
	{
	if (p == NULL)
		Fail ("out of memory (a tumor of this size does not fit: lower --size or --time)%s", "");
	return p;
	}

static void Usage (FILE *fp)
	{
	fprintf (fp,
"%s %s: simulation of a growing tumor forward in time (the tree of a sample of cells, for CellCoal)\n\n"
"usage: %s --birth B (--size N | --time T) [options]\n\n"
"growth (the tumor starts from one cell; the rates are per generation)\n"
"  --birth B           birth (division) rate of a cell, needed; the clones without drivers have this rate\n"
"  --death D           death rate of a cell (default 0)\n"
"  --size N            stop when the tumor has N cells\n"
"  --time T            stop after T generations (the tumor can have any size)\n"
"                      exactly one of --size, --time and --sample-after-plateau is needed; a tumor that dies out is simulated again\n\n"
"scenarios without selection (all the cells have the same fitness; they also work with the clones of --clone-time)\n"
"  --carrying-capacity K  logistic growth: the birth rate of a cell is b (1 - N / K), N the cells of the tumor, and the death rate does not change,\n"
"                      so the tumor stops growing around its plateau K (1 - death / birth) (K when --death is 0). Not with --cycle-shape\n"
"  --sample-after-plateau T  with --carrying-capacity: the tumor is sampled T generations after it reaches 0.9 of its plateau (the time of that\n"
"                      is plateau_time in summary.tsv); instead of --size and --time\n"
"  --death-schedule \"N1:d1,N2:d2,...\"  the death rate by steps of the number of cells N of the tumor: d1 when it has N1 cells or more, until N2, ...\n"
"                      (the death rate below N1, and with N1 = 0 always, is --death), e.g. \"0:0.1,1000:0.45\" for a tumor that slows down\n"
"  --sample-window F   the cells are chosen at random in a window of contiguous leaves of the tree of the tumor with a fraction F of its cells, at a\n"
"                      random place (default 1: all the tumor). A case of strong isolation by distance, a sample biased to a clade; F is a knob\n"
"                      of the bias, not the size of a biopsy. With --size, or the full simulation (--tree-method forward)\n"
"  --sample-windows W  W windows of this size, with s / W cells in each, that do not overlap (multi-region; default 1)\n\n"
"driver mutations (they raise the birth rate; the fitness of a clone is not an input but the result of its drivers)\n"
"  --driver-rate P     probability that a daughter cell of a division gets a new driver (default: none without --driver-effect; with it, a rate\n"
"                      that gives about 3 or 4 clones with a driver per tumor, from --size or --time)\n"
"  --driver-effect S   effect of a driver on the birth rate: the rate of the cell is multiplied by 1 + S (needed with --driver-rate)\n"
"  --max-clones N      at most N clones with a random driver per tumor (default 0: no limit; the clones of --clone-time do not count).\n"
"                      The N clones are the first that appear; to keep the natural probabilities lower --driver-rate instead\n"
"  --driver-dist D     exponential (default: S is the mean of an exponential variable) or fixed (every driver has the effect S)\n"
"  --driver-acts-on W  growth (default): the net growth rate (birth - death) is multiplied by 1 + S, as the fitness of --clone-fitness;\n"
"                      birth: the birth rate is multiplied by 1 + S and the death rate does not change (the gain in growth is then larger than S);\n"
"                      death: the DEATH rate falls so that the net growth rate is multiplied by 1 + S (the birth rate does not change; the death rate\n"
"                      cannot go below 0, so the gain is at most birth / (birth - death)); needs --death greater than 0\n\n"
"clones started by the user (a cell of the parent clone gets a growth advantage at a time; the size and the frequency of the clone are a result)\n"
"  --clone-time T1:T2:...   generations after the start of the tumor at which each clone starts (increasing; at most %d clones)\n"
"  --clone-fitness F1:F2:.. growth rate of each clone relative to the first clone, as in CellCoal --clones: the birth rate of the clone\n"
"                      is death + F (birth - death); 1.5 grows 50%% faster\n"
"  --clone-parent P1:P2:... clone (0 is the first clone, 1 the first started by the user, ...) from which each clone starts (default 0)\n"
"                      a clone that has no cell when it has to start, or a tumor that reaches --size before the time of a clone, is simulated again\n\n"
"  --clone-mutation-factor M1:M2:...  mutation rate of each clone relative to the normal cells (a hypermutator clone has M > 1); default 1.\n"
"                      The mutation rate does not need to follow the growth: use --clone-fitness 1 for a clone that grows as the first one\n\n"
"hypermutators that appear at random (independent of the drivers of growth; the mutation rate is inherited by the descendants)\n"
"  --mutator-rate P    probability that a daughter cell of a division gets a mutator mutation (default 0)\n"
"  --mutator-factor M  the mutation rate of the cell (per generation and per division) is multiplied by M (needed with --mutator-rate)\n\n"
"sample and output\n"
"  -s, --sample K      number of cells sampled at random from the tumor (default 20)\n"
"  -n, --replicates R  number of tumors, each with its own tree (default 1)\n"
"  -j, --jobs J       replicates run at the same time in J processes (default 1; 0: all the cores). The results do not depend on J: every replicate has\n"
"                      its own random numbers, from --seed and the number of the replicate\n"
"  --tree-method M    auto (default), forward or reconstructed. A neutral tumor (no drivers, clones or hypermutators, --cycle-shape 1) is a birth-death\n"
"                      process: with auto its tree is drawn directly (coalescent point process), in a time that does not depend on the size of the tumor;\n"
"                      forward simulates all the cells. The two give the same distribution (see the manual)\n"
"  --mutation-rate U   mutations per site and generation: the branch length is the generations times U plus the divisions times V\n"
"                      (CellCoal reads the branch lengths of a user tree as expected mutations per site); default 1, which gives generations\n"
"  --cycle-shape K     waiting time between divisions: gamma with shape K and mean 1 / birth rate (default 1: exponential, the cells have no memory of their\n"
"                      last division; a large K makes the cells divide almost in synchrony, as in a cell cycle). Deaths stay exponential. A clone of\n"
"                      --clone-time starts its cycle again\n"
"  --division-mutation-rate V  mutations per site and cell division (those linked to the replication of the DNA; default 0). With V the number of\n"
"                      mutations of a branch depends on the divisions of the lineage and not only on the time, so a clone that divides more\n"
"                      accumulates more mutations. Use --mutation-rate 0 for divisions only\n"
"  --seed X            seed of the random numbers (default: from the clock; it is written in log.txt)\n"
"  -o, --output DIR    folder of the results (default cellforward_out)\n"
"  -h, --help          this help\n\n"
"results (in the folder): trees.nwk (one tree per line, the cells are tumor0001, tumor0002, ...), clones.tsv (the clone of every sampled\n"
"cell), drivers.tsv (every clone: its parent, birth time, birth rate and cells), summary.tsv (one line per replicate), log.txt\n\n"
"example, with CellCoal simulating the genotypes on the trees:\n"
"  %s --birth 0.5 --death 0.1 --size 100000 --driver-rate 1e-5 --driver-effect 0.1 -s 30 -n 100 -o fwd\n"
"  cellcoal -n100 -s30 -l10000 -Tfwd/trees.nwk\n",
		PROGRAM, VERSION, PROGRAM, MAX_PRESET, PROGRAM);
	}

static double Number (const char *opt, const char *text)
	{
	char	*end;
	double	v = strtod (text, &end);

	if (end == text || *end != '\0' || !isfinite (v))
		Fail ("%s needs a number", opt);
	return v;
	}

/* a list of numbers separated by : */
static int NumberList (const char *opt, const char *text, double *v, int max)
	{
	int		n = 0;
	char	*copy = strdup (text), *tok, *save = NULL;

	for (tok = strtok_r (copy, ":", &save); tok != NULL; tok = strtok_r (NULL, ":", &save))
		{
		if (n >= max)
			Fail ("%s has too many values", opt);
		v[n++] = Number (opt, tok);
		}
	free (copy);
	if (n == 0)
		Fail ("%s needs numbers separated by :", opt);
	return n;
	}

/* the scenarios of CellRate: logistic growth, death by steps of the size, sampling in a window of the tumor */
static void CheckScenarios (void)
	{
	int		i, n;
	double	keq;
	char	part[256];

	if (cycleShape != 1.0 && (carryK != 0.0 || schedN > 0))
		Fail ("--carrying-capacity and --death-schedule need --cycle-shape 1 (exponential waiting times)%s", "");
	if (carryK != 0.0)
		{
		if (!(carryK > 0.0))
			Fail ("--carrying-capacity is a number of cells, greater than 0%s", "");
		if (!(birthRate > deathRate))
			Fail ("--carrying-capacity needs a tumor that grows (--birth greater than --death)%s", "");
		keq = carryK * (1.0 - deathRate / birthRate);
		if (keq < 10.0)
			Fail ("the plateau of --carrying-capacity, K (1 - death / birth), has to be at least 10 cells%s", "");
		if (stopSize > 0.0 && stopSize >= keq)
			Fail ("--size is not below the plateau of the tumor, K (1 - death / birth): use --sample-after-plateau or --time%s", "");
		if (schedN > 0)
			Fail ("--carrying-capacity and --death-schedule are not combined%s", "");
		}
	if (plateauAfter >= 0.0 && !(carryK > 0.0))
		Fail ("--sample-after-plateau needs --carrying-capacity%s", "");
	if (schedN > 0)
		{
		for (i=0; i<schedN; i++)
			{
			if (schedSize[i] < 0.0 || schedDeath[i] < 0.0 || (i > 0 && !(schedSize[i] > schedSize[i-1])))
				Fail ("--death-schedule: sizes increasing and from 0, death rates not negative%s", "");
			}
		if (schedSize[0] == 0.0)				/* the first step starts at the beginning: it is the death rate of the tumor */
			{
			if (deathGiven && deathRate != schedDeath[0])
				Fail ("--death and the first step (size 0) of --death-schedule are different%s", "");
			deathRate = schedDeath[0];
			}
		if (driverRate > 0.0 && driverOnDeath)
			Fail ("--death-schedule is not combined with --driver-acts-on death%s", "");
		}
	if (!(windowFraction > 0.0) || windowFraction > 1.0)
		Fail ("--sample-window is a fraction of the tumor, in (0, 1]%s", "");
	if (windowCount < 1 || windowCount * windowFraction > 1.0 + 1e-9)
		Fail ("--sample-windows is a number of windows (at least 1) that fit in the tumor: windows x fraction at most 1%s", "");
	if (sampleSize < windowCount)
		Fail ("the sample (-s) has fewer cells than --sample-windows%s", "");
	if (stopSize > 0.0 && ceil (windowFraction * stopSize) < ceil ((double) sampleSize / windowCount))
		Fail ("the window (--sample-window x --size cells) has fewer cells than the sample in it%s", "");
	if (!(driverRateGiven) && driverEffect > -1.0 && (carryK > 0.0 || schedN > 0))
		Fail ("--driver-rate is needed with --carrying-capacity or --death-schedule%s", "");
	/* the scenario and its parameters, for summary.tsv */
	n = 0;
	scenarioText[0] = '\0';
	if (carryK > 0.0)
		{
		snprintf (part, sizeof (part), "logistic-birth;carrying-capacity=%g", carryK);
		n += snprintf (scenarioText + n, sizeof (scenarioText) - n, "%s", part);
		if (plateauAfter >= 0.0)
			n += snprintf (scenarioText + n, sizeof (scenarioText) - n, ";sample-after-plateau=%g", plateauAfter);
		}
	if (schedN > 0)
		{
		n += snprintf (scenarioText + n, sizeof (scenarioText) - n, "%sdeath-schedule=", n ? ";" : "");
		for (i=0; i<schedN && n < (int) sizeof (scenarioText) - 64; i++)
			n += snprintf (scenarioText + n, sizeof (scenarioText) - n, "%s%g:%g", i ? "," : "", schedSize[i], schedDeath[i]);
		}
	if (windowFraction != 1.0 || windowCount != 1)
		n += snprintf (scenarioText + n, sizeof (scenarioText) - n, "%ssample-window=%g;sample-windows=%d", n ? ";" : "", windowFraction, windowCount);
	if (n == 0)
		snprintf (scenarioText, sizeof (scenarioText), "exponential");
	}

static void ReadOptions (int argc, char **argv)
	{
	int		i;
	char	*opt, *val, name[64];
	int		haveSeed = 0, nTime = 0, nFit = 0, nPar = 0, nMut = 0, k;
	double	parents[MAX_PRESET];

	for (i=1; i<argc; i++)
		{
		opt = argv[i];
		val = NULL;
		if (strncmp (opt, "--", 2) == 0 && strchr (opt, '=') != NULL)
			{
			val = strchr (opt, '=') + 1;
			snprintf (name, sizeof (name), "%.*s", (int) (strchr (opt, '=') - opt), opt);
			opt = name;
			}
		if (strcmp (opt, "-h") == 0 || strcmp (opt, "--help") == 0)
			{
			Usage (stdout);
			exit (0);
			}
		if (val == NULL)
			{
			if (i + 1 >= argc)
				Fail ("%s needs a value (see --help)", opt);
			val = argv[++i];
			}
		if (strcmp (opt, "--birth") == 0)
			birthRate = Number (opt, val);
		else if (strcmp (opt, "--death") == 0)
			{
			deathRate = Number (opt, val);
			deathGiven = 1;
			}
		else if (strcmp (opt, "--carrying-capacity") == 0)
			carryK = Number (opt, val);
		else if (strcmp (opt, "--sample-after-plateau") == 0)
			plateauAfter = Number (opt, val);
		else if (strcmp (opt, "--sample-window") == 0)
			windowFraction = Number (opt, val);
		else if (strcmp (opt, "--sample-windows") == 0)
			windowCount = (int) Number (opt, val);
		else if (strcmp (opt, "--death-schedule") == 0)
			{
			char	*copy = strdup (val), *tok, *save = NULL, *colon;

			for (tok = strtok_r (copy, ",", &save); tok != NULL; tok = strtok_r (NULL, ",", &save))
				{
				colon = strchr (tok, ':');
				if (colon == NULL || schedN >= MAX_SCHED)
					Fail ("--death-schedule is size:death pairs separated by commas, like 0:0.1,1000:0.45 (at most 64)%s", "");
				*colon = '\0';
				schedSize[schedN] = Number (opt, tok);
				schedDeath[schedN] = Number (opt, colon + 1);
				schedN++;
				}
			free (copy);
			if (schedN == 0)
				Fail ("--death-schedule needs size:death pairs%s", "");
			}
		else if (strcmp (opt, "--size") == 0)
			stopSize = Number (opt, val);
		else if (strcmp (opt, "--time") == 0)
			stopTime = Number (opt, val);
		else if (strcmp (opt, "--driver-rate") == 0)
			{
			driverRate = Number (opt, val);
			driverRateGiven = 1;
			}
		else if (strcmp (opt, "--cycle-shape") == 0)
			cycleShape = Number (opt, val);
		else if (strcmp (opt, "--max-clones") == 0)
			maxClones = (long) Number (opt, val);
		else if (strcmp (opt, "--driver-effect") == 0)
			driverEffect = Number (opt, val);
		else if (strcmp (opt, "--driver-dist") == 0)
			{
			if (strcmp (val, "exponential") == 0)
				driverExponential = 1;
			else if (strcmp (val, "fixed") == 0)
				driverExponential = 0;
			else
				Fail ("--driver-dist is exponential or fixed (not %s)", val);
			}
		else if (strcmp (opt, "--clone-time") == 0)
			nTime = NumberList (opt, val, presetTime, MAX_PRESET);
		else if (strcmp (opt, "--clone-fitness") == 0)
			nFit = NumberList (opt, val, presetFitness, MAX_PRESET);
		else if (strcmp (opt, "--clone-mutation-factor") == 0)
			nMut = NumberList (opt, val, presetMutation, MAX_PRESET);
		else if (strcmp (opt, "--mutator-rate") == 0)
			mutatorRate = Number (opt, val);
		else if (strcmp (opt, "--mutator-factor") == 0)
			mutatorFactor = Number (opt, val);
		else if (strcmp (opt, "--clone-parent") == 0)
			nPar = NumberList (opt, val, parents, MAX_PRESET);
		else if (strcmp (opt, "-s") == 0 || strcmp (opt, "--sample") == 0)
			sampleSize = (int) Number (opt, val);
		else if (strcmp (opt, "--tree-method") == 0)
			{
			if (strcmp (val, "auto") == 0)
				treeMethod = 0;
			else if (strcmp (val, "forward") == 0)
				treeMethod = 1;
			else if (strcmp (val, "reconstructed") == 0)
				treeMethod = 2;
			else
				Fail ("--tree-method is auto, forward or reconstructed (not %s)", val);
			}
		else if (strcmp (opt, "-j") == 0 || strcmp (opt, "--jobs") == 0)
			jobs = (int) Number (opt, val);
		else if (strcmp (opt, "-n") == 0 || strcmp (opt, "--replicates") == 0)
			replicates = (int) Number (opt, val);
		else if (strcmp (opt, "--mutation-rate") == 0)
			mutationRate = Number (opt, val);
		else if (strcmp (opt, "--division-mutation-rate") == 0)
			divisionMutationRate = Number (opt, val);
		else if (strcmp (opt, "--driver-acts-on") == 0)
			{
			if (strcmp (val, "growth") == 0)
				driverOnGrowth = 1;
			else if (strcmp (val, "birth") == 0)
				driverOnGrowth = 0;
			else if (strcmp (val, "death") == 0)
				{
				driverOnGrowth = 0;
				driverOnDeath = 1;
				}
			else
				Fail ("--driver-acts-on is growth, birth or death (not %s)", val);
			}
		else if (strcmp (opt, "--seed") == 0)
			{
			seed = (uint64_t) Number (opt, val);
			haveSeed = 1;
			}
		else if (strcmp (opt, "-o") == 0 || strcmp (opt, "--output") == 0)
			outDir = val;
		else
			Fail ("unknown option %s (see --help)", opt);
		}
	if (!haveSeed)
		seed = (uint64_t) time (NULL) * 2654435761ULL + (uint64_t) clock ();
	if (!(birthRate > 0.0))
		Fail ("--birth is needed (the birth rate per generation, greater than 0)%s", "");
	if (deathRate < 0.0)
		Fail ("--death cannot be negative%s", "");
	if ((stopSize > 0.0) + (stopTime > 0.0) + (plateauAfter >= 0.0) != 1)
		Fail ("exactly one of --size (cells), --time (generations) and --sample-after-plateau is needed%s", "");
	if (stopSize > 0.0 && (stopSize < 2.0 || stopSize > 1e15))
		Fail ("--size is between 2 and 1e15 cells%s", "");
	if (sampleSize < 2)
		Fail ("-s needs at least 2 cells%s", "");
	if (stopSize > 0.0 && sampleSize > stopSize)
		Fail ("the sample (-s) is larger than the tumor (--size)%s", "");
	if (replicates < 1)
		Fail ("-n needs at least 1 replicate%s", "");
	if (!driverRateGiven && driverEffect > -1.0)		/* the rate of the drivers is chosen so that a tumor has a few clones (about 3 or 4) */
		{
		double	g = birthRate - deathRate, cells;

		if (!(g > 0.0))
			Fail ("--driver-rate is needed when the tumor does not grow (--birth not greater than --death)%s", "");
		cells = (stopSize > 0.0) ? stopSize : exp (g * stopTime) * birthRate / g;		/* with --time: the size of the tumors that survive */
		driverRate = driverTarget * g / (2.0 * birthRate * cells);		/* the tumor makes about cells * birth / growth divisions, with two daughters each */
		if (driverRate > 1.0)
			driverRate = 1.0;
		fprintf (stderr, "--driver-rate not given: %.3g, for about %.1f clones with a driver per tumor\n", driverRate, driverTarget);
		}
	if (!(cycleShape > 0.0) || cycleShape > 1e6)
		Fail ("--cycle-shape is the shape of a gamma distribution, greater than 0 (and not above 1e6)%s", "");
	if (driverRate > 0.0 && driverOnDeath && !(deathRate > 0.0))
		Fail ("--driver-acts-on death needs a death rate (--death greater than 0)%s", "");
	if (driverEffect > -1.0 && driverOnDeath && !(birthRate > deathRate))
		Fail ("--driver-acts-on death needs a tumor that grows (--birth greater than --death)%s", "");
	if (maxClones < 0)
		Fail ("--max-clones is a number of clones, 0 or more%s", "");
	if (driverRate < 0.0 || driverRate > 1.0)
		Fail ("--driver-rate is a probability, between 0 and 1%s", "");
	if (driverRate > 0.0 && !(driverEffect > -1.0) )
		Fail ("--driver-effect is needed with --driver-rate (the birth rate is multiplied by 1 + S, so S > -1)%s", "");
	if (driverRate > 0.0 && driverExponential && !(driverEffect > 0.0))
		Fail ("with --driver-dist exponential the effect --driver-effect (the mean) has to be greater than 0%s", "");
	if (mutationRate < 0.0 || divisionMutationRate < 0.0 || (mutationRate == 0.0 && divisionMutationRate == 0.0))
		Fail ("--mutation-rate and --division-mutation-rate cannot be negative, and one of them has to be greater than 0%s", "");
	if (driverRate > 0.0 && driverOnGrowth && !(birthRate > deathRate))
		Fail ("--driver-acts-on growth needs a tumor that grows (--birth greater than --death); use --driver-acts-on birth%s", "");
	presetN = nTime;
	if (carryK != 0.0 || plateauAfter >= 0.0 || schedN > 0 || windowFraction != 1.0 || windowCount != 1)
		CheckScenarios ();
	if (!(driverEffect > -1.0) && presetN == 0 && driverRate == 0.0)
		{
		neutralNotice = 1;
		fprintf (stderr, "No drivers: --driver-effect not given; tumors are neutral unless --clone-time is used\n");
		}
	if (mutatorRate > 0.0)
		mutatorsOn = 1;
	if (nTime != nFit || (nPar > 0 && nPar != nTime))
		Fail ("--clone-time, --clone-fitness and --clone-parent need the same number of values (--clone-parent is optional)%s", "");
	if (nMut > 0 && nMut != nTime)
		Fail ("--clone-mutation-factor needs one value for every clone of --clone-time%s", "");
	if (mutatorRate < 0.0 || mutatorRate > 1.0)
		Fail ("--mutator-rate is a probability, between 0 and 1%s", "");
	if (mutatorRate > 0.0 && !(mutatorFactor > 0.0))
		Fail ("--mutator-factor is needed with --mutator-rate (greater than 0)%s", "");
	for (k=0; k<presetN; k++)
		{
		if (nMut == 0)
			presetMutation[k] = 1.0;
		else if (!(presetMutation[k] > 0.0))
			Fail ("--clone-mutation-factor: the factors have to be greater than 0%s", "");
		if (presetMutation[k] != 1.0)
			mutatorsOn = 1;
		presetParent[k] = (nPar > 0) ? (int) parents[k] : 0;
		if (!(presetTime[k] > 0.0) || (k > 0 && !(presetTime[k] > presetTime[k-1])))
			Fail ("--clone-time: the times are greater than 0 and increasing%s", "");
		if (stopTime > 0.0 && presetTime[k] >= stopTime)
			Fail ("--clone-time: a clone starts after the end of the tumor (--time)%s", "");
		if (!(presetFitness[k] > 0.0))
			Fail ("--clone-fitness: the fitness (growth rate relative to the first clone) has to be greater than 0%s", "");
		if (presetParent[k] < 0 || presetParent[k] > k || (nPar > 0 && parents[k] != (double) presetParent[k]))
			Fail ("--clone-parent: the parent of a clone is a clone that starts before it (0 is the first clone)%s", "");
		if (deathRate + presetFitness[k] * (birthRate - deathRate) <= 0.0)
			Fail ("--clone-fitness: the birth rate of a clone would not be positive%s", "");
		}
	if (presetN > 0 && !(birthRate > deathRate))
		Fail ("clones of different fitness need a tumor that grows (--birth greater than --death)%s", "");
	}

/* ------------------------------ the tumor ------------------------------ */

/* the lineages of all the cells ever born: a binary tree of divisions. A node is born at the time of the division of its parent. */
static int32_t	*nodeParent = NULL;
static double	*nodeTime = NULL;
static int32_t	*nodeDivs = NULL;			/* divisions of the lineage from the start of the tumor */
static double	*nodeMutStart = NULL, *nodeMutEnd = NULL;	/* with hypermutators: mutations (per site) of the lineage when the node starts and ends */
static long		numNodes = 0, capNodes = 0;
static double	*nodeNext = NULL;			/* gamma waiting times: time of the next event of the cell of a node */
static int32_t	*nodeCell = NULL;			/* gamma waiting times: alive cell of a node (-1: the node has divided or died) */
static unsigned char *nodeDeath = NULL;		/* gamma waiting times: the next event is a death */

/* the cells that are alive */
static int32_t	*cellNode = NULL, *cellClone = NULL;
static long		numAlive = 0, capAlive = 0;
static double	*cellBase = NULL, *cellLast = NULL, *cellMult = NULL;	/* with hypermutators: mutations of the lineage at the last update, time of it, mutation factor */

/* mutations accumulated by the lineage of the cell i up to the time t, at its mutation factor */
static void SyncMutations (long i, double t)
	{
	cellBase[i] += (t - cellLast[i]) * mutationRate * cellMult[i];
	cellLast[i] = t;
	}

/* the clones: a clone starts with a driver and has the drivers of its parent plus that one */
static int32_t	*cloneParent = NULL, *cloneDepth = NULL;
static double	*cloneTime = NULL, *cloneRate = NULL;		/* birth rate relative to the clones without drivers */
static long		*cloneAlive = NULL;
static long		numClones = 0, capClones = 0;

static double	bMax, dMax;
static double	*cloneDeath = NULL;						/* death rate of every clone */

static void GrowNodes (void)
	{
	if (numNodes + 2 > capNodes)
		{
		capNodes = capNodes ? 2 * capNodes : 1024;
		if (capNodes > 2000000000L)
			Fail ("the tumor needs more than 2e9 divisions: lower --size or --time%s", "");
		nodeParent = (int32_t*) Checked (realloc (nodeParent, capNodes * sizeof (int32_t)));
		nodeTime = (double*) Checked (realloc (nodeTime, capNodes * sizeof (double)));
		nodeDivs = (int32_t*) Checked (realloc (nodeDivs, capNodes * sizeof (int32_t)));
		if (cycleShape != 1.0)
			{
			nodeNext = (double*) Checked (realloc (nodeNext, capNodes * sizeof (double)));
			nodeCell = (int32_t*) Checked (realloc (nodeCell, capNodes * sizeof (int32_t)));
			nodeDeath = (unsigned char*) Checked (realloc (nodeDeath, capNodes * sizeof (unsigned char)));
			}
		if (mutatorsOn)
			{
			nodeMutStart = (double*) Checked (realloc (nodeMutStart, capNodes * sizeof (double)));
			nodeMutEnd = (double*) Checked (realloc (nodeMutEnd, capNodes * sizeof (double)));
			}
		}
	}

static void GrowAlive (void)
	{
	if (numAlive + 1 > capAlive)
		{
		capAlive = capAlive ? 2 * capAlive : 1024;
		cellNode = (int32_t*) Checked (realloc (cellNode, capAlive * sizeof (int32_t)));
		cellClone = (int32_t*) Checked (realloc (cellClone, capAlive * sizeof (int32_t)));
		if (mutatorsOn)
			{
			cellBase = (double*) Checked (realloc (cellBase, capAlive * sizeof (double)));
			cellLast = (double*) Checked (realloc (cellLast, capAlive * sizeof (double)));
			cellMult = (double*) Checked (realloc (cellMult, capAlive * sizeof (double)));
			}
		}
	}

static int NewClone (int parent, double t)
	{
	double	s;

	if (numClones + 1 > capClones)
		{
		capClones = capClones ? 2 * capClones : 256;
		cloneParent = (int32_t*) Checked (realloc (cloneParent, capClones * sizeof (int32_t)));
		cloneDepth = (int32_t*) Checked (realloc (cloneDepth, capClones * sizeof (int32_t)));
		cloneTime = (double*) Checked (realloc (cloneTime, capClones * sizeof (double)));
		cloneRate = (double*) Checked (realloc (cloneRate, capClones * sizeof (double)));
		cloneDeath = (double*) Checked (realloc (cloneDeath, capClones * sizeof (double)));
		cloneAlive = (long*) Checked (realloc (cloneAlive, capClones * sizeof (long)));
		}
	cloneParent[numClones] = parent;
	cloneTime[numClones] = t;
	cloneAlive[numClones] = 0;
	if (parent < 0)
		{
		cloneDepth[numClones] = 0;
		cloneRate[numClones] = 1.0;
		cloneDeath[numClones] = deathRate;
		}
	else
		{
		s = driverExponential ? driverEffect * Exponential (1.0) : driverEffect;
		cloneDepth[numClones] = cloneDepth[parent] + 1;
		cloneDeath[numClones] = cloneDeath[parent];
		if (driverOnDeath)			/* the death rate falls so that the net growth rate is multiplied by 1 + s */
			{
			cloneRate[numClones] = cloneRate[parent];
			cloneDeath[numClones] = birthRate * cloneRate[parent] - (1.0 + s) * (birthRate * cloneRate[parent] - cloneDeath[parent]);
			if (cloneDeath[numClones] < 0.0)
				cloneDeath[numClones] = 0.0;
			}
		else if (driverOnGrowth)			/* the net growth rate is multiplied by 1 + s */
			cloneRate[numClones] = (deathRate + (1.0 + s) * (birthRate * cloneRate[parent] - deathRate)) / birthRate;
		else						/* the birth rate is multiplied by 1 + s */
			cloneRate[numClones] = cloneRate[parent] * (1.0 + s);
		if (birthRate * cloneRate[numClones] > bMax)
			bMax = birthRate * cloneRate[numClones];
		if (cloneDeath[numClones] > dMax)
			dMax = cloneDeath[numClones];
		}
	return (int) numClones++;
	}

/* a daughter cell of a division: it can get a driver, which makes a new clone */
static int Daughter (int clone, double t)
	{
	if (driverRate > 0.0 && (maxClones == 0 || driverClones < maxClones) && Uniform () < driverRate)
		{
		driverClones++;
		return NewClone (clone, t);
		}
	return clone;
	}

/* a division of the alive cell i at the time t: both daughters are new lineages, and can get a driver */
static void Division (long i, double t)
	{
	long	n;
	int		k = cellClone[i], c1, c2;

	GrowNodes ();
	GrowAlive ();
	c1 = (int) numNodes++;
	c2 = (int) numNodes++;
	nodeParent[c1] = nodeParent[c2] = cellNode[i];
	nodeTime[c1] = nodeTime[c2] = t;
	nodeDivs[c1] = nodeDivs[c2] = nodeDivs[cellNode[i]] + 1;
	if (cycleShape != 1.0)
		nodeCell[cellNode[i]] = -1;
	if (mutatorsOn)			/* mutations per generation until now, and per division: both at the mutation factor of the dividing cell */
		{
		SyncMutations (i, t);
		nodeMutEnd[cellNode[i]] = cellBase[i];
		cellBase[i] += divisionMutationRate * cellMult[i];
		nodeMutStart[c1] = nodeMutStart[c2] = cellBase[i];
		cellBase[numAlive] = cellBase[i];
		cellLast[numAlive] = t;
		cellMult[numAlive] = cellMult[i];
		if (mutatorRate > 0.0 && Uniform () < mutatorRate)
			cellMult[i] *= mutatorFactor;
		if (mutatorRate > 0.0 && Uniform () < mutatorRate)
			cellMult[numAlive] *= mutatorFactor;
		}
	cloneAlive[k]--;
	n = numAlive++;
	cellNode[i] = c1;
	cellNode[n] = c2;
	cellClone[i] = Daughter (k, t);
	cellClone[n] = Daughter (k, t);
	cloneAlive[cellClone[i]]++;
	cloneAlive[cellClone[n]]++;
	}

/* a death of the alive cell i: the lineage stays in the tree of divisions, as a branch with no sampled cell */
static void Death (long i)
	{
	cloneAlive[cellClone[i]]--;
	if (cycleShape != 1.0)
		nodeCell[cellNode[i]] = -1;
	numAlive--;
	cellNode[i] = cellNode[numAlive];
	cellClone[i] = cellClone[numAlive];
	if (cycleShape != 1.0 && i < numAlive)
		nodeCell[cellNode[i]] = (int32_t) i;
	if (mutatorsOn)
		{
		cellBase[i] = cellBase[numAlive];
		cellLast[i] = cellLast[numAlive];
		cellMult[i] = cellMult[numAlive];
		}
	}

/* a clone of the user starts: a cell of its parent clone gets the advantage; returns the cell, or -1 if the parent clone has no cell */
static long StartPresetClone (int nextPreset, double t)
	{
	long	i, tries;
	int		j = nextPreset + 1, p = cloneParent[j];

	if (cloneAlive[p] <= 0)
		return -1;
	for (tries=0, i=0; tries<100000; tries++)
		{
		i = (long) (Uniform () * (double) numAlive);
		if (cellClone[i] == p)
			break;
		}
	if (tries == 100000)			/* the parent is rare: look for one of its cells */
		for (i=(long) (Uniform () * (double) numAlive), tries=0; tries<numAlive && cellClone[i] != p; tries++)
			i = (i + 1) % numAlive;
	if (mutatorsOn)
		{
		SyncMutations (i, t);
		cellMult[i] = presetMutation[j-1];
		}
	cloneAlive[p]--;
	cellClone[i] = j;
	cloneAlive[j]++;
	return i;
	}

/* gamma waiting times: the events of the cells in a heap ordered by time (an event is valid if its node still has the same time) */
typedef struct { double t; int32_t node; } Event;
static Event	*heap = NULL;
static long		heapN = 0, heapCap = 0;

static void HeapPush (double t, int32_t node)
	{
	long	c, p;

	if (heapN + 1 > heapCap)
		{
		heapCap = heapCap ? 2 * heapCap : 1024;
		heap = (Event*) Checked (realloc (heap, heapCap * sizeof (Event)));
		}
	for (c=heapN++; c>0; c=p)
		{
		p = (c - 1) / 2;
		if (heap[p].t <= t)
			break;
		heap[c] = heap[p];
		}
	heap[c].t = t;
	heap[c].node = node;
	}

static void HeapPop (void)
	{
	Event	last;
	long	c, p = 0;

	last = heap[--heapN];
	if (heapN == 0)
		return;
	/* bottom-up: the hole goes down to a leaf following the smaller child (one comparison per level), and the last event climbs from there */
	for (;;)
		{
		c = 2 * p + 1;
		if (c >= heapN)
			break;
		if (c + 1 < heapN && heap[c+1].t < heap[c].t)
			c++;
		heap[p] = heap[c];
		p = c;
		}
	for (; p>0; p=c)
		{
		c = (p - 1) / 2;
		if (heap[c].t <= last.t)
			break;
		heap[p] = heap[c];
		}
	heap[p] = last;
	}

/* the next event of the cell i, which is new or has changed clone at the time t: its division (gamma) or its death (exponential), whichever comes first */
static void Schedule (long i, double t)
	{
	int32_t	node = cellNode[i];
	int		k = cellClone[i];
	double	bk = birthRate * cloneRate[k], td, tx = 1e300;

	td = t + Gamma (cycleShape) / (cycleShape * bk);
	if (cloneDeath[k] > 0.0)
		tx = t + Exponential (cloneDeath[k]);
	nodeCell[node] = (int32_t) i;
	nodeDeath[node] = (tx < td);
	nodeNext[node] = (tx < td) ? tx : td;
	HeapPush (nodeNext[node], node);
	}

/* one tumor, from one cell until the size or the time; returns 1 if the tumor survives to the end with enough cells, 0 if it has to be simulated again */
static int GrowTumor (double *endTime)
	{
	double	t = 0.0, rate, r, bk, dk, tStop;
	long	i, n;
	int		k, nextPreset = 0, j;

	numNodes = 0;
	numAlive = 0;
	numClones = 0;
	driverClones = 0;
	heapN = 0;
	bMax = birthRate;
	dMax = deathRate;
	for (j=0; j<schedN; j++)
		if (schedDeath[j] > dMax)
			dMax = schedDeath[j];
	tStop = stopTime;
	plateauTime = -1.0;
	GrowNodes ();
	GrowAlive ();
	nodeParent[0] = -1;
	nodeTime[0] = 0.0;
	nodeDivs[0] = 0;
	if (mutatorsOn)
		{
		nodeMutStart[0] = 0.0;
		cellBase[0] = 0.0;
		cellLast[0] = 0.0;
		cellMult[0] = 1.0;
		}
	numNodes = 1;
	NewClone (-1, 0.0);
	for (j=0; j<presetN; j++)			/* the clones of the user, with the numbers 1, 2, ... */
		{
		NewClone (-1, presetTime[j]);
		cloneParent[j+1] = presetParent[j];
		cloneDepth[j+1] = cloneDepth[presetParent[j]] + 1;
		cloneRate[j+1] = (deathRate + presetFitness[j] * (birthRate - deathRate)) / birthRate;
		if (birthRate * cloneRate[j+1] > bMax)
			bMax = birthRate * cloneRate[j+1];
		}
	cellNode[0] = 0;
	cellClone[0] = 0;
	cloneAlive[0] = 1;
	numAlive = 1;
	if (cycleShape != 1.0)
		{
		Schedule (0, 0.0);
		for (;;)
			{
			while (heapN > 0 && !(nodeCell[heap[0].node] >= 0 && nodeNext[heap[0].node] == heap[0].t))	/* events of cells that have changed */
				HeapPop ();
			if (heapN == 0)
				return 0;
			t = heap[0].t;
			if (nextPreset < presetN && t >= presetTime[nextPreset])
				{
				t = presetTime[nextPreset];
				i = StartPresetClone (nextPreset, t);
				if (i < 0)
					return 0;
				nextPreset++;
				Schedule (i, t);				/* the cell starts its cycle again with the rates of the clone */
				continue;
				}
			if (stopTime > 0.0 && t >= stopTime)
				{
				t = stopTime;
				break;
				}
			i = nodeCell[heap[0].node];
			k = nodeDeath[heap[0].node];
			HeapPop ();
			if (k)
				{
				Death (i);
				if (numAlive == 0)
					return 0;
				}
			else
				{
				Division (i, t);
				n = numAlive - 1;
				if (stopSize > 0.0 && (double) numAlive >= stopSize)
					break;
				if ((double) numAlive > MAX_CELLS)
					Fail ("the tumor has more than 5e7 cells (every division is kept in memory): lower --time or the growth rate%s", "");
				Schedule (i, t);
				Schedule (n, t);
				}
			}
		}
	else
	for (;;)
		{
		rate = bMax + dMax;
		t += Exponential ((double) numAlive * rate);
		if (nextPreset < presetN && t >= presetTime[nextPreset])	/* a clone of the user starts here */
			{
			t = presetTime[nextPreset];
			if (StartPresetClone (nextPreset, t) < 0)
				return 0;
			nextPreset++;
			continue;
			}
		if (tStop > 0.0 && t >= tStop)
			{
			t = tStop;
			break;
			}
		i = (long) (Uniform () * (double) numAlive);
		k = cellClone[i];
		bk = birthRate * cloneRate[k];
		if (carryK > 0.0)			/* logistic growth: the birth rate falls with the size of the tumor */
			{
			bk *= 1.0 - (double) numAlive / carryK;
			if (bk < 0.0)
				bk = 0.0;
			}
		dk = cloneDeath[k];
		if (schedN > 0)				/* the death rate by steps of the size of the tumor */
			{
			dk = deathRate;
			for (j=0; j<schedN; j++)
				if ((double) numAlive >= schedSize[j])
					dk = schedDeath[j];
			}
		r = Uniform () * rate;
		if (r < bk)					/* division */
			{
			Division (i, t);
			if (stopSize > 0.0 && (double) numAlive >= stopSize)
				break;
			if (plateauAfter >= 0.0 && plateauTime < 0.0 && (double) numAlive >= 0.9 * carryK * (1.0 - deathRate / birthRate))
				{
				plateauTime = t;			/* 0.9 of the plateau reached: the sample is taken plateauAfter generations later */
				if (plateauAfter == 0.0)
					break;
				tStop = t + plateauAfter;
				}
			if ((double) numAlive > MAX_CELLS)
				Fail ("the tumor has more than 5e7 cells (every division is kept in memory): lower --time or the growth rate%s", "");
			}
		else if (r < bk + dk)			/* death */
			{
			Death (i);
			if (numAlive == 0)
				return 0;
			}
		}
	*endTime = t;
	if (nextPreset < presetN)			/* the tumor reached its size before a clone of the user started */
		return 0;
	return numAlive >= sampleSize;
	}

/* ------------------------------ the tree of the sample ------------------------------ */

static int32_t	*sCount, *sChildren, *sKeptAnc, *sKid0, *sKid1;
static double	*sDiv;
static unsigned char *sLeaf;
static int32_t	*leafOfNode;		/* number of the sampled cell (1 to K) of a leaf node */
static double	treeEnd;

static int32_t	*sTop;			/* for a kept node: the first node of its branch (the child of the kept ancestor) */

static void WriteNewick (FILE *fp, int node, int parentKept)
	{
	double	h, hp;

	if (sKid0[node] >= 0)
		{
		fputc ('(', fp);
		WriteNewick (fp, sKid0[node], node);
		fputc (',', fp);
		WriteNewick (fp, sKid1[node], node);
		fputc (')', fp);
		h = sDiv[node];
		}
	else
		{
		fprintf (fp, "tumor%04d", leafOfNode[node]);
		h = treeEnd;
		}
	if (parentKept >= 0)
		{
		hp = sDiv[parentKept];
		if (mutatorsOn)
			fprintf (fp, ":%.10g", nodeMutEnd[node] - nodeMutStart[sTop[node]]);
		else
			fprintf (fp, ":%.10g", (h - hp) * mutationRate + (double) (nodeDivs[node] - nodeDivs[parentKept]) * divisionMutationRate);
		}
	}

/* samples the cells, finds the tree of the sample inside the tree of divisions and writes it; returns the time to the MRCA and the sampled cells of every clone */
/* sampling in a window: the alive cells in the order of the leaves of the tree of divisions (a depth first walk), and sampleSize / windowCount of them
   chosen at random in each of windowCount windows of contiguous cells with a fraction windowFraction of the tumor, at random places that do not overlap */
static int Windowing (void)
	{
	return windowFraction < 1.0 || windowCount > 1;
	}

static void ChooseStarts (long N, long m, long *start)
	{
	int		w, j, tries, ok;
	long	a;

	if ((double) m * windowCount > (double) N)
		Fail ("the windows do not fit in the tumor (windows x fraction above 1 once rounded to cells)%s", "");
	for (w=0, tries=0; w<windowCount; )
		{
		a = (long) (Uniform () * (double) (N - m + 1));
		for (j=0, ok=1; j<w; j++)
			if (labs (a - start[j]) < m)
				ok = 0;
		if (ok)
			start[w++] = a;
		else if (++tries > 100000)
			Fail ("cannot place the windows without overlap: lower --sample-windows or --sample-window%s", "");
		}
	for (w=1; w<windowCount; w++)			/* in order */
		for (j=w; j>0 && start[j] < start[j-1]; j--)
			{
			a = start[j]; start[j] = start[j-1]; start[j-1] = a;
			}
	}

static void ChooseWindowCells (long *out)
	{
	long	n = numNodes, N = numAlive, cnt = 0, *order, m, *start, lo, r, tmp, sj, i, got = 0;
	int32_t	*kid0, *kid1, *aliveOf, *stack, v;
	long	cap = 1024, top = 0;
	int		w;

	kid0 = (int32_t*) Checked (malloc (n * sizeof (int32_t)));
	kid1 = (int32_t*) Checked (malloc (n * sizeof (int32_t)));
	aliveOf = (int32_t*) Checked (malloc (n * sizeof (int32_t)));
	for (i=0; i<n; i++)
		kid0[i] = kid1[i] = aliveOf[i] = -1;
	for (i=1; i<n; i++)
		{
		if (kid0[nodeParent[i]] < 0)
			kid0[nodeParent[i]] = (int32_t) i;
		else
			kid1[nodeParent[i]] = (int32_t) i;
		}
	for (i=0; i<N; i++)
		aliveOf[cellNode[i]] = (int32_t) i;
	order = (long*) Checked (malloc (N * sizeof (long)));
	stack = (int32_t*) Checked (malloc (cap * sizeof (int32_t)));
	stack[top++] = 0;
	while (top > 0)
		{
		v = stack[--top];
		if (aliveOf[v] >= 0)
			{
			order[cnt++] = aliveOf[v];
			continue;
			}
		if (top + 2 > cap)
			{
			cap *= 2;
			stack = (int32_t*) Checked (realloc (stack, cap * sizeof (int32_t)));
			}
		if (kid1[v] >= 0)
			stack[top++] = kid1[v];
		if (kid0[v] >= 0)
			stack[top++] = kid0[v];
		}
	if (cnt != N)
		Fail ("internal error: the leaves of the tree are not the alive cells%s", "");
	m = (long) ceil (windowFraction * (double) N);
	if (m < (sampleSize + windowCount - 1) / windowCount)
		m = (sampleSize + windowCount - 1) / windowCount;
	if (m > N)
		m = N;
	start = (long*) Checked (calloc (windowCount, sizeof (long)));
	ChooseStarts (N, m, start);
	for (w=0; w<windowCount; w++)
		{
		lo = start[w];
		sj = sampleSize / windowCount + (w < sampleSize % windowCount);
		for (i=0; i<sj; i++)			/* partial shuffle inside the window */
			{
			r = lo + i + (long) (Uniform () * (double) (m - i));
			tmp = order[r]; order[r] = order[lo+i]; order[lo+i] = tmp;
			out[got++] = order[lo+i];
			}
		}
	free (kid0); free (kid1); free (aliveOf); free (order); free (stack); free (start);
	}

static double SampleAndWriteTree (FILE *fpTrees, FILE *fpClones, int rep, int *sampledClones)
	{
	long	i, j, n = numNodes, *pick;
	int		root = -1, v, k;
	double	tmrca;

	sCount = (int32_t*) Checked (calloc (n, sizeof (int32_t)));
	sChildren = (int32_t*) Checked (calloc (n, sizeof (int32_t)));
	sKeptAnc = (int32_t*) Checked (malloc (n * sizeof (int32_t)));
	sKid0 = (int32_t*) Checked (malloc (n * sizeof (int32_t)));
	sKid1 = (int32_t*) Checked (malloc (n * sizeof (int32_t)));
	leafOfNode = (int32_t*) Checked (calloc (n, sizeof (int32_t)));
	sDiv = (double*) Checked (calloc (n, sizeof (double)));
	sLeaf = (unsigned char*) Checked (calloc (n, 1));
	sTop = (int32_t*) Checked (calloc (n, sizeof (int32_t)));
	pick = (long*) Checked (malloc (numAlive * sizeof (long)));
	for (i=0; i<n; i++)
		sKid0[i] = sKid1[i] = -1;
	for (i=0; i<numAlive; i++)
		pick[i] = i;
	if (Windowing ())
		ChooseWindowCells (pick);
	for (i=0; i<sampleSize; i++)		/* a random sample without replacement (partial shuffle) */
		{
		if (Windowing ())
			v = (int) pick[i];
		else
			{
			j = i + (long) (Uniform () * (double) (numAlive - i));
			v = (int) pick[j];
			pick[j] = pick[i];
			pick[i] = v;
			}
		sLeaf[cellNode[v]] = 1;
		sCount[cellNode[v]] = 1;
		leafOfNode[cellNode[v]] = (int32_t) (i + 1);
		if (mutatorsOn)
			{
			SyncMutations (v, treeEnd);
			nodeMutEnd[cellNode[v]] = cellBase[v];
			}
		if (fpClones != NULL)
			{
			k = cellClone[v];
			fprintf (fpClones, "%d\ttumor%04ld\t%d\t%d\t%.6g\t%.6g\n", rep, i + 1, k, cloneDepth[k], cloneRate[k], mutatorsOn ? cellMult[v] : 1.0);
			sampledClones[k]++;
			}
		}
	for (i=n-1; i>0; i--)				/* the parents have a smaller number than their children */
		if (sCount[i] > 0)
			{
			sCount[nodeParent[i]] += sCount[i];
			sChildren[nodeParent[i]]++;
			sDiv[nodeParent[i]] = nodeTime[i];	/* the time of the division of the parent: when its children are born */
			}
	for (i=0; i<n; i++)					/* nearest ancestor that is a leaf or a branching node */
		{
		if (i == 0)
			sKeptAnc[i] = -1;
		else
			sKeptAnc[i] = (sLeaf[nodeParent[i]] || sChildren[nodeParent[i]] >= 2) ? nodeParent[i] : sKeptAnc[nodeParent[i]];
		}
	for (i=1; i<n; i++)
		sTop[i] = (sLeaf[nodeParent[i]] || sChildren[nodeParent[i]] >= 2) ? (int32_t) i : sTop[nodeParent[i]];
	for (i=0; i<n; i++)
		if (sCount[i] > 0 && (sLeaf[i] || sChildren[i] >= 2))
			{
			if (sKeptAnc[i] < 0)
				root = (int) i;
			else if (sKid0[sKeptAnc[i]] < 0)
				sKid0[sKeptAnc[i]] = (int32_t) i;
			else
				sKid1[sKeptAnc[i]] = (int32_t) i;
			}
	if (root < 0)
		Fail ("internal error: no root in the tree of the sample%s", "");
	WriteNewick (fpTrees, root, -1);
	fputs (";\n", fpTrees);
	tmrca = sDiv[root];
	free (sCount);
	free (sChildren);
	free (sKeptAnc);
	free (sKid0);
	free (sKid1);
	free (leafOfNode);
	free (sDiv);
	free (sLeaf);
	free (sTop);
	free (pick);
	return tmrca;
	}

/* ------------------------------ main ------------------------------ */

/* ------------------------------ the tree of the sample, without the tumor ------------------------------ */

/* A neutral tumor (birth b, death d, exponential waiting times, no drivers) is a birth-death process, and the tree of the cells that are
   sampled can be drawn directly, with a cost that does not depend on the size of the tumor:
   - the reconstructed tree of the cells alive at the time T is a coalescent point process (Lambert and Stadler 2013): the depths of the
     nodes are independent, with P(H > t) = 1 / F(t), F(t) = 1 + (b / g) (e^{g t} - 1), g = b - d;
   - at a fixed time T (--time), the tree of s cells chosen at random is exact (Lambert 2018): Y is drawn from a density s (1 - a) y^(s-1) /
     (1 - a (1 - y))^(s+1), with a = 1 - 1 / F(T), and then s - 1 independent depths with density f_y / c on (0, T), where F_y = 1 - y + y F;
   - when the tumor stops at N cells (--size): the time T is that of a chain of the number of cells (exact up to 2e4 cells, and then the
     exponential growth), and the s cells are chosen among the N tips of the coalescent point process: the depth between two chosen tips is
     the maximum of the depths of the tips between them;
   - the divisions of the lineages that do not leave a sampled cell (the other daughter has no sampled cells, or dies out) happen along the
     branches at the rate 2 b (1 - p(t)), p(t) = 1 / (b / g + (1 / y - b / g) e^{-g t}) being the probability that a cell at the time t before the
     end has a sampled descendant, when every cell is sampled with probability y (s / N for --size). Every branch has these divisions and the
     one of its first node. */
/* can the tree of the sample be drawn without simulating the tumor? */
static int FastOK (void)
	{
	int		ok = (driverRate == 0.0 && presetN == 0 && !mutatorsOn && cycleShape == 1.0 && birthRate > deathRate && sampleSize >= 2
				&& carryK == 0.0 && schedN == 0 && !(Windowing () && stopTime > 0.0));

	if (treeMethod == 2 && !ok)
		Fail ("--tree-method reconstructed needs a neutral tumor that grows: no drivers, no clones, no hypermutators, --cycle-shape 1, --birth greater than --death, no --carrying-capacity or --death-schedule, and with --sample-window the size (--size) and not the time%s", "");
	return treeMethod != 1 && ok;
	}

static double Poisson (double mean)
	{
	double	l, p;
	long	k, total = 0;

	while (mean > 20.0)
		{
		l = exp (-20.0);
		for (k=0, p=1.0; ; k++)
			{
			p *= Uniform ();
			if (p <= l)
				break;
			}
		total += k;
		mean -= 20.0;
		}
	l = exp (-mean);
	for (k=0, p=1.0; ; k++)
		{
		p *= Uniform ();
		if (p <= l)
			break;
		}
	return (double) (total + k);
	}

/* time of the first passage of the number of cells to N (chain of the births and deaths of the cells) */
static double TimeToSize (double N)
	{
	double	t, M = (N < 2e4) ? N : 2e4, g = birthRate - deathRate, tot = birthRate + deathRate;
	long	n;

	for (;;)
		{
		n = 1;
		t = 0.0;
		while (n > 0 && (double) n < M)
			{
			t += Exponential ((double) n * tot);
			n += (Uniform () * tot < birthRate) ? 1 : -1;
			}
		if (n > 0)
			break;
		}
	if (N > M)
		t += log (N / M) / g;
	return t;
	}

static double FofT (double t)			/* F(t) - 1 */
	{
	return birthRate / (birthRate - deathRate) * expm1 ((birthRate - deathRate) * t);
	}

static double TofF1 (double f1)			/* t such that F(t) - 1 = f1 */
	{
	double	g = birthRate - deathRate;

	return log1p (g / birthRate * f1) / g;
	}

static int		*fKid0, *fKid1, *fLeafLabel;
static double	*fDepth, *fHidden;

static void WriteNewickFast (FILE *fp, int node, int parent)
	{
	if (node < sampleSize)
		fprintf (fp, "tumor%04d", fLeafLabel[node] + 1);
	else
		{
		fputc ('(', fp);
		WriteNewickFast (fp, fKid0[node - sampleSize], node);
		fputc (',', fp);
		WriteNewickFast (fp, fKid1[node - sampleSize], node);
		fputc (')', fp);
		}
	if (parent >= 0)
		fprintf (fp, ":%.10g", (fDepth[parent] - fDepth[node]) * mutationRate + (1.0 + fHidden[node]) * divisionMutationRate);
	}

/* size mode: the divisions of the whole tumor that leave no sampled cell, drawn exactly. In the coalescent point process of the N cells the nodes of the
   lineage of a sampled cell that hang from a run of L unsampled cells (depths iid, below xtop) are the records of the run, seen from the lineage;
   a record at depth H is a division on the branch of the sampled tree that covers that depth.  The number of records of L values is
   about log L, so the cost does not depend on N */
static int		*fParent;

static void HiddenRecords (int tip, long L, double xtop)
	{
	double	u = 0.0, q, f1, H, c = 1.0 - 1.0 / (1.0 + FofT (xtop));
	long	at = 0;
	int		node;

	for (;;)
		{
		at += (u > 0.0) ? 1 + (long) floor (log (Uniform ()) / log (u)) : 1;
		if (at > L || at < 0)
			break;
		u += (1.0 - u) * Uniform ();
		q = u * c;
		f1 = q / (1.0 - q);
		H = TofF1 (f1);
		for (node=tip; fParent[node] >= 0 && fDepth[fParent[node]] < H; node=fParent[node])
			;
		if (fParent[node] >= 0)
			fHidden[node] += 1.0;
		}
	}

/* one replicate without simulating the tumor */
/* Floyd's sample of kk of the len positions from lo, kept in order */
static void FloydSample (long lo, long len, long kk, long *pos)
	{
	long	count, cell, r, a, b, mid;

	for (count=0, cell=len-kk; cell<len; cell++)
		{
		r = (long) (Uniform () * (double) (cell + 1));
		a = 0;
		b = count;
		while (a < b)
			{
			mid = (a + b) / 2;
			if (pos[mid] < lo + r)
				a = mid + 1;
			else
				b = mid;
			}
		if (a < count && pos[a] == lo + r)			/* taken: the largest position is added */
			a = count, r = cell;
		memmove (pos + a + 1, pos + a, (size_t) (count - a) * sizeof (long));
		pos[a] = lo + r;
		count++;
		}
	}

static void FastTree (FILE *fpTrees, FILE *fpClones, FILE *fpDrivers, FILE *fpSummary, int rep, int attempts)
	{
	int		k = sampleSize, i, j, top, *stack, *left, *right, root, m, tmp;
	double	T, N = -1.0, g = birthRate - deathRate, b = birthRate, F1T, oneMinusA, a, y, c, w, v, u, *x, A, B, tau1, tau2, mean, rootDepth;
	long	*pos = NULL;

	if (stopSize > 0.0)
		{
		N = stopSize;
		T = TimeToSize (N);
		}
	else
		T = stopTime;
	F1T = FofT (T);
	oneMinusA = 1.0 / (1.0 + F1T);					/* 1 - a, with a = 1 - 1 / F(T) */
	a = F1T / (1.0 + F1T);
	x = (double*) Checked (calloc (k, sizeof (double)));
	if (N < 0.0)							/* a fixed time: the sample is exact (Lambert 2018) */
		{
		v = pow (Uniform (), 1.0 / (double) k);
		y = v * oneMinusA / ((1.0 - v) + v * oneMinusA);
		w = oneMinusA + a * y;
		c = a * y / w;
		for (i=0; i<k-1; i++)
			{
			u = Uniform ();
			x[i] = TofF1 (u * c / (y * (1.0 - u * c)));
			}
		}
	else								/* the number of cells at the end is N: k tips chosen among the N tips of the coalescent point process */
		{
		y = (double) k / N;
		pos = (long*) Checked (calloc (k, sizeof (long)));
		if (Windowing ())
			{
			long	mm = (long) ceil (windowFraction * N), *start = (long*) Checked (calloc (windowCount, sizeof (long))), off = 0, sj;
			int		wi;

			if (mm < (k + windowCount - 1) / windowCount)
				mm = (k + windowCount - 1) / windowCount;
			ChooseStarts ((long) N, mm, start);
			for (wi=0; wi<windowCount; wi++)
				{
				sj = k / windowCount + (wi < k % windowCount);
				FloydSample (start[wi], mm, sj, pos + off);
				off += sj;
				}
			free (start);
			}
		else
			FloydSample (0, (long) N, k, pos);
		for (i=0; i<k-1; i++)
			{
			double	gap = (double) (pos[i+1] - pos[i]), u1 = pow (Uniform (), 1.0 / gap);	/* maximum of gap depths: the distribution function to the power gap */

			/* P(H < t | H < T) = (1 - 1/F(t)) / (1 - 1/F(T)) = u1, so F(t) - 1 = u1 a / (1 - u1 a) */
			x[i] = TofF1 (u1 * a / ((1.0 - u1) + u1 * oneMinusA));
			}
		}
	/* the tree: a Cartesian tree on the depths (leaves 0 ... k-1, internal nodes k ... 2k-2) */
	stack = (int*) Checked (calloc (k, sizeof (int)));
	left = (int*) Checked (calloc (k, sizeof (int)));
	right = (int*) Checked (calloc (k, sizeof (int)));
	fKid0 = (int*) Checked (calloc (k, sizeof (int)));
	fKid1 = (int*) Checked (calloc (k, sizeof (int)));
	fDepth = (double*) Checked (calloc (2 * k, sizeof (double)));
	fHidden = (double*) Checked (calloc (2 * k, sizeof (double)));
	fLeafLabel = (int*) Checked (calloc (k, sizeof (int)));
	for (i=0; i<k-1; i++)
		left[i] = right[i] = -1;
	for (i=0, top=0; i<k-1; i++)
		{
		j = -1;
		while (top > 0 && x[stack[top-1]] < x[i])
			j = stack[--top];
		left[i] = j;
		if (top > 0)
			right[stack[top-1]] = i;
		stack[top++] = i;
		}
	root = stack[0];
	for (i=0; i<k-1; i++)
		{
		fKid0[i] = (left[i] >= 0) ? k + left[i] : i;
		fKid1[i] = (right[i] >= 0) ? k + right[i] : i + 1;
		fDepth[k + i] = x[i];
		}
	rootDepth = x[root];
	/* the divisions that leave no sampled cell, on every branch */
	if (N < 0.0)							/* a fixed time: independent Poisson numbers, with the rate of the birth-death process given the tree */
		{
		A = b / g;
		B = 1.0 / y - A;
		for (i=0; i<k-1; i++)
			for (j=0; j<2; j++)
				{
				m = (j == 0) ? fKid0[i] : fKid1[i];
				tau1 = fDepth[m];
				tau2 = x[i];
				mean = 2.0 * b * (tau2 - tau1) - 2.0 * ((g * tau2 + log (A + B * exp (-g * tau2))) - (g * tau1 + log (A + B * exp (-g * tau1))));
				fHidden[m] = (mean > 0.0) ? Poisson (mean) : 0.0;
				}
		}
	else								/* the size is fixed: the hidden divisions are not independent (they add up to the N - k cells that are not sampled) */
		{
		A = b / g;							/* divisions whose other daughter has no descendants at all (extinct): Poisson, as when every cell is sampled (y = 1) */
		B = 1.0 - A;
		for (i=0; i<k-1; i++)
			for (j=0; j<2; j++)
				{
				m = (j == 0) ? fKid0[i] : fKid1[i];
				tau1 = fDepth[m];
				tau2 = x[i];
				mean = 2.0 * b * (tau2 - tau1) - 2.0 * ((g * tau2 + log (A + B * exp (-g * tau2))) - (g * tau1 + log (A + B * exp (-g * tau1))));
				fHidden[m] = (mean > 0.0) ? Poisson (mean) : 0.0;
				}
		fParent = (int*) Checked (calloc (2 * k, sizeof (int)));
		for (i=0; i<2*k; i++)
			fParent[i] = -1;
		for (i=0; i<k-1; i++)
			{
			fParent[fKid0[i]] = k + i;
			fParent[fKid1[i]] = k + i;
			}
		for (i=0; i<k-1; i++)
			{
			long	gap = pos[i+1] - pos[i], nl = (long) (Uniform () * (double) gap);	/* the maximum of the run is the node i; nl values before it, gap - 1 - nl after it */

			HiddenRecords (i, nl, x[i]);
			HiddenRecords (i + 1, gap - 1 - nl, x[i]);
			}
		HiddenRecords (0, pos[0], T);				/* the cells to the left of the first sampled cell and to the right of the last one */
		HiddenRecords (k - 1, (long) N - 1 - pos[k-1], T);
		free (fParent);
		free (pos);
		}
	for (i=0; i<k; i++)						/* the leaves get the labels in random order */
		fLeafLabel[i] = i;
	for (i=k-1; i>0; i--)
		{
		j = (int) (Uniform () * (double) (i + 1));
		tmp = fLeafLabel[i];
		fLeafLabel[i] = fLeafLabel[j];
		fLeafLabel[j] = tmp;
		}
	WriteNewickFast (fpTrees, k + root, -1);
	fputs (";\n", fpTrees);
	for (i=0; i<k; i++)
		fprintf (fpClones, "%d\ttumor%04d\t0\t0\t1\t1\n", rep, i + 1);
	if (N >= 0.0)
		fprintf (fpDrivers, "%d\t0\t-1\t0\t0\t1\t%.0f\t%d\t%.6g\n", rep, N, k, deathRate);
	else
		fprintf (fpDrivers, "%d\t0\t-1\t0\t0\t1\tNA\t%d\t%.6g\n", rep, k, deathRate);
	if (N >= 0.0)
		fprintf (fpSummary, "%d\t%d\t%.6g\t%.0f\t1\t0\t%.6g\tNA\t%s\n", rep, attempts, T, N, rootDepth, scenarioText);
	else
		fprintf (fpSummary, "%d\t%d\t%.6g\tNA\t1\t0\t%.6g\tNA\t%s\n", rep, attempts, T, rootDepth, scenarioText);
	free (stack); free (left); free (right); free (fKid0); free (fKid1); free (fDepth); free (fHidden); free (fLeafLabel); free (x);
	}


/* one replicate: simulates the tumor and writes its tree and tables; returns the number of tumors that were simulated (more than one if they die out) */
static long RunReplicate (int rep, FILE *fpTrees, FILE *fpClones, FILE *fpDrivers, FILE *fpSummary)
	{
	int		attempts = 0, i, usedClones, *sampledClones, drivers;
	double	t, tmrca, mean;

	SeedRandom (seed + (uint64_t) rep * 0x9E3779B97F4A7C15ULL);		/* the replicate does not depend on the others, nor on the number of jobs */
	if (FastOK ())
		{
		FastTree (fpTrees, fpClones, fpDrivers, fpSummary, rep, 1);
		return 1;
		}
	if (stopSize > MAX_CELLS)
		Fail ("--size above 5e7 cells (every division is kept in memory) is only possible for a neutral tumor that grows, with --tree-method auto or reconstructed%s", "");
	while (!GrowTumor (&t))
		if (++attempts >= 100000)
			Fail ("the tumor dies out, or has fewer cells than the sample, in 100000 attempts: raise --birth, or lower --death or -s%s", "");
	treeEnd = t;
	usedClones = (int) numClones;
	sampledClones = (int*) Checked (calloc (usedClones, sizeof (int)));
	tmrca = SampleAndWriteTree (fpTrees, fpClones, rep, sampledClones);
	drivers = 0;
	for (i=0; i<usedClones; i++)
		{
		if (cloneDepth[i] > drivers)
			drivers = cloneDepth[i];
		if (cloneAlive[i] > 0 || sampledClones[i] > 0)
			fprintf (fpDrivers, "%d\t%d\t%d\t%d\t%.6g\t%.6g\t%ld\t%d\t%.6g\n", rep, i, cloneParent[i], cloneDepth[i], cloneTime[i], cloneRate[i], cloneAlive[i], sampledClones[i], cloneDeath[i]);
		}
	mean = t - tmrca;
	if (plateauTime >= 0.0)
		fprintf (fpSummary, "%d\t%d\t%.6g\t%ld\t%ld\t%d\t%.6g\t%.6g\t%s\n", rep, attempts + 1, t, numAlive, numClones, drivers, mean, plateauTime, scenarioText);
	else
		fprintf (fpSummary, "%d\t%d\t%.6g\t%ld\t%ld\t%d\t%.6g\tNA\t%s\n", rep, attempts + 1, t, numAlive, numClones, drivers, mean, scenarioText);
	free (sampledClones);
	return attempts + 1;
	}

static const char *kinds[4] = {"trees.nwk", "clones.tsv", "drivers.tsv", "summary.tsv"};

static FILE *Open (const char *name, const char *mode)
	{
	char	path[4096];
	FILE	*fp;

	snprintf (path, sizeof (path), "%s/%s", outDir, name);
	fp = fopen (path, mode);
	if (fp == NULL)
		Fail ("cannot write in the folder %s", outDir);
	return fp;
	}

int main (int argc, char **argv)
	{
	FILE	*fp[4], *fpLog, *part[4], *in;
	char	name[4096], buf[65536];
	int		rep, i, w, status, failed = 0;
	long	totalAttempts = 0, got;
	pid_t	*pid;

	if (argc < 2)
		{
		Usage (stderr);
		return 1;
		}
	ReadOptions (argc, argv);
	if (jobs < 0)
		Fail ("-j is a number of jobs, 0 or more%s", "");
	if (jobs == 0)
		jobs = (int) sysconf (_SC_NPROCESSORS_ONLN);
	if (jobs < 1)
		jobs = 1;
	if (jobs > replicates)
		jobs = replicates;
	mkdir (outDir, 0777);
	for (i=0; i<4; i++)
		fp[i] = Open (kinds[i], "w");
	fpLog = Open ("log.txt", "w");
	fprintf (fpLog, "%s %s\ncommand:", PROGRAM, VERSION);
	for (i=1; i<argc; i++)
		fprintf (fpLog, " %s", argv[i]);
	fprintf (fpLog, "\nseed: %llu\n", (unsigned long long) seed);
	if (neutralNotice)
		fprintf (fpLog, "No drivers: --driver-effect not given; tumors are neutral unless --clone-time is used\n");
	fclose (fpLog);
	fprintf (fp[1], "replicate\tcell\tclone\tdrivers\tbirth_rate_relative\tmutation_factor\n");
	fprintf (fp[2], "replicate\tclone\tparent_clone\tdrivers\ttime\tbirth_rate_relative\tcells_at_end\tcells_sampled\tdeath_rate\n");
	fprintf (fp[3], "replicate\tattempts\ttime\tcells\tclones\tmax_drivers\ttmrca\tplateau_time\tscenario\n");
	if (jobs == 1)
		{
		for (rep=1; rep<=replicates; rep++)
			totalAttempts += RunReplicate (rep, fp[0], fp[1], fp[2], fp[3]);
		}
	else
		{
		/* every process takes the replicates w+1, w+1+jobs, ... and writes each one in its own small files, which are joined in order */
		fflush (NULL);
		pid = (pid_t*) Checked (calloc (jobs, sizeof (pid_t)));
		for (w=0; w<jobs; w++)
			{
			pid[w] = fork ();
			if (pid[w] < 0)
				Fail ("cannot start the processes of -j%s", "");
			if (pid[w] == 0)
				{
				for (i=0; i<4; i++)
					fclose (fp[i]);
				for (rep=w+1; rep<=replicates; rep+=jobs)
					{
					for (i=0; i<4; i++)
						{
						snprintf (name, sizeof (name), ".part%d.%s", rep, kinds[i]);
						part[i] = Open (name, "w");
						}
					RunReplicate (rep, part[0], part[1], part[2], part[3]);
					for (i=0; i<4; i++)
						fclose (part[i]);
					}
				_exit (0);
				}
			}
		for (w=0; w<jobs; w++)
			{
			waitpid (pid[w], &status, 0);
			if (!WIFEXITED (status) || WEXITSTATUS (status) != 0)
				failed = 1;
			}
		if (failed)
			Fail ("a process of -j failed (see the message above)%s", "");
		for (rep=1; rep<=replicates; rep++)
			for (i=0; i<4; i++)
				{
				snprintf (name, sizeof (name), "%s/.part%d.%s", outDir, rep, kinds[i]);
				in = fopen (name, "r");
				if (in == NULL)
					Fail ("a replicate is missing (a process of -j failed)%s", "");
				while ((got = (long) fread (buf, 1, sizeof (buf), in)) > 0)
					fwrite (buf, 1, got, fp[i]);
				fclose (in);
				if (i == 3)
					{
					int		r, a;
					in = fopen (name, "r");
					if (in && fscanf (in, "%d %d", &r, &a) == 2)
						totalAttempts += a;
					if (in)
						fclose (in);
					}
				remove (name);
				}
		free (pid);
		}
	for (i=0; i<4; i++)
		fclose (fp[i]);
	fprintf (stderr, "%s: %d replicates (%ld tumors simulated), results in %s/\n", PROGRAM, replicates, totalAttempts, outDir);
	return 0;
	}
