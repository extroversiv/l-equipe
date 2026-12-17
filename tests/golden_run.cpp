/*
 * golden_run.cpp
 *
 * Deterministic scenario runner. Prints a full-precision digest of several
 * simulation scenarios. The output is compared bitwise against
 * golden/expected.txt (captured from the pristine code) to prove that
 * optimizations preserve the logic exactly.
 *
 * Usage:
 *   ./golden_run          run all golden scenarios
 *   ./golden_run bench    run the performance scenario (timing + short digest)
 */

#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <ctime>
#include <vector>
#include "helpers.h"
#include "../code/LEnetwork.h"
#include "../code/LEanalysis.h"

using namespace std;

static void print_spikeTrain(st_out& out) {
	printf("spikeTrain %zu\n", out.spikeTrain.size());
	for (size_t i = 0; i < out.spikeTrain.size(); i++)
		printf("  %.17g %d\n", (double)out.spikeTrain[i].time, out.spikeTrain[i].neuron);
}

static void print_states(LE_network& net) {
	vector<vector<reell> > st = net.get_state_Nloc();
	printf("finalStates %zu\n", st.size());
	for (size_t n = 0; n < st.size(); n++) {
		printf("  n%zu:", n);
		for (size_t d = 0; d < st[n].size(); d++)
			printf(" %.17g", (double)st[n][d]);
		printf("\n");
	}
}

static void print_out_scalars(st_out& out) {
	printf("SC %.17g TC %.17g rateC %.17g\n", (double)out.SC, (double)out.TC, (double)out.rateC);
}

// S1: plain rapidtheta network, spike-count-terminated
static void scenario_plain() {
	printf("SCENARIO plain\n");
	st_in in;
	setup_network(in, 16, 1, 2.0, 5.0, 1.5, -0.4, 4, 12345ULL, 1.0);
	setup_sim(in, 300, 0);
	LE_network net(&in);
	LE_analysis sim(&net);
	st_out out;
	out.N = in.Nall;
	out.phases = in.phases;
	sim.multitask(&in, &out, false);
	print_out_scalars(out);
	print_spikeTrain(out);
	print_states(net);
	fflush(stdout);
}

// S2: stochastic synapses (release probability < 1, seeded rng)
static void scenario_stochastic() {
	printf("SCENARIO stochastic\n");
	st_in in;
	setup_network(in, 16, 1, 2.0, 5.0, 1.5, -0.4, 4, 12345ULL, 0.5);
	setup_sim(in, 300, 0);
	LE_network net(&in);
	net.set_rngSynapses(42);
	LE_analysis sim(&net);
	st_out out;
	out.N = in.Nall;
	out.phases = in.phases;
	sim.multitask(&in, &out, false);
	print_out_scalars(out);
	print_spikeTrain(out);
	print_states(net);
	fflush(stdout);
}

// S3: Lyapunov exponents with Jacobian + ONS
static void scenario_lyapunov() {
	printf("SCENARIO lyapunov\n");
	st_in in;
	setup_network(in, 12, 1, 1.0, 10.0, 2.0, -0.3, 3, 999ULL, 1.0);
	setup_sim(in, 400, 0);
	in.LyapunovExponents = 4;
	in.SWONS = 30;
	in.seedONS = 7;
	in.ONstep = 3;
	in.LyapunovExponentsConvergence = 1;
	LE_network net(&in);
	LE_analysis sim(&net);
	st_out out;
	out.N = in.Nall;
	out.phases = in.phases;
	sim.multitask(&in, &out, false);
	print_out_scalars(out);
	printf("LEONS");
	for (size_t n = 0; n < out.LyapunovExponentsONS.size(); n++)
		printf(" %.17g", (double)out.LyapunovExponentsONS[n]);
	printf("\n");
	printf("LEtimes %zu\n", out.LEtimes.size());
	for (size_t t = 0; t < out.LEtimes.size(); t++)
		printf("  %.17g\n", (double)out.LEtimes[t]);
	printf("LEconvergence %zu\n", out.LEconvergence.size());
	for (size_t t = 0; t < out.LEconvergence.size(); t++) {
		printf("  ");
		for (size_t n = 0; n < out.LEconvergence[t].size(); n++)
			printf(" %.17g", (double)out.LEconvergence[t][n]);
		printf("\n");
	}
	print_spikeTrain(out);
	print_states(net);
	fflush(stdout);
}

// S4: cLIF network (closed-form cubic spike times)
static void scenario_clif() {
	printf("SCENARIO clif\n");
	st_in in;
	setup_network(in, 8, 11, 1.0, 10.0, 2.0, 0.25, 3, 555ULL, 1.0);   // type 11 = clif_fast3
	setup_sim(in, 200, 0);
	LE_network net(&in);
	LE_analysis sim(&net);
	st_out out;
	out.N = in.Nall;
	out.phases = in.phases;
	sim.multitask(&in, &out, false);
	print_out_scalars(out);
	print_spikeTrain(out);
	print_states(net);
	fflush(stdout);
}

// S5: twoDlinear network (Newton root finding per spike time)
static void scenario_twoDlinear() {
	printf("SCENARIO twoDlinear\n");
	st_in in;
	setup_network(in, 4, 10, 1.0, 10.0, 2.0, 0.2, 2, 31337ULL, 1.0);  // type 10 = twoDlinear
	setup_sim(in, 60, 0);
	LE_network net(&in);
	LE_analysis sim(&net);
	st_out out;
	out.N = in.Nall;
	out.phases = in.phases;
	sim.multitask(&in, &out, false);
	print_out_scalars(out);
	print_spikeTrain(out);
	print_states(net);
	fflush(stdout);
}

// S6: ISI statistics + histograms
static void scenario_isi() {
	printf("SCENARIO isi\n");
	st_in in;
	setup_network(in, 6, 2, 1.0, 10.0, 2.0, -0.2, 2, 77ULL, 1.0);      // type 2 = LIF
	setup_sim(in, 600, 0);
	for (int n = 0; n < in.Nall; n++) in.ISIneurons.push_back(n);
	in.ISIstats = 4;
	in.ISIbins = 8;
	LE_network net(&in);
	LE_analysis sim(&net);
	st_out out;
	out.N = in.Nall;
	out.phases = in.phases;
	sim.multitask(&in, &out, false);
	print_out_scalars(out);
	printf("rateNeurons");   for (size_t n = 0; n < out.rateNeurons.size(); n++)     printf(" %.17g", (double)out.rateNeurons[n]);   printf("\n");
	printf("cvNeurons");     for (size_t n = 0; n < out.cvNeurons.size(); n++)       printf(" %.17g", (double)out.cvNeurons[n]);     printf("\n");
	printf("skewnessNeurons"); for (size_t n = 0; n < out.skewnessNeurons.size(); n++) printf(" %.17g", (double)out.skewnessNeurons[n]); printf("\n");
	printf("kurtosisNeurons"); for (size_t n = 0; n < out.kurtosisNeurons.size(); n++) printf(" %.17g", (double)out.kurtosisNeurons[n]); printf("\n");
	const char* names[4] = {"rateDist", "cvDist", "skewnessDist", "kurtosisDist"};
	vector<vector<reell> >* dists[4] = {&out.rateDist, &out.cvDist, &out.skewnessDist, &out.kurtosisDist};
	for (int k = 0; k < 4; k++) {
		printf("%s %zu\n", names[k], dists[k]->size());
		for (size_t b = 0; b < dists[k]->size(); b++)
			printf("  %.17g %.17g\n", (double)(*dists[k])[b][0], (double)(*dists[k])[b][1]);
	}
	fflush(stdout);
}

// S7: phase export at given times + time-varying additional current + perturbation path
static void scenario_phases_addcur() {
	printf("SCENARIO phases_addcur\n");
	st_in in;
	setup_network(in, 8, 1, 1.0, 10.0, 2.0, -0.3, 3, 4242ULL, 1.0);
	setup_sim(in, 0, 200.0);                     // time-terminated run
	in.pertSize = 0.01;
	in.pertVector = vector<double>(in.Nall, 0.1);
	in.phaseTimes = vector<double>(); in.phaseTimes.push_back(20); in.phaseTimes.push_back(80); in.phaseTimes.push_back(150);
	in.addCur = 1;
	in.addCurHomo = 0;
	in.addCurNeurons = vector<int>(); in.addCurNeurons.push_back(0); in.addCurNeurons.push_back(1);
	in.addCurTimes = vector<double>(); in.addCurTimes.push_back(50);
	in.addCurIext = vector<vector<double> >(1, vector<double>());
	in.addCurIext[0].push_back(0.3); in.addCurIext[0].push_back(-0.3);
	LE_network net(&in);
	LE_analysis sim(&net);
	st_out out;
	out.N = in.Nall;
	out.phases = in.phases;
	sim.multitask(&in, &out, false);
	print_out_scalars(out);
	printf("phaseTimes %zu\n", out.phaseTimes.size());
	for (size_t t = 0; t < out.phaseTimes.size(); t++)
		printf("  %.17g\n", (double)out.phaseTimes[t]);
	printf("phaseNeurons %zu\n", out.phaseNeurons.size());
	for (size_t t = 0; t < out.phaseNeurons.size(); t++) {
		printf("  ");
		for (size_t n = 0; n < out.phaseNeurons[t].size(); n++)
			printf(" %.17g", (double)out.phaseNeurons[t][n]);
		printf("\n");
	}
	printf("finalCurrents"); for (size_t n = 0; n < out.finalCurrents.size(); n++) printf(" %.17g", (double)out.finalCurrents[n]); printf("\n");
	print_spikeTrain(out);
	print_states(net);
	fflush(stdout);
}

// Benchmark scenario: larger network with Lyapunov exponents (the heavy path)
static void bench(long long scOverride = 0) {
	printf("BENCH start\n");
	st_in in;
	setup_network(in, 200, 1, 1.0, 10.0, 2.0, -0.14, 50, 2024ULL, 1.0);
	setup_sim(in, 0, 0);
	in.SC = scOverride > 0 ? scOverride : 20000;
	in.LyapunovExponents = 10;
	in.SWONS = 200;
	in.seedONS = 3;
	in.ONstep = 5;
	in.LyapunovExponentsConvergence = 0;
	LE_network net(&in);
	LE_analysis sim(&net);
	st_out out;
	out.N = in.Nall;
	out.phases = in.phases;

	clock_t t0 = clock();
	sim.multitask(&in, &out, false);
	clock_t t1 = clock();

	printf("BENCH cpu_seconds %.3f\n", (double)(t1 - t0)/CLOCKS_PER_SEC);
	printf("BENCH SC %.17g TC %.17g\n", (double)out.SC, (double)out.TC);
	printf("BENCH LEONS");
	for (size_t n = 0; n < out.LyapunovExponentsONS.size(); n++)
		printf(" %.17g", (double)out.LyapunovExponentsONS[n]);
	printf("\n");
	vector<vector<reell> > st = net.get_state_Nloc();
	printf("BENCH finalStateHash");
	unsigned long long h = 1469598103934665603ULL;
	for (size_t n = 0; n < st.size(); n++)
		for (size_t d = 0; d < st[n].size(); d++) {
			unsigned long long bits;
			memcpy(&bits, &st[n][d], sizeof(bits));
			h ^= bits; h *= 1099511628211ULL;
		}
	printf(" %llx\n", h);
	fflush(stdout);
}

int main(int argc, char** argv) {
	if (argc > 1 && strcmp(argv[1], "bench") == 0) {
		long long sc = (argc > 2) ? atoll(argv[2]) : 0;
		bench(sc);
		return 0;
	}
	scenario_plain();
	scenario_stochastic();
	scenario_lyapunov();
	scenario_clif();
	scenario_twoDlinear();
	scenario_isi();
	scenario_phases_addcur();
	printf("ALL SCENARIOS DONE\n");
	return 0;
}
