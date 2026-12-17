/*
 * helpers.h
 *
 * Builders for st_in test fixtures: small deterministic networks that can be
 * constructed without netcdf input files.
 */

#ifndef TEST_HELPERS_H_
#define TEST_HELPERS_H_

#include <cmath>
#include <vector>
#include <algorithm>
#include "../code/structures.h"

//! Deterministic linear congruential generator, independent of gsl (used only
//! to fabricate input fixtures, not inside the code under test).
struct Lcg {
	unsigned long long s;
	Lcg(unsigned long long seed) : s(seed) {}
	double next() {
		s = s*6364136223846793005ULL + 1442695040888963407ULL;
		return (double)(s >> 11) / (double)(1ULL << 53);
	}
};

//! state dimension of a neuron type (1 for phase models, 2 for cLIF/twoDlinear)
inline int stateDimOfType(int type) {
	return (type == 10 || (type >= 11 && type <= 14)) ? 2 : 1;
}

//! Configure a homogeneous network of N neurons of the given type with a
//! deterministic random graph (K postsynaptic neurons per neuron, no autapses,
//! postsynaptic indices sorted increasingly as required by the Jacobian path).
inline void setup_network(st_in& in, int N, int type, double rap, double tauM, double Iext,
						  double J, int K, unsigned long long seed, double prob) {
	in = st_in();

	in.Nall = N;
	in.Nloc = N;
	in.Noffset = 0;
	in.homogNet = 1;

	in.neuronType = std::vector<int>(1, type);
	in.rapidness = std::vector<double>(1, rap);
	in.type1type2Para = std::vector<double>(1, 0.25);
	in.reset = std::vector<double>(1, -M_PI);
	in.threshold = std::vector<double>(1, M_PI);

	st_twoDlinear p;
	p.alpha = 1; p.beta = 0; p.gamma = 0; p.delta = 1; p.Cw = 0; p.tauS = tauM/2;
	in.twoDlinearParas = std::vector<st_twoDlinear>(1, p);

	in.tauM = std::vector<double>(1, tauM);
	in.Iext = std::vector<double>(1, Iext);

	int dim = stateDimOfType(type);
	Lcg rng(seed);

	// initial states within [reset, threshold) of the model: phase models with
	// threshold pi use [-pi, pi), LIF/cLIF/twoDlinear use [0, 1) for the voltage
	in.init = std::vector<std::vector<reell> >(N, std::vector<reell>(dim));
	for (int n = 0; n < N; n++) {
		if (dim == 2) {
			in.init[n][0] = rng.next();
			in.init[n][1] = rng.next() - 0.5;
		}
		else if (type == 2)
			in.init[n][0] = rng.next();
		else
			in.init[n][0] = -M_PI + 2*M_PI*rng.next();
	}

	in.synapses = std::vector<std::vector<st_synapse> >(N);
	for (int n = 0; n < N; n++) {
		std::vector<int> posts;
		while ((int)posts.size() < K) {
			int m = (int)(rng.next()*N);
			if (m != n && std::find(posts.begin(), posts.end(), m) == posts.end())
				posts.push_back(m);
		}
		std::sort(posts.begin(), posts.end());
		for (size_t i = 0; i < posts.size(); i++) {
			st_synapse s;
			s.post = posts[i];
			s.cplg = J;
			s.prob = prob;
			in.synapses[n].push_back(s);
		}
	}
}

//! Simulation-level defaults for a multitask run of SC spikes.
inline void setup_sim(st_in& in, long long SC, double TC) {
	in.SR = 0; in.SW = 0; in.SC = SC;
	in.TR = 0; in.TW = 0; in.TC = TC;
	in.rateWnt = 0; in.pR = 0;

	in.train = std::vector<int>();
	for (int n = 0; n < in.Nall; n++)
		in.train.push_back(n);

	in.ISIneurons = std::vector<int>();
	in.ISIstats = 0;
	in.ISIbins = 0;

	in.LyapunovExponents = 0;
	in.SWONS = 0;
	in.seedONS = 0;
	in.ONstep = 1;
	in.LyapunovExponentsConvergence = 0;
	in.pLEONS = 0;

	in.CLV = 0;
	in.SWCLV = 0;

	in.saveFinalState = 1;

	in.addCur = 0;
	in.addCurHomo = 0;

	in.phases = 0;
	in.distances = 0;

	in.pertSpike = 0;
	in.pertSynapse = 0;
	in.pertSize = 0;

	in.instPopRateBinSize = 0;
}

#endif /* TEST_HELPERS_H_ */
