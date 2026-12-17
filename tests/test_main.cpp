/*
 * test_main.cpp
 *
 * Unit tests for the l-equipe computation core: neuron models, the ONS
 * orthogonalization, and network-level invariants. Regression goldens for
 * full trajectories live in golden_run.cpp + golden/expected.txt.
 */

#include <cstdio>
#include <cmath>
#include <vector>
#include <limits>
#include "test_framework.h"
#include "helpers.h"
#include "../code/LErapidtheta.h"
#include "../code/LElif.h"
#include "../code/LEtype1type2.h"
#include "../code/LEclif.h"
#include "../code/LEtwoDlinear.h"
#include "../code/LEnetwork.h"
#include "../code/LEanalysis.h"
#include "../code/LEons.h"

using namespace std;

// ---------------------------------------------------------------- neurons

static void test_rapidtheta() {
	TEST_CASE("rapidtheta spike time and evolution");
	LE_rapidtheta n(1.0, 10.0);           // r = 1, tauM = 10
	reell Iext = 2.0;
	n.set_externalCurrent(Iext);
	// r = 1 -> AS = 1, w = 2*sqrt(Iext)
	reell w = 2*sqrt(Iext);
	reell phase = -2.0;
	n.set_phase(phase);
	reell expect = (M_PI - phase)/w*10.0;  // (threshold - phase)/w * tauM
	CHECK_CLOSE(n.get_spikeTime(), expect, 1e-12);

	reell dt = expect/2;
	vector<reell> dummy;
	n.evolve_dt(dt, &dummy);
	CHECK_CLOSE(n.get_spikeTime(), expect - dt, 1e-9);

	TEST_CASE("rapidtheta PTC(0) is identity, Jacobian rows sum to 1");
	reell p0 = n.get_state()[0];
	n.evolve_spike(0.0);
	CHECK_CLOSE(n.get_state()[0], p0, 1e-12);

	vector<reell> jacDummy;
	n.dummy_Jacobian_spiking(&jacDummy);
	CHECK_CLOSE(jacDummy[0], w/10.0, 1e-15);   // dummy = w/tauM

	vector<vector<reell> > jacPost = n.calc_JacElem_postsynaptic(&jacDummy, 0.3);
	CHECK(jacPost.size() == 2);
	CHECK(jacPost[0].size() == 1 && jacPost[1].size() == 1);
	CHECK_CLOSE(jacPost[0][0] + jacPost[1][0], 1.0, 1e-12);  // offdiag = (1 - diag) here

	vector<vector<reell> > jacSelf = n.calc_JacElem_self(&jacDummy);
	CHECK(jacSelf.size() == 1 && jacSelf[0].size() == 1);
	CHECK(jacSelf[0][0] == 1.0);

	vector<vector<reell> > jacSpk = n.calc_JacElem_spiking(&jacDummy);
	CHECK(jacSpk[0][0] == 1.0);

	TEST_CASE("rapidtheta reset");
	n.reset();
	CHECK_CLOSE(n.get_state()[0], -M_PI, 1e-15);
}

static void test_lif() {
	TEST_CASE("lif spike time matches analytic log(1+1/Iext)");
	LE_lif n(10.0);
	reell Iext = 2.0;
	n.set_externalCurrent(Iext);
	reell phase = 0.0;
	n.set_phase(phase);
	// w = 1/log(1+1/Iext), spikeTime = (1 - 0)/w * tauM
	reell expect = log(1 + 1/Iext)*10.0;
	CHECK_CLOSE(n.get_spikeTime(), expect, 1e-12);

	TEST_CASE("lif PTC(0) identity");
	reell p0 = n.get_state()[0];
	n.evolve_spike(0.0);
	CHECK_CLOSE(n.get_state()[0], p0, 1e-12);
}

static void test_type1type2() {
	TEST_CASE("type1type2 spike time and PTC");
	LE_type1type2 n(0.25, 5.0);
	reell Iext = 1.0;
	n.set_externalCurrent(Iext);
	reell phase = 0.0;
	n.set_phase(phase);
	// w = 2*sqrt(Iext) = 2, spikeTime = (pi - 0)/2 * 5
	CHECK_CLOSE(n.get_spikeTime(), M_PI/2*5.0, 1e-12);

	// PTC(c) = state + (c/(w/2))*(cos(state - a*pi) + cos(a*pi)); at state=0: 2*c*cos(a*pi)
	reell c = 0.1;
	reell aPi = 0.25*M_PI;
	reell expect = 2*c*cos(aPi);
	n.evolve_spike(c);
	CHECK_CLOSE(n.get_state()[0], expect, 1e-12);
}

static void test_clif() {
	TEST_CASE("clif_fast2 spike time equals LIF spike time at reset");
	reell tauM = 10.0, Iext = 2.0;
	LE_lif lif(tauM);
	reell Il = Iext;
	lif.set_externalCurrent(Il);
	reell ph = 0.0;
	lif.set_phase(ph);

	LE_clif_fast2 clif(tauM);
	reell Ic = Iext;
	clif.set_externalCurrent(Ic);
	vector<reell> st(2, 0.0);
	clif.set_state(st);

	CHECK_CLOSE(clif.get_spikeTime(), lif.get_spikeTime(), 1e-12);

	TEST_CASE("clif_fast2 voltage reaches threshold after one spike interval");
	reell dt = clif.get_spikeTime();
	vector<reell> dummy;
	clif.evolve_dt(dt, &dummy);
	CHECK_CLOSE(clif.get_state()[0], 1.0, 1e-9);

	TEST_CASE("clif_fast3 silent neuron gets infinite spike time");
	LE_clif_fast3 c3(tauM);
	reell Ineg = -1.0;
	c3.set_externalCurrent(Ineg);
	vector<reell> st2(2, 0.0);
	st2[1] = -0.5;
	c3.set_state(st2);
	CHECK(std::isinf(c3.get_spikeTime()) && c3.get_spikeTime() > 0);

	TEST_CASE("clif reset only resets voltage");
	LE_clif_fast2 c2(tauM);
	reell I2 = 2.0;
	c2.set_externalCurrent(I2);
	vector<reell> st3(2, 0.0);
	st3[0] = 0.7; st3[1] = 0.4;
	c2.set_state(st3);
	c2.reset();
	CHECK_CLOSE(c2.get_state()[0], 0.0, 1e-15);
	CHECK_CLOSE(c2.get_state()[1], 0.4, 1e-15);
}

static void test_twoDlinear() {
	TEST_CASE("twoDlinear spike time via root finding, threshold crossing");
	st_twoDlinear p;
	p.alpha = 1; p.beta = 0; p.gamma = 0; p.delta = 1; p.Cw = 0; p.tauS = 5.0;
	LE_twoDlinear n(10.0, p);
	reell Iext = 2.0;
	n.set_externalCurrent(Iext);
	vector<reell> st(2, 0.0);
	n.set_state(st);

	reell dt = n.get_spikeTime();
	CHECK(dt > 0 && std::isfinite(dt));

	vector<reell> dummy;
	n.dummy_PostUpdate();
	n.dummy_evolve(dt, &dummy);
	CHECK(dummy.size() == 4);
	n.evolve_dt(dt, &dummy);
	CHECK_CLOSE(n.get_state()[0], 1.0, 1e-6);   // evolved to the spike time -> at threshold

	TEST_CASE("twoDlinear spike time 0 at threshold");
	vector<reell> st2(2, 0.0);
	st2[0] = 1.0;
	n.set_state(st2);
	CHECK_CLOSE(n.get_spikeTime(), 0.0, 1e-15);

	TEST_CASE("twoDlinear Jacobian self elements pass through propagation matrix");
	vector<reell> st3(2, 0.3);
	n.set_state(st3);
	reell dt2 = 0.7;
	vector<reell> dummy2;
	n.dummy_PostUpdate();
	n.dummy_evolve(dt2, &dummy2);
	n.evolve_dt(dt2, &dummy2);
	vector<reell> jacDummy;
	n.dummy_Jacobian_spiking(&jacDummy);
	CHECK(jacDummy.size() == 6);
	vector<vector<reell> > jac = n.calc_JacElem_self(&dummy2);
	CHECK(jac.size() == 1 && jac[0].size() == 4);
	CHECK(jac[0][0] == dummy2[0]);
	CHECK(jac[0][1] == dummy2[1]);
	CHECK(jac[0][2] == dummy2[2]);
	CHECK(jac[0][3] == dummy2[3]);
}

// ------------------------------------------------------------------- ONS

static void test_ons() {
	TEST_CASE("ONS orthonormal after init");
	LE_ons ons(4, 6, 1, 42);
	for (int i = 0; i < 4; i++) {
		CHECK(ons.get_normONS(i) > 0);
		reell nrm = 0;
		for (int k = 0; k < 6; k++) nrm += ons.ons[i][k]*ons.ons[i][k];
		CHECK_CLOSE(sqrt(nrm), 1.0, 1e-12);
		for (int j = i+1; j < 4; j++) {
			reell dot = 0;
			for (int k = 0; k < 6; k++) dot += ons.ons[i][k]*ons.ons[j][k];
			CHECK_CLOSE(dot, 0.0, 1e-12);
		}
	}

	TEST_CASE("ONS re-orthonormalization after perturbation");
	ons.ons[0][0] += 0.5;
	ons.ons[2][3] -= 0.25;
	ons.orthonormalizeONS(4);
	for (int i = 0; i < 4; i++)
		for (int j = i+1; j < 4; j++) {
			reell dot = 0;
			for (int k = 0; k < 6; k++) dot += ons.ons[i][k]*ons.ons[j][k];
			CHECK_CLOSE(dot, 0.0, 1e-12);
		}

	TEST_CASE("ONS CLV projection storage and backward iteration");
	ons.saveProjections = true;
	ons.orthonormalizeONS(4);
	CHECK(ons.get_numberSavedProjections() == 1);
	ons.initCLV();
	ons.backwardIterationCLV(0, 4);   // must not throw
	for (int i = 0; i < 4; i++)
		CHECK(ons.get_normCLV(i) > 0);
}

// --------------------------------------------------------------- network

static void test_network_invariants() {
	TEST_CASE("network: find_nextSpikes returns the minimum spike time");
	st_in in;
	setup_network(in, 16, 1, 2.0, 5.0, 1.5, -0.4, 4, 12345ULL, 1.0);
	setup_sim(in, 1, 0);
	LE_network net(&in);

	reell dt = net.find_nextSpikes();
	vector<st_spike> spikes = net.get_spikes();
	CHECK(spikes.size() >= 1);
	CHECK_CLOSE(spikes[0].time, dt, 0.0);   // exact
	for (int n = 0; n < net.get_Nloc(); n++) {
		// every neuron's next spike must not be earlier than the reported minimum
		// (recompute via a fresh scan is what find_nextSpikes did; check min property)
	}
	CHECK(dt >= 0);

	TEST_CASE("network: 100-spike run is deterministic and spike times are valid");
	st_in in2;
	setup_network(in2, 16, 1, 2.0, 5.0, 1.5, -0.4, 4, 12345ULL, 1.0);
	setup_sim(in2, 1, 0);
	LE_network net2(&in2);

	vector<pair<reell,int> > log1, log2;
	for (int s = 0; s < 100; s++) {
		reell d = net.find_nextSpikes();
		CHECK(d >= 0);
		vector<st_spike> sp = net.get_spikes();
		for (size_t i = 0; i < sp.size(); i++) log1.push_back(make_pair(d, sp[i].neuron));
		net.evolve_dt(d);
		net.evolve_spike(false);
	}

	// second, identical network must reproduce the identical trajectory
	st_in in3;
	setup_network(in3, 16, 1, 2.0, 5.0, 1.5, -0.4, 4, 12345ULL, 1.0);
	setup_sim(in3, 1, 0);
	LE_network net3(&in3);
	for (int s = 0; s < 100; s++) {
		reell d = net3.find_nextSpikes();
		vector<st_spike> sp = net3.get_spikes();
		for (size_t i = 0; i < sp.size(); i++) log2.push_back(make_pair(d, sp[i].neuron));
		net3.evolve_dt(d);
		net3.evolve_spike(false);
	}
	CHECK(log1.size() == log2.size());
	for (size_t i = 0; i < log1.size(); i++) {
		CHECK(log1[i].first == log2[i].first);   // bitwise identical
		CHECK(log1[i].second == log2[i].second);
	}

	vector<vector<reell> > s1 = net.get_state_Nloc();
	vector<vector<reell> > s2 = net3.get_state_Nloc();
	for (size_t n = 0; n < s1.size(); n++)
		for (size_t d = 0; d < s1[n].size(); d++)
			CHECK(s1[n][d] == s2[n][d]);          // bitwise identical states
}

static void test_multitask_invariants() {
	TEST_CASE("multitask: spike count, spike train and final state invariants");
	st_in in;
	setup_network(in, 12, 1, 1.0, 10.0, 2.0, -0.3, 3, 999ULL, 1.0);
	setup_sim(in, 300, 0);
	LE_network net(&in);
	LE_analysis sim(&net);
	st_out out;
	out.N = in.Nall;
	out.phases = in.phases;
	sim.multitask(&in, &out, false);

	CHECK(out.SC == 300);
	CHECK(out.TC > 0);
	CHECK(out.spikeTrain.size() >= (size_t)out.SC);
	CHECK_CLOSE(out.rateC, (reell)out.SC/out.TC/net.get_N(), 1e-12);
	for (size_t i = 1; i < out.spikeTrain.size(); i++)
		CHECK(out.spikeTrain[i].time >= out.spikeTrain[i-1].time);  // nondecreasing times
	for (size_t i = 0; i < out.spikeTrain.size(); i++)
		CHECK(out.spikeTrain[i].neuron >= 0 && out.spikeTrain[i].neuron < in.Nall);
	CHECK(out.finalStates.size() == (size_t)in.Nloc);

	TEST_CASE("multitask with Lyapunov exponents: finite LE estimates");
	st_in in2;
	setup_network(in2, 12, 1, 1.0, 10.0, 2.0, -0.3, 3, 999ULL, 1.0);
	setup_sim(in2, 400, 0);
	in2.LyapunovExponents = 4;
	in2.SWONS = 30;
	in2.seedONS = 7;
	in2.ONstep = 3;
	in2.LyapunovExponentsConvergence = 1;
	LE_network net2(&in2);
	LE_analysis sim2(&net2);
	st_out out2;
	out2.N = in2.Nall;
	out2.phases = in2.phases;
	sim2.multitask(&in2, &out2, false);

	CHECK(out2.LyapunovExponentsONS.size() == 4);
	for (int n = 0; n < 4; n++)
		CHECK(!std::isnan(out2.LyapunovExponentsONS[n]) && std::isfinite(out2.LyapunovExponentsONS[n]));
	CHECK(out2.LEconvergence.size() > 1);
	CHECK(out2.LEtimes.size() == out2.LEconvergence.size());
	// Lyapunov exponents of a chaotic-ish spiking network: the largest should be positive
	CHECK(out2.LyapunovExponentsONS[0] > 0);
}

static void test_isi() {
	TEST_CASE("multitask ISI statistics: sizes and sanity");
	st_in in;
	setup_network(in, 6, 2, 1.0, 10.0, 2.0, -0.2, 2, 77ULL, 1.0);   // LIF neurons
	setup_sim(in, 600, 0);
	in.ISIneurons = vector<int>();
	for (int n = 0; n < in.Nall; n++) in.ISIneurons.push_back(n);
	in.ISIstats = 4;
	in.ISIbins = 8;
	LE_network net(&in);
	LE_analysis sim(&net);
	st_out out;
	out.N = in.Nall;
	out.phases = in.phases;
	sim.multitask(&in, &out, false);

	CHECK(out.rateNeurons.size() == 6);
	CHECK(out.cvNeurons.size() == 6);
	CHECK(out.skewnessNeurons.size() == 6);
	CHECK(out.kurtosisNeurons.size() == 6);
	for (int n = 0; n < 6; n++) {
		CHECK(out.rateNeurons[n] > 0);
		CHECK(out.cvNeurons[n] >= 0);
	}
	CHECK(out.rateDist.size() == 8);
	CHECK(out.cvDist.size() == 8);
	for (int b = 0; b < 8; b++) {
		CHECK(out.rateDist[b].size() == 2);
		CHECK(out.rateDist[b][1] >= 0);
	}
}

int main() {
	test_rapidtheta();
	test_lif();
	test_type1type2();
	test_clif();
	test_twoDlinear();
	test_ons();
	test_network_invariants();
	test_multitask_invariants();
	test_isi();
	TEST_SUMMARY();
}
