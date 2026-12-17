/*
 * LEphaseneuron.cpp
 *
 *  Created on: 02.01.2012
 *      Author: mik
 */

#include "LEphaseneuron.h"

LE_phaseneuron::LE_phaseneuron(reell tauM, vector<reell> reset, vector<reell> threshold) : LE_neuron(tauM, reset, threshold)
{
	//! The state variable is one-dimensional in the phase neuron class.
	state = vector<reell> (1);
}

LE_phaseneuron::~LE_phaseneuron()
{

}

reell LE_phaseneuron::get_phase()
{
	//! In the phase neuron class, the phase is obviously the state variable. This is returned here.
	return state[0];
}

void LE_phaseneuron::set_phase(reell& phase)
{
	//! If the phase is above threshold, it's set to the threshold.
	state[0] = (phase < stateThreshold[0]) ? phase : stateThreshold[0];

	calcSpikeTime = true;
}

inline void LE_phaseneuron::calc_spikeTime()
{
	spikeTime = (stateThreshold[0] - state[0])/w;

	calcSpikeTime = false;
}

//! The phase evolves with constant phase velocity w between spike events.
void LE_phaseneuron::evolve_dt(reell dt, vector<reell>* dummy)
{
	dt /= tauM;

	state[0] += w*dt;

	calcSpikeTime = true;
	//! We cannot just use spikeTime -= dt because this acccumulates precision losses. For a demonstration run a distance measurement
	//! of a zero vector with spikeTime -= dt and you will see how the distance increases.
}

//! This is the neuron model specific phase transition curve.
void LE_phaseneuron::evolve_spike(reell c)
{
	state[0] = PTC(c);

	calcSpikeTime = true;
}

//! Fused postsynaptic update and Jacobian element calculation: PTC and PTCprime are evaluated
//! on the same pre-spike state, so both are computed before the state is overwritten.
void LE_phaseneuron::evolve_spike_and_calcJacElem(vector<reell>* dummy, reell c, reell* jac)
{
	reell ptc, prime;
	PTC_and_prime(c, &ptc, &prime);

	jac[0] = prime;											//!< the diagonal element
	jac[1] = w/tauM/(*dummy)[0]*(1 - jac[0]);				//!< the offdiagonal element

	state[0] = ptc;

	calcSpikeTime = true;
}

void LE_phaseneuron::PTC_and_prime(reell c, reell* ptc, reell* prime)
{
	*prime = PTCprime(c);
	*ptc = PTC(c);
}


//! Set the state variable to the reset value.
void LE_phaseneuron::reset()
{
	state = stateReset;

	calcSpikeTime = true;
}

//! Calculate the elements using the derivative of the phase transition curve of the neuron model.
//! \awSpike is one-dimensional and contains the phase velocity of the spiking neuron
//! For phase neurons DIM = 1, so jac[0] is the diagonal and jac[1] the nondiagonal element.
void LE_phaseneuron::calc_JacElem_postsynaptic(vector<reell>* dummy, reell c, reell* jac)
{
	jac[0] = PTCprime(c);											//!< the diagonal element
	jac[1] = w/tauM/(*dummy)[0]*(1 - jac[0]);						//!< the offdiagonal element
}

void LE_phaseneuron::calc_JacElem_self(vector<reell>* dummy, reell* jac)
{
	jac[0] = 1;														//!< the diagonal element
}

void LE_phaseneuron::calc_JacElem_spiking(vector<reell>* dummy, reell* jac)
{
	//! nothing special for the spiking neuron in phase neuron models,
	//! because the phase velocity is the same before and after the spike
	calc_JacElem_self(dummy, jac);
}

//! For phase neurons the phase velocity of the spiking neuron is needed to set up the Jacobian.
void LE_phaseneuron::dummy_Jacobian_spiking(vector<reell>* dummy)
{
	dummy->resize(1);

	(*dummy)[0] = w/tauM;
}
