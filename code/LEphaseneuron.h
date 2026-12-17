/*
 * LEphaseneuron.h
 *
 *  Created on: 02.01.2012
 *      Author: mik
 */

#ifndef LEPHASENEURON_H_
#define LEPHASENEURON_H_

#include "LEneuron.h"
#include <iostream>
#include <vector>

using namespace std;




//! The generic phase neuron class.

class LE_phaseneuron : public LE_neuron
{
	public:
		LE_phaseneuron(reell, vector<reell>, vector<reell>);
		virtual ~LE_phaseneuron();

		virtual reell get_phase();

		virtual void set_phase(reell&);
		virtual void set_externalCurrent(reell&) = 0;

		virtual void evolve_dt(reell, vector<reell>*);
		virtual void evolve_spike(reell);
		virtual void evolve_spike_and_calcJacElem(vector<reell>*, reell, reell*);
		virtual void reset();

		virtual void calc_JacElem_postsynaptic(vector<reell>*, reell, reell*);
		virtual void calc_JacElem_self(vector<reell>*, reell*);
		virtual void calc_JacElem_spiking(vector<reell>*, reell*);
		virtual void dummy_Jacobian_spiking(vector<reell>*);

	protected:
		void calc_spikeTime();
		virtual reell PTC(reell) = 0;							//!< This method returns the new state value from the model specific phase transition curve.
		virtual reell PTCprime(reell) = 0;						//!< This method returns the derivative of the model specific phase transition curve
		//! Computes PTC(c) and PTCprime(c) together; the default just calls both (same results);
		//! model specific overrides may share intermediate results, e.g. a single tan evaluation.
		virtual void PTC_and_prime(reell, reell*, reell*);

		reell w;												//!< phase velocity
};

#endif /* LEPHASENEURON_H_ */



