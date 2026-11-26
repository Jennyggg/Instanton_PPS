#ifndef FINALSTATE_H
#define FINALSTATE_H

// Instanton final state g g -> sum_{f=1}^{Nf} (q_f qbar_f) + n_g g, with n_g ~ Poisson(<n_g>(M)),
// and a random colour-flow assignment (same algorithm as InstantonGEN).

#include <vector>
#include "particles.h"
#include "TRandom3.h"

// Outgoing partons (momenta not set). Quarks d,u,s,c,... in that order, then gluons.
std::vector<particle> buildFinalState(int Nf, double meanNg, TRandom3& rng);

// Assign LHE colour tags (starting at 501) to the two incoming gluons and the outgoing partons.
void assignColours(particle& in1, particle& in2, std::vector<particle>& out, int Nf, TRandom3& rng);

// Variation: colour-singlet instanton. The two incoming gluons form a colour singlet (their lines join),
// and the outgoing partons are connected only among themselves (random q - g ... - qbar chains / loops).
void assignColoursSinglet(particle& in1, particle& in2, std::vector<particle>& out, TRandom3& rng);

#endif
