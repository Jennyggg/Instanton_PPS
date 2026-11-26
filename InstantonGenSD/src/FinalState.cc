#include "../include/FinalState.h"

#include <stdexcept>

std::vector<particle> buildFinalState(int Nf, double meanNg, TRandom3& rng)
{
  if (Nf < 1 || Nf > 5) throw std::invalid_argument("buildFinalState: Nf must be 1-5");
  static particleBase base;
  std::vector<particle> conf;
  for (int f = 1; f <= Nf; f++) {
    particle q = base.getParticle(f);
    q.color[0] = 1; q.color[1] = 0;
    conf.push_back(q);
    particle qb = base.getParticle(-f);
    qb.color[0] = 0; qb.color[1] = 1;
    conf.push_back(qb);
  }
  int ng = rng.Poisson(meanNg);  // drawn once per event
  for (int j = 0; j < ng; j++) {
    particle g = base.getParticle(GLU_PID);
    g.color[0] = 1; g.color[1] = 1;
    conf.push_back(g);
  }
  for (auto& p : conf) { p.m1 = 1; p.m2 = 2; }
  return conf;
}

void assignColoursSinglet(particle& in1, particle& in2, std::vector<particle>& out, TRandom3& rng)
{
  in1.color[0] = 501; in2.color[1] = 501;   // incoming colour/anticolour pairs annihilate
  in1.color[1] = 502; in2.color[0] = 502;
  bool done = false;
  while (!done) {
    std::vector<int> col, acol;
    for (int i = 0; i < int(out.size()); i++) {
      int id = out[i].pid;
      if (id > 0 && id < 7) col.push_back(i);
      else if (id < 0 && id > -7) acol.push_back(i);
      else if (id == 21) { col.push_back(i); acol.push_back(i); }
    }
    done = true;
    int line = 503;
    while (!col.empty()) {
      int ic = rng.Integer(col.size());
      int ia = rng.Integer(acol.size());
      if (acol[ia] == col[ic]) {
        if (acol.size() == 1) { done = false; break; }
        while (acol[ia] == col[ic]) ia = rng.Integer(acol.size());
      }
      out[col[ic]].color[0] = line;
      out[acol[ia]].color[1] = line;
      col.erase(col.begin() + ic);
      acol.erase(acol.begin() + ia);
      line++;
    }
  }
}

// Colour lines: every colour slot (outgoing quark/gluon colour, incoming gluon anticolour) is paired
// with a random anticolour slot (outgoing antiquark/gluon anticolour, incoming gluon colour); a gluon
// may not be paired with itself. Number of lines = (2 Nf + n_g) - Nf + 2.
void assignColours(particle& in1, particle& in2, std::vector<particle>& out, int Nf, TRandom3& rng)
{
  const int nLine = int(out.size()) - Nf + 2;
  bool done = false;
  while (!done) {
    std::vector<int> col = {-1, -2}, acol = {-1, -2};  // -1/-2 = incoming 1/2
    for (int i = 0; i < int(out.size()); i++) {
      int id = out[i].pid;
      if (id > 0 && id < 7) col.push_back(i);
      else if (id < 0 && id > -7) acol.push_back(i);
      else if (id == 21) { col.push_back(i); acol.push_back(i); }
    }
    done = true;
    int line = 501;
    for (int l = 0; l < nLine; l++) {
      int ic = rng.Integer(col.size());
      int ia = rng.Integer(acol.size());
      if (acol[ia] == col[ic]) {
        if (acol.size() == 1) { done = false; break; }  // only a self-pairing left: restart
        while (acol[ia] == col[ic]) ia = rng.Integer(acol.size());
      }
      if (col[ic] == -1) in1.color[1] = line;
      else if (col[ic] == -2) in2.color[1] = line;
      else out[col[ic]].color[0] = line;
      if (acol[ia] == -1) in1.color[0] = line;
      else if (acol[ia] == -2) in2.color[0] = line;
      else out[acol[ia]].color[1] = line;
      col.erase(col.begin() + ic);
      acol.erase(acol.begin() + ia);
      line++;
    }
  }
}
