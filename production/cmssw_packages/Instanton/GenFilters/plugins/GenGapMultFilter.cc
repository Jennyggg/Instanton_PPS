// Generator-level filter: >= nChMin stable charged particles with pT > chPtMin, |eta| < chEtaMax, and at least one side
// (eta in [hfEtaMin, hfEtaMax] or [-hfEtaMax, -hfEtaMin]) without a visible stable particle of energy > hfEmax.
#include "FWCore/Framework/interface/global/EDFilter.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "SimDataFormats/GeneratorProducts/interface/HepMCProduct.h"
#include "HepPDT/ParticleID.hh"
#include <cmath>

class GenGapMultFilter : public edm::global::EDFilter<> {
public:
  explicit GenGapMultFilter(const edm::ParameterSet& p)
      : token_(consumes<edm::HepMCProduct>(p.getParameter<edm::InputTag>("src"))),
        nChMin_(p.getParameter<int>("nChMin")), chPtMin_(p.getParameter<double>("chPtMin")),
        chEtaMax_(p.getParameter<double>("chEtaMax")), hfEtaMin_(p.getParameter<double>("hfEtaMin")),
        hfEtaMax_(p.getParameter<double>("hfEtaMax")), hfEmax_(p.getParameter<double>("hfEmax")) {}
  bool filter(edm::StreamID, edm::Event& ev, const edm::EventSetup&) const override {
    edm::Handle<edm::HepMCProduct> h;
    ev.getByToken(token_, h);
    const HepMC::GenEvent* g = h->GetEvent();
    int nch = 0; bool actMinus = false, actPlus = false;
    for (auto it = g->particles_begin(); it != g->particles_end(); ++it) {
      const HepMC::GenParticle* p = *it;
      if (p->status() != 1) continue;
      int a = std::abs(p->pdg_id());
      if (a == 12 || a == 14 || a == 16) continue;
      const auto& m = p->momentum();
      double pt = m.perp(), eta = (pt > 0 ? m.eta() : (m.pz() > 0 ? 99. : -99.));
      if (HepPDT::ParticleID(p->pdg_id()).threeCharge() != 0 && pt > chPtMin_ && std::abs(eta) < chEtaMax_) nch++;
      if (m.e() > hfEmax_) {
        if (eta > hfEtaMin_ && eta < hfEtaMax_) actPlus = true;
        if (eta < -hfEtaMin_ && eta > -hfEtaMax_) actMinus = true;
      }
    }
    return nch >= nChMin_ && !(actMinus && actPlus);
  }
private:
  edm::EDGetTokenT<edm::HepMCProduct> token_;
  int nChMin_; double chPtMin_, chEtaMax_, hfEtaMin_, hfEtaMax_, hfEmax_;
};
DEFINE_FWK_MODULE(GenGapMultFilter);
