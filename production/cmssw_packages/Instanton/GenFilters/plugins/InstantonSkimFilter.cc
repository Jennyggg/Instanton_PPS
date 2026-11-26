// Loose reco-level skim for the instanton ntuple: >= nTrkMin charged PF candidates (pT > trkPtMin, |eta| < trkEtaMax) and at
// least one HF side (|eta| > hfEtaMin) whose most energetic HF PF candidate (pdgId 1, 2) is below hfEmax.
#include "FWCore/Framework/interface/global/EDFilter.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "DataFormats/PatCandidates/interface/PackedCandidate.h"
#include <algorithm>
#include <cmath>
#include <vector>

class InstantonSkimFilter : public edm::global::EDFilter<> {
public:
  explicit InstantonSkimFilter(const edm::ParameterSet& p)
      : token_(consumes<std::vector<pat::PackedCandidate>>(p.getParameter<edm::InputTag>("src"))),
        nTrkMin_(p.getParameter<int>("nTrkMin")), trkPtMin_(p.getParameter<double>("trkPtMin")),
        trkEtaMax_(p.getParameter<double>("trkEtaMax")), hfEtaMin_(p.getParameter<double>("hfEtaMin")),
        hfEmax_(p.getParameter<double>("hfEmax")) {}
  bool filter(edm::StreamID, edm::Event& ev, const edm::EventSetup&) const override {
    edm::Handle<std::vector<pat::PackedCandidate>> h; ev.getByToken(token_, h);
    int ntrk = 0; double emaxM = 0, emaxP = 0;
    for (const auto& c : *h) {
      int a = std::abs(c.pdgId());
      if ((a == 1 || a == 2) && std::abs(c.eta()) > hfEtaMin_) {
        if (c.eta() > 0) emaxP = std::max(emaxP, c.energy()); else emaxM = std::max(emaxM, c.energy());
      } else if (c.charge() != 0 && c.pt() > trkPtMin_ && std::abs(c.eta()) < trkEtaMax_) ntrk++;
    }
    return ntrk >= nTrkMin_ && std::min(emaxM, emaxP) < hfEmax_;
  }
private:
  edm::EDGetTokenT<std::vector<pat::PackedCandidate>> token_;
  int nTrkMin_; double trkPtMin_, trkEtaMax_, hfEtaMin_, hfEmax_;
};
DEFINE_FWK_MODULE(InstantonSkimFilter);
