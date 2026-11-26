// NanoAOD tables of HF calorimeter towers ("HFTower", from CaloTowers, |ieta| >= 29) and HF rechits ("HFRecHit") for a
// tower-level rapidity-gap definition as in the CMS SD-enhanced measurement (arXiv:1806.11245: tower E > 5 GeV, 3 < |eta| < 5).
// Neither collection is in standard AOD/MiniAOD in CMSSW_10_6 (reducedHcalRecHits:hfreco keeps only hits near HF electrons),
// so the producer runs on RECO output where `towerMaker` and `hfreco` were kept explicitly.
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DataFormats/CaloTowers/interface/CaloTowerCollection.h"
#include "DataFormats/HcalRecHit/interface/HcalRecHitCollections.h"
#include "DataFormats/HcalDetId/interface/HcalDetId.h"
#include <memory>
#include <vector>

class HFTowerTableProducer : public edm::global::EDProducer<> {
public:
  explicit HFTowerTableProducer(const edm::ParameterSet& p)
      : towToken_(consumes<CaloTowerCollection>(p.getParameter<edm::InputTag>("towers"))),
        rhToken_(consumes<HFRecHitCollection>(p.getParameter<edm::InputTag>("recHits"))),
        towEmin_(p.getParameter<double>("towerEmin")), rhEmin_(p.getParameter<double>("recHitEmin")) {
    produces<nanoaod::FlatTable>("towers");
    produces<nanoaod::FlatTable>("rechits");
  }
  void produce(edm::StreamID, edm::Event& ev, const edm::EventSetup&) const override {
    std::vector<float> eta, phi, e, em, had; std::vector<int> ieta, iphi;
    edm::Handle<CaloTowerCollection> tow;
    if (ev.getByToken(towToken_, tow) && tow.isValid())
      for (const auto& t : *tow) {
        if (t.ietaAbs() < 29 || t.energy() < towEmin_) continue;
        eta.push_back(t.eta()); phi.push_back(t.phi()); e.push_back(t.energy());
        em.push_back(t.emEnergy()); had.push_back(t.hadEnergy()); ieta.push_back(t.ieta()); iphi.push_back(t.iphi());
      }
    auto tt = std::make_unique<nanoaod::FlatTable>(e.size(), "HFTower", false);
    tt->addColumn<float>("eta", eta, "tower eta", nanoaod::FlatTable::FloatColumn, 12);
    tt->addColumn<float>("phi", phi, "tower phi", nanoaod::FlatTable::FloatColumn, 12);
    tt->addColumn<float>("energy", e, "tower energy [GeV]", nanoaod::FlatTable::FloatColumn, 14);
    tt->addColumn<float>("emEnergy", em, "EM part (long-fibre based) [GeV]", nanoaod::FlatTable::FloatColumn, 14);
    tt->addColumn<float>("hadEnergy", had, "hadronic part [GeV]", nanoaod::FlatTable::FloatColumn, 14);
    tt->addColumn<int>("ieta", ieta, "tower ieta", nanoaod::FlatTable::IntColumn);
    tt->addColumn<int>("iphi", iphi, "tower iphi", nanoaod::FlatTable::IntColumn);
    ev.put(std::move(tt), "towers");

    std::vector<float> re, rt; std::vector<int> rieta, riphi, rdepth, rflags;
    edm::Handle<HFRecHitCollection> rh;
    if (ev.getByToken(rhToken_, rh) && rh.isValid())
      for (const auto& h : *rh) {
        if (h.energy() < rhEmin_) continue;
        HcalDetId id(h.id());
        re.push_back(h.energy()); rt.push_back(h.time()); rieta.push_back(id.ieta()); riphi.push_back(id.iphi());
        rdepth.push_back(id.depth()); rflags.push_back(int(h.flags()));
      }
    auto tr = std::make_unique<nanoaod::FlatTable>(re.size(), "HFRecHit", false);
    tr->addColumn<float>("energy", re, "rechit energy [GeV]", nanoaod::FlatTable::FloatColumn, 14);
    tr->addColumn<float>("time", rt, "rechit time [ns]", nanoaod::FlatTable::FloatColumn, 10);
    tr->addColumn<int>("ieta", rieta, "ieta", nanoaod::FlatTable::IntColumn);
    tr->addColumn<int>("iphi", riphi, "iphi", nanoaod::FlatTable::IntColumn);
    tr->addColumn<int>("depth", rdepth, "depth (1 = long, 2 = short fibre; 3-4 dual-anode)", nanoaod::FlatTable::IntColumn);
    tr->addColumn<int>("flags", rflags, "HcalCaloFlagLabels bits (HFLongShort, HFDigiTime, HFS8S1Ratio, HFPET, ...)",
                       nanoaod::FlatTable::IntColumn);
    ev.put(std::move(tr), "rechits");
  }
private:
  edm::EDGetTokenT<CaloTowerCollection> towToken_;
  edm::EDGetTokenT<HFRecHitCollection> rhToken_;
  double towEmin_, rhEmin_;
};
DEFINE_FWK_MODULE(HFTowerTableProducer);
