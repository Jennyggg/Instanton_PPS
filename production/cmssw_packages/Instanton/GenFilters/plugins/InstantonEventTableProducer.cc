// NanoAOD tables for the instanton ntuple: singleton "Event" (bunch crossing, beam spot) and "PV" (primary vertices).
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DataFormats/BeamSpot/interface/BeamSpot.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "SimDataFormats/PileupSummaryInfo/interface/PileupSummaryInfo.h"
#include <memory>
#include <vector>

class InstantonEventTableProducer : public edm::global::EDProducer<> {
public:
  explicit InstantonEventTableProducer(const edm::ParameterSet& p)
      : bsToken_(consumes<reco::BeamSpot>(p.getParameter<edm::InputTag>("beamSpot"))),
        pvToken_(consumes<std::vector<reco::Vertex>>(p.getParameter<edm::InputTag>("vertices"))),
        puToken_(consumes<std::vector<PileupSummaryInfo>>(p.getParameter<edm::InputTag>("pileup"))) {
    produces<nanoaod::FlatTable>("event");
    produces<nanoaod::FlatTable>("pv");
  }
  void produce(edm::StreamID, edm::Event& ev, const edm::EventSetup&) const override {
    edm::Handle<reco::BeamSpot> bs; ev.getByToken(bsToken_, bs);
    auto te = std::make_unique<nanoaod::FlatTable>(1, "Event", true);
    te->addColumnValue<int>("bunchCrossing", ev.bunchCrossing(), "LHC bunch crossing number", nanoaod::FlatTable::IntColumn);
    te->addColumnValue<float>("BS_x", bs->x0(), "beam spot x [cm]", nanoaod::FlatTable::FloatColumn);
    te->addColumnValue<float>("BS_y", bs->y0(), "beam spot y [cm]", nanoaod::FlatTable::FloatColumn);
    te->addColumnValue<float>("BS_z", bs->z0(), "beam spot z [cm]", nanoaod::FlatTable::FloatColumn);
    te->addColumnValue<float>("BS_widthX", bs->BeamWidthX(), "beam width x [cm]", nanoaod::FlatTable::FloatColumn);
    te->addColumnValue<float>("BS_widthY", bs->BeamWidthY(), "beam width y [cm]", nanoaod::FlatTable::FloatColumn);
    te->addColumnValue<float>("BS_sigmaZ", bs->sigmaZ(), "beam length [cm]", nanoaod::FlatTable::FloatColumn);
    edm::Handle<std::vector<PileupSummaryInfo>> pu;
    int nPU = -1; float nTrue = -1;
    if (!ev.isRealData() && ev.getByToken(puToken_, pu) && pu.isValid())
      for (const auto& x : *pu) if (x.getBunchCrossing() == 0) { nPU = x.getPU_NumInteractions(); nTrue = x.getTrueNumInteractions(); }
    te->addColumnValue<int>("nPU", nPU, "MC: number of pileup interactions in BX 0 (-1 in data)", nanoaod::FlatTable::IntColumn);
    te->addColumnValue<float>("nTrueInt", nTrue, "MC: true mean number of interactions (-1 in data)", nanoaod::FlatTable::FloatColumn);
    ev.put(std::move(te), "event");
    edm::Handle<std::vector<reco::Vertex>> pv; ev.getByToken(pvToken_, pv);
    std::vector<float> x, y, z, ndof, chi2; std::vector<int> fake;
    for (const auto& v : *pv) { x.push_back(v.x()); y.push_back(v.y()); z.push_back(v.z()); ndof.push_back(v.ndof());
                                chi2.push_back(v.chi2()); fake.push_back(v.isFake()); }
    auto tp = std::make_unique<nanoaod::FlatTable>(x.size(), "PV", false);
    tp->addColumn<float>("x", x, "PV x [cm]", nanoaod::FlatTable::FloatColumn);
    tp->addColumn<float>("y", y, "PV y [cm]", nanoaod::FlatTable::FloatColumn);
    tp->addColumn<float>("z", z, "PV z [cm]", nanoaod::FlatTable::FloatColumn);
    tp->addColumn<float>("ndof", ndof, "PV ndof", nanoaod::FlatTable::FloatColumn);
    tp->addColumn<float>("chi2", chi2, "PV chi2", nanoaod::FlatTable::FloatColumn);
    tp->addColumn<int>("isFake", fake, "fake (beam-spot) vertex", nanoaod::FlatTable::IntColumn);
    ev.put(std::move(tp), "pv");
  }
private:
  edm::EDGetTokenT<reco::BeamSpot> bsToken_;
  edm::EDGetTokenT<std::vector<reco::Vertex>> pvToken_;
  edm::EDGetTokenT<std::vector<PileupSummaryInfo>> puToken_;
};
DEFINE_FWK_MODULE(InstantonEventTableProducer);
