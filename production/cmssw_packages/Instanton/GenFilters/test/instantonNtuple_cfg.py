# Flat NanoAOD-format ntuple ("reNano") from MiniAOD for the instanton search in single-diffractive events, 2017H low PU.
# Standard NanoAODv9 has no general track or HF candidate tables, so this config writes them from MiniAOD:
#   Trk      : charged packedPFCandidates, pT > 0.5 GeV, |eta| < 2.5 (all have track details above 0.5 GeV in 2017H MiniAOD)
#   LostTrk  : lostTracks, pT > 0.5 GeV, |eta| < 2.5
#   HFCand   : HF PF candidates (pdgId 1, 2), all
#   Neu      : neutral PF candidates, |eta| < 3, pT > 0.5 GeV
#   HFTower, HFRecHit (option hfTowers=True): HF CaloTowers / rechits with E > 0.5 GeV (tower-level gap, as CMS 2015 SD-enhanced)
#   Event    : bunch crossing, beam spot; PV: primary vertices (InstantonEventTableProducer); HLT bits kept
#   MC only  : GenCh (stable charged, pT > 0.3, |eta| < 2.5), GenFwd (stable visible, 2.8 < |eta| < 5.3),
#              GenHF (charm hadrons, K0S, Lambda from prunedGenParticles)
# Usage: cmsRun instantonNtuple_cfg.py inputFiles=file:a.root[,..] outputFile=out.root isMC=True|False skim=True|False maxEvents=N
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
from PhysicsTools.NanoAOD.common_cff import Var, P3Vars, CandVars

opt = VarParsing("analysis")
opt.register("isMC", False, VarParsing.multiplicity.singleton, VarParsing.varType.bool, "MC input")
opt.register("skim", False, VarParsing.multiplicity.singleton, VarParsing.varType.bool,
             "keep only events with >= 5 tracks (pT>0.5, |eta|<2.4) and one HF side with max candidate energy < 40 GeV")
opt.register("hfTowers", False, VarParsing.multiplicity.singleton, VarParsing.varType.bool,
             "add HFTower / HFRecHit tables (needs towerMaker and hfreco kept in the input, i.e. our MC chain or a RAW re-reco)")
opt.setDefault("outputFile", "instantonNtuple.root")
opt.parseArguments()

process = cms.Process("INSTNANO")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.MessageLogger.cerr.FwkReport.reportEvery = 1000
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(opt.maxEvents))
process.source = cms.Source("PoolSource", fileNames=cms.untracked.vstring(opt.inputFiles))
process.options = cms.untracked.PSet(wantSummary=cms.untracked.bool(False))

def candTable(name, src, cut, doc, variables):
    return cms.EDProducer("SimpleCandidateFlatTableProducer", src=cms.InputTag(src), cut=cms.string(cut), name=cms.string(name),
                          doc=cms.string(doc), singleton=cms.bool(False), extension=cms.bool(False), variables=variables)

trkVars = cms.PSet(
    pt=Var("pt", float, precision=-1), eta=Var("eta", float, precision=12), phi=Var("phi", float, precision=12),
    charge=Var("charge", int), pdgId=Var("pdgId", int),
    dxy=Var("dxy", float, precision=-1, doc="transverse IP w.r.t. the associated PV [cm]"),
    dz=Var("dz", float, precision=-1, doc="longitudinal IP w.r.t. the associated PV [cm]"),
    dxyError=Var("dxyError", float, precision=-1), dzError=Var("dzError", float, precision=-1),
    vx=Var("vx", float, precision=-1, doc="reference point x [cm]"), vy=Var("vy", float, precision=-1), vz=Var("vz", float, precision=-1),
    fromPV=Var("fromPV", int, doc="PV association (0-3)"), pvAssocQuality=Var("pvAssociationQuality", int),
    vertexRef=Var("vertexRef().key()", int, doc="index of the associated PV"),
    highPurity=Var("trackHighPurity", bool), lostInnerHits=Var("lostInnerHits", int),
    nHits=Var("numberOfHits", int), nPixelHits=Var("numberOfPixelHits", int),
)
process.trkTable = candTable("Trk", "packedPFCandidates", "charge != 0 && pt > 0.5 && abs(eta) < 2.5 && hasTrackDetails",
                             "charged PF candidates (tracks)", trkVars)
process.lostTrkTable = candTable("LostTrk", "lostTracks", "charge != 0 && pt > 0.5 && abs(eta) < 2.5 && hasTrackDetails",
                                 "tracks not used as PF candidates", trkVars)
process.hfTable = candTable("HFCand", "packedPFCandidates", "abs(pdgId) == 1 || abs(pdgId) == 2", "HF PF candidates",
    cms.PSet(eta=Var("eta", float, precision=12), phi=Var("phi", float, precision=12), energy=Var("energy", float, precision=14),
             pdgId=Var("pdgId", int, doc="1 = HF hadronic, 2 = HF EM")))
process.neuTable = candTable("Neu", "packedPFCandidates", "charge == 0 && abs(pdgId) > 2 && abs(eta) < 3.0 && pt > 0.5",
                             "neutral PF candidates", cms.PSet(CandVars, energy=Var("energy", float, precision=14)))
process.evTable = cms.EDProducer("InstantonEventTableProducer", beamSpot=cms.InputTag("offlineBeamSpot"),
                                 vertices=cms.InputTag("offlineSlimmedPrimaryVertices"),
                                 pileup=cms.InputTag("slimmedAddPileupInfo"))
tables = [process.trkTable, process.lostTrkTable, process.hfTable, process.neuTable, process.evTable]
if opt.hfTowers:
    process.hfTowerTable = cms.EDProducer("HFTowerTableProducer", towers=cms.InputTag("towerMaker"), recHits=cms.InputTag("hfreco"),
                                          towerEmin=cms.double(0.5), recHitEmin=cms.double(0.5))
    tables.append(process.hfTowerTable)
if opt.isMC:
    genVars = cms.PSet(CandVars, energy=Var("energy", float, precision=14))
    process.genChTable = candTable("GenCh", "packedGenParticles", "charge != 0 && pt > 0.3 && abs(eta) < 2.5", "stable charged gen", genVars)
    process.genFwdTable = candTable("GenFwd", "packedGenParticles",
        "abs(eta) > 2.8 && abs(eta) < 5.3 && abs(pdgId) != 12 && abs(pdgId) != 14 && abs(pdgId) != 16", "stable visible gen, forward", genVars)
    process.genHFTable = candTable("GenHF", "prunedGenParticles",
        "(abs(pdgId) > 400 && abs(pdgId) < 500) || (abs(pdgId) > 4000 && abs(pdgId) < 5000) || abs(pdgId) == 310 || abs(pdgId) == 3122",
        "charm hadrons, K0S, Lambda", cms.PSet(CandVars, vx=Var("vx", float), vy=Var("vy", float), vz=Var("vz", float)))
    tables += [process.genChTable, process.genFwdTable, process.genHFTable]
process.tablesTask = cms.Task(*tables)
process.out = cms.OutputModule("NanoAODOutputModule", fileName=cms.untracked.string(opt.outputFile),
    outputCommands=cms.untracked.vstring("drop *", "keep nanoaodFlatTable_*Table_*_*", "keep nanoaodFlatTable_evTable_*_*", "keep nanoaodFlatTable_hfTowerTable_*_*", "keep edmTriggerResults_*_*_HLT"),
    compressionLevel=cms.untracked.int32(9), compressionAlgorithm=cms.untracked.string("LZMA"))
if opt.skim:
    process.skim = cms.EDFilter("InstantonSkimFilter", src=cms.InputTag("packedPFCandidates"),
                                nTrkMin=cms.int32(5), trkPtMin=cms.double(0.5), trkEtaMax=cms.double(2.4),
                                hfEtaMin=cms.double(2.9), hfEmax=cms.double(40.0))
    process.skimPath = cms.Path(process.skim)
    process.out.SelectEvents = cms.untracked.PSet(SelectEvents=cms.vstring("skimPath"))
process.end = cms.EndPath(process.out, process.tablesTask)
