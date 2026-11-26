# Customisation for GEN,SIM from externally hadronised events (HepMC2 IO_GenEvent, e.g. InstantonGenSD/test/hadronizeHepMC
# with Pythia 8.3): replaces the source by MCFileSource (products "source:generator": HepMCProduct and GenEventInfoProduct),
# removes the generator module and points every InputTag that referred to "generator" (e.g. VtxSmeared "generator:unsmeared")
# to "source:generator". (An EDAlias to source products is not supported.)
# Use with cmsDriver: --filein file:events.hepmc --customise Instanton/GenFilters/externalHepMC.customiseExternalHepMC
import FWCore.ParameterSet.Config as cms

def _retag(pset):
    for name in pset.parameterNames_():
        p = getattr(pset, name)
        if isinstance(p, cms.InputTag) and p.getModuleLabel() == "generator":
            new = cms.InputTag("source", "generator") if p.isTracked() else cms.untracked.InputTag("source", "generator")
            setattr(pset, name, new)
        elif isinstance(p, cms.VInputTag):
            def lab(t): return t.getModuleLabel() if isinstance(t, cms.InputTag) else str(t).split(":")[0]
            if any(lab(t) == "generator" for t in p):
                new = cms.VInputTag(*[cms.InputTag("source", "generator") if lab(t) == "generator" else t for t in p])
                setattr(pset, name, new if p.isTracked() else cms.untracked(new))
        elif isinstance(p, cms.PSet):
            _retag(p)
        elif isinstance(p, cms.VPSet):
            for x in p: _retag(x)

def customiseExternalHepMC(process):
    files = process.source.fileNames
    process.source = cms.Source("MCFileSource", fileNames=files,
                                firstLuminosityBlockForEachRun=cms.untracked.VLuminosityBlockID())
    if hasattr(process, "generator"):
        if hasattr(process, "ProductionFilterSequence"):
            process.ProductionFilterSequence.remove(process.generator)
        del process.generator
    for coll in (process.producers_(), process.filters_(), process.analyzers_(), process.outputModules_()):
        for label, mod in coll.items():
            _retag(mod)
    return process
