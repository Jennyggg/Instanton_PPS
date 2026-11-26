# Python 2 (CMSSW_10_6 FWLite). Measured PPS proton spectrum in 2017H low-PU ZeroBias data, input to the relative PPS acceptance
# (acc_pps.py). Reads ctppsProtons (singleRP, multiRP) in COLLIDING bunch crossings of a UL ZeroBias MiniAOD file and saves, per
# reconstructed proton with a valid fit: (xi, t [multiRP only, else 0], arm), arm 0 = pz > 0 (+z), arm 1 = pz < 0 (-z).
# Usage (inside cmssw-el7 with CMSSW_10_6_30_patch1 environment):
#   python pps_proton_spectrum_fwlite.py <MiniAOD file or xrootd URL> <colliding_bx.txt> <outdir>
# Outputs <outdir>/pps_singleRP.npy, <outdir>/pps_multiRP.npy and prints the number of colliding crossings read (needed as NCROSS).
import sys, numpy as np, ROOT
from DataFormats.FWLite import Events, Handle
inp, bxfile, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
coll = set(int(l.split()[0]) for l in open(bxfile) if l.strip() and not l.startswith("#"))
ev = Events(inp)
h = dict((k, Handle("std::vector<reco::ForwardProton>")) for k in ("singleRP", "multiRP"))
out = dict((k, []) for k in h); ncross = 0
for e in ev:
    if e.eventAuxiliary().bunchCrossing() not in coll: continue
    ncross += 1
    for k, hh in h.items():
        e.getByLabel(("ctppsProtons", k), hh)
        for p in hh.product():
            if p.validFit(): out[k].append((p.xi(), p.t() if k == "multiRP" else 0.0, 0 if p.pz() > 0 else 1))
for k, v in out.items():
    np.save("%s/pps_%s.npy" % (outdir, k), np.array(v))
    print("%s: %d protons" % (k, len(v)))
print("colliding crossings read: %d" % ncross)
