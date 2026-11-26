# Build after "source setup.sh" (LCG_106 view: gcc 13, ROOT, LHAPDF 6.5, Pythia 8.312, HepMC 2.06.11).
# Targets needed for the PPS-region signal chain (README.md): generator, standalone hadronisation checks, HepMC hadronisation,
# pi+ stand-in MPI calibration, Pomeron / pion gluon-density tables.
CXX      ?= g++
CXXFLAGS := -O2 -Wall -Wno-sign-compare $(shell root-config --cflags) $(shell lhapdf-config --cflags) -I$(shell pythia8-config --includedir)
LIBS     := $(shell root-config --libs) $(shell lhapdf-config --libs) $(shell pythia8-config --libs) -ldl
HEPMC2   := /cvmfs/sft.cern.ch/lcg/releases/HepMC/2.06.11-d5a39/x86_64-el9-gcc13-opt

SRCS := $(wildcard src/*.cc)

all: InstantonGenSD test/pythiaCheck test/hadronizeHepMC validation/mpi/piCal validation/reggeon/gtab2

InstantonGenSD: $(SRCS) $(wildcard include/*.h)
	$(CXX) $(CXXFLAGS) $(SRCS) -o $@ $(LIBS)

test/pythiaCheck: test/pythiaCheck.cc test/CentralObs.h
	$(CXX) $(CXXFLAGS) $< -o $@ $(LIBS)

test/hadronizeHepMC: test/hadronizeHepMC.cc
	$(CXX) $(CXXFLAGS) -I$(HEPMC2)/include $< -o $@ $(LIBS) -L$(HEPMC2)/lib -Wl,-rpath,$(HEPMC2)/lib -lHepMC

validation/mpi/piCal: validation/mpi/piCal.cc test/CentralObs.h
	$(CXX) $(CXXFLAGS) -Itest $< -o $@ $(LIBS)

validation/reggeon/gtab2: validation/reggeon/gtab2.cc
	$(CXX) $(CXXFLAGS) $< -o $@ $(LIBS)

clean:
	rm -f InstantonGenSD test/pythiaCheck test/hadronizeHepMC validation/mpi/piCal validation/reggeon/gtab2

.PHONY: all clean
