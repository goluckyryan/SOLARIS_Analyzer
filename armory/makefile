#---- SolBuilder: .sol -> gen_runXXX.root, Mapping.h compiled in (greatPlan Phase 3)
#
#   make -C armory                        # working/Mapping.h (from SOLARIS_Analysis)
#   make MAPPING=../working/Mapping_old.h
#   make MAPPING=../working/Mapping_old.h OUT=variants/old/SolBuilder   # a variant beside the main binary
#                                         # (`Solaris run --mapping`); its stamp and text file go with it
#
# The stamp file holds the MAPPING path; it is rewritten (and the binary removed) only when MAPPING
# changes, so a switch of mapping file never depends on 1-second timestamp resolution. An edit of the
# same file is caught by the normal prerequisite rule.
# Needs ROOT (root-config) and GSL (gsl-config; libgsl-dev / brew install gsl).
#
#---- libSolMonitor.so: the Monitor engine, compiled once (SolMonitor.cpp; `make -C armory monitor`)
#   `Solaris monitor` loads it and runs working/Monitor.C interpreted: no ACLiC compilation (~30 s) after an
#   edit of Monitor.C, the event loop still at -O3. Rebuilt when any header it includes changes (-MMD).

CXX ?= g++

MAPPING ?= ../working/Mapping.h
ifeq ($(strip $(MAPPING)),)
override MAPPING = ../working/Mapping.h
endif
MAPPING_ABS = $(or $(realpath $(MAPPING)),$(abspath $(MAPPING)))
OUT ?= SolBuilder
OUTDIR = $(patsubst %/,%,$(dir $(OUT)))
ifeq ($(OUT),SolBuilder)
STAMP = .mapping.stamp
MAPTEXT = .mapping_text.inc
else
STAMP = $(OUTDIR)/.mapping.stamp
MAPTEXT = $(OUTDIR)/.mapping_text.inc
endif
_MAPPING_CHECK := $(shell mkdir -p $(OUTDIR); echo "$(MAPPING_ABS)" | cmp -s - $(STAMP) || { echo "$(MAPPING_ABS)" > $(STAMP); rm -f $(OUT); })

#---- the .sol format (Hit.h, SolReader.h): the git submodule SOLARIS_Analysis/SolFormat, shared with
# SOLARIS_DAQ (greatPlan B10; github.com/goluckyryan/SolFormat). Empty after a plain clone: git submodule update --init
SOLFORMAT ?= ../SolFormat

ROOTCFLAGS := $(shell root-config --cflags 2>/dev/null)
ROOTLIBS   := $(shell root-config --libs 2>/dev/null)
GSLCFLAGS  := $(shell gsl-config --cflags 2>/dev/null)
GSLLIBS    := $(shell gsl-config --libs 2>/dev/null)
GIT_HASH   := $(shell git -C .. describe --always --dirty 2>/dev/null || echo unknown)

CXXFLAGS ?= -O2
CXXFLAGS += -Wall -pthread

all: $(OUT) monitor

builder: $(OUT)

#---- the Monitor engine library
MONLIB = libSolMonitor.so
# every inline function into the library, so cling finds them all there (GCC; clang has no such flag)
KEEPINLINE := $(shell $(CXX) --version 2>/dev/null | grep -qi clang || echo -fkeep-inline-functions)

monitor: $(MONLIB)

$(MONLIB): SolMonitor.cpp | check-root
	$(CXX) -O3 -DNDEBUG -fPIC -shared -pthread -w -Wno-psabi $(KEEPINLINE) -MMD -MP -MT $(MONLIB) -MF .libSolMonitor.d \
	  SolMonitor.cpp -o $(MONLIB) $(ROOTCFLAGS) $(ROOTLIBS) -lTreePlayer -lSpectrum

-include .libSolMonitor.d

check-root:
	@test -n "$(ROOTLIBS)" || { echo "root-config not found: set up ROOT first (source thisroot.sh)"; exit 1; }

check-deps:
	@test -n "$(SOLFORMAT)" -a -f "$(SOLFORMAT)/SolReader.h" || { echo "SolFormat/ (in SOLARIS_Analysis) is empty: Hit.h, SolReader.h missing. Run:  git submodule update --init"; exit 1; }
	@test -n "$(ROOTLIBS)" || { echo "root-config not found: set up ROOT first (source thisroot.sh)"; exit 1; }
	@test -n "$(GSLLIBS)" || { echo "gsl-config not found: install GSL (libgsl-dev / brew install gsl)"; exit 1; }
	@test -f "$(MAPPING_ABS)" || { echo "MAPPING=$(MAPPING): no such file"; exit 1; }

# the Mapping.h text as one raw string literal, stored in the output (TMacro "mapping")
$(MAPTEXT): $(MAPPING_ABS) $(STAMP)
	@{ printf 'R"SOLMAP('; cat "$(MAPPING_ABS)"; printf ')SOLMAP"\n'; } > $@

$(OUT): SolBuilder.cpp MappedEvent.h TraceFit.h $(wildcard $(SOLFORMAT)/*.h) $(MAPPING_ABS) $(STAMP) $(MAPTEXT) | check-deps
	$(CXX) $(CXXFLAGS) SolBuilder.cpp -o $(OUT) -I$(SOLFORMAT) -DMAPPING_TEXT='"$(abspath $(MAPTEXT))"' \
	  -DMAPPING_FILE='"$(MAPPING_ABS)"' -DSOLBUILDER_GIT='"$(GIT_HASH)"' \
	  $(ROOTCFLAGS) $(GSLCFLAGS) $(ROOTLIBS) $(GSLLIBS)

clean:
	-rm -f $(OUT) $(STAMP) $(MAPTEXT) $(MONLIB) .libSolMonitor.d

.PHONY: all builder monitor clean check-deps check-root
