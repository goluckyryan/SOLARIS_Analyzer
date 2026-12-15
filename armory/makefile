#---- SolBuilder: .sol -> gen_runXXX.root, Mapping.h compiled in (greatPlan Phase 3)
#
#   make -C armory                        # working/Mapping.h (from SOLARIS_Analysis)
#   make MAPPING=../working/Mapping_old.h
#
# The stamp file holds the MAPPING path; it is rewritten (and the binary removed) only when MAPPING
# changes, so a switch of mapping file never depends on 1-second timestamp resolution. An edit of the
# same file is caught by the normal prerequisite rule.
# Needs ROOT (root-config) and GSL (gsl-config; libgsl-dev / brew install gsl).

CXX ?= g++

MAPPING ?= ../working/Mapping.h
ifeq ($(strip $(MAPPING)),)
override MAPPING = ../working/Mapping.h
endif
MAPPING_ABS = $(or $(realpath $(MAPPING)),$(abspath $(MAPPING)))
STAMP = .mapping.stamp
_MAPPING_CHECK := $(shell echo "$(MAPPING_ABS)" | cmp -s - $(STAMP) || { echo "$(MAPPING_ABS)" > $(STAMP); rm -f SolBuilder; })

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

all: SolBuilder

check-deps:
	@test -n "$(SOLFORMAT)" -a -f "$(SOLFORMAT)/SolReader.h" || { echo "SolFormat/ (in SOLARIS_Analysis) is empty: Hit.h, SolReader.h missing. Run:  git submodule update --init"; exit 1; }
	@test -n "$(ROOTLIBS)" || { echo "root-config not found: set up ROOT first (source thisroot.sh)"; exit 1; }
	@test -n "$(GSLLIBS)" || { echo "gsl-config not found: install GSL (libgsl-dev / brew install gsl)"; exit 1; }
	@test -f "$(MAPPING_ABS)" || { echo "MAPPING=$(MAPPING): no such file"; exit 1; }

# the Mapping.h text as one raw string literal, stored in the output (TMacro "mapping")
.mapping_text.inc: $(MAPPING_ABS) $(STAMP)
	@{ printf 'R"SOLMAP('; cat "$(MAPPING_ABS)"; printf ')SOLMAP"\n'; } > $@

SolBuilder: SolBuilder.cpp MappedEvent.h TraceFit.h $(wildcard $(SOLFORMAT)/*.h) $(MAPPING_ABS) $(STAMP) .mapping_text.inc | check-deps
	$(CXX) $(CXXFLAGS) SolBuilder.cpp -o SolBuilder -I$(SOLFORMAT) \
	  -DMAPPING_FILE='"$(MAPPING_ABS)"' -DSOLBUILDER_GIT='"$(GIT_HASH)"' \
	  $(ROOTCFLAGS) $(GSLCFLAGS) $(ROOTLIBS) $(GSLLIBS)

clean:
	-rm -f SolBuilder $(STAMP) .mapping_text.inc

.PHONY: all clean check-deps
