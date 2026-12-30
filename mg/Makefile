PYTHON ?= python3
CXX ?= c++
PYINC := $(shell $(PYTHON) -c 'import sysconfig; print(sysconfig.get_path("include"))')
PREFIX ?= $(shell $(PYTHON) -c 'import sys; print(sys.prefix)')
EXT := $(shell $(PYTHON) -c 'import sysconfig; print(sysconfig.get_config_var("EXT_SUFFIX"))')
CXXFLAGS ?= -O3
ifeq ($(shell uname),Darwin)
SOFLAGS := -bundle -undefined dynamic_lookup
else
SOFLAGS := -shared
endif

_leaf$(EXT): native.cpp junctions.hpp
	$(CXX) $(CPPFLAGS) -I$(PYINC) -I$(PREFIX)/include $(CXXFLAGS) -std=c++11 -fPIC -ffp-contract=off -fno-fast-math $(SOFLAGS) $< $(LDFLAGS) -L$(PREFIX)/lib -Wl,-rpath,$(PREFIX)/lib -ldeflate -lz -o $@
