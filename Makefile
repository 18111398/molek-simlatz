CXX ?= g++
CXXFLAGS ?= -O2 -std=c++23
LDFLAGS ?= -s

HEADERS = $(wildcard *.hpp)

.PHONY: all clean debug

molek-simlatz: main.cpp sim.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) main.cpp sim.cpp -o $@

molek-traz: main_trace.cpp sim.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) main_trace.cpp sim.cpp -o $@

libmoleksimlatz.so: moleksimlatz.cpp sim.cpp moleksimlatz.h $(HEADERS)
	$(CXX) $(CXXFLAGS) -fPIC -shared moleksimlatz.cpp sim.cpp -o $@

all: molek-simlatz molek-traz libmoleksimlatz.so

clean:
	rm -f molek-simlatz molek-traz libmoleksimlatz.so

debug: LDFLAGS = -g
debug: molek-simlatz
