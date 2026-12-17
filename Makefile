# greefter Makefile
# Requires: a C++14 compiler, GSL, Armadillo (with BLAS/LAPACK).
# Override paths if needed, e.g.  make PREFIX=/usr/local   or   make PREFIX=$HOME/.local
#   macOS (Homebrew):  brew install gsl armadillo
#   Debian/Ubuntu:     apt install libgsl-dev libarmadillo-dev

CXX      ?= g++
PREFIX   ?= $(shell brew --prefix 2>/dev/null || echo /usr)
CXXFLAGS ?= -std=c++14 -O3
CPPFLAGS += -I. -I$(PREFIX)/include
LDFLAGS  += -L$(PREFIX)/lib
LDLIBS   += -lgsl -lgslcblas -larmadillo

OBJ  = greefter.o greens.o capture.o inelastic.o phonons.o racah_algebra.o
DEPS = greefter.h structs.h declarations.h selfe.h complex_functions.H cwfcomp.H cwfcomp.cpp test_rec_rel.cpp

greefter: $(OBJ)
	$(CXX) $(CXXFLAGS) -o $@ $(OBJ) $(LDFLAGS) $(LDLIBS)

%.o: %.cpp $(DEPS)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -c $<

clean:
	rm -f *.o greefter

.PHONY: clean
