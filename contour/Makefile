CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wno-sign-compare -Wno-unused-variable -Wno-self-assign -Wno-nontrivial-memcall
contour: contour.cpp contour.hpp $(wildcard upmr/*)
	$(CXX) $(CXXFLAGS) -o contour contour.cpp
test: contour
	python3 tests/quadrature.py
	python3 tests/run_tests.py
clean:
	rm -f contour
.PHONY: test clean
