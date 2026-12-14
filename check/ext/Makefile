CXX ?= c++
CXXFLAGS ?= -std=c++20 -O3 -Wall -Wextra -pedantic

.PHONY: test
test: check
	./check
check: check.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<
