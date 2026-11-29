CXX ?= c++
CXXFLAGS ?= -O2 -Wall -Wextra -Wpedantic
LDLIBS += -lgmpxx -lgmp -lcrypto

BINARY := ../bin/drnas-mathphy
SOURCES := main.cpp exact.cpp search.cpp audit.cpp shear.cpp weyl_search.cpp weyl_audit.cpp

.PHONY: all test
all: $(BINARY)

$(BINARY): $(SOURCES) exact.hpp weyl_basis.hpp Makefile
	mkdir -p $(@D)
	@set -eu; tmp=$$(mktemp "$@.XXXXXX"); \
	  trap 'rm -f "$$tmp"' EXIT; \
	  $(CXX) -std=c++20 $(CPPFLAGS) $(CXXFLAGS) $(SOURCES) $(LDFLAGS) $(LDLIBS) -o "$$tmp"; \
	  chmod 755 "$$tmp"; mv -f "$$tmp" "$@"

test: $(BINARY)
	python3 test_mathphy.py
