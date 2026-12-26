CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror
LDLIBS  += -lm
PYTHON  ?= python3

MODEL   := src/lotka.c
HEADERS := src/lotka.h

.PHONY: all test check clean
all: test_lotka

test_lotka: $(MODEL) tests/test_lotka.c $(HEADERS) tests/check.h
	$(CC) $(CFLAGS) -o $@ $(MODEL) tests/test_lotka.c $(LDLIBS)

# Unit tests of the models against theory.
test: test_lotka
	./test_lotka

# Build and tests.
check: all test

clean:
	rm -f test_lotka theory_figs
