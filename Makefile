CC     ?= cc
CFLAGS ?= -O2 -std=c99 -Wall -Wextra -pedantic

all: test_exhaustive

test_exhaustive: tests/test_exhaustive.c src/sqrt_int.c src/sqrt_int.h
	$(CC) $(CFLAGS) -o $@ tests/test_exhaustive.c src/sqrt_int.c -lm

test: test_exhaustive
	./test_exhaustive

test-all: test_exhaustive
	./test_exhaustive --all

clean:
	rm -f test_exhaustive

.PHONY: all test test-all clean
