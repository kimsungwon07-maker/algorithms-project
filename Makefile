CC ?= cc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra -Wpedantic
CPPFLAGS += -Iinclude
LDLIBS += -lm
CORE = src/trapezoidal.c src/simpson.c src/monte_carlo.c src/functions.c
.PHONY: all test run clean
all: build/benchmark
build/benchmark: src/benchmark.c $(CORE) include/integration.h
	mkdir -p build
	$(CC) $(CPPFLAGS) $(CFLAGS) src/benchmark.c $(CORE) $(LDLIBS) -o $@
build/test_integration: tests/test_integration.c $(CORE) include/integration.h
	mkdir -p build
	$(CC) $(CPPFLAGS) $(CFLAGS) tests/test_integration.c $(CORE) $(LDLIBS) -o $@
test: build/test_integration
	./build/test_integration
run: build/benchmark
	mkdir -p results
	./build/benchmark results/benchmark.csv
clean:
	rm -rf build
