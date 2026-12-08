CC = gcc-16
CFLAGS = -O2 -Wall
LDLIBS = -lm

all: mc_serial mc_omp

mc_serial: src/mc_serial.c src/rng.c src/bs.c
	$(CC) $(CFLAGS) -o $@ src/mc_serial.c $(LDLIBS)

mc_omp: src/mc_omp.c src/rng.c src/bs.c
	$(CC) $(CFLAGS) -fopenmp -o $@ src/mc_omp.c $(LDLIBS)

test:
	CC=$(CC) bash tests/test_identical.sh
	CC=$(CC) bash tests/test_statistical.sh

clean:
	rm -f mc_serial mc_omp

.PHONY: all test clean