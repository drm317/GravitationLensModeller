CC ?= cc
CPPFLAGS += -Iinclude
CFLAGS ?= -O3 -std=c17 -Wall -Wextra -Wpedantic
LDLIBS += -lm

.PHONY: all test clean examples
all: lens b1555

LENSING = src/lens.c src/fermat.c src/point_solver.c src/ray_tracing.c
HEADERS = include/lens.h include/fermat.h include/point_solver.h include/ray_tracing.h

lens: src/main.c src/simulation.c src/simulation.h src/output.c src/output.h
b1555: src/b1555.c src/b1555_model.c src/b1555_fit.c src/b1555_report.c src/b1555.h src/output.c src/output.h
test_lens: tests/test_lens.c
test_point_solver: tests/test_point_solver.c

lens b1555 test_lens test_point_solver: $(LENSING) $(HEADERS)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(LDFLAGS) $(filter %.c,$^) $(LDLIBS) -o $@

test: lens test_lens test_point_solver b1555
	./test_lens
	./test_point_solver
	sh tests/test_cli.sh
	sh tests/test_b1555.sh

examples: lens
	mkdir -p examples/generated
	./lens --prefix examples/generated/quad --time-delay-distance 1000 --fermat-grid 200
	./lens 0 0 .05 1 1 0 0 4 --prefix examples/generated/ring
	./lens .09 .04 .045 1 .7 .08 .04 4 --prefix examples/generated/shear --time-delay-distance 1000 --fermat-grid 200
	./lens .2 0 .05 1 1 0 0 4 --prefix examples/generated/double --time-delay-distance 1000 --fermat-grid 200

clean:
	rm -f lens test_lens test_point_solver b1555
	rm -rf examples/generated

.PHONY: reproduce
reproduce: b1555
	mkdir -p results
	./b1555 results/b1555
