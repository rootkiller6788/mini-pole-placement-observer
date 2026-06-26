CC = gcc
CFLAGS = -Wall -Wextra -std=c99 -O2 -Iinclude
LDFLAGS = -lm

SRCS = src/matrix_utils.c src/full_order_observer.c src/observer_gain.c \
       src/error_dynamics.c src/observer_simulation.c src/observer_robustness.c \
       src/observer_bandwidth.c
OBJS = $(SRCS:.c=.o)

TEST_SRCS = tests/test_full_observer.c tests/test_observer_gain.c \
            tests/test_error_dynamics.c
TEST_BINS = $(TEST_SRCS:.c=)

EXAMPLE_SRCS = examples/example_dc_motor_observer.c \
               examples/example_double_integrator.c \
               examples/example_flexible_beam.c
EXAMPLE_BINS = $(EXAMPLE_SRCS:.c=)

.PHONY: all clean test examples

all: $(OBJS)

test: $(TEST_BINS)
	@for t in $(TEST_BINS); do echo "Running $$t..."; ./$$t && echo "PASS: $$t" || echo "FAIL: $$t"; done

examples: $(EXAMPLE_BINS)
	@for e in $(EXAMPLE_BINS); do echo "Running $$e..."; ./$$e || echo "FAIL: $$e"; done

tests/test_full_observer: tests/test_full_observer.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ tests/test_full_observer.c $(OBJS) $(LDFLAGS)

tests/test_observer_gain: tests/test_observer_gain.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ tests/test_observer_gain.c $(OBJS) $(LDFLAGS)

tests/test_error_dynamics: tests/test_error_dynamics.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ tests/test_error_dynamics.c $(OBJS) $(LDFLAGS)

examples/example_dc_motor_observer: examples/example_dc_motor_observer.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ examples/example_dc_motor_observer.c $(OBJS) $(LDFLAGS)

examples/example_double_integrator: examples/example_double_integrator.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ examples/example_double_integrator.c $(OBJS) $(LDFLAGS)

examples/example_flexible_beam: examples/example_flexible_beam.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ examples/example_flexible_beam.c $(OBJS) $(LDFLAGS)

%.o: %.c
	$(CC) $(CFLAGS) -c -o $@ $<

clean:
	rm -f src/*.o tests/*.o examples/*.o $(TEST_BINS) $(EXAMPLE_BINS)
