CC = gcc
CFLAGS = -Wall -Wextra -std=c99 -O2 -Iinclude
LDFLAGS = -lm

SRCS = src/ro_matrix_utils.c src/state_transform.c src/observer_gain.c \
       src/error_dynamics.c src/reduced_observer.c
OBJS = $(SRCS:.c=.o)
TEST_SRCS = tests/test_reduced_observer.c
TEST_BINS = $(TEST_SRCS:.c=)
EXAMPLE_SRCS = examples/dc_motor_reduced_observer_demo.c \
               examples/inverted_pendulum_reduced_observer_demo.c \
               examples/distillation_column_observer_demo.c
EXAMPLE_BINS = $(EXAMPLE_SRCS:.c=)

.PHONY: all clean test examples

all: $(OBJS)

test: $(TEST_BINS)
	@for t in $(TEST_BINS); do \
		echo "Running $$t..."; \
		./$$t && echo "PASS: $$t" || echo "FAIL: $$t"; \
	done

examples: $(EXAMPLE_BINS)

tests/test_reduced_observer: tests/test_reduced_observer.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ tests/test_reduced_observer.c $(OBJS) $(LDFLAGS)

examples/dc_motor_reduced_observer_demo: examples/dc_motor_reduced_observer_demo.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ examples/dc_motor_reduced_observer_demo.c $(OBJS) $(LDFLAGS)

examples/inverted_pendulum_reduced_observer_demo: examples/inverted_pendulum_reduced_observer_demo.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ examples/inverted_pendulum_reduced_observer_demo.c $(OBJS) $(LDFLAGS)

examples/distillation_column_observer_demo: examples/distillation_column_observer_demo.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ examples/distillation_column_observer_demo.c $(OBJS) $(LDFLAGS)

%.o: %.c
	$(CC) $(CFLAGS) -c -o $@ $<

clean:
	rm -f src/*.o tests/*.o tests/*.exe examples/*.o examples/*.exe $(TEST_BINS) $(EXAMPLE_BINS) *.exe
