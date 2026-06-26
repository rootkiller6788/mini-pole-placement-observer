CC = gcc
CFLAGS = -Wall -Wextra -std=c99 -O2 -Iinclude
LDFLAGS = -lm

SRCS = src/matrix.c src/vector.c src/eigen.c src/pole_placement.c \
       src/observer_design.c src/separation_principle.c src/compensator.c
OBJS = $(SRCS:.c=.o)
TEST_SRCS = tests/test_separation.c
TEST_BINS = $(TEST_SRCS:.c=)

EXAMPLE_SRCS = examples/dc_motor_observer.c examples/inverted_pendulum_obs.c \
               examples/separation_verification.c
EXAMPLE_BINS = $(EXAMPLE_SRCS:.c=)

.PHONY: all clean test examples

all: $(OBJS)

test: $(TEST_BINS)
	@for t in $(TEST_BINS); do echo "Running $$t..."; ./$$t && echo "PASS: $$t" || echo "FAIL: $$t"; done

examples: $(EXAMPLE_BINS)
	@for e in $(EXAMPLE_BINS); do echo "Running $$e..."; ./$$e || echo "FAIL: $$e"; done

tests/test_separation: tests/test_separation.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ tests/test_separation.c $(OBJS) $(LDFLAGS)

examples/dc_motor_observer: examples/dc_motor_observer.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ examples/dc_motor_observer.c $(OBJS) $(LDFLAGS)

examples/inverted_pendulum_obs: examples/inverted_pendulum_obs.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ examples/inverted_pendulum_obs.c $(OBJS) $(LDFLAGS)

examples/separation_verification: examples/separation_verification.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ examples/separation_verification.c $(OBJS) $(LDFLAGS)

%.o: %.c
	$(CC) $(CFLAGS) -c -o $@ $<

clean:
	rm -f src/*.o tests/*.o examples/*.o $(TEST_BINS) $(EXAMPLE_BINS)
