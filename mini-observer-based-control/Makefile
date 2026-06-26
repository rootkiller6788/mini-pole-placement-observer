CC = gcc
CFLAGS = -Wall -Wextra -std=c99 -O2 -Iinclude
LDFLAGS = -lm

SRCS = src/observer_control.c \
       src/separation_principle.c \
       src/compensator_equivalent.c \
       src/observer_control_advanced.c

OBJS = $(SRCS:.c=.o)

TEST_SRCS = tests/test_observer_control.c
TEST_BINS = $(TEST_SRCS:.c=)

EXAMPLE_SRCS = examples/ex1_inverted_pendulum_obc.c \
               examples/ex2_dc_motor_obc.c \
               examples/ex3_quadrotor_attitude_obc.c
EXAMPLE_BINS = $(EXAMPLE_SRCS:.c=)

.PHONY: all clean test examples

all: $(OBJS)

test: $(TEST_BINS)
	@for t in $(TEST_BINS); do echo "Running $$t..."; ./$$t && echo "PASS: $$t" || echo "FAIL: $$t"; done

examples: $(EXAMPLE_BINS)
	@for e in $(EXAMPLE_BINS); do echo "Running $$e..."; ./$$e && echo "PASS: $$e" || echo "FAIL: $$e"; done

tests/test_observer_control: tests/test_observer_control.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ tests/test_observer_control.c $(OBJS) $(LDFLAGS)

examples/ex1_inverted_pendulum_obc: examples/ex1_inverted_pendulum_obc.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ examples/ex1_inverted_pendulum_obc.c $(OBJS) $(LDFLAGS)

examples/ex2_dc_motor_obc: examples/ex2_dc_motor_obc.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ examples/ex2_dc_motor_obc.c $(OBJS) $(LDFLAGS)

examples/ex3_quadrotor_attitude_obc: examples/ex3_quadrotor_attitude_obc.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ examples/ex3_quadrotor_attitude_obc.c $(OBJS) $(LDFLAGS)

%.o: %.c
	$(CC) $(CFLAGS) -c -o $@ $<

clean:
	rm -f src/*.o tests/*.o examples/*.o $(TEST_BINS) $(EXAMPLE_BINS)
