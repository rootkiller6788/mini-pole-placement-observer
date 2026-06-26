# Makefile for mini-pole-placement-mimo
# MIMO Pole Placement: Modern Control Theory (L1-L9)
CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -Iinclude
LDFLAGS = -lm

SRC = src/mimo_pp_utilities.c \
      src/mimo_pp_kronecker.c \
      src/mimo_pp_core.c \
      src/mimo_pp_robust.c \
      src/mimo_pp_eigenstructure.c \
      src/mimo_pp_lyapunov.c \
      src/mimo_pp_lmi.c

OBJ = $(SRC:.c=.o)

TEST_SRC = tests/test_mimo_pp.c

EXAMPLES = examples/example_aircraft.c \
           examples/example_quadrotor.c \
           examples/example_robot_arm.c \
           examples/example_f16.c

.PHONY: all clean test examples

all: $(OBJ)
	@echo "mini-pole-placement-mimo: all objects built ($(words $(OBJ)) files)"

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

test: $(OBJ) $(TEST_SRC)
	$(CC) $(CFLAGS) $(TEST_SRC) $(OBJ) -o tests/test_runner $(LDFLAGS)
	./tests/test_runner

examples: $(OBJ)
	$(CC) $(CFLAGS) examples/example_aircraft.c $(OBJ) -o examples/ex_aircraft $(LDFLAGS)
	$(CC) $(CFLAGS) examples/example_quadrotor.c $(OBJ) -o examples/ex_quadrotor $(LDFLAGS)
	$(CC) $(CFLAGS) examples/example_robot_arm.c $(OBJ) -o examples/ex_robot_arm $(LDFLAGS)
	$(CC) $(CFLAGS) examples/example_f16.c $(OBJ) -o examples/ex_f16 $(LDFLAGS)

clean:
	rm -f src/*.o tests/test_runner examples/ex_aircraft examples/ex_quadrotor examples/ex_robot_arm examples/ex_f16