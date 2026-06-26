# Makefile for mini-luenberger-observer
# Luenberger State Observer Theory
# L1-L9: Complete engineering implementation

CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -Iinclude
LDFLAGS = -lm

SRC = src/luenberger_observer.c \
      src/observer_error_dynamics.c \
      src/observer_gain_design.c \
      src/observer_discrete.c \
      src/observer_applications.c

OBJ = $(SRC:.c=.o)

TEST_SRC = tests/test_observer.c
EX_SRC  = examples/ex_first_order_observer.c \
          examples/ex_dc_motor_observer.c \
          examples/ex_inverted_pendulum_observer.c

.PHONY: all clean test examples

all: $(OBJ)
	@echo "mini-luenberger-observer: all objects built ($(words $(OBJ)) files)"

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

test: $(OBJ) $(TEST_SRC)
	$(CC) $(CFLAGS) $(TEST_SRC) $(OBJ) -o tests/test_runner $(LDFLAGS)
	./tests/test_runner

examples: $(OBJ)
	$(CC) $(CFLAGS) examples/ex_first_order_observer.c $(OBJ) -o examples/ex_first_order_observer $(LDFLAGS)
	$(CC) $(CFLAGS) examples/ex_dc_motor_observer.c $(OBJ) -o examples/ex_dc_motor_observer $(LDFLAGS)
	$(CC) $(CFLAGS) examples/ex_inverted_pendulum_observer.c $(OBJ) -o examples/ex_inverted_pendulum_observer $(LDFLAGS)

clean:
	rm -f src/*.o tests/test_runner examples/ex_first_order_observer examples/ex_dc_motor_observer examples/ex_inverted_pendulum_observer
