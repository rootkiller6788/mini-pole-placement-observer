# Makefile for mini-pole-placement-siso
# Pole Placement and Observer Design for SISO Systems

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
CFLAGS  += -Iinclude

SRCDIR   = src
INCDIR   = include
TESTDIR  = tests
EXAMDIR  = examples

SRC      = $(wildcard $(SRCDIR)/*.c)
OBJ      = $(SRC:.c=.o)

# Test targets
TEST_SRC = $(wildcard $(TESTDIR)/*.c)
TEST_BIN = $(TEST_SRC:.c=.exe)

# Example targets
EXAM_SRC = $(wildcard $(EXAMDIR)/*.c)
EXAM_BIN = $(EXAM_SRC:.c=.exe)

.PHONY: all clean test examples check

all: libpoleplacement.a

libpoleplacement.a: $(OBJ)
	$(AR) rcs $@ $^

$(SRCDIR)/%.o: $(SRCDIR)/%.c $(INCDIR)/*.h
	$(CC) $(CFLAGS) -c $< -o $@

test: libpoleplacement.a $(TEST_BIN)
	@echo "=== Running Tests ==="
	@for t in $(TEST_BIN); do echo "--- $$(basename $$t) ---"; ./$$t || exit 1; done
	@echo "=== All Tests Passed ==="

examples: libpoleplacement.a $(EXAM_BIN)

$(TESTDIR)/%.exe: $(TESTDIR)/%.c libpoleplacement.a
	$(CC) $(CFLAGS) $< -L. -lpoleplacement -lm -o $@

$(EXAMDIR)/%.exe: $(EXAMDIR)/%.c libpoleplacement.a
	$(CC) $(CFLAGS) $< -L. -lpoleplacement -lm -o $@

check: test
	@echo "=== Compilation & Tests: OK ==="

clean:
	rm -f $(SRCDIR)/*.o
	rm -f libpoleplacement.a
	rm -f $(TESTDIR)/*.exe
	rm -f $(EXAMDIR)/*.exe
	rm -f *.exe

# Quick compile check without tests
quick: libpoleplacement.a
	@echo "=== Compilation OK ==="

help:
	@echo "Targets:"
	@echo "  all       - Build static library"
	@echo "  test      - Build and run all tests"
	@echo "  examples  - Build all examples"
	@echo "  check     - test + final status"
	@echo "  quick     - Compile check only"
	@echo "  clean     - Remove build artifacts"

