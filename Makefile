# Makefile for Payne-Hanek argument reduction library
#
# Targets:
#   all       - Build library and tests
#   test      - Run test suite
#   clean     - Remove build artifacts
#   generate  - Regenerate the 2/pi constant table

CC = gcc
CFLAGS = -Wall -Wextra -O2 -std=c99
LDFLAGS = -lm

# Source files
SRCS = rem_pio2.c rem_pio2f.c
OBJS = $(SRCS:.c=.o)
HEADERS = rem_pio2.h rem_pio2_common.h two_over_pi.h

# Library
LIB = librem_pio2.a

# Test program
TEST_SRC = test_rem_pio2.c
TEST_BIN = test_rem_pio2

.PHONY: all test clean generate

all: $(LIB) $(TEST_BIN)

# Build static library
$(LIB): $(OBJS)
	$(AR) rcs $@ $^

# Compile object files
%.o: %.c $(HEADERS)
	$(CC) $(CFLAGS) -c $< -o $@

# Build test program
$(TEST_BIN): $(TEST_SRC) $(LIB) $(HEADERS)
	$(CC) $(CFLAGS) $< -L. -lrem_pio2 $(LDFLAGS) -o $@

# Run tests
test: $(TEST_BIN)
	./$(TEST_BIN)

# Regenerate constant table
generate: generate_table.py
	python3 generate_table.py > two_over_pi.h
	@echo "Generated two_over_pi.h"

# Verify the generated table
verify: generate_table.py
	python3 generate_table.py --verify

# Clean build artifacts
clean:
	rm -f $(OBJS) $(LIB) $(TEST_BIN)

# Debug build
debug: CFLAGS += -g -O0 -DDEBUG
debug: clean all

# Optimized build
release: CFLAGS += -O3 -DNDEBUG -march=native
release: clean all

# Install (to /usr/local by default)
PREFIX ?= /usr/local
install: $(LIB) rem_pio2.h
	install -d $(PREFIX)/lib $(PREFIX)/include
	install -m 644 $(LIB) $(PREFIX)/lib/
	install -m 644 rem_pio2.h $(PREFIX)/include/

# Show help
help:
	@echo "Payne-Hanek Argument Reduction Library"
	@echo ""
	@echo "Targets:"
	@echo "  all       - Build library and tests (default)"
	@echo "  test      - Run test suite"
	@echo "  clean     - Remove build artifacts"
	@echo "  generate  - Regenerate 2/pi constant table"
	@echo "  verify    - Verify generated constants"
	@echo "  debug     - Build with debug symbols"
	@echo "  release   - Build optimized release"
	@echo "  install   - Install to PREFIX (default /usr/local)"
	@echo ""
	@echo "Example usage:"
	@echo "  make && make test"
