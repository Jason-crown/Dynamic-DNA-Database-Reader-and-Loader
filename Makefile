ifeq ($(origin CC),default)
CC := gcc
endif
CFLAGS  ?= -std=c99 -Wall -Wextra -pedantic -O2
LDFLAGS ?=

ifeq ($(OS),Windows_NT)
EXE := .exe
endif

BUILD   := build
LIB_SRC := src/dnadb.c src/fasta.c src/seq.c src/align.c src/util.c
LIB_OBJ := $(LIB_SRC:src/%.c=$(BUILD)/%.o)
HEADERS := $(wildcard src/*.h)

BIN      := dnadb$(EXE)
TEST_BIN := $(BUILD)/test_dnadb$(EXE)

.PHONY: all test sanitize clean

all: $(BIN)

$(BIN): $(LIB_OBJ) $(BUILD)/main.o
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

$(TEST_BIN): $(LIB_OBJ) tests/test_dnadb.c $(HEADERS)
	$(CC) $(CFLAGS) -o $@ $(LIB_OBJ) tests/test_dnadb.c $(LDFLAGS)

$(BUILD)/%.o: src/%.c $(HEADERS) | $(BUILD)
	$(CC) $(CFLAGS) -c -o $@ $<

$(BUILD):
	mkdir -p $(BUILD)

test: $(TEST_BIN)
	./$(TEST_BIN)

# AddressSanitizer + UBSan build of the tests (Linux/macOS; not supported by MinGW).
# Uses its own object directory so instrumented objects never leak into the normal build.
sanitize:
	$(MAKE) test BUILD=$(BUILD)/asan CFLAGS="-std=c99 -Wall -Wextra -g -O1 -fsanitize=address,undefined -fno-omit-frame-pointer" \
	             LDFLAGS="-fsanitize=address,undefined"

clean:
	rm -rf $(BUILD) dnadb dnadb.exe
