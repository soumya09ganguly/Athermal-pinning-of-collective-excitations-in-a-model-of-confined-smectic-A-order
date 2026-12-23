CC = cc
CFLAGS = -O2 -std=c11 -Wall -Wextra -Wpedantic -Werror
CPPFLAGS = -Iinclude
LDLIBS = -lm
PYTHON = python3
SOURCES = src/fk.c src/relax.c tests/validate.c

.PHONY: all check validation sanitize compiler-info clean
all: build/fk_validate

compiler-info:
	@$(CC) --version

build/fk_validate: $(SOURCES) include/fk.h
	mkdir -p build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(SOURCES) $(LDLIBS) -o $@

check: build/fk_validate
	mkdir -p build/check-output
	./build/fk_validate build/check-output

validation: build/fk_validate
	$(PYTHON) analysis/run_stage01.py

build/fk_validate_sanitize: $(SOURCES) include/fk.h
	mkdir -p build
	$(CC) $(CPPFLAGS) -O1 -g -std=c11 -Wall -Wextra -Wpedantic -Werror -fsanitize=address,undefined -fno-omit-frame-pointer $(SOURCES) $(LDLIBS) -o $@

sanitize: build/fk_validate_sanitize
	mkdir -p build/sanitizer-output
	ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 ./build/fk_validate_sanitize build/sanitizer-output

clean:
	rm -rf build
