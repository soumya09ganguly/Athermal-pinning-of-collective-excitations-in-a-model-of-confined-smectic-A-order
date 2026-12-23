CC = cc
CFLAGS = -O2 -std=c11 -Wall -Wextra -Wpedantic -Werror
CPPFLAGS = -Iinclude
LDLIBS = -lm
PYTHON = python3
SOURCES = src/fk.c src/relax.c tests/validate.c
EQUILIBRIUM_SOURCES = src/fk.c src/relax.c src/equilibrium.c
DYNAMICS_SOURCES = src/fk.c src/dynamics.c

.PHONY: all check check-equilibrium check-dynamics validation sanitize compiler-info clean
all: build/fk_validate build/fk_equilibrium build/fk_dynamics

build/fk_dynamics: $(DYNAMICS_SOURCES) include/fk.h
	mkdir -p build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(DYNAMICS_SOURCES) $(LDLIBS) -o $@

check-dynamics: build/fk_dynamics
	$(PYTHON) tests/test_dynamics_driver.py

compiler-info:
	@$(CC) --version

build/fk_validate: $(SOURCES) include/fk.h
	mkdir -p build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(SOURCES) $(LDLIBS) -o $@

build/fk_equilibrium: $(EQUILIBRIUM_SOURCES) include/fk.h
	mkdir -p build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(EQUILIBRIUM_SOURCES) $(LDLIBS) -o $@

build/fk_equilibrium_unit: src/fk.c src/relax.c tests/equilibrium_unit.c include/fk.h
	mkdir -p build
	$(CC) $(CPPFLAGS) $(CFLAGS) src/fk.c src/relax.c tests/equilibrium_unit.c $(LDLIBS) -o $@

check-equilibrium: build/fk_equilibrium build/fk_equilibrium_unit
	./build/fk_equilibrium_unit

check: build/fk_validate
	mkdir -p build/check-output
	./build/fk_validate build/check-output

validation: build/fk_validate
	$(PYTHON) analysis/run_stage01.py

build/fk_validate_sanitize: $(SOURCES) include/fk.h
	mkdir -p build
	$(CC) $(CPPFLAGS) -O1 -g -std=c11 -Wall -Wextra -Wpedantic -Werror -fsanitize=address,undefined -fno-omit-frame-pointer $(SOURCES) $(LDLIBS) -o $@

build/fk_equilibrium_sanitize: $(EQUILIBRIUM_SOURCES) include/fk.h
	mkdir -p build
	$(CC) $(CPPFLAGS) -O1 -g -std=c11 -Wall -Wextra -Wpedantic -Werror -fsanitize=address,undefined -fno-omit-frame-pointer $(EQUILIBRIUM_SOURCES) $(LDLIBS) -o $@

sanitize: build/fk_validate_sanitize
	mkdir -p build/sanitizer-output
	ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 ./build/fk_validate_sanitize build/sanitizer-output

clean:
	rm -rf build
