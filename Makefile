# Convenience Makefile.  CMake is the primary build system; see README.
CXX      ?= g++
CC       ?= gcc
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra
CFLAGS   ?= -O2 -std=c99 -Wall -Wextra
INCLUDES  = -Iinclude -Isrc -Idata
BUILD     = build

CORE_SRC = src/time.cpp src/frames.cpp src/vsop87.cpp src/moon.cpp \
           src/elp.cpp src/pluto.cpp src/ephemeris.cpp src/correction.cpp \
           src/compressed.cpp src/houses.cpp src/asteroids.cpp src/data.cpp \
           src/util.cpp src/ayanamsa.cpp src/search.cpp src/phenomena.cpp \
           src/stars.cpp src/eclipses.cpp src/orbits.cpp src/uranian.cpp src/minor.cpp \
           src/horizon.cpp data/delta_t_data.cpp
LIB_SRC = $(CORE_SRC)

# make NO_ECLIPSES=1 and/or NO_STARS=1 leave those features out (their
# functions become stubs returning -1); use a separate BUILD directory.
FEATURES = $(if $(NO_ECLIPSES),-DEPHEMERIS_NO_ECLIPSES) $(if $(NO_STARS),-DEPHEMERIS_NO_STARS)

# make EMBED=data/eph-1as.bin BUILD=build-1as compiles that data file into
# the library (loaded at start-up; cmake generates the source).  Use a
# separate BUILD directory per EMBED setting.
EMBED ?=
ifeq ($(EMBED),)
LIB_SRC += src/embedded_none.cpp
else
LIB_SRC += $(BUILD)/embedded_data.cpp
endif
LIB_OBJ = $(patsubst %.cpp,$(BUILD)/%.o,$(patsubst $(BUILD)/%,%,$(LIB_SRC)))
LIB     = $(BUILD)/libephemeris.a

.PHONY: all test tools data wasm wasm-test npm npm-test npm-de440 npm-de440-test npm-de441 npm-de441-test python python-test kotlin-test swift-test bindings-js bindings-py bindings-kotlin bindings-swift bindings-test doc-examples sanitize tsan clean

# The DE440 tables covering the test reference (1850-2140).
DE440_1800_2200 = $(foreach y,1800 1900 2000 2100,data/de440/de440-$(y).bin)

TESTS = $(BUILD)/test_ephemeris $(BUILD)/test_compressed $(BUILD)/test_topocentric \
        $(BUILD)/test_houses $(BUILD)/test_asteroids $(BUILD)/test_data \
        $(BUILD)/test_lunar_points $(BUILD)/test_time $(BUILD)/test_search \
        $(BUILD)/test_phenomena $(if $(NO_STARS),,$(BUILD)/test_stars) \
        $(if $(NO_ECLIPSES),,$(BUILD)/test_eclipses $(if $(NO_STARS),,$(BUILD)/test_occultations)) $(BUILD)/test_orbits \
        $(BUILD)/test_uranian $(BUILD)/test_minor $(BUILD)/test_horizon \
        $(BUILD)/test_threads $(BUILD)/test_hostile $(BUILD)/test_long_term

all: $(LIB) $(BUILD)/ephcliapp $(TESTS)

# -MMD -MP: rebuild objects when a header they include changes.
$(BUILD)/%.o: %.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(FEATURES) $(INCLUDES) -MMD -MP -c $< -o $@

$(BUILD)/embedded_data.cpp: $(EMBED) tools/embed.cmake
	@mkdir -p $(BUILD)
	cmake -DIN=$(EMBED) -DOUT=$@ -P tools/embed.cmake

$(BUILD)/embedded_data.o: $(BUILD)/embedded_data.cpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) -MMD -MP -c $< -o $@

$(LIB): $(LIB_OBJ)
	rm -f $@
	ar rcs $@ $^

$(BUILD)/ephcliapp: examples/positions.c $(LIB)
	$(CC) $(CFLAGS) -Iinclude $< $(LIB) -lm -o $@

$(BUILD)/test_ephemeris: tests/test_ephemeris.cpp tests/reference_data.h $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

test: $(TESTS)
	$(BUILD)/test_ephemeris data/eph-full.bin
	$(BUILD)/test_compressed $(DE440_1800_2200)
	$(BUILD)/test_topocentric data/eph-full.bin
	$(BUILD)/test_houses data/eph-full.bin
	$(BUILD)/test_asteroids data/eph-full.bin data/eph-asteroids.bin
	$(BUILD)/test_data data
	$(BUILD)/test_lunar_points data/eph-full.bin
	$(BUILD)/test_time data/eph-full.bin
	$(BUILD)/test_long_term data/eph-full.bin data/de441/de441-m2000.bin data/de441/de441-m1000.bin
	$(BUILD)/test_search data/eph-full.bin
	$(BUILD)/test_phenomena data/eph-full.bin data/eph-asteroids.bin
	$(if $(NO_STARS),,$(BUILD)/test_stars data/eph-full.bin data/eph-stars.bin)
	$(if $(NO_ECLIPSES),,$(BUILD)/test_eclipses data/eph-full.bin)
	$(if $(NO_ECLIPSES)$(NO_STARS),,$(BUILD)/test_occultations 4 data/eph-full.bin data/eph-stars.bin)
	$(if $(NO_ECLIPSES)$(NO_STARS),,$(BUILD)/test_occultations 0.1 data/de440/de440-1900.bin data/de440/de440-2000.bin data/eph-stars.bin)
	$(BUILD)/test_orbits data/eph-full.bin $(wildcard data/de440/de440-*.bin)
	$(BUILD)/test_uranian data/eph-full.bin
	$(BUILD)/test_minor data/eph-full.bin data/eph-minor.bin
	$(BUILD)/test_horizon data/eph-full.bin data/eph-stars.bin
	$(BUILD)/test_threads data/eph-1as.bin data/eph-asteroids.bin $(if $(NO_STARS),,data/eph-stars.bin) data/eph-minor.bin data/de440/de440-2000.bin
	$(BUILD)/test_hostile data/eph-1as-chiron.bin $(if $(NO_STARS),,data/eph-stars.bin)

$(BUILD)/test_compressed: tests/test_compressed.cpp $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_topocentric: tests/test_topocentric.cpp tests/topo_ref.h $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_houses: tests/test_houses.cpp tests/houses_ref.h tests/lahiri_ref.h $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_asteroids: tests/test_asteroids.cpp tests/asteroid_ref.h $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_data: tests/test_data.cpp tests/reference_data.h $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_lunar_points: tests/test_lunar_points.cpp tests/lunar_points_ref.h $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_time: tests/test_time.cpp $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

# White-box for the frame check: needs src/internal.h.
$(BUILD)/test_long_term: tests/test_long_term.cpp tests/long_term_ref.h $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Isrc -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_search: tests/test_search.cpp $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_phenomena: tests/test_phenomena.cpp tests/phenomena_ref.h $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_stars: tests/test_stars.cpp tests/stars_ref.h $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_minor: tests/test_minor.cpp tests/minor_ref.h $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_uranian: tests/test_uranian.cpp $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_orbits: tests/test_orbits.cpp tests/orbit_ref.h $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_eclipses: tests/test_eclipses.cpp tests/eclipse_ref.h tests/eclipse_nasa_ref.h $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_occultations: tests/test_occultations.cpp tests/occultation_ref.h $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_horizon: tests/test_horizon.cpp $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude -Itests $< $(LIB) -lm -o $@

$(BUILD)/test_threads: tests/test_threads.cpp $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude $< $(LIB) -lm -pthread -o $@

$(BUILD)/test_hostile: tests/test_hostile.cpp $(LIB)
	$(CXX) $(CXXFLAGS) -Iinclude $< $(LIB) -lm -o $@

# The test suite, the hostile-input sweep and a short fuzz run of the data
# loader under AddressSanitizer + UBSan (build-asan), and the thread test
# under ThreadSanitizer (build-tsan).  CI: .github/workflows/sanitizers.yml.
SANFLAGS = -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=undefined
FUZZ_RUNS ?= 400

sanitize:
	ASAN_OPTIONS=detect_leaks=0 $(MAKE) BUILD=build-asan CXXFLAGS="$(SANFLAGS) -std=c++17" \
	    CFLAGS="$(SANFLAGS) -std=c99" test
	$(CXX) $(SANFLAGS) -std=c++17 -Iinclude tests/fuzz_data.cpp build-asan/libephemeris.a -lm \
	    -o build-asan/fuzz_data
	ASAN_OPTIONS=detect_leaks=0 build-asan/fuzz_data $(FUZZ_RUNS) 1 data/eph-1as-chiron.bin data/eph-asteroids.bin
	ASAN_OPTIONS=detect_leaks=0 build-asan/fuzz_data $(FUZZ_RUNS) 2 data/de440/de440-2000.bin data/eph-stars.bin
	ASAN_OPTIONS=detect_leaks=0 build-asan/fuzz_data $(FUZZ_RUNS) 3 data/eph-01as.bin data/eph-chiron.bin data/eph-stars.bin

tsan:
	mkdir -p build-tsan
	$(CXX) -O1 -g -fsanitize=thread -std=c++17 $(INCLUDES) tests/test_threads.cpp $(CORE_SRC) \
	    src/embedded_none.cpp -pthread -o build-tsan/test_threads
	TSAN_OPTIONS=halt_on_error=1 build-tsan/test_threads data/eph-1as.bin data/eph-asteroids.bin \
	    data/eph-stars.bin data/eph-minor.bin data/de440/de440-2000.bin

# Development tools and the series data files (see README).
SERIES_SRC = data/vsop87d_data.cpp data/elp_data.cpp data/pluto_data.cpp \
             data/corr_data.cpp data/asteroid_data.cpp data/stars_data.cpp

tools: $(BUILD)/pack_series

$(BUILD)/pack_series: tools/pack_series.cpp $(SERIES_SRC)
	@mkdir -p $(BUILD)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $^ -o $@

# Truncation thresholds (radians) per planet, Mercury..Neptune, and for the
# Moon, chosen so each level stays within its accuracy over 1550-2650.
LEVEL_01AS = 3e-8,1e-8,3e-9,1e-9,1e-8,3e-9,1e-8,1e-8 1e-8
LEVEL_1AS  = 3e-7,1e-7,3e-8,3e-8,1e-7,1e-7,1e-7,3e-7 5e-8

# Each series level with and without Chiron, Chiron alone, and all five
# minor bodies.
data: $(BUILD)/pack_series
	$(BUILD)/pack_series series data/eph-full.bin 0 0
	$(BUILD)/pack_series series data/eph-01as.bin $(LEVEL_01AS)
	$(BUILD)/pack_series series data/eph-1as.bin $(LEVEL_1AS)
	$(BUILD)/pack_series series+chiron data/eph-full-chiron.bin 0 0
	$(BUILD)/pack_series series+chiron data/eph-01as-chiron.bin $(LEVEL_01AS)
	$(BUILD)/pack_series series+chiron data/eph-1as-chiron.bin $(LEVEL_1AS)
	$(BUILD)/pack_series chiron data/eph-chiron.bin
	$(BUILD)/pack_series asteroids data/eph-asteroids.bin
	$(BUILD)/pack_series stars data/eph-stars.bin

# WebAssembly (wasm32-wasi reactor modules exporting the C API plus
# malloc/free; no file I/O, data comes from JavaScript as bytes):
#   build/wasm/ephemeris.wasm              core only
#   build/wasm/ephemeris-lite.wasm         core without eclipses and stars
#   build/wasm/ephemeris-1as.wasm          core with data/eph-1as.bin built in
#   build/wasm/ephemeris-1as-chiron.wasm   ... with data/eph-1as-chiron.bin
# WASM_CXX can also be a wasi-sdk clang, e.g.
#   make wasm WASM_CXX="clang++ --target=wasm32-wasi --sysroot=/opt/wasi-sdk/share/wasi-sysroot"
WASM_CXX   ?= zig c++ -target wasm32-wasi
WASM_FLAGS  = -Os -std=c++17 -fno-exceptions -fno-rtti -DEPHEMERIS_NO_FILE_IO \
              -ffunction-sections -fdata-sections -mexec-model=reactor \
              -Wl,--gc-sections -Wl,--strip-all $(INCLUDES)
comma  := ,
lparen := (
WASM_API   := $(shell sed -n 's/^[a-z].*[ *]\(eph_[a-z0-9_]*\)$(lparen).*/\1/p' \
                include/ephemeris/ephemeris.h)
WASM_LINK   = $(addprefix -Wl$(comma)--export=,$(WASM_API) malloc free)
# Headers are prerequisites (a version bump changes only ephemeris.h) but are
# not passed to the compiler: WASM_IN keeps the .cpp files.
WASM_HDRS  := include/ephemeris/ephemeris.h $(wildcard src/*.h data/*.h)
WASM_IN     = $(filter %.cpp,$^)

wasm: $(BUILD)/wasm/ephemeris.wasm $(BUILD)/wasm/ephemeris-lite.wasm \
      $(BUILD)/wasm/ephemeris-1as.wasm \
      $(BUILD)/wasm/ephemeris-1as-chiron.wasm

$(BUILD)/wasm/ephemeris.wasm: $(CORE_SRC) src/embedded_none.cpp $(WASM_HDRS)
	@mkdir -p $(dir $@)
	$(WASM_CXX) $(WASM_FLAGS) $(WASM_IN) $(WASM_LINK) -o $@

$(BUILD)/wasm/ephemeris-lite.wasm: $(CORE_SRC) src/embedded_none.cpp $(WASM_HDRS)
	@mkdir -p $(dir $@)
	$(WASM_CXX) $(WASM_FLAGS) -DEPHEMERIS_NO_ECLIPSES -DEPHEMERIS_NO_STARS $(WASM_IN) \
	    $(WASM_LINK) -o $@

.PRECIOUS: $(BUILD)/wasm/embedded_%.cpp
$(BUILD)/wasm/embedded_%.cpp: data/eph-%.bin tools/embed.cmake
	@mkdir -p $(dir $@)
	cmake -DIN=$< -DOUT=$@ -P tools/embed.cmake

$(BUILD)/wasm/ephemeris-%.wasm: $(CORE_SRC) $(BUILD)/wasm/embedded_%.cpp $(WASM_HDRS)
	@mkdir -p $(dir $@)
	$(WASM_CXX) $(WASM_FLAGS) $(WASM_IN) $(WASM_LINK) -o $@

$(BUILD)/test_wasm_ref: tests/test_wasm_ref.c $(LIB)
	$(CC) $(CFLAGS) -Iinclude $< $(LIB) -lm -o $@

wasm-test: wasm $(BUILD)/test_wasm_ref
	node tests/test_wasm.mjs $(BUILD) data

# The npm package @astrologer/ephemera, staged in build/npm (publish with
# `cd build/npm && npm publish --access public`).
NPM_DATA = 1as 1as-chiron 01as 01as-chiron chiron asteroids stars

npm: wasm
	rm -rf $(BUILD)/npm
	mkdir -p $(BUILD)/npm/wasm $(BUILD)/npm/data
	cp bindings/js/package.json bindings/js/README.md bindings/js/index.mjs \
	   bindings/js/index.d.ts bindings/js/ephemeris.mjs bindings/js/demo.html \
	   LICENSE $(BUILD)/npm/
	node tools/llms.mjs > $(BUILD)/npm/llms.txt
	cp $(BUILD)/wasm/*.wasm $(BUILD)/npm/wasm/
	cp $(foreach d,$(NPM_DATA),data/eph-$(d).bin) $(BUILD)/npm/data/

npm-test: npm
	node tests/test_npm.mjs $(BUILD)/npm
	cd $(BUILD)/npm && npm pack --dry-run 2>&1 | tail -n 6

# The separate DE440 tables package @astrologer/ephemera-de440, staged in
# build/npm-de440.
npm-de440:
	rm -rf $(BUILD)/npm-de440
	mkdir -p $(BUILD)/npm-de440/data
	cp bindings/js-de440/package.json bindings/js-de440/README.md \
	   bindings/js-de440/index.mjs bindings/js-de440/index.d.ts \
	   LICENSE $(BUILD)/npm-de440/
	cp data/de440/de440-*.bin $(BUILD)/npm-de440/data/

npm-de440-test: npm npm-de440
	node tests/test_npm_de440.mjs $(BUILD)/npm $(BUILD)/npm-de440
	# Both packages install together (their peer dependency resolves).
	rm -rf $(BUILD)/npm-peer && mkdir -p $(BUILD)/npm-peer
	cd $(BUILD)/npm-peer && npm init -y >/dev/null && npm pack ../npm ../npm-de440 --silent >/dev/null && \
	    npm install --no-audit --no-fund --silent ./astrologer-ephemera-*.tgz && \
	    echo "Both npm packages install together."
	cd $(BUILD)/npm-de440 && npm pack --dry-run 2>&1 | tail -n 6

# The DE441 tables package @astrologer/ephemera-de441 (3000 BC - AD 3000
# outside DE440), staged in build/npm-de441.  The full 13,000 BC - AD 17,000
# set is made with tools/pack_ephemeris.py (see docs/data.md).
npm-de441:
	rm -rf $(BUILD)/npm-de441
	mkdir -p $(BUILD)/npm-de441/data
	cp bindings/js-de441/package.json bindings/js-de441/README.md \
	   bindings/js-de441/index.mjs bindings/js-de441/index.d.ts \
	   LICENSE $(BUILD)/npm-de441/
	cp data/de441/de441-*.bin $(BUILD)/npm-de441/data/

npm-de441-test: npm npm-de440 npm-de441
	node tests/test_npm_de441.mjs $(BUILD)/npm $(BUILD)/npm-de441
	# The core and both table packages install together (peer dependencies).
	rm -rf $(BUILD)/npm-peer441 && mkdir -p $(BUILD)/npm-peer441
	cd $(BUILD)/npm-peer441 && npm init -y >/dev/null && \
	    npm pack ../npm ../npm-de440 ../npm-de441 --silent >/dev/null && \
	    npm install --no-audit --no-fund --silent ./astrologer-ephemera-*.tgz && \
	    echo "All three npm packages install together."

# The Python package pyephemera, staged in build/python with the C sources
# it compiles (build a wheel with `pip wheel build/python`; release wheels
# come from cibuildwheel).
PY = $(BUILD)/python

python:
	rm -rf $(PY)
	mkdir -p $(PY)/csrc/src $(PY)/csrc/include/ephemeris $(PY)/csrc/data $(PY)/csrc/tools
	cp -r bindings/python/pyproject.toml bindings/python/CMakeLists.txt bindings/python/README.md \
	   bindings/python/src bindings/python/tests LICENSE $(PY)/
	cp src/*.cpp src/*.h $(PY)/csrc/src/
	cp include/ephemeris/ephemeris.h $(PY)/csrc/include/ephemeris/
	cp data/*.h data/delta_t_data.cpp $(PY)/csrc/data/
	cp tools/embed.cmake $(PY)/csrc/tools/
	cp data/eph-1as-chiron.bin $(PY)/csrc/
	mkdir -p $(PY)/src/ephemera/data
	node tools/llms.mjs > $(PY)/src/ephemera/llms.txt
	cp $(foreach d,$(NPM_DATA),data/eph-$(d).bin) $(PY)/src/ephemera/data/

# Builds a wheel, installs it in a fresh virtual environment and runs the
# tests there (needs python3 with venv and network access for the build).
python-test: python
	rm -rf $(BUILD)/python-venv $(BUILD)/python-dist
	python3 -m venv $(BUILD)/python-venv
	$(BUILD)/python-venv/bin/pip install -q pytest
	$(BUILD)/python-venv/bin/pip wheel -q $(PY) -w $(BUILD)/python-dist
	$(BUILD)/python-venv/bin/pip install -q $(BUILD)/python-dist/pyephemera-*.whl
	cd $(BUILD) && python-venv/bin/python -m pytest -q $(abspath $(PY))/tests
	ls -l $(BUILD)/python-dist

# The Kotlin binding (bindings/kotlin) on the desktop JVM: its JNI library
# built for this machine with the 1" series and Chiron, and its Kotlin
# sources with jvmtest/Check.kt (needs JAVA_HOME with a JDK, and kotlinc).
# The Android library is built with Gradle (bindings/kotlin, CI).
KOTLINC ?= kotlinc
KT = $(BUILD)/kotlin

kotlin-test:
	mkdir -p $(KT)
	cmake -DIN=data/eph-1as-chiron.bin -DOUT=$(KT)/embedded_data.cpp -P tools/embed.cmake
	$(CC) -O2 -fPIC -Iinclude -I$(JAVA_HOME)/include -I$(JAVA_HOME)/include/linux \
	   -c bindings/kotlin/src/main/cpp/ephemera_jni.c -o $(KT)/ephemera_jni.o
	$(CXX) $(CXXFLAGS) -fPIC -shared $(INCLUDES) $(CORE_SRC) $(KT)/embedded_data.cpp $(KT)/ephemera_jni.o \
	   -o $(KT)/libephemera.so
	$(KOTLINC) bindings/kotlin/src/main/kotlin bindings/kotlin/jvmtest/Check.kt -include-runtime \
	   -d $(KT)/check.jar 2>&1 | grep -v '^warning: unable to find kotlin-stdlib' || true
	$(JAVA_HOME)/bin/java -Djava.library.path=$(KT) -jar $(KT)/check.jar data

# The Swift package (Package.swift, bindings/swift); its built-in data must
# match data/eph-1as-chiron.bin.
swift-test:
	cmp data/eph-1as-chiron.bin bindings/swift/Sources/Ephemera/Resources/eph-1as-chiron.bin
	swift test

# The same calls through every binding, every returned field compared with
# tests/bindings/expected.txt (see tests/bindings/cases.py).
XB = $(BUILD)/bindings
XB_CASES = python3 tests/bindings/cases.py
XB_DATA = $(abspath data)/eph-stars.bin $(abspath data)/eph-minor.bin

bindings-js: npm
	mkdir -p $(XB)
	$(XB_CASES) emit js > $(XB)/cases.mjs
	node $(XB)/cases.mjs $(abspath $(BUILD))/npm $(XB_DATA) > $(XB)/js.txt
	$(XB_CASES) check js $(XB)/js.txt

bindings-py: python-test
	mkdir -p $(XB)
	$(XB_CASES) emit py > $(XB)/cases.py
	$(BUILD)/python-venv/bin/python $(XB)/cases.py $(XB_DATA) > $(XB)/py.txt
	$(XB_CASES) check py $(XB)/py.txt

bindings-kotlin: kotlin-test
	mkdir -p $(XB)
	$(XB_CASES) emit kotlin > $(XB)/Cases.kt
	$(KOTLINC) bindings/kotlin/src/main/kotlin $(XB)/Cases.kt -include-runtime -nowarn -d $(XB)/cases.jar
	$(JAVA_HOME)/bin/java -Djava.library.path=$(KT) -jar $(XB)/cases.jar $(XB_DATA) > $(XB)/kotlin.txt
	$(XB_CASES) check kotlin $(XB)/kotlin.txt

bindings-swift:
	mkdir -p $(XB)/swift/Sources/Cases
	$(XB_CASES) emit swift > $(XB)/swift/Sources/Cases/main.swift
	printf '%s\n' '// swift-tools-version:5.9' 'import PackageDescription' \
	  'let package = Package(name: "Cases", dependencies: [.package(name: "Ephemera", path: "$(CURDIR)")],' \
	  '    targets: [.executableTarget(name: "Cases", dependencies: ["Ephemera"])])' > $(XB)/swift/Package.swift
	swift build --package-path $(XB)/swift
	$(XB)/swift/.build/debug/Cases $(XB_DATA) > $(XB)/swift.txt
	$(XB_CASES) check swift $(XB)/swift.txt

bindings-test: bindings-js bindings-py bindings-kotlin bindings-swift
	$(XB_CASES) coverage

# Every complete example in the documentation, and the homepage's JavaScript
# and Python samples, run as written; after bindings-test (which builds the
# packages).  Some download a data file.
DOCEX = $(BUILD)/docs
DOC_RUN = python3 tests/bindings/doc_examples.py
doc-examples: npm-de440 npm-de441 $(LIB)
	rm -rf $(DOCEX)
	mkdir -p $(DOCEX)/js/node_modules/@astrologer $(DOCEX)/c
	$(foreach p,ephemera ephemera-de440 ephemera-de441,ln -sfn $(abspath $(BUILD))/$(p:ephemera%=npm%) $(DOCEX)/js/node_modules/@astrologer/$(p) &&) true
	curl -sSLf https://ephemera.astrologer.com.br/app.js -o $(DOCEX)/app.js
	$(DOC_RUN) js $(DOCEX)/js node {file}
	EPHEMERA_CACHE=$(abspath $(BUILD))/doc-cache $(DOC_RUN) python $(DOCEX)/py $(abspath $(BUILD))/python-venv/bin/python {file}
	ln -sfn $(abspath data) $(DOCEX)/c/data
	cp data/de441/de441-m1000.bin $(DOCEX)/c/
	$(DOC_RUN) c $(DOCEX)/c '$(CC) -w {file} -I$(abspath include) $(abspath $(LIB)) -lstdc++ -lm -o {exe} && {exe}'
	$(DOC_RUN) kotlin $(DOCEX)/c
	$(KOTLINC) bindings/kotlin/src/main/kotlin $(DOCEX)/c/Main.kt -include-runtime -nowarn -d $(DOCEX)/kotlin.jar
	cd $(DOCEX)/c && $(JAVA_HOME)/bin/java -Djava.library.path=$(abspath $(KT)) -jar ../kotlin.jar > ../kotlin.txt
	$(DOC_RUN) check kotlin $(DOCEX)/kotlin.txt
	$(DOC_RUN) swift $(DOCEX)/c
	mkdir -p $(XB)/swift/Sources/Docs && cp $(DOCEX)/c/main.swift $(XB)/swift/Sources/Docs/main.swift
	printf '%s\n' '// swift-tools-version:5.9' 'import PackageDescription' \
	  'let package = Package(name: "Cases", dependencies: [.package(name: "Ephemera", path: "$(CURDIR)")],' \
	  '    targets: [.executableTarget(name: "Cases", dependencies: ["Ephemera"]), .executableTarget(name: "Docs", dependencies: ["Ephemera"])])' > $(XB)/swift/Package.swift
	swift build --package-path $(XB)/swift --product Docs
	cd $(DOCEX)/c && $(abspath $(XB))/swift/.build/debug/Docs > ../swift.txt
	$(DOC_RUN) check swift $(DOCEX)/swift.txt
	node tests/bindings/site_samples.mjs $(DOCEX)/app.js js $(DOCEX)/js node
	node tests/bindings/site_samples.mjs $(DOCEX)/app.js py $(DOCEX)/py $(abspath $(BUILD))/python-venv/bin/python

clean:
	rm -rf $(BUILD)

-include $(LIB_OBJ:.o=.d)
