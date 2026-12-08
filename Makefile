# Makefile for DRQ: DMK-accelerated regularized quadrature for Laplace
# layer potentials in three dimensions.
#
# Compiler settings are in make.inc (Linux, GCC, OpenBLAS); on macOS use
# make MAKE_INC=make.inc.macos.  Type "make help" for the targets.

MAKE_INC ?= make.inc
include $(MAKE_INC)

ifneq ($(filter ifx ifort,$(notdir $(FC))),)
LAPACK_LIBS ?= -qmkl=sequential
else
LAPACK_LIBS ?= -llapack -lopenblas
endif

AR ?= ar
OMPFLAGS ?= -fopenmp
QUIET_FFLAGS ?= -w
CXX_LIBS ?= -lstdc++
PYTHON ?= python3
LIBS += $(CXX_LIBS)
LINK_LIBS = $(LDFLAGS) $(LIBS) $(LAPACK_LIBS) $(OMPFLAGS)

.DELETE_ON_ERROR:
.PHONY: all help lib test example examples bench test-scripts clean

# ----------------------------------------------------------------------
# Sources of the library

COMMON_SRC = \
	src/common/wall_clock.f \
	src/common/drq_opts.f \
	src/common/cumsum.f \
	src/common/binsort3d.f \
	src/common/mknbor3d.f \
	src/common/pts_tree3d.f \
	src/common/tree_routs3d.f \
	src/common/legeexps.f \
	src/common/chebexps.f \
	src/common/prolcrea.f \
	src/common/koornexps.f90 \
	src/common/lapack_wrap.f90

SURFACE_SRC = \
	src/surface/sphere_mesh.f \
	src/surface/meshes.f \
	src/surface/surf_routs.f \
	src/surface/closest_point.f \
	src/surface/sphere_meshes.f90

KERNELS_SRC = \
	src/kernels/prolate_window.f \
	src/kernels/reg_kernels.f \
	src/kernels/diffker.f

LOCAL_SRC = \
	src/local/onsurf.f \
	src/local/offsurf.f \
	src/local/adaptive.f \
	src/local/direct.f

DMK_SRC = \
	src/dmk/l3d_dmk.f \
	src/dmk/dmk_core.f \
	src/dmk/leaf_eval.f \
	src/dmk/gauss_direct.f \
	src/dmk/dmk_routs.f \
	src/dmk/tensor_prod_routs.f \
	src/dmk/pdmk_pwrouts.f \
	src/dmk/pdmk_pwterms.f \
	src/dmk/kernel_ft.f \
	src/dmk/dmk_utils.f

DRIVERS_SRC = \
	src/drivers/drq.f90 \
	src/drivers/drq_near.f90

CPP_SRC = \
	src/local/direct_simd.cpp \
	src/local/wnear_simd.cpp

FORTRAN_SRC = $(COMMON_SRC) $(SURFACE_SRC) $(KERNELS_SRC) $(LOCAL_SRC) \
	$(DMK_SRC) $(DRIVERS_SRC)
OBJECTS = \
	$(patsubst %.f,build/obj/%.o,$(filter %.f,$(FORTRAN_SRC))) \
	$(patsubst %.f90,build/obj/%.o,$(filter %.f90,$(FORTRAN_SRC))) \
	$(patsubst %.cpp,build/obj/%.o,$(CPP_SRC))
LIBRARY = lib-static/libdrq.a

# ----------------------------------------------------------------------
# Tests, benchmark, and example programs

TESTS = \
	test_drq test_drq_near test_sm_rules \
	test_moments test_reg_tables test_diffker test_regoff_tables \
	test_rules test_simd \
	test_dmk test_dmk_surf test_leaf
TEST_BIN = $(addprefix bin/,$(TESTS))
vpath test_%.f90 tests/drivers tests/kernels tests/local tests/dmk
vpath test_%.f tests/kernels

EXAMPLE = bin/drq_example
PAPER_PROGRAMS = bin/lap_green bin/lap_bie bin/lap_mollified \
	bin/sphere_umax
EX_GEOM = build/obj/examples/programs/ex_geom.o

# ----------------------------------------------------------------------

all: lib

help:
	@echo "make lib          build the library $(LIBRARY)"
	@echo "make test         build and run the tests"
	@echo "make example      build and run examples/drq_example.f90"
	@echo "make examples     build the example programs in bin/"
	@echo "make bench        build and run the DMK benchmark"
	@echo "make test-scripts run the tests of the Python scripts in examples/"
	@echo "make clean        remove build/, bin/ and lib-static/"
	@echo ""
	@echo "Compiler settings: make.inc (Linux); make MAKE_INC=make.inc.macos"
	@echo "Numerical results of the paper: python3 examples/run.py --help"

lib: $(LIBRARY)

$(LIBRARY): $(OBJECTS)
	@mkdir -p $(dir $@)
	$(RM) $@
	$(AR) rcs $@ $^

build/obj/%.o: %.f
	@mkdir -p $(dir $@) build/mod
	$(FC) $(FFLAGS) $(QUIET_FFLAGS) $(OMPFLAGS) -Jbuild/mod -Ibuild/mod \
		-Isrc/common -c -o $@ $<

build/obj/%.o: %.f90
	@mkdir -p $(dir $@) build/mod
	$(FC) $(FFLAGS) $(QUIET_FFLAGS) $(OMPFLAGS) -Jbuild/mod -Ibuild/mod \
		-Isrc/common -c -o $@ $<

build/obj/%.o: %.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -c -o $@ $<

test: $(TEST_BIN)
	@mkdir -p build/test; pass=0; fail=0; \
	for t in $(TESTS); do \
	  if ./bin/$$t > build/test/$$t.log 2>&1; then \
	    echo "PASS  $$t"; pass=$$((pass+1)); \
	  else \
	    echo "FAIL  $$t  (see build/test/$$t.log)"; fail=$$((fail+1)); \
	  fi; \
	done; \
	echo "$$pass of $$((pass+fail)) tests passed"; test $$fail -eq 0

# The tests check that the outputs are finite, which -ffast-math alone
# would optimize away.
TEST_FFLAGS = $(FFLAGS) -fno-finite-math-only

bin/test_%: test_%.f90 $(LIBRARY)
	@mkdir -p bin
	$(FC) $(TEST_FFLAGS) $(QUIET_FFLAGS) $(OMPFLAGS) -Ibuild/mod -o $@ $< \
		$(LIBRARY) $(LINK_LIBS)

bin/test_%: test_%.f $(LIBRARY)
	@mkdir -p bin
	$(FC) $(TEST_FFLAGS) $(QUIET_FFLAGS) $(OMPFLAGS) -Ibuild/mod -o $@ $< \
		$(LIBRARY) $(LINK_LIBS)

bench: bin/bench_dmk
	./bin/bench_dmk

bin/bench_dmk: tests/dmk/bench_dmk.f90 $(LIBRARY)
	@mkdir -p bin
	$(FC) $(FFLAGS) $(QUIET_FFLAGS) $(OMPFLAGS) -Ibuild/mod -o $@ $< \
		$(LIBRARY) $(LINK_LIBS)

example: $(EXAMPLE)
	./$(EXAMPLE)

examples: $(EXAMPLE) $(PAPER_PROGRAMS)

$(EXAMPLE): examples/drq_example.f90 $(LIBRARY)
	@mkdir -p bin
	$(FC) $(FFLAGS) $(QUIET_FFLAGS) $(OMPFLAGS) -Ibuild/mod -o $@ $< \
		$(LIBRARY) $(LINK_LIBS)

$(EX_GEOM): examples/programs/ex_geom.f90 $(LIBRARY)
	@mkdir -p $(dir $@) build/mod
	$(FC) $(FFLAGS) $(QUIET_FFLAGS) $(OMPFLAGS) -Jbuild/mod -Ibuild/mod \
		-c -o $@ $<

$(PAPER_PROGRAMS): bin/%: examples/programs/%.f90 $(EX_GEOM) $(LIBRARY)
	@mkdir -p bin
	$(FC) $(FFLAGS) $(QUIET_FFLAGS) $(OMPFLAGS) -Ibuild/mod -o $@ $< \
		$(EX_GEOM) $(LIBRARY) $(LINK_LIBS)

test-scripts:
	$(PYTHON) -m unittest discover -s tests/examples

clean:
	rm -rf build/obj build/mod build/test bin lib-static \
		examples/__pycache__ examples/cases/__pycache__ \
		tests/examples/__pycache__
	-@rmdir build 2>/dev/null || true
