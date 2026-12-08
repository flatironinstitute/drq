FC = gfortran
CXX = g++
FFLAGS = -O3 -ffast-math -funroll-loops -march=native -std=legacy \
	-ffixed-line-length-none -fallow-argument-mismatch
CXXFLAGS = -O3 -ffast-math -funroll-loops -march=native -std=c++17 \
	-fopenmp-simd
LDFLAGS =
LAPACK_LIBS = -llapack -lopenblas
LIBS =
