##################################################################
##################################################################
# User settings: modify these for your use case
##################################################################
##################################################################
# Host compiler choice (needs support for C++20)
HOST_COMPILER ?= g++


##################################################################
##################################################################
# Non-user-settings: You probably won't need to change these.
##################################################################
##################################################################
# File names and file paths for the program
program_NAME := main
src_DIR := src
program_C_SRCS := $(wildcard $(src_DIR)/*.c)
program_CXX_SRCS := $(wildcard $(src_DIR)/*.cpp)
program_H_SRCS := $(wildcard $(src_DIR)/*.h)
program_HPP_SRCS := $(wildcard $(src_DIR)/*.hpp)
program_C_OBJS := ${program_C_SRCS:.c=.o}
program_CXX_OBJS := ${program_CXX_SRCS:.cpp=.o}
program_CXX_ASMS := ${program_CXX_SRCS:.cpp=.s}

program_OBJS := $(program_C_OBJS) $(program_CXX_OBJS)
program_INCLUDE_DIRS := external/eigen external/boost-pfr/include
program_LIBRARY_DIRS :=
program_LIBRARIES := m dl quadmath openblas lapacke lapack


# Compiler flags
CXXFLAGS += $(foreach includedir,$(program_INCLUDE_DIRS),-I$(includedir))
CXXFLAGS += -std=c++20 -Wall
#-fext-numeric-literals  	#-DEIGEN_HAS_CONSTEXPR=1 #-DEIGEN_NO_DEBUG
CXXFLAGS += -march=native -pthread -fopenmp
#CXXFLAGS += -march=native -pthread
CXXFLAGS += -O3 -ffast-math
#CXXFLAGS += -g -fno-omit-frame-pointer -fext-numeric-literals
CXXFLAGS += -DNDEBUG

# The standalone relaxation check deliberately excludes -ffast-math so that
# its finiteness and fixed-point checks retain standard IEEE semantics.
check_CXXFLAGS = $(filter-out -ffast-math,$(CXXFLAGS))
check_NAME := check_hydrostatic_relaxation
solver_check_OBJS := test/three_fluid.o test/evolution.o test/statler_reproduction.o
check_OBJS := test/check_hydrostatic_relaxation.o $(solver_check_OBJS)


# Add linker flags
LDFLAGS += $(foreach librarydir,$(program_LIBRARY_DIRS),-L$(librarydir)) 
LDLIBS += $(foreach library,$(program_LIBRARIES),-l$(library))


.PHONY: all check check-moving-symbolic clean distclean

all: $(program_NAME)

output/run_plan: test/run_plan.o $(solver_check_OBJS)
	mkdir -p output
	$(CXX) $(check_CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LDLIBS)

output/diagnose_plan: test/diagnose_plan.cpp $(solver_check_OBJS) src/plan_reproduction.hpp
	mkdir -p output
	$(CXX) $(check_CXXFLAGS) $(LDFLAGS) test/diagnose_plan.cpp $(solver_check_OBJS) -o $@ $(LDLIBS)

output/diagnose_conduction_boundary: test/diagnose_conduction_boundary.cpp $(solver_check_OBJS)
	mkdir -p output
	$(CXX) $(check_CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LDLIBS)

test/run_plan.o: test/run_plan.cpp $(program_HPP_SRCS)
	$(CXX) $(CPPFLAGS) $(check_CXXFLAGS) -c $< -o $@

$(program_NAME): $(program_OBJS)
	$(LINK.cc) $(program_OBJS) -o $(program_NAME) $(LDLIBS)

check: $(check_NAME) check_statler check_examples check_moving output/check_heggie_hydro output/check_tidal_cutoff output/check_plan output/run_plan output/run_december output/diagnose_plan output/diagnose_conduction_boundary
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./output/check_plan
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./$(check_NAME)
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./check_statler
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./check_examples
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./output/diagnose_conduction_boundary
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./check_moving
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./output/check_heggie_hydro
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./output/check_tidal_cutoff
	python3 -m unittest discover -s test -p 'test_*.py'

output/check_tidal_cutoff: test/check_tidal_cutoff.o $(solver_check_OBJS)
	mkdir -p output
	$(CXX) $(check_CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LDLIBS)

output/run_december: test/run_december.cpp $(solver_check_OBJS) src/plan_december.hpp src/plan_reproduction.hpp
	mkdir -p output
	$(CXX) $(check_CXXFLAGS) $(LDFLAGS) test/run_december.cpp $(solver_check_OBJS) -o $@ $(LDLIBS)

output/check_plan: test/check_plan.cpp $(solver_check_OBJS) src/plan_reproduction.hpp src/plan_december.hpp
	mkdir -p output
	$(CXX) $(check_CXXFLAGS) $(LDFLAGS) test/check_plan.cpp $(solver_check_OBJS) -o $@ $(LDLIBS)

test/check_tidal_cutoff.o: test/check_tidal_cutoff.cpp $(program_HPP_SRCS)
	$(CXX) $(CPPFLAGS) $(check_CXXFLAGS) -c $< -o $@

output/check_heggie_hydro: test/check_heggie_hydro.o $(solver_check_OBJS)
	mkdir -p output
	$(CXX) $(check_CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LDLIBS)

test/check_heggie_hydro.o: test/check_heggie_hydro.cpp $(program_HPP_SRCS)
	$(CXX) $(CPPFLAGS) $(check_CXXFLAGS) -c $< -o $@

check-moving-symbolic: check_moving
	wolframscript -code 'Get["script/mathematica/moving_three_fluid_compiler.wl"]; If[TrueQ[MovingThreeFluid`allChecksPassed],Exit[0],Exit[1]]'
	OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./check_moving --export output/moving_matrix_fixture
	wolframscript -file script/mathematica/check_moving_cpp.wls
	wolframscript -file script/mathematica/export_moving_band_pattern.wls
	python3 script/mathematica/check_moving_bandwidth.py

check_statler: test/check_statler.o $(solver_check_OBJS)
	$(CXX) $(check_CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LDLIBS)

check_examples: test/check_examples.o $(solver_check_OBJS)
	$(CXX) $(check_CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LDLIBS)

check_moving: test/check_moving.o test/moving_three_fluid.o $(solver_check_OBJS)
	$(CXX) $(check_CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LDLIBS)

test/check_moving.o: test/check_moving.cpp $(program_HPP_SRCS)
	$(CXX) $(CPPFLAGS) $(check_CXXFLAGS) -c $< -o $@

test/moving_three_fluid.o: src/moving_three_fluid.cpp $(program_HPP_SRCS)
	$(CXX) $(CPPFLAGS) $(check_CXXFLAGS) -c $< -o $@

src/moving_three_fluid.o: src/moving_three_fluid.cpp $(program_HPP_SRCS)
	$(CXX) $(CPPFLAGS) $(check_CXXFLAGS) -c $< -o $@

test/check_examples.o: test/check_examples.cpp $(program_HPP_SRCS)
	$(CXX) $(CPPFLAGS) $(check_CXXFLAGS) -c $< -o $@

main-strict: test/main.o test/moving_three_fluid.o $(solver_check_OBJS)
	$(CXX) $(check_CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LDLIBS)

test/main.o: src/main.cpp $(program_HPP_SRCS)
	$(CXX) $(CPPFLAGS) $(check_CXXFLAGS) -c $< -o $@

test/check_statler.o: test/check_statler.cpp $(program_HPP_SRCS)
	$(CXX) $(CPPFLAGS) $(check_CXXFLAGS) -c $< -o $@

test/evolution.o: src/evolution.cpp $(program_HPP_SRCS)
	$(CXX) $(CPPFLAGS) $(check_CXXFLAGS) -c $< -o $@

test/statler_reproduction.o: src/statler_reproduction.cpp $(program_HPP_SRCS)
	$(CXX) $(CPPFLAGS) $(check_CXXFLAGS) -c $< -o $@

$(check_NAME): $(check_OBJS)
	$(CXX) $(check_CXXFLAGS) $(LDFLAGS) $(check_OBJS) -o $@ $(LDLIBS)

test/check_hydrostatic_relaxation.o: test/check_hydrostatic_relaxation.cpp $(program_H_SRCS) $(program_HPP_SRCS)
	$(CXX) $(CPPFLAGS) $(check_CXXFLAGS) -c $< -o $@

test/three_fluid.o: src/three_fluid.cpp $(program_H_SRCS) $(program_HPP_SRCS)
	$(CXX) $(CPPFLAGS) $(check_CXXFLAGS) -c $< -o $@

$(program_OBJS): $(program_H_SRCS) $(program_HPP_SRCS) $(program_CUH_SRCS) $(program_GEN_SRCS)

%.o: %.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@

%.s: %.cpp
	$(CXX) $(CXXFLAGS) -S -fverbose-asm $< -o $@

asm: $(program_CXX_ASMS)

clean:
	$(RM) $(program_NAME)
	$(RM) $(program_OBJS)
	$(RM) $(check_NAME)
	$(RM) $(check_OBJS)
	$(RM) check_statler check_examples main-strict test/check_statler.o test/check_examples.o test/main.o
	$(RM) check_moving test/check_moving.o test/moving_three_fluid.o
	$(RM) $(program_CXX_ASMS)
	$(RM) $(wildcard *~)
	$(RM) -r html latex

distclean: clean

show:
	echo $(CXX)
	echo $(GXX)
	echo $(GCC)
	echo $(LINK.cc)
	echo $(CC)
	echo $(CPP)
	echo $(RM)
	echo $(CXXFLAGS)
	echo $(NVCC)
	echo $(program_CXX_SRCS) "\n"
	echo $(program_HPP_SRCS) "\n"
	echo $(program_CXX_OBJS) "\n"
	echo $(program_OBJS) "\n"
	echo $(program_CU_SRCS) "\n"
	echo $(program_CUH_SRCS) "\n"
	echo $(program_CU_OBJS) "\n"
	echo $(device_link_OBJ) "\n"
	echo $(program_CXX_ASMS) "\n"
