# =============================================================================
# MCNT — Monte Carlo Neutral Transport Code (Clean Open-Source Build)
# =============================================================================
# Usage:
#   make                   # Standard build (classical B2 grid, capacity 98x38)
#   make -j4               # Parallel build
#   make WIDE=1 -j4        # Wide-grid build (flattened B2 cells, capacity 20000x1)
#   make HDF5_DIR=/path    # Custom HDF5 installation prefix
#   make clean             # Remove build artifacts
#
# Compile-time grid capacities can also be overridden on the command line:
#   make NT_POLOIDAL_GRID=128 NT_RADIAL_GRID=48 NT_MAX_TARGETS=120
# =============================================================================

CXX      ?= g++
WIDE     ?= 0
OPT      ?= -O3

BIN_DIR  ?= bin
OBJ_DIR  ?= build/obj
TARGET   ?= $(BIN_DIR)/mcnt

# Optional Git commit hash embedded into --version and HDF5 metadata
GIT_COMMIT ?= $(shell git rev-parse --short HEAD 2>/dev/null || echo "release")

# Grid capacity defaults (must be >= N_poloidal, N_radial, and TargetCount())
ifeq ($(WIDE),1)
  NT_POLOIDAL_GRID ?= 20000
  NT_RADIAL_GRID   ?= 1
  NT_MAX_TARGETS   ?= 2000
  OBJ_DIR          := build/obj_wide
  TARGET           := $(BIN_DIR)/mcnt_wide
else
  NT_POLOIDAL_GRID ?= 98
  NT_RADIAL_GRID   ?= 38
  NT_MAX_TARGETS   ?= 80
endif

# HDF5 C++ discovery:
#   1. Explicit HDF5_DIR=/path/to/hdf5
#   2. pkg-config (hdf5_cpp / hdf5-serial)
#   3. Standard Ubuntu/Debian paths (/usr/include/hdf5/serial)
ifdef HDF5_DIR
  HDF5_INC  := -I$(HDF5_DIR)/include
  HDF5_LIBS := -L$(HDF5_DIR)/lib -Wl,-rpath,$(HDF5_DIR)/lib -lhdf5_cpp -lhdf5
else
  PKG_HDF5_CFLAGS := $(shell pkg-config --cflags hdf5_cpp 2>/dev/null || pkg-config --cflags hdf5-serial 2>/dev/null)
  PKG_HDF5_LIBS   := $(shell pkg-config --libs hdf5_cpp 2>/dev/null || pkg-config --libs hdf5-serial 2>/dev/null)
  ifneq ($(strip $(PKG_HDF5_LIBS)),)
    HDF5_INC  := $(PKG_HDF5_CFLAGS)
    HDF5_LIBS := $(PKG_HDF5_LIBS)
  else ifneq ($(wildcard /usr/include/hdf5/serial/H5Cpp.h),)
    HDF5_INC  := -I/usr/include/hdf5/serial
    HDF5_LIBS := -L/usr/lib/x86_64-linux-gnu/hdf5/serial -lhdf5_cpp -lhdf5
  else
    HDF5_INC  :=
    HDF5_LIBS := -lhdf5_cpp -lhdf5
  endif
endif

CXXFLAGS := -std=gnu++17 $(OPT) -fopenmp -Wall -Wno-unused-variable -Wno-sign-compare \
            -Iinclude $(HDF5_INC) \
            -DNT_POLOIDAL_GRID=$(NT_POLOIDAL_GRID) \
            -DNT_RADIAL_GRID=$(NT_RADIAL_GRID) \
            -DNT_MAX_TARGETS=$(NT_MAX_TARGETS) \
            -DNT_GIT_COMMIT=\"$(GIT_COMMIT)\"

LDFLAGS  := -fopenmp
LDLIBS   := $(HDF5_LIBS) -lm

SRCS     := $(sort $(wildcard src/*.cpp))
OBJS     := $(patsubst src/%.cpp,$(OBJ_DIR)/%.o,$(SRCS))
DEPS     := $(OBJS:.o=.d)

.PHONY: all clean dirs info

all: dirs $(TARGET)

dirs:
	@mkdir -p $(BIN_DIR) $(OBJ_DIR)

$(TARGET): $(OBJS)
	$(CXX) $(LDFLAGS) -o $@ $^ $(LDLIBS)
	@echo "Built $(TARGET) (WIDE=$(WIDE), grid capacity $(NT_POLOIDAL_GRID)x$(NT_RADIAL_GRID), max targets $(NT_MAX_TARGETS))"

$(OBJ_DIR)/%.o: src/%.cpp | dirs
	$(CXX) $(CXXFLAGS) -MMD -MP -c $< -o $@

-include $(DEPS)

info:
	@echo "CXX        = $(CXX)"
	@echo "TARGET     = $(TARGET)"
	@echo "WIDE       = $(WIDE)"
	@echo "GRID CAP   = $(NT_POLOIDAL_GRID) x $(NT_RADIAL_GRID) (max targets: $(NT_MAX_TARGETS))"
	@echo "HDF5_INC   = $(HDF5_INC)"
	@echo "HDF5_LIBS  = $(HDF5_LIBS)"
	@echo "GIT_COMMIT = $(GIT_COMMIT)"

clean:
	rm -rf build $(BIN_DIR)/mcnt $(BIN_DIR)/mcnt_wide
