CXX ?= c++
AR ?= ar
CXXFLAGS ?= -O2
HDF5IO ?= no
BUILD_DIR ?= build$(if $(filter yes,$(HDF5IO)),-hdf5)
FFTW_LIBS ?= -lfftw3
LAPACK_LIBS ?= -llapack -lblas

LIB_SOURCES = solver.cpp control.cpp initial.cpp fields.cpp checkpoint.cpp diagnostics.cpp nonlinear.cpp
LIB_SOURCES += step.cpp params.cpp fd_init.cpp fft.cpp snapshot.cpp
LIB_OBJECTS = $(LIB_SOURCES:%.cpp=$(BUILD_DIR)/%.o)
LIBRARY = $(BUILD_DIR)/libnscouette.a

ifeq ($(HDF5IO),yes)
HDF5_CFLAGS ?= $(shell pkg-config --cflags hdf5-serial)
HDF5_LIBS ?= $(shell pkg-config --libs hdf5-serial)
$(BUILD_DIR)/snapshot.o: CPPFLAGS += -DHDF5IO $(HDF5_CFLAGS)
endif

.PHONY: all
all: $(LIBRARY) $(BUILD_DIR)/nsCouette

$(LIBRARY): $(LIB_OBJECTS)
	$(AR) rcs $@ $^

$(BUILD_DIR)/nsCouette: $(BUILD_DIR)/main.o $(LIBRARY)
	$(CXX) $(LDFLAGS) -o $@ $^ $(FFTW_LIBS) $(LAPACK_LIBS) $(HDF5_LIBS) -lm $(LDLIBS)

$(BUILD_DIR)/%.o: src/%.cpp | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) -Iinclude $(CXXFLAGS) -std=c++20 -Wall -Wextra -Wpedantic -ffp-contract=off -MMD -MP -c $< -o $@

$(BUILD_DIR):
	mkdir -p $@

-include $(LIB_OBJECTS:.o=.d) $(BUILD_DIR)/main.d
