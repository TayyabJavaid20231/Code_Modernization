CC ?= cc
CFLAGS ?= -O2
HDF5IO ?= no
BUILD_DIR ?= build$(if $(filter yes,$(HDF5IO)),-hdf5)
FFTW_LIBS ?= -lfftw3
LAPACK_LIBS ?= -llapack -lblas

SOURCES = main.c control.c initial.c fields.c checkpoint.c diagnostics.c nonlinear.c
SOURCES += step.c params.c fd_init.c fft.c snapshot.c
OBJECTS = $(SOURCES:%.c=$(BUILD_DIR)/%.o)

ifeq ($(HDF5IO),yes)
HDF5_CFLAGS ?= $(shell pkg-config --cflags hdf5-serial)
HDF5_LIBS ?= $(shell pkg-config --libs hdf5-serial)
$(BUILD_DIR)/snapshot.o: CPPFLAGS += -DHDF5IO $(HDF5_CFLAGS)
endif

.PHONY: all
all: $(BUILD_DIR)/nsCouette

$(BUILD_DIR)/nsCouette: $(OBJECTS)
	$(CC) $(LDFLAGS) -o $@ $^ $(FFTW_LIBS) $(LAPACK_LIBS) $(HDF5_LIBS) -lm $(LDLIBS)

$(BUILD_DIR)/%.o: src/%.c | $(BUILD_DIR)
	$(CC) $(CPPFLAGS) -Iinclude $(CFLAGS) -std=c11 -Wall -Wextra -Wpedantic -ffp-contract=off -MMD -MP -c $< -o $@

$(BUILD_DIR):
	mkdir -p $@

-include $(OBJECTS:.o=.d)
