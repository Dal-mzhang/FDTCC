CC ?= cc
CFLAGS ?= -O2
BIN ?= ../bin
SAC_PREFIX ?= /usr/local/sac
OPENMP_CFLAGS ?= -fopenmp
OPENMP_LDLIBS ?= -fopenmp
UNAME := $(shell uname -s)
ifeq ($(UNAME),Darwin)
LIBRARY = $(BIN)/libfdtcc.dylib
SHARED_FLAGS = -dynamiclib -Wl,-install_name,@rpath/libfdtcc.dylib
ifneq ($(findstring Apple clang,$(shell $(CC) --version)),)
OMP_PREFIX ?= $(if $(filter arm64,$(shell uname -m)),/opt/homebrew,/usr/local)/opt/libomp
OPENMP_CFLAGS = -Xpreprocessor -fopenmp -I$(OMP_PREFIX)/include
OPENMP_LDLIBS = -L$(OMP_PREFIX)/lib -lomp
endif
else
LIBRARY = $(BIN)/libfdtcc.so
SHARED_FLAGS = -shared
endif

.PHONY: all FDTCC clean
all: FDTCC
FDTCC: $(LIBRARY)

$(LIBRARY): FDTCC.o waveform.o | $(BIN)
	$(CC) $(CFLAGS) $(SHARED_FLAGS) $(LDFLAGS) -o $@ $^ $(OPENMP_LDLIBS) -L$(SAC_PREFIX)/lib -lsac -lsacio -lm $(LDLIBS)

%.o: %.c waveform.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -fPIC $(OPENMP_CFLAGS) -c -o $@ $<

$(BIN):
	mkdir -p $@

clean:
	$(RM) FDTCC.o waveform.o
