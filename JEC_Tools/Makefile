# Compiler and flags
CXX      = g++
#CXXFLAGS = -Wall -O2 $(shell root-config --cflags)
#LDFLAGS  = $(shell root-config --libs)

# Target executable and source files
TARGET   = runEventLoop
SRCS     = main.cpp LoopingInterface.C LoopingInterface2.C LoopingInterfaceSMS.C JEC_Helper.cpp
OBJS     = $(SRCS:.cpp=.o)
OBJS     := $(OBJS:.C=.o)

# Default rule: build the executable
all: $(TARGET)

# 2. correctionlib paths
#CORR_DIR    = corrlib/install/correctionlib
#CORR_INC    = -I$(CORR_DIR)/include
#CORR_LIBS   = -L$(CORR_DIR)/lib -lcorrectionlib -Wl,-rpath,$(abspath $(CORR_DIR)/lib)
#can point at corrlib built inside cvmfs
CORRLIB_INC := $(shell scram tool tag correctionlib INCLUDE)
CORRLIB_LIB := $(shell scram tool tag correctionlib LIBDIR)

CXXFLAGS += -I$(CORRLIB_INC) $(shell root-config --cflags)
LDFLAGS  += -L$(CORRLIB_LIB) -Wl,-rpath,$(CORRLIB_LIB) -lcorrectionlib $(shell root-config --libs)



# Link object files into the final executable
$(TARGET): $(OBJS)
	$(CXX) -o $@ $^ $(LDFLAGS) $(CORR_LIBS)

# Compile .cpp files to .o
%.o: %.cpp
	$(CXX) $(CXXFLAGS) $(CORR_INC) -c $< -o $@

# Compile .C files to .o
%.o: %.C LoopingInterface.h LoopingInterface2.h LoopingINterfaceSMS.h JEC_Helper.h
	$(CXX) $(CXXFLAGS) $(CORR_INC) -c $< -o $@

# Clean up build artifacts
clean:
	rm -f $(OBJS) $(TARGET)

