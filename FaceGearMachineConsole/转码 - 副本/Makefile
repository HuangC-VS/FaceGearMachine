# Makefile for Worm Machining System
# Fortran conversion from Mathematica notebook

# Compiler settings
FC = gfortran
FFLAGS = -O2 -Wall -Wextra -std=f2008
DEBUG_FLAGS = -g -O0 -Wall -Wextra -std=f2008 -fcheck=all -fbacktrace
LDFLAGS = 

# Source files
SOURCES = worm_machining_complete.f90
OBJECTS = $(SOURCES:.f90=.o)
EXECUTABLE = worm_machining

# Default target
all: $(EXECUTABLE)

# Debug build
debug: FFLAGS = $(DEBUG_FLAGS)
debug: $(EXECUTABLE)

# Build executable
$(EXECUTABLE): $(OBJECTS)
	$(FC) $(FFLAGS) -o $@ $^ $(LDFLAGS)

# Compile source files
%.o: %.f90
	$(FC) $(FFLAGS) -c $< -o $@

# Clean build artifacts
clean:
	rm -f $(OBJECTS) $(EXECUTABLE) *.mod

# Clean output files
clean-output:
	rm -f *.dat *.nc

# Clean everything
distclean: clean clean-output

# Run the program
run: $(EXECUTABLE)
	./$(EXECUTABLE)

# Install (copy to /usr/local/bin)
install: $(EXECUTABLE)
	cp $(EXECUTABLE) /usr/local/bin/

# Uninstall
uninstall:
	rm -f /usr/local/bin/$(EXECUTABLE)

# Help
help:
	@echo "Available targets:"
	@echo "  all        - Build the executable (default)"
	@echo "  debug      - Build with debug flags"
	@echo "  clean      - Remove object files and executable"
	@echo "  clean-output - Remove output files (*.dat, *.nc)"
	@echo "  distclean  - Remove all generated files"
	@echo "  run        - Build and run the program"
	@echo "  install    - Install to /usr/local/bin"
	@echo "  uninstall  - Remove from /usr/local/bin"
	@echo "  help       - Show this help message"

# Phony targets
.PHONY: all debug clean clean-output distclean run install uninstall help
