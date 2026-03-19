# Quick Build Guide for ModCell HPC (C++ Version)

## Prerequisites
- MPI compiler (mpic++)
- GLPK library (set path in Makefile)
- C++11 or later compiler

## Building

### Main Application
```bash
cd src/
# Clean previous build
make clean

# Build (default: optimized)
make

# Or with specific flags:
make flags=develop    # Debug build
make flags=optimize   # Optimized with -march=native
make flags=portable   # Portable optimized build
```

### Library (libdom)
```bash
cd io/libdom/
make
```

## Compilation Options

### Static vs Dynamic Linking
```bash
make link=static    # Static link to GLPK (default)
make link=dynamic   # Dynamic link to GLPK
```

### Custom GLPK Path
Edit the Makefile and set:
```makefile
GLPK_DIR ?= /path/to/your/glpk-4.65
```

Or set as environment variable:
```bash
export GLPK_DIR=/path/to/your/glpk-4.65
make
```

## Running

### Single Process
```bash
./modcell /path/to/problem_dir output.pop [options]
```

### MPI Parallel
```bash
mpirun -np 4 ./modcell /path/to/problem_dir output.pop [options]
```

## Common Issues

### Error: "glpk.h: No such file or directory"
**Solution**: Set the correct GLPK_DIR path in the Makefile

### Error: "mpic++ command not found"  
**Solution**: Load MPI module or install OpenMPI/MPICH

### Link Errors with GLPK
**Solution**: Ensure GLPK is compiled and libglpk.a exists in $(GLPK_DIR)/src/.libs/

## Verification

After building, verify the executable:
```bash
./modcell --version
./modcell --help
```

Run a test case:
```bash
cd test/1
bash test.sh
```

## Performance Notes

- The C++ version maintains the same performance as the C version
- Use `flags=optimize` for best performance on your specific hardware
- Use `flags=portable` for binaries that run on different systems
- MPI scaling should be identical to the original C version
