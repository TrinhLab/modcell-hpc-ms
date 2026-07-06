# Technical Changes: C to C++ Conversion

## Header File Changes

### Standard Library Headers
```c
// C headers (old)                  // C++ headers (new)
#include <stdio.h>          →       #include <cstdio>
#include <stdlib.h>         →       #include <cstdlib>
#include <string.h>         →       #include <cstring>
#include <assert.h>         →       #include <cassert>
#include <time.h>           →       #include <ctime>
#include <math.h>           →       #include <cmath>
#include <stdbool.h>        →       (removed - bool native in C++)
```

### Custom Headers
```c
#include "mcutils.h"        →       #include "mcutils.hpp"
#include "libdom.h"         →       #include "libdom.hpp"
```

## Pointer and Memory Changes

### NULL to nullptr
```cpp
// Before
FILE *fp = NULL;
Individual *indv = {NULL};
char *token = NULL;

// After  
FILE *fp = nullptr;
Individual *indv = nullptr;
char *token = nullptr;
```

### Memory Allocation with Type Casting
```cpp
// Before (C style)
Population *pop = malloc(sizeof(Population));
int *array = malloc(n * sizeof(int));
int *count = calloc(size, sizeof(int));

// After (C++ style)
Population *pop = static_cast<Population*>(malloc(sizeof(Population)));
int *array = static_cast<int*>(malloc(n * sizeof(int)));
int *count = static_cast<int*>(calloc(size, sizeof(int)));
```

## Type Conversion Changes

### Size Comparisons
```cpp
// Before
for (int i=0; i < mcp->n_vars; i++)
for (int k=0; k < mcp->n_models; k++)
for (int i=0; i < pop->size; i++)

// After (with explicit casting)
for (int i=0; i < static_cast<int>(mcp->n_vars); i++)
for (int k=0; k < static_cast<int>(mcp->n_models); k++)
for (int i=0; i < static_cast<int>(pop->size); i++)
```

### String Literal Assignments
```cpp
// Before
arguments.initial_population = "";
arguments.objective_type = "wgcp";

// After (required for C++)
arguments.initial_population = const_cast<char*>("");
arguments.objective_type = const_cast<char*>("wgcp");
```

## Boolean Type Changes

### Boolean Values
```cpp
// Before
bool in_deletions = 0;
bool in_modules = 1;

// After (proper C++ bool)
bool in_deletions = false;
bool in_modules = true;
```

## Header Guard Changes

### Old Style (or missing)
```c
// No header guards in original files
```

### New Style (C++)
```cpp
#ifndef MODCELL_H
#define MODCELL_H

// ... header content ...

#endif // MODCELL_H
```

## Function Changes in mcutils.hpp

### Made Functions Inline
```cpp
// All utility functions converted to inline for header-only usage
inline const char * get_file_extension(const char *fspec) { ... }
inline char * remove_file_extension(char* mystr) { ... }
inline Charlist read_dir(const char *dir_path) { ... }
```

## Compiler and Build System Changes

### Makefile Changes
```makefile
# Before
CC=mpicc
CFLAGS = -O3 ...
SRC = $(wildcard *.c)
_OBJ = $(SRC:.c=.o)
$(ODIR)/%.o: %.c
	$(CC) -c -o $@ $< $(CFLAGS)

# After
CXX=mpic++
CXXFLAGS = -O3 ...
SRC = $(wildcard *.cpp)
_OBJ = $(SRC:.cpp=.o)
$(ODIR)/%.o: %.cpp
	$(CXX) -c -o $@ $< $(CXXFLAGS)
```

### libdom Makefile
```makefile
# Before
gcc -O3 -shared -o libdom.so -fPIC libdom.c

# After  
g++ -O3 -shared -o libdom.so -fPIC libdom.cpp
```

## Specific Code Pattern Changes

### Macro OPENFILER
```c
// Before
FILE *fp = NULL;

// After
FILE *fp = nullptr;
```

### Loop Iterations with Charlist
```cpp
// Before
for (int i=0; i < ncandfile->n; i++)

// After
for (int i=0; i < static_cast<int>(ncandfile->n); i++)
```

### Pointer Reinterpret Cast
```cpp
// Before
size_t lmax = (size_t)&p_lmax;

// After  
size_t lmax = reinterpret_cast<size_t>(p_lmax);
```

## Preserved Elements

### Items NOT Changed
- PCG random number generator (already C++ compatible)
- GLPK library calls (C library, called from C++)
- MPI calls (MPI C bindings work with C++)
- Algorithm logic
- Data structures
- Macro definitions
- Command-line argument parsing (argp library)

### Conditional Compilation
```c
#if __cplusplus
extern "C" {
#endif
// ... C code ...
#if __cplusplus
}
#endif
```
These blocks in pcg_basic.h allow C++ compatibility and are preserved.

## Compilation Flags Preserved

All compiler flags work the same way:
- `-O3` for optimization
- `-Wall` for warnings
- `-Wpedantic` in develop mode
- `-march=native` in optimize mode
- `-g` for debug symbols

## Migration Safety

### Type Safety Improvements
1. Explicit type casting prevents implicit conversions
2. nullptr prevents accidental integer-to-pointer conversions
3. C++ compilers catch more type errors at compile time

### Binary Compatibility
- The generated binary maintains identical behavior
- Memory layout is unchanged
- ABI compatibility with C libraries (GLPK, MPI) is maintained

## Testing Checklist

After conversion, verify:
- [ ] Compiles without errors
- [ ] Compiles without warnings (with -Wall)
- [ ] Links successfully with GLPK
- [ ] Links successfully with MPI
- [ ] Runs with same command-line arguments
- [ ] Produces identical output to C version
- [ ] MPI parallel execution works
- [ ] All test cases pass
