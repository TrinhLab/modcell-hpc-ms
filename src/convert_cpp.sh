#!/bin/bash
# Script to convert C headers to C++ headers in cpp files

for file in moea.cpp module_minimizer.cpp; do
    sed -i 's/#include <stdlib\.h>/#include <cstdlib>/g' "$file"
    sed -i 's/#include <time\.h>/#include <ctime>/g' "$file"
    sed -i 's/malloc(/static_cast<void*>(malloc(/g' "$file"
    sed -i 's/ = NULL/ = nullptr/g' "$file"
    sed -i 's/(NULL)/(nullptr)/g' "$file"
    sed -i 's/, NULL/, nullptr/g' "$file"
    sed -i 's/!= NULL/!= nullptr/g' "$file"
    sed -i 's/== NULL/== nullptr/g' "$file"
done
