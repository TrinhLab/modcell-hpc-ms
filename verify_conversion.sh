#!/bin/bash
# Verification script for C++ conversion of ModCell HPC

echo "================================================"
echo "ModCell HPC C++ Conversion Verification Script"
echo "================================================"
echo ""

# Color codes
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

# Check for required files
echo "1. Checking for C++ source files..."
REQUIRED_CPP=(
    "src/modcell.cpp"
    "src/init.cpp"
    "src/functions.cpp"
    "src/moea.cpp"
    "src/module_minimizer.cpp"
    "src/pcg_basic.cpp"
)

all_present=true
for file in "${REQUIRED_CPP[@]}"; do
    if [ -f "$file" ]; then
        echo -e "  ${GREEN}✓${NC} $file"
    else
        echo -e "  ${RED}✗${NC} $file (MISSING)"
        all_present=false
    fi
done

# Check for headers
echo ""
echo "2. Checking for C++ header files..."
REQUIRED_HEADERS=(
    "src/modcell.h"
    "src/mcutils.hpp"
    "io/libdom/libdom.hpp"
)

for file in "${REQUIRED_HEADERS[@]}"; do
    if [ -f "$file" ]; then
        echo -e "  ${GREEN}✓${NC} $file"
    else
        echo -e "  ${RED}✗${NC} $file (MISSING)"
        all_present=false
    fi
done

# Check for Makefiles
echo ""
echo "3. Checking for updated Makefiles..."
if grep -q "CXX=mpic++" src/Makefile 2>/dev/null; then
    echo -e "  ${GREEN}✓${NC} src/Makefile uses C++ compiler"
else
    echo -e "  ${RED}✗${NC} src/Makefile not updated"
    all_present=false
fi

if grep -q "g++ -O3 -shared" io/libdom/Makefile 2>/dev/null; then
    echo -e "  ${GREEN}✓${NC} io/libdom/Makefile uses C++ compiler"
else
    echo -e "  ${RED}✗${NC} io/libdom/Makefile not updated"
    all_present=false
fi

# Check for old C files (should still be present as backup)
echo ""
echo "4. Checking for original C files (backup)..."
OLD_C_FILES=(
    "src/modcell.c"
    "src/init.c"
    "src/functions.c"
)

for file in "${OLD_C_FILES[@]}"; do
    if [ -f "$file" ]; then
        echo -e "  ${GREEN}✓${NC} $file (preserved as backup)"
    else
        echo -e "  ${YELLOW}⚠${NC} $file (not found - optional)"
    fi
done

# Check for NULL/nullptr conversion
echo ""
echo "5. Checking for proper C++ conversions..."
if ! grep -q "= NULL" src/modcell.cpp 2>/dev/null; then
    echo -e "  ${GREEN}✓${NC} modcell.cpp: NULL converted to nullptr"
else
    echo -e "  ${YELLOW}⚠${NC} modcell.cpp: Still contains NULL (should be nullptr)"
fi

if grep -q "static_cast" src/modcell.cpp 2>/dev/null; then
    echo -e "  ${GREEN}✓${NC} modcell.cpp: Uses static_cast"
else
    echo -e "  ${YELLOW}⚠${NC} modcell.cpp: May need static_cast additions"
fi

if grep -q "#include <cstdlib>" src/modcell.cpp 2>/dev/null; then
    echo -e "  ${GREEN}✓${NC} modcell.cpp: Uses C++ headers"
else
    echo -e "  ${YELLOW}⚠${NC} modcell.cpp: May still use C headers"
fi

# Check for documentation
echo ""
echo "6. Checking for documentation..."
DOC_FILES=(
    "CPP_CONVERSION_SUMMARY.md"
    "BUILD_GUIDE.md"
    "TECHNICAL_CHANGES.md"
)

for file in "${DOC_FILES[@]}"; do
    if [ -f "$file" ]; then
        echo -e "  ${GREEN}✓${NC} $file"
    else
        echo -e "  ${YELLOW}⚠${NC} $file (documentation missing)"
    fi
done

# Try compilation test
echo ""
echo "7. Testing compilation..."
if [ -d "src/obj" ]; then
    echo "  Cleaning previous build..."
    cd src && make clean > /dev/null 2>&1
    
    echo "  Attempting to compile (may fail if GLPK not configured)..."
    if make > /tmp/modcell_build.log 2>&1; then
        echo -e "  ${GREEN}✓${NC} Compilation successful!"
    else
        echo -e "  ${YELLOW}⚠${NC} Compilation failed (check GLPK_DIR in Makefile)"
        echo "    See /tmp/modcell_build.log for details"
    fi
    cd ..
else
    echo -e "  ${YELLOW}⚠${NC} src/obj directory not found"
fi

# Summary
echo ""
echo "================================================"
if $all_present; then
    echo -e "${GREEN}All required files are present!${NC}"
else
    echo -e "${YELLOW}Some files are missing - please review above${NC}"
fi
echo "================================================"
echo ""
echo "Next steps:"
echo "1. Review any warnings above"
echo "2. Set GLPK_DIR in src/Makefile to your GLPK installation"
echo "3. Run 'cd src && make' to build"
echo "4. Test with existing test cases in test/ directory"
echo "5. Compare outputs with original C version"
echo ""
