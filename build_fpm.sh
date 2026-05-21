#!/bin/bash
# Build script for FLIES using fpm
# Usage: ./build_fpm.sh [compiler] [profile]
# Example: ./build_fpm.sh gfortran release
#          ./build_fpm.sh ifx debug

set -e  # Exit on error

COMPILER=${1:-gfortran}
PROFILE=${2:-release}

echo "=========================================="
echo "Building FLIES with fpm"
echo "Compiler: $COMPILER"
echo "Profile: $PROFILE"
echo "=========================================="

# Detect OS
if [[ "$OSTYPE" == "linux-gnu"* ]]; then
    OS="linux"
elif [[ "$OSTYPE" == "darwin"* ]]; then
    OS="macos"
elif [[ "$OSTYPE" == "msys" || "$OSTYPE" == "win32" ]]; then
    OS="windows"
else
    OS="unknown"
fi

echo "Detected OS: $OS"
echo

# Build based on compiler and OS
if [ "$COMPILER" == "gfortran" ]; then
    echo "Building with gfortran..."
    fpm build --profile $PROFILE
elif [ "$COMPILER" == "ifx" ]; then
    if [ "$OS" == "linux" ] || [ "$OS" == "macos" ]; then
        echo "Building with ifx on $OS..."
        if [ "$PROFILE" == "release" ]; then
            fpm build --profile ifx-linux
        else
            fpm build --profile debug --compiler ifx
        fi
    elif [ "$OS" == "windows" ]; then
        echo "Building with ifx on Windows..."
        fpm build --profile ifx-windows
    else
        echo "Error: Unsupported OS for ifx: $OS"
        exit 1
    fi
else
    echo "Error: Unknown compiler: $COMPILER"
    echo "Supported compilers: gfortran, ifx"
    exit 1
fi

echo
echo "=========================================="
echo "Build completed successfully!"
echo "=========================================="
echo
echo "To run examples:"
echo "  fpm run --example example_Bezier --profile $PROFILE"
echo "  fpm run --example example_BSpline --profile $PROFILE"
echo "  fpm run --example example_surface --profile $PROFILE"
echo "  fpm run --example example_intersection --profile $PROFILE"
echo "  fpm run --example example_blend_curve --profile $PROFILE"
echo "  fpm run --example example_cs_intersection --profile $PROFILE"
