#!/bin/bash
# fpm wrapper for GNU/Linux and macOS; the only place where compiler flags are defined for fpm.
# Usage: ./build_fpm.sh [compiler] [profile] [fpm command and arguments]
# Example: ./build_fpm.sh gfortran release
#          ./build_fpm.sh ifx debug run --example example_Bezier

set -e

COMPILER=${1:-gfortran}
PROFILE=${2:-release}
shift $(( $# < 2 ? $# : 2 ))
[ $# -eq 0 ] && set -- build

case "$COMPILER" in
    gfortran)
        FLAGS="-ffree-line-length-none -Wrealloc-lhs"
        LINK_ARGS=()
        ;;
    ifx)
        FLAGS="-extend-source -assume realloc_lhs"
        LINK_ARGS=(--link-flag "-qmkl")
        ;;
    *)
        echo "Error: Unknown compiler: $COMPILER (supported: gfortran, ifx)"
        exit 1
        ;;
esac

case "$PROFILE" in
    debug|release) ;;
    *)
        echo "Error: Unknown profile: $PROFILE (supported: debug, release)"
        exit 1
        ;;
esac

echo "fpm $1 | compiler: $COMPILER | profile: $PROFILE"
fpm "$1" --compiler "$COMPILER" --profile "$PROFILE" --flag "$FLAGS" "${LINK_ARGS[@]}" "${@:2}"
