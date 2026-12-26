#!/usr/bin/env bash
set -euo pipefail
case "${0##*/}" in
    cc) compiler=$REAL_CC;;
    cxx) compiler=$REAL_CXX;;
    *) exit 2;;
esac
args=("$@")
compile=0
for arg in "$@"; do
    case "$arg" in
        -c) compile=1;;
        *.c|*.cc|*.cpp|*.cxx)
            if [[ -f $arg ]]; then
                compile=1
                if [[ -n ${SOURCE_TRACE:-} ]]; then
                    sha256sum -- "$arg" >> "$SOURCE_TRACE"
                fi
            fi;;
    esac
done
if ((compile)) && [[ -n ${EXPERIMENT_CFLAG:-} ]]; then
    args+=("$EXPERIMENT_CFLAG")
fi
{ printf '%q ' "$compiler" "${args[@]}"; printf '\n'; } >> "$COMPILER_TRACE"
# Only the compiler metadata probe is expected during follow-up measurements.
if [[ ${NO_COMPILATION:-0} == 1 ]] && ! [[ $# == 1 && $1 == --version ]]; then
    echo "Unexpected compiler invocation during a prebuilt-kernel measurement" >&2
    exit 1
fi
exec "$compiler" "${args[@]}"
