#!/usr/bin/env bash
set -euo pipefail

if (( $# < 1 )); then
    printf 'Использование: %s OUTPUT_FILE [ARG ...]\n' "$0" >&2
    exit 2
fi

output=$1
shift
{
    printf 'Количество аргументов: %d\n' "$#"
    index=1
    for argument in "$@"; do
        printf '%d: %s\n' "$index" "$argument"
        ((index += 1))
    done
} | tee "$output"
