#!/usr/bin/env bash
set -euo pipefail

if (( $# != 2 )); then
    printf 'Использование: %s SOURCE_FILE OUTPUT_EXECUTABLE\n' "$0" >&2
    exit 2
fi

source_file=$1
output_file=$2
[[ -f "$source_file" ]] || { printf 'Исходный файл не найден: %s\n' "$source_file" >&2; exit 1; }
gcc -Wall -Wextra -Werror "$source_file" -o "$output_file"
if [[ "$output_file" == */* ]]; then
    "$output_file"
else
    "./$output_file"
fi
