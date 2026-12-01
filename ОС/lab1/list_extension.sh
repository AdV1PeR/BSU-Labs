#!/usr/bin/env bash
set -euo pipefail

if (( $# != 3 )); then
    printf 'Использование: %s OUTPUT_FILE DIRECTORY EXTENSION\n' "$0" >&2
    exit 2
fi

output=$1
directory=$2
extension=${3#.}
[[ -d "$directory" ]] || { printf 'Каталог не найден: %s\n' "$directory" >&2; exit 1; }

find "$directory" -maxdepth 1 -type f -name "*.$extension" -print | sort | tee "$output"
