#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"
g++ -std=c++17 -Wall -Wextra -Werror -O2 -pthread downloader.cpp -o downloader

if [[ ${1-} == test ]]; then
    temporary=$(mktemp -d)
    trap 'rm -rf -- "$temporary"' EXIT
    printf 'test image bytes\n' > "$temporary/source.png"
    printf 'second image bytes\n' > "$temporary/second.jpg"
    printf 'file://%s\nfile://%s\n\n' "$temporary/source.png" "$temporary/second.jpg" |
        ./downloader "$temporary/out" "$temporary/download.log"
    cmp "$temporary/source.png" "$temporary/out/image_1.png"
    cmp "$temporary/second.jpg" "$temporary/out/image_2.jpg"
    [[ $(grep -c 'start url=' "$temporary/download.log") -eq 2 ]]
    [[ $(grep -c 'completed ' "$temporary/download.log") -eq 2 ]]
    printf 'Лабораторная 3: проверки пройдены.\n'
    exit 0
fi

./downloader
