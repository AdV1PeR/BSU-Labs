#!/usr/bin/env bash
set -euo pipefail

if (( $# != 2 )); then
    printf 'Использование: %s DIRECTORY_1 DIRECTORY_2\n' "$0" >&2
    exit 2
fi

dir1=$1
dir2=$2
[[ -d "$dir1" ]] || { printf 'Каталог не найден: %s\n' "$dir1" >&2; exit 1; }
[[ -d "$dir2" ]] || { printf 'Каталог не найден: %s\n' "$dir2" >&2; exit 1; }

files1=()
files2=()
while IFS= read -r -d '' path; do files1+=("$path"); done < <(find "$dir1" -maxdepth 1 -type f -print0 | sort -z)
while IFS= read -r -d '' path; do files2+=("$path"); done < <(find "$dir2" -maxdepth 1 -type f -print0 | sort -z)

comparisons=0
matches=0
for left in "${files1[@]}"; do
    for right in "${files2[@]}"; do
        ((comparisons += 1))
        if cmp -s -- "$left" "$right"; then
            ((matches += 1))
            printf 'Совпадают: %s == %s\n' "$left" "$right"
        fi
    done
done
printf 'Просмотрено файлов: %d (каталог 1: %d, каталог 2: %d)\n' \
    "$(( ${#files1[@]} + ${#files2[@]} ))" "${#files1[@]}" "${#files2[@]}"
printf 'Сравнений: %d; совпадающих пар: %d\n' "$comparisons" "$matches"
