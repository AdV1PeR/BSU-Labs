#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"
gcc -std=c11 -Wall -Wextra -Werror -O2 process_demo.c -o process_demo
gcc -std=c11 -Wall -Wextra -Werror -O2 search_bytes.c -o search_bytes

if [[ ${1-} == test ]]; then
    output=$(./process_demo)
    [[ $(grep -c 'pid=' <<< "$output") -eq 3 ]]
    grep -q 'PID TTY' <<< "$output"
    temporary=$(mktemp -d)
    trap 'rm -rf -- "$temporary"' EXIT
    printf 'xxpatternxx\n' > "$temporary/has match.txt"
    printf 'without the token\n' > "$temporary/other.txt"
    output=$(./search_bytes "$temporary" 1 pattern)
    grep -q 'has match.txt.*найдено' <<< "$output"
    grep -q 'other.txt.*не найдено' <<< "$output"
    printf 'Лабораторная 2: проверки пройдены.\n'
    exit 0
fi

printf 'Лабораторная 2 — вариант 4\n'
printf '1) Родитель и два потомка (fork)\n'
printf '2) Поиск последовательности байт отдельными процессами\n'
printf '0) Назад\n'
read -r -p 'Выбор: ' choice
case "$choice" in
    1) ./process_demo ;;
    2)
        read -r -p 'Каталог: ' directory
        read -r -p 'Максимум параллельных процессов N: ' maximum
        read -r -p 'Искомая последовательность (1–254 байта): ' pattern
        ./search_bytes "$directory" "$maximum" "$pattern"
        ;;
    0) exit 0 ;;
    *) printf 'Неизвестный пункт меню.\n' >&2; exit 2 ;;
esac
