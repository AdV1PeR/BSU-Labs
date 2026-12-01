#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"
gcc -std=c11 -Wall -Wextra -Werror -O2 memory_manager.c memory_cli.c -o memory_cli
gcc -std=c11 -Wall -Wextra -Werror -O2 memory_manager.c test_memory.c -o test_memory
gcc -std=c11 -Wall -Wextra -Werror -O2 memory_manager.c benchmark.c -o benchmark

case ${1-} in
    test)
        ./test_memory
        ;;
    bench)
        ./benchmark > benchmark.csv
        python3 plot.py benchmark.csv benchmark.svg
        printf 'Нагрузочный тест записан в benchmark.csv; график: benchmark.svg\n'
        ;;
    *)
        printf 'Лабораторная 4 — вариант 4: сегментное разбиение памяти\n'
        printf '1) Интерактивный менеджер\n2) Модульные тесты\n3) Нагрузочный тест и график\n0) Назад\n'
        read -r -p 'Выбор: ' choice
        case "$choice" in
            1) ./memory_cli ;;
            2) ./test_memory ;;
            3) "$0" bench ;;
            0) exit 0 ;;
            *) printf 'Неизвестный пункт меню.\n' >&2; exit 2 ;;
        esac
        ;;
esac
