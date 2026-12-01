#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"
g++ -std=c++17 -Wall -Wextra -Werror -O2 fs_cli.cpp -o fs_cli
g++ -std=c++17 -Wall -Wextra -Werror -O2 test_filesystem.cpp -o test_filesystem
g++ -std=c++17 -Wall -Wextra -Werror -O2 benchmark.cpp -o benchmark

case ${1-} in
    test)
        ./test_filesystem
        printf 'Лабораторная 5: проверки пройдены.\n'
        ;;
    bench)
        ./benchmark > benchmark.csv
        python3 plot.py benchmark.csv benchmark.svg
        printf 'Нагрузочный тест записан в benchmark.csv; график: benchmark.svg\n'
        ;;
    *)
        printf 'Лабораторная 5 — вариант 4: одноуровневая ФС со списком блоков\n'
        printf '1) Интерактивная файловая система\n2) Модульные тесты\n3) Нагрузочный тест и график\n0) Назад\n'
        read -r -p 'Выбор: ' choice
        case "$choice" in
            1) ./fs_cli ;;
            2) ./test_filesystem ;;
            3) "$0" bench ;;
            0) exit 0 ;;
            *) printf 'Неизвестный пункт меню.\n' >&2; exit 2 ;;
        esac
        ;;
esac
