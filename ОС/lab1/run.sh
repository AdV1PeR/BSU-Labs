#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"

if [[ ${1-} == test ]]; then
    temporary=$(mktemp -d)
    trap 'rm -rf -- "$temporary"' EXIT
    mkdir "$temporary/a" "$temporary/b"
    printf same > "$temporary/a/one"
    printf same > "$temporary/b/two"
    printf different > "$temporary/b/three"
    result=$(./compare_files.sh "$temporary/a" "$temporary/b")
    grep -q 'Совпадают:' <<< "$result"
    grep -q 'совпадающих пар: 1' <<< "$result"
    ./arguments.sh "$temporary/args.txt" one 'two words' | grep -q '2: two words'
    grep -q 'Количество аргументов: 2' "$temporary/args.txt"
    printf '#include <stdio.h>\nint main(void){puts("HELLO Ubuntu");return 0;}\n' > "$temporary/program.c"
    printf 'notes\n' > "$temporary/notes.txt"
    ./list_extension.sh "$temporary/list.txt" "$temporary" c >/dev/null
    grep -q 'program.c' "$temporary/list.txt"
    ! grep -q 'notes.txt' "$temporary/list.txt"
    (cd "$temporary" && "$ROOT_DIR/compile_run.sh" program.c program) | grep -q 'HELLO Ubuntu'
    printf 'Лабораторная 1: проверки пройдены.\n'
    exit 0
fi

printf 'Лабораторная 1 — вариант 4\n'
printf '1) Компиляция и запуск HELLO Ubuntu\n'
printf '2) Показать аргументы и записать их в файл\n'
printf '3) Найти файлы по расширению в каталоге\n'
printf '4) Поиск одинакового содержимого в двух каталогах (вариант 4)\n'
printf '5) Запустить проверки\n'
printf '0) Назад\n'
read -r -p 'Выбор: ' choice
case "$choice" in
    1) ./compile_run.sh hello.c hello ;;
    2)
        read -r -p 'Файл для записи: ' output
        read -r -p 'Аргументы через пробел: ' args
        # Intentional splitting mirrors the command-line arguments exercise.
        read -r -a parsed_args <<< "$args"
        ./arguments.sh "$output" "${parsed_args[@]}"
        ;;
    3)
        read -r -p 'Файл результата: ' output
        read -r -p 'Каталог: ' directory
        read -r -p 'Расширение (например, c): ' extension
        ./list_extension.sh "$output" "$directory" "$extension"
        ;;
    4)
        read -r -p 'Первый каталог: ' dir1
        read -r -p 'Второй каталог: ' dir2
        ./compare_files.sh "$dir1" "$dir2"
        ;;
    5)
        "$0" test
        ;;
    0) exit 0 ;;
    *) printf 'Неизвестный пункт меню.\n' >&2; exit 2 ;;
esac
