#!/usr/bin/env bash

set -u

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
BIN_DIR="$SCRIPT_DIR/bin"

build_labs() {
    printf 'Сборка всех лабораторных...\n'
    make -C "$SCRIPT_DIR" all || {
        printf 'Ошибка: сборка лабораторных не завершилась успешно.\n' >&2
        return 1
    }
}

run_lab() {
    local number="$1"
    printf '\n========== Лабораторная работа %s ==========\n' "$number"
    if [[ "$number" == "1" && "${2-}" == "demo" ]]; then
        printf '1\n1\nHello, world!\n3\n1\n5\n' | "$BIN_DIR/lab1"
    elif [[ "$number" == "7" && "${2-}" == "demo" ]]; then
        "$BIN_DIR/lab7" demo --out "$BIN_DIR/demo"
    else
        "$BIN_DIR/lab$number"
    fi
    local status=$?
    if (( status != 0 )); then
        printf 'Лабораторная работа %s завершилась с кодом %s.\n' \
            "$number" "$status" >&2
    fi
    return "$status"
}

run_all() {
    local number
    local failed=()
    for number in {1..7}; do
        if ! run_lab "$number" demo; then
            failed+=("$number")
        fi
    done

    printf '\n========== Итог запуска ==========\n'
    if (( ${#failed[@]} == 0 )); then
        printf 'Все лабораторные завершились успешно.\n'
        return 0
    fi

    printf 'С ошибкой завершились лабораторные: %s\n' "${failed[*]}" >&2
    return 1
}

usage() {
    printf 'Использование: %s [--all|--help]\n' "$0"
    printf '  без аргументов  — открыть клавиатурное меню\n'
    printf '  --all           — последовательно выполнить все лабораторные\n'
    printf '  --help          — показать эту справку\n'
}

case "${1-}" in
    --all)
        if (( $# != 1 )); then
            usage >&2
            exit 2
        fi
        build_labs || exit 1
        run_all
        exit $?
        ;;
    --help|-h)
        if (( $# != 1 )); then
            usage >&2
            exit 2
        fi
        usage
        exit 0
        ;;
    '')
        ;;
    *)
        usage >&2
        exit 2
        ;;
esac

if [[ ! -t 0 || ! -t 1 ]]; then
    printf 'Для клавиатурного меню запустите скрипт в интерактивном терминале.\n' >&2
    printf 'Для последовательного запуска используйте: %s --all\n' "$0" >&2
    exit 2
fi

build_labs || exit 1

items=(
    "Лабораторная работа 1 — Шифры Цезаря и Виженера"
    "Лабораторная работа 2 — Модульная арифметика"
    "Лабораторная работа 3 — BELT"
    "Лабораторная работа 4 — SHA-256"
    "Лабораторная работа 5 — RSA"
    "Лабораторная работа 6 — Диффи—Хеллман"
    "Лабораторная работа 7 — BIGN"
    "Запустить все лабораторные"
    "Выход"
)
selected=0
saved_tty_settings="$(stty -g)" || {
    printf 'Ошибка: не удалось сохранить настройки терминала.\n' >&2
    exit 1
}

restore_terminal() {
    stty "$saved_tty_settings" || {
        printf 'Ошибка: не удалось восстановить настройки терминала.\n' >&2
        return 1
    }
}

if ! stty -echo -icanon min 1 time 0; then
    printf 'Ошибка: не удалось включить режим клавиатурного меню.\n' >&2
    exit 1
fi
trap restore_terminal EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 143' TERM

draw_menu() {
    local i
    printf '\033[H\033[2J'
    printf 'Запуск лабораторных работ\n'
    printf 'Стрелки вверх/вниз — выбор, Enter — запуск, 1–9 — быстрый выбор.\n\n'
    for i in "${!items[@]}"; do
        if (( i == selected )); then
            printf '  \033[7m %d. %s \033[0m\n' "$((i + 1))" "${items[$i]}"
        else
            printf '    %d. %s\n' "$((i + 1))" "${items[$i]}"
        fi
    done
}

pause_after_run() {
    printf '\nНажмите любую клавишу, чтобы вернуться в меню...'
    IFS= read -rsn1 || true
}

while true; do
    draw_menu
    IFS= read -rsn1 key || break

    case "$key" in
        $'\x1b')
            IFS= read -rsn2 -t 0.1 sequence || sequence=''
            case "$sequence" in
                '[A')
                    selected=$(( (selected + ${#items[@]} - 1) % ${#items[@]} ))
                    ;;
                '[B')
                    selected=$(( (selected + 1) % ${#items[@]} ))
                    ;;
            esac
            ;;
        [1-9])
            selected=$((10#$key - 1))
            if (( selected == ${#items[@]} - 1 )); then
                break
            elif (( selected == ${#items[@]} - 2 )); then
                run_all || true
                pause_after_run
            else
                run_lab "$((selected + 1))" || true
                pause_after_run
            fi
            ;;
        ''|$'\n'|$'\r')
            if (( selected == ${#items[@]} - 1 )); then
                break
            elif (( selected == ${#items[@]} - 2 )); then
                run_all || true
                pause_after_run
            else
                run_lab "$((selected + 1))" || true
                pause_after_run
            fi
            ;;
    esac
done

printf '\n'
