#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
selection=0
options=("Лабораторная 1 — Bash" "Лабораторная 2 — процессы" \
         "Лабораторная 3 — потоки и события" "Лабораторная 4 — сегментная память" \
         "Лабораторная 5 — файловая система" "Тесты всех лабораторных" "Выход")

draw_menu() {
    if [[ -t 1 ]]; then
        clear
    fi
    printf 'Операционные системы — вариант 4\n'
    printf 'Стрелки ↑/↓, Enter или клавиши 1–5; t — тесты, q — выход\n\n'
    local i
    for i in "${!options[@]}"; do
        if (( i == selection )); then
            printf '  > %s\n' "${options[$i]}"
        else
            printf '    %s\n' "${options[$i]}"
        fi
    done
}

while true; do
    draw_menu
    key=''
    IFS= read -r -n1 key || exit 0
    if [[ "$key" == $'\x1b' ]]; then
        IFS= read -r -n2 -t 1 key || true
        case "$key" in
            '[A') selection=$(((selection + ${#options[@]} - 1) % ${#options[@]})) ;;
            '[B') selection=$(((selection + 1) % ${#options[@]})) ;;
        esac
        continue
    fi
    activate=0
    case "$key" in
        q|Q) exit 0 ;;
        t|T) selection=5; activate=1 ;;
        1|2|3|4|5) selection=$((key - 1)); activate=1 ;;
        '') activate=1 ;;
        *) continue ;;
    esac
    (( activate == 1 )) || continue
    case "$selection" in
        0) "$ROOT_DIR/lab1/run.sh" ;;
        1) "$ROOT_DIR/lab2/run.sh" ;;
        2) "$ROOT_DIR/lab3/run.sh" ;;
        3) "$ROOT_DIR/lab4/run.sh" ;;
        4) "$ROOT_DIR/lab5/run.sh" ;;
        5)
            "$ROOT_DIR/lab1/run.sh" test
            "$ROOT_DIR/lab2/run.sh" test
            "$ROOT_DIR/lab3/run.sh" test
            "$ROOT_DIR/lab4/run.sh" test
            "$ROOT_DIR/lab5/run.sh" test
            ;;
        6) exit 0 ;;
    esac
    printf '\nНажмите любую клавишу для возврата в меню...'
    IFS= read -r -n1 || true
done
