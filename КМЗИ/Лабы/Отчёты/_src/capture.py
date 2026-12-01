#!/usr/bin/env python3
"""Снимает реальные сеансы работы программ КМЗИ и рисует скриншоты терминала.

Скрипт запускает bash в псевдотерминале, вводит команды и реакции на запросы
программ, сохраняет транскрипт в _assets/logs и PNG в _assets/screens.
"""

import io
import os
import re
import shutil
import sys

import pexpect

HERE = os.path.dirname(os.path.abspath(__file__))
REPORTS = os.path.dirname(HERE)
LABS = os.path.dirname(REPORTS)
ASSETS = os.path.join(REPORTS, "_assets")
LOGS = os.path.join(ASSETS, "logs")
SCREENS = os.path.join(ASSETS, "screens")

PROMPT = "user@bgu:~/КМЗИ/Лабы$ "

sys.path.insert(0, HERE)
from render_terminal import load_lines, render  # noqa: E402

ANSI = re.compile(r"\x1b\[[0-9;?]*[a-zA-Z]|\x1b\][^\x07]*\x07")


def ensure_dirs():
    for path in (LOGS, SCREENS):
        os.makedirs(path, exist_ok=True)


def clean(text):
    text = ANSI.sub("", text)
    lines = []
    for line in text.replace("\r\n", "\n").replace("\r", "\n").split("\n"):
        line = line.rstrip()
        if line.strip() in ("exit", "logout"):
            continue
        lines.append(line)
    while lines and not lines[0].strip():
        lines.pop(0)
    while lines and not lines[-1].strip():
        lines.pop()
    return "\n".join(lines) + "\n"


def session(name, title, command, steps, prelude=(), postlude=(),
            timeout=10):
    env = dict(os.environ)
    env["PS1"] = PROMPT
    env["TERM"] = "xterm"
    child = pexpect.spawn("/bin/bash", ["--noprofile", "--norc"],
                          cwd=LABS, env=env, encoding="utf-8", timeout=timeout,
                          dimensions=(50, 130))
    buffer = io.StringIO()
    child.logfile_read = buffer
    try:
        child.expect("\\$ ")
        for line in prelude:
            child.sendline(line)
            child.expect("\\$ ")
        child.sendline(command)
        for prompt, answer in steps:
            child.expect_exact(prompt)
            child.sendline(answer)
        for line in postlude:
            child.sendline(line)
            child.expect("\\$ ")
    finally:
        child.sendline("exit")
        try:
            child.expect(pexpect.EOF, timeout=timeout)
        except pexpect.TIMEOUT:
            child.close(force=True)

    text = clean(buffer.getvalue())
    log_path = os.path.join(LOGS, name + ".txt")
    with open(log_path, "w", encoding="utf-8") as fh:
        fh.write(text)
    png_path = os.path.join(SCREENS, name + ".png")
    size = render(load_lines(log_path), png_path, title)
    print("{} -> {} {}".format(name, png_path, size))


def option(value):
    return [("Select option: ", value)]


def input_line(text):
    return [("Text: ", text)]


def source(value):
    return [("Select source: ", value)]


def destination(value):
    return [("Select destination: ", value)]


def caesar(mode, text, shift):
    return (option(mode) + source("1") + input_line(text) +
            [("Shift: ", shift)] + destination("1"))


def vigenere(mode, text, key):
    return (option(mode) + source("1") + input_line(text) +
            [("Key (Latin or Russian letters): ", key)] + destination("1"))


LAB1_CAESAR = caesar("1", "Hello, world!", "3") + caesar("2", "Khoor, zruog!", "3") + option("5")
LAB1_VIGENERE = vigenere("3", "HELLO", "KEY") + vigenere("4", "RIJVS", "KEY") + option("5")
LAB1_RU = (caesar("1", "Привет, мир!", "3") +
           vigenere("3", "Привет, Ёж!", "КЛЮЧ") +
           vigenere("4", "Ъьжщпю, Дю!", "КЛЮЧ") + option("5"))
LAB1_FILES = (option("3") + source("2") +
              [("Input file path: ", "/tmp/kmzi/in.txt"),
               ("Key (Latin or Russian letters): ", "KEY")] +
              destination("2") +
              [("Output file path: ", "/tmp/kmzi/out.txt")] + option("5"))
LAB1_ERRORS = (option("9") + option("abc") + option("1") + source("5") +
               option("1") + source("1") + input_line("Test") +
               [("Shift: ", "not-a-number")] + option("5"))


LAB3_KEY = ("000102030405060708090a0b0c0d0e0f"
            "101112131415161718191a1b1c1d1e1f")
LAB3_IV = "102030405060708090a0b0c0d0e0f000"


def capture_lab1():
    session("lab1_caesar", "user@bgu:~/КМЗИ/Лабы", "./bin/lab1", LAB1_CAESAR)
    session("lab1_vigenere", "user@bgu:~/КМЗИ/Лабы", "./bin/lab1", LAB1_VIGENERE)
    session("lab1_ru", "user@bgu:~/КМЗИ/Лабы", "./bin/lab1", LAB1_RU,
            prelude=["mkdir -p /tmp/kmzi",
                     "printf 'Файл для проверки\\n' > /tmp/kmzi/in.txt"],
            postlude=[])
    session("lab1_files", "user@bgu:~/КМЗИ/Лабы", "./bin/lab1", LAB1_FILES,
            prelude=["mkdir -p /tmp/kmzi",
                     "printf 'Файл для проверки\\n' > /tmp/kmzi/in.txt"],
            postlude=["echo -n 'содержимое out.txt: '; cat /tmp/kmzi/out.txt"])
    session("lab1_errors", "user@bgu:~/КМЗИ/Лабы", "./bin/lab1", LAB1_ERRORS)


def capture_lab2():
    session("lab2_demo", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab2 --csv /tmp/kmzi/lab2_bench.csv", [],
            prelude=["mkdir -p /tmp/kmzi"], timeout=120)
    session("lab2_cli", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab2 $B $E $M --out /tmp/kmzi/lab2_out.txt", [],
            prelude=["mkdir -p /tmp/kmzi",
                     "B=12345678901234567890; E=12345; M=1000000007"],
            postlude=["cat /tmp/kmzi/lab2_out.txt"], timeout=60)
    session("lab2_error", "user@bgu:~/КМЗИ/Лабы", "./bin/lab2 5 3 1000", [])


def capture_lab3():
    os.makedirs("/tmp/kmzi", exist_ok=True)
    with open("/tmp/kmzi/m.txt", "w", encoding="utf-8") as fh:
        fh.write("Файл BELT\n")
    with open("/tmp/kmzi/k.txt", "w", encoding="utf-8") as fh:
        fh.write(LAB3_KEY + "\n")
    with open("/tmp/kmzi/v.txt", "w", encoding="utf-8") as fh:
        fh.write(LAB3_IV + "\n")
    session("lab3_demo", "user@bgu:~/КМЗИ/Лабы", "./bin/lab3", [], timeout=30)
    session("lab3_cli", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab3 -m 'BELT test' -o /tmp/kmzi/o.txt", [],
            postlude=["cat /tmp/kmzi/o.txt"], timeout=30)
    session("lab3_files", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab3 -M /tmp/kmzi/m.txt -K /tmp/kmzi/k.txt -V /tmp/kmzi/v.txt",
            [], timeout=30)
    session("lab3_error", "user@bgu:~/КМЗИ/Лабы", "./bin/lab3 -k 1234", [])


def capture_lab4():
    os.makedirs("/tmp/kmzi", exist_ok=True)
    with open("/tmp/kmzi/lab4_msg.txt", "w", encoding="utf-8") as fh:
        fh.write("Сообщение из файла для SHA-256\n")
    with open("/tmp/kmzi/lab4_key.txt", "w", encoding="utf-8") as fh:
        fh.write("секретный ключ")
    session("lab4_demo", "user@bgu:~/КМЗИ/Лабы", "./bin/lab4", [], timeout=30)
    session("lab4_cli", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab4 -m 'abc' -o /tmp/kmzi/lab4_out.txt", [],
            postlude=["cat /tmp/kmzi/lab4_out.txt"], timeout=30)
    session("lab4_hmac", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab4 -H -M /tmp/kmzi/lab4_msg.txt -K /tmp/kmzi/lab4_key.txt",
            [], timeout=30)
    session("lab4_error", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab4 -M /tmp/kmzi/no_such_file.txt", [], timeout=30)


def capture_lab5():
    os.makedirs("/tmp/kmzi", exist_ok=True)
    with open("/tmp/kmzi/lab5_msg.txt", "w", encoding="utf-8") as fh:
        fh.write("Файл RSA")
    session("lab5_demo", "user@bgu:~/КМЗИ/Лабы", "./bin/lab5", [], timeout=120)
    session("lab5_cli", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab5 -m 'secret' -b 256 -o /tmp/kmzi/lab5_out.txt", [],
            postlude=["head -8 /tmp/kmzi/lab5_out.txt"], timeout=120)
    session("lab5_file", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab5 -M /tmp/kmzi/lab5_msg.txt -b 256", [], timeout=120)
    session("lab5_error", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab5 -m 'long message' -b 64", [], timeout=120)


def capture_lab6():
    session("lab6_demo", "user@bgu:~/КМЗИ/Лабы", "./bin/lab6 -b 128", [],
            timeout=60)
    session("lab6_small", "user@bgu:~/КМЗИ/Лабы", "./bin/lab6 -b 48", [],
            timeout=60)
    session("lab6_help", "user@bgu:~/КМЗИ/Лабы", "./bin/lab6 --help", [],
            timeout=30)
    session("lab6_error", "user@bgu:~/КМЗИ/Лабы", "./bin/lab6 -b 8", [],
            timeout=30)


def capture_lab7():
    session("lab7_selftest", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab7 selftest", [], timeout=30)
    session("lab7_keygen", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab7 keygen --out /tmp/lab7_demo", [], timeout=30)
    session("lab7_sign", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab7 sign --text \"hello, Bign!\" --out /tmp/lab7_demo",
            [], timeout=30)
    session("lab7_verify", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab7 verify --file /tmp/lab7_demo/message.txt.signed "
            "--out /tmp/lab7_demo", [], timeout=30)
    session("lab7_invalid", "user@bgu:~/КМЗИ/Лабы",
            "./bin/lab7 verify --file /tmp/lab7_demo/other.txt "
            "--out /tmp/lab7_demo", [], timeout=30,
            prelude=["printf 'tampered' > /tmp/lab7_demo/other.txt",
                     "./bin/lab7 sign --file /tmp/lab7_demo/other.txt "
                     "--out /tmp/lab7_demo >/dev/null",
                     "printf 'Xampered' > /tmp/lab7_demo/other.txt"])


def main():
    ensure_dirs()
    capture_lab1()
    capture_lab2()
    capture_lab3()
    capture_lab4()
    capture_lab5()
    capture_lab6()
    capture_lab7()
    shutil.copyfile("/tmp/kmzi/lab2_bench.csv",
                    os.path.join(LOGS, "lab2_bench.csv"))


if __name__ == "__main__":
    main()
