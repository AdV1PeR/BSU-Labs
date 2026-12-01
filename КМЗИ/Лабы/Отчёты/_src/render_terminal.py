#!/usr/bin/env python3
"""Рисует «скриншот терминала» из текстового лога реального прогона программы.

Использование:
    python3 render_terminal.py <лог.txt> <скрин.png> [--title "..."]

Лог — обычный текст (UTF-8). Каждая строка выводится моноширинным шрифтом
DejaVu Sans Mono на тёмном фоне с заголовком окна.
"""

import argparse
import os
import sys

from PIL import Image, ImageDraw, ImageFont

FONT_MONO = "/usr/share/fonts/TTF/DejaVuSansMono.ttf"
FONT_UI = "/usr/share/fonts/TTF/DejaVuSans.ttf"

FONT_SIZE = 22
LINE_HEIGHT = 30
PAD = 26
HEADER_H = 46

BG = (22, 24, 28)
HEADER = (44, 47, 53)
HEADER_TEXT = (222, 222, 222)
FG = (222, 224, 228)
ACCENT = (171, 205, 239)


def load_lines(path):
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    lines = [line.rstrip() for line in text.split("\n")]
    while lines and not lines[0]:
        lines.pop(0)
    while lines and not lines[-1]:
        lines.pop()
    return lines


def render(lines, out_path, title="user@bgu:~/КМЗИ/Лабы"):
    mono = ImageFont.truetype(FONT_MONO, FONT_SIZE)
    ui = ImageFont.truetype(FONT_UI, 20)
    char_w = mono.getlength("M")
    max_chars = max((len(line) for line in lines), default=40)
    width = int(max(1100, char_w * max_chars + 2 * PAD + 10))
    height = HEADER_H + PAD + LINE_HEIGHT * len(lines) + PAD
    image = Image.new("RGB", (width, height), BG)
    draw = ImageDraw.Draw(image)

    draw.rectangle([0, 0, width, HEADER_H], fill=HEADER)
    for i, color in enumerate([(255, 95, 86), (255, 189, 46), (39, 201, 63)]):
        cx = 26 + i * 26
        draw.ellipse([cx - 8, HEADER_H // 2 - 8, cx + 8, HEADER_H // 2 + 8],
                     fill=color)
    draw.text((120, HEADER_H // 2), title, font=ui, fill=HEADER_TEXT,
              anchor="lm")

    y = HEADER_H + PAD // 2
    for line in lines:
        color = ACCENT if line.startswith("$") else FG
        draw.text((PAD, y), line, font=mono, fill=color)
        y += LINE_HEIGHT

    image.save(out_path, "PNG")
    return image.size


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("log")
    parser.add_argument("png")
    parser.add_argument("--title", default="user@bgu:~/КМЗИ/Лабы")
    args = parser.parse_args()
    size = render(load_lines(args.log), args.png, args.title)
    print("{}: {}".format(args.png, size))


if __name__ == "__main__":
    main()
