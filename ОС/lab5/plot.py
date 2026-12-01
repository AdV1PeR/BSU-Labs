#!/usr/bin/env python3
import csv
import sys


def main():
    if len(sys.argv) != 3:
        raise SystemExit(f"Usage: {sys.argv[0]} INPUT.csv OUTPUT.svg")
    with open(sys.argv[1], newline="", encoding="utf-8") as source:
        rows = list(csv.DictReader(source))
    width, height = 800, 480
    left, right, top, bottom = 80, 30, 35, 65
    xs = [int(row["logical_blocks"]) for row in rows]
    ys = [int(row["inspected_disk_blocks"]) for row in rows]
    x_max, y_max = max(xs), max(ys)
    points = [
        (left + x / x_max * (width - left - right),
         height - bottom - y / y_max * (height - top - bottom))
        for x, y in zip(xs, ys)
    ]
    polyline = " ".join(f"{x:.1f},{y:.1f}" for x, y in points)
    with open(sys.argv[2], "w", encoding="utf-8") as output:
        output.write(
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
            f'viewBox="0 0 {width} {height}">\n'
            '<rect width="100%" height="100%" fill="white"/>\n'
            '<text x="400" y="24" text-anchor="middle" font-family="sans-serif" '
            'font-size="18">ФС: просмотр блока при размещении списка блоков</text>\n'
            f'<path d="M{left},{top} V{height-bottom} H{width-right}" fill="none" '
            'stroke="black"/>\n'
            f'<polyline points="{polyline}" fill="none" stroke="#14804a" '
            'stroke-width="3"/>\n'
            f'<text x="400" y="{height-18}" text-anchor="middle" '
            'font-family="sans-serif">Логических блоков файла</text>\n'
            f'<text x="18" y="220" transform="rotate(-90 18 220)" text-anchor="middle" '
            'font-family="sans-serif">Просмотрено блоков диска</text>\n'
        )
        for tick in range(5):
            x = left + tick / 4 * (width - left - right)
            y = height - bottom - tick / 4 * (height - top - bottom)
            output.write(
                f'<text x="{x:.1f}" y="{height-bottom+20}" text-anchor="middle" '
                f'font-family="sans-serif" font-size="12">{x_max*tick//4}</text>\n'
                f'<text x="{left-10}" y="{y+4:.1f}" text-anchor="end" '
                f'font-family="sans-serif" font-size="12">{y_max*tick//4}</text>\n'
            )
        output.write("</svg>\n")


if __name__ == "__main__":
    main()
