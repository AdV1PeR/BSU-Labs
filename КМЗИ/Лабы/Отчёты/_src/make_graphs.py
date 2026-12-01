#!/usr/bin/env python3
"""Строит графики по логам реальных прогонов лабораторных работ КМЗИ."""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 12, "axes.titlesize": 13,
                     "axes.labelsize": 12, "legend.fontsize": 11})

HERE = os.path.dirname(os.path.abspath(__file__))
REPORTS = os.path.dirname(HERE)
LOGS = os.path.join(REPORTS, "_assets", "logs")
GRAPHS = os.path.join(REPORTS, "_assets", "graphs")


def lab2():
    sizes, ordinary, montgomery = [], [], []
    with open(os.path.join(LOGS, "lab2_bench.csv"), encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith("size,"):
                continue
            bits, t_ord, t_mont, _init = line.split(",")
            sizes.append(int(bits))
            ordinary.append(float(t_ord))
            montgomery.append(float(t_mont))

    fig, ax = plt.subplots(figsize=(8.6, 5.2))
    ax.plot(sizes, ordinary, "o-", color="#1f4e79", linewidth=2,
            label="обычное возведение в степень")
    ax.plot(sizes, montgomery, "s--", color="#c00000", linewidth=2,
            label="возведение по Монтгомери")
    ax.set_xlabel("размер чисел, бит")
    ax.set_ylabel("время выполнения, мс")
    ax.set_yscale("log")
    ax.grid(True, which="both", linestyle=":", linewidth=0.7)
    ax.legend(loc="upper left")
    ax.set_title("Зависимость времени возведения в степень от размера чисел")
    fig.tight_layout()
    out = os.path.join(GRAPHS, "lab2_bench.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(out)


def main():
    os.makedirs(GRAPHS, exist_ok=True)
    lab2()


if __name__ == "__main__":
    main()
