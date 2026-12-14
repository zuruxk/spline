import csv
from pathlib import Path
import matplotlib.pyplot as plt

DATA_FILE = Path(__file__).with_name("plot_data.csv")


def main():
    if not DATA_FILE.exists():
        raise SystemExit(
            "Файл plot_data.csv не найден. Сначала запустите ./spline, "
            "постройте сплайны и завершите или оставьте программу запущенной."
        )

    curves = {"data": ([], []), "cubic": ([], []), "bspline": ([], [])}
    with DATA_FILE.open(newline="", encoding="utf-8") as file:
        for row in csv.DictReader(file):
            key = row["series"]
            curves[key][0].append(float(row["x"]))
            curves[key][1].append(float(row["y"]))

    if not curves["data"][0] or not curves["cubic"][0] or not curves["bspline"][0]:
        raise SystemExit("В plot_data.csv нет всех необходимых рядов данных.")

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(*curves["cubic"], label="Кубический сплайн", linewidth=2.2)
    ax.plot(*curves["bspline"], label="B-сплайн (МНК)", linewidth=2.2)
    ax.scatter(*curves["data"], label="Исходные узлы", color="black", s=48, zorder=3)
    ax.set_title("Сравнение кубического сплайна и B-сплайна")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
