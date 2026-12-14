#include "spline.h"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

// Записывает точки и выборки обеих кривых в CSV для Python-визуализатора.
void exportPlotData(const CubicSpline& cubic, const BSpline& bspline) {
    const auto& points = cubic.points();
    const double xmin = points.front().x;
    const double xmax = points.back().x;
    const int samples = std::max(400, static_cast<int>(points.size()) * 100);
    std::ofstream out("plot_data.csv");
    if (!out) throw std::runtime_error("Не удалось создать plot_data.csv");
    out << "series,x,y\n" << std::setprecision(17);
    for (const auto& p : points) out << "data," << p.x << ',' << p.y << '\n';
    for (int i = 0; i <= samples; ++i) {
        const double x = xmin + (xmax - xmin) * i / samples;
        out << "cubic," << x << ',' << cubic.evaluate(x) << '\n';
        out << "bspline," << x << ',' << bspline.evaluate(x) << '\n';
    }
}

void printResults(const CubicSpline& cubic, const BSpline& bspline) {
    cubic.printPolynomials(std::cout);
    bspline.printModel(std::cout);
    exportPlotData(cubic, bspline);
    std::cout << "\nДанные для графика сохранены в plot_data.csv.\n"
              << "Чтобы открыть график, выполните в другом терминале: python3 plot_splines.py\n";
}

int main() {
    try {
        int n;
        std::cout << "Количество исходных точек (не менее 4): ";
        if (!(std::cin >> n) || n < 4) throw std::runtime_error("Некорректное количество точек.");

        std::vector<Point> points(n);
        std::cout << "Введите пары x y в порядке возрастания x:\n";
        for (int i = 0; i < n; ++i) {
            std::cout << "Точка " << i << ": ";
            if (!(std::cin >> points[i].x >> points[i].y)) throw std::runtime_error("Ошибка ввода точки.");
        }
        validatePoints(points);

        int k;
        std::cout << "Количество коэффициентов B-сплайна (4.." << n << "): ";
        if (!(std::cin >> k)) throw std::runtime_error("Ошибка ввода.");

        CubicSpline cubic(points);
        BSpline bspline(points, k);
        std::cout << std::setprecision(10);
        printResults(cubic, bspline);

        std::cout << "\nКоманды:\n"
                  << "1 — вычислить оба сплайна в x\n"
                  << "2 — изменить точку (индексация с 0)\n"
                  << "3 — повторно вывести формулы и обновить данные графика\n"
                  << "0 — выход\n";
        while (true) {
            int command;
            std::cout << "\nКоманда: ";
            if (!(std::cin >> command)) break;
            if (command == 0) break;
            if (command == 1) {
                double x;
                std::cout << "x = ";
                if (!(std::cin >> x)) throw std::runtime_error("Ошибка ввода x.");
                std::cout << "Кубический сплайн: " << cubic.evaluate(x) << '\n';
                std::cout << "B-сплайн:         " << bspline.evaluate(x) << '\n';
            } else if (command == 2) {
                int index;
                double x, y;
                std::cout << "Индекс новой точки, x, y: ";
                if (!(std::cin >> index >> x >> y)) throw std::runtime_error("Ошибка ввода новой точки.");
                // B-сплайн проверяет фиксированный диапазон; при ошибке оба объекта остаются неизменными.
                bspline.updatePoint(index, x, y);
                cubic.updatePoint(index, x, y);
                std::cout << "Точка обновлена, оба сплайна пересчитаны.\n";
                printResults(cubic, bspline);
            } else if (command == 3) {
                printResults(cubic, bspline);
            } else std::cout << "Неизвестная команда.\n";
        }
    } catch (const std::exception& e) {
        std::cerr << "Ошибка: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
