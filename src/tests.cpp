#include "spline.h"
#include <cmath>
#include <iostream>
#include <stdexcept>

void check(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

bool near(double a, double b, double eps = 1e-8) {
    return std::abs(a - b) <= eps * (1.0 + std::max(std::abs(a), std::abs(b)));
}

int main() {
    try {
        // 1. Кубический сплайн интерполирует исходные узлы
        std::vector<Point> p = {{0, 0}, {1, 1}, {2, 0}, {3, 1}, {4, 0}};
        CubicSpline c(p);
        for (const auto& v : p) check(near(c.evaluate(v.x), v.y), "Cubic interpolation failed");

        // 2. После изменения обеих координат сохраняется интерполяция
        c.updatePoint(2, 2.2, 1.5);
        check(near(c.evaluate(2.2), 1.5), "Cubic update failed");

        // 3. B-сплайн: проверка конечности результата и обновления точки
        BSpline b(p, 5);
        for (double x = 0; x <= 4; x += 0.1)
            check(std::isfinite(b.evaluate(x)), "B-spline produced non-finite value");
        b.updatePoint(2, 2.2, 1.5);
        check(std::isfinite(b.evaluate(2.2)), "B-spline update failed");

        // 4. Некорректное перемещение не должно менять данные объекта
        bool thrown = false;
        try { c.updatePoint(2, 4.5, 1.0); }
        catch (const std::exception&) { thrown = true; }
        check(thrown, "Invalid x order was not rejected");
        check(near(c.evaluate(2.2), 1.5), "Object changed after rejected update");

        // 5. B-сплайн запрещает выход за исходный диапазон узлового вектора
        thrown = false;
        try { b.updatePoint(1, -0.5, 2.0); }
        catch (const std::exception&) { thrown = true; }
        check(thrown, "B-spline range violation was not rejected");

        std::cout << "Все тесты пройдены.\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "ТЕСТ НЕ ПРОЙДЕН: " << e.what() << '\n';
        return 1;
    }
}
