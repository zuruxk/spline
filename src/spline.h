#ifndef SPLINE_H
#define SPLINE_H

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <ostream>
#include <iomanip>
#include <string>
#include <vector>

struct Point {
    double x, y;
};

inline void validatePoints(const std::vector<Point>& points) {
    if (points.size() < 3) throw std::invalid_argument("Нужно минимум 3 точки.");
    for (std::size_t i = 0; i < points.size(); ++i) {
        if (!std::isfinite(points[i].x) || !std::isfinite(points[i].y))
            throw std::invalid_argument("Координаты должны быть конечными числами.");
        if (i && !(points[i].x > points[i - 1].x))
            throw std::invalid_argument("Координаты x должны строго возрастать.");
    }
}

// Естественный интерполяционный кубический сплайн
class CubicSpline {
    std::vector<Point> pts;
    std::vector<double> h, M;

    void rebuild() {
        const int n = static_cast<int>(pts.size());
        h.resize(n - 1);
        for (int i = 0; i < n - 1; ++i) h[i] = pts[i + 1].x - pts[i].x;

        M.assign(n, 0.0); // M[0] = M[n-1] = 0.
        const int q = n - 2;
        if (q <= 0) return;

        std::vector<double> a(q), b(q), c(q), d(q);
        for (int r = 0; r < q; ++r) {
            const int i = r + 1;
            const double sum = h[i - 1] + h[i];
            a[r] = (r == 0) ? 0.0 : h[i - 1] / sum;
            b[r] = 2.0;
            c[r] = (r == q - 1) ? 0.0 : h[i] / sum;
            d[r] = 6.0 / sum * ((pts[i + 1].y - pts[i].y) / h[i] - (pts[i].y - pts[i - 1].y) / h[i - 1]);
        }

        // Метод Томаса
        for (int i = 1; i < q; ++i) {
            const double factor = a[i] / b[i - 1];
            b[i] -= factor * c[i - 1];
            d[i] -= factor * d[i - 1];
        }
        std::vector<double> sol(q);
        sol[q - 1] = d[q - 1] / b[q - 1];
        for (int i = q - 2; i >= 0; --i)
            sol[i] = (d[i] - c[i] * sol[i + 1]) / b[i];
        for (int i = 0; i < q; ++i) M[i + 1] = sol[i];
    }

public:
    explicit CubicSpline(const std::vector<Point>& points) : pts(points) {
        validatePoints(pts);
        rebuild();
    }

    void updatePoint(int index, double newX, double newY) {
        if (index < 0 || index >= static_cast<int>(pts.size()))
            throw std::out_of_range("Неверный индекс точки.");
        if (!std::isfinite(newX) || !std::isfinite(newY))
            throw std::invalid_argument("Координаты должны быть конечными числами.");
        auto candidate = pts;
        candidate[index] = {newX, newY};
        validatePoints(candidate);
        pts.swap(candidate);
        rebuild(); // x изменился - изменились h и матрица системы
    }

    double evaluate(double x) const {
        if (!std::isfinite(x)) throw std::invalid_argument("Аргумент должен быть конечным.");
        int i;
        if (x <= pts.front().x) i = 0;
        else if (x >= pts.back().x) i = static_cast<int>(pts.size()) - 2;
        else i = static_cast<int>(std::upper_bound(
            pts.begin(), pts.end(), x,
            [](double v, const Point& p) { return v < p.x; }) - pts.begin()) - 1;

        const double hi = h[i], dx = x - pts[i].x;
        const double a = pts[i].y;
        const double b = (pts[i + 1].y - pts[i].y) / hi - hi * (2 * M[i] + M[i + 1]) / 6.0;
        const double c = M[i] / 2.0;
        const double d = (M[i + 1] - M[i]) / (6.0 * hi);
        return a + b * dx + c * dx * dx + d * dx * dx * dx;
    }

    const std::vector<Point>& points() const { return pts; }

    void printPolynomials(std::ostream& out) const {
        out << "\nКУБИЧЕСКИЙ СПЛАЙН (естественные граничные условия)\n";
        out << "На каждом интервале S_i(x) = a_i + b_i*(x-x_i) + c_i*(x-x_i)^2 + d_i*(x-x_i)^3\n";
        out << std::setprecision(10);
        for (std::size_t i = 0; i + 1 < pts.size(); ++i) {
            const double hi = h[i];
            const double a = pts[i].y;
            const double b = (pts[i + 1].y - pts[i].y) / hi - hi * (2 * M[i] + M[i + 1]) / 6.0;
            const double c = M[i] / 2.0;
            const double d = (M[i + 1] - M[i]) / (6.0 * hi);
            out << "Интервал [" << pts[i].x << ", " << pts[i + 1].x << "]:\n";
            out << "S_" << i << "(x) = " << a << " + (" << b << ")*(x-" << pts[i].x << ") + (" << c << ")*(x-" << pts[i].x << ")^2 + (" << d << ")*(x-" << pts[i].x << ")^3\n";
        }
    }
};

class BSpline {
    static constexpr int degree = 3;
    std::vector<Point> pts;
    int nBasis;
    double xmin, xmax;
    std::vector<double> knots;
    std::vector<std::vector<double>> rows; // Строки дизайн-матрицы A
    std::vector<std::vector<double>> normal; // A^T A
    std::vector<std::vector<double>> L; // Разложение Холецкого, сохраняется между обновлениями y
    std::vector<double> rhs, coeff;

    std::vector<double> basis(double x) const {
        const int total = static_cast<int>(knots.size()) - 1;
        std::vector<double> N(total, 0.0);
        if (x == xmax) {
            std::vector<double> result(nBasis, 0.0);
            result[nBasis - 1] = 1.0;
            return result;
        }
        for (int i = 0; i < total; ++i)
            if (knots[i] <= x && x < knots[i + 1]) N[i] = 1.0;

        for (int p = 1; p <= degree; ++p) {
            std::vector<double> next(total - p, 0.0);
            for (int i = 0; i < total - p; ++i) {
                const double leftDen = knots[i + p] - knots[i];
                const double rightDen = knots[i + p + 1] - knots[i + 1];
                if (leftDen > 0) next[i] += (x - knots[i]) / leftDen * N[i];
                if (rightDen > 0) next[i] += (knots[i + p + 1] - x) / rightDen * N[i + 1];
            }
            N.swap(next);
        }
        N.resize(nBasis);
        return N;
    }

    void buildKnots() {
        knots.assign(nBasis + degree + 1, 0.0);
        for (int i = 0; i <= degree; ++i) {
            knots[i] = xmin;
            knots[nBasis + i] = xmax;
        }
        const int internal = nBasis - degree - 1;
        for (int j = 1; j <= internal; ++j)
            knots[degree + j] = xmin + (xmax - xmin) * j / (internal + 1);
    }

    void solveWithFactor() {
        std::vector<double> z(nBasis);
        for (int i = 0; i < nBasis; ++i) {
            double s = rhs[i];
            for (int j = std::max(0, i - degree); j < i; ++j) s -= L[i][j] * z[j];
            z[i] = s / L[i][i];
        }
        coeff.assign(nBasis, 0.0);
        for (int i = nBasis - 1; i >= 0; --i) {
            double s = z[i];
            for (int j = i + 1; j <= std::min(nBasis - 1, i + degree); ++j)
                s -= L[j][i] * coeff[j];
            coeff[i] = s / L[i][i];
        }
    }

    void factorAndSolve() {
        // Матрица A^T A
        L.assign(nBasis, std::vector<double>(nBasis, 0.0));
        for (int i = 0; i < nBasis; ++i) {
            for (int j = std::max(0, i - degree); j <= i; ++j) {
                double s = normal[i][j];
                for (int k = std::max(0, i - degree); k < j; ++k)
                    s -= L[i][k] * L[j][k];
                if (i == j) {
                    if (s <= 1e-12) throw std::runtime_error("Матрица МНК не положительно определена. Измените число коэффициентов.");
                    L[i][j] = std::sqrt(s);
                } else L[i][j] = s / L[j][j];
            }
        }
        solveWithFactor();
    }

    void addRowContribution(const std::vector<double>& row, double y, double sign) {
        for (int a = 0; a < nBasis; ++a) {
            if (row[a] == 0.0) continue;
            rhs[a] += sign * row[a] * y;
            for (int b = std::max(0, a - degree); b <= std::min(nBasis - 1, a + degree); ++b)
                normal[a][b] += sign * row[a] * row[b];
        }
    }

public:
    BSpline(const std::vector<Point>& points, int coefficientCount)
        : pts(points), nBasis(coefficientCount), xmin(0.0), xmax(0.0) {
        validatePoints(pts);
        xmin = pts.front().x;
        xmax = pts.back().x;
        if (nBasis < degree + 1 || nBasis > static_cast<int>(pts.size()))
            throw std::invalid_argument("Число коэффициентов B-сплайна должно быть от 4 до числа точек.");
        buildKnots();
        rows.resize(pts.size());
        normal.assign(nBasis, std::vector<double>(nBasis, 0.0));
        rhs.assign(nBasis, 0.0);
        for (std::size_t j = 0; j < pts.size(); ++j) {
            rows[j] = basis(pts[j].x);
            addRowContribution(rows[j], pts[j].y, 1.0);
        }
        factorAndSolve();
    }

    void updatePoint(int index, double newX, double newY) {
        if (index < 0 || index >= static_cast<int>(pts.size()))
            throw std::out_of_range("Неверный индекс точки.");
        if (!std::isfinite(newX) || !std::isfinite(newY))
            throw std::invalid_argument("Координаты должны быть конечными числами.");
        auto candidate = pts;
        candidate[index] = {newX, newY};
        validatePoints(candidate);
        if (newX < xmin || newX > xmax)
            throw std::invalid_argument("Для B-сплайна новая x должна оставаться в исходном диапазоне.");

        if (newX == pts[index].x) {
            // При изменении только y матрица A^T A и L не меняются
            const double delta = newY - pts[index].y;
            for (int i = 0; i < nBasis; ++i)
                rhs[i] += delta * rows[index][i];
            pts[index].y = newY;
            solveWithFactor();
            return;
        }

        // При изменении x удаляем старый вклад строки A и добавляем новый
        // Ненулевы максимум degree+1 = 4 базисных функций
        addRowContribution(rows[index], pts[index].y, -1.0);
        std::vector<double> newRow = basis(newX);
        addRowContribution(newRow, newY, 1.0);
        pts[index] = {newX, newY};
        rows[index] = std::move(newRow);
        factorAndSolve(); // A^T A изменилась - пересчитываем разложение
    }

    double evaluate(double x) const {
        if (!std::isfinite(x)) throw std::invalid_argument("Аргумент должен быть конечным.");
        if (x < xmin || x > xmax) throw std::out_of_range("B-сплайн вычисляется в исходном диапазоне.");
        const auto N = basis(x);
        double value = 0.0;
        for (int i = 0; i < nBasis; ++i) value += coeff[i] * N[i];
        return value;
    }

    const std::vector<double>& coefficients() const { return coeff; }
    const std::vector<double>& knotVector() const { return knots; }

    void printModel(std::ostream& out) const {
        out << "\nКУБИЧЕСКИЙ B-СПЛАЙН\n";
        out << "S(x) = sum(c_i * B_i,3(x)), степень p = 3\n";
        out << "Коэффициенты c_i (индексация с 0):\n" << std::setprecision(10);
        for (std::size_t i = 0; i < coeff.size(); ++i)
            out << "  c_" << i << " = " << coeff[i] << '\n';
        out << "Узловой вектор: ";
        for (double t : knots) out << t << ' ';
        out << "\nБазисные функции B_i,3(x) вычисляются рекурсией Кокса—де Бура.\n";
    }
};

#endif
