#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <iomanip>

using namespace std;

typedef vector<double> vd;

const int K = 2;

double X0, Y0;

double f(double x, double y) {
    return y - x;
}

void printRow(int n, const vd &vals) {
    cout << left << setw(3) << n << right;
    for (double v: vals)
        cout << " | " << setw(13) << fixed << setprecision(9) << v;
    cout << '\n';
}

void printHeader(const string &cols) {
    cout << "i   " << cols << '\n';
    cout << string(4 + cols.size(), '-') << '\n';
}

double half(double x, double y, double h) {
    return y + h / 2 * f(x, y);
}

double step(double x, double y, double h) {
    return y + h * f(x + h / 2, half(x, y, h));
}

void advance(double x, double h, double &yh, double &yh2) {
    yh = step(x, yh, h);
    yh2 = step(x + h / 2, step(x, yh2, h / 2), h / 2);
}

void polyline(double l, double h) {
    cout << "Improved Polyline Method, h = " << defaultfloat << h << '\n';
    printHeader("| xi            | yi            | f(xi, yi)     | xi+1/2        | yi+1/2        | f(xi+1/2, yi+1/2)");

    const int n = round(l / h);
    double y = Y0;
    for (int i = 0; i < n; i++) {
        double x = X0 + i * h;
        double yHalf = half(x, y, h);
        printRow(i, {x, y, f(x, y), x + h / 2, yHalf, f(x + h / 2, yHalf)});
        y = step(x, y, h);
    }
    printRow(n, {X0 + n * h, y});

    cout << '\n';
}

void runge(double l, double h) {
    const double d = pow(2, K) - 1;
    cout << "Runge Error Estimate, k = " << K << '\n';
    printHeader("| xi            | y_h           | y_h/2         | R             | y_h/2 + R");

    const int n = round(l / h);
    double yh = Y0, yh2 = Y0;
    for (int i = 0; i <= n; i++) {
        double x = X0 + i * h;
        double r = (yh2 - yh) / d;
        printRow(i, {x, yh, yh2, r, yh2 + r});
        advance(x, h, yh, yh2);
    }

    cout << '\n';
}

int main() {
    freopen("11.in", "r", stdin);
    freopen("11.out", "w", stdout);

    double l, h;
    cin >> X0 >> Y0 >> l >> h;

    cout << "y' = y - x, y(" << X0 << ") = " << Y0 << '\n';
    cout << "[" << X0 << ", " << X0 + l << "], h = " << h << "\n\n";

    polyline(l, h);
    polyline(l, h / 2);
    runge(l, h);

    return 0;
}
