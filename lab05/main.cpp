#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <iomanip>

using namespace std;

typedef vector<double> vd;

struct Condition {
    double c0, c1, value;
};

struct Coef {
    double a, b, d;
};

const int K = 2;

double X0, Y0;

double f(double x, double y) {
    return y - x;
}

double p(double x) {
    return 2 * x;
}

double q(double x) {
    return -1;
}

double f(double x) {
    return 0.4;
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

void printCondition(const string &at, const Condition &c) {
    cout << c.c0 << " y(" << at << ") + " << c.c1 << " y'(" << at << ") = " << c.value << '\n';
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

Coef coefs(double x, double h) {
    double den = 1 + 0.5 * p(x) * h;
    return {(1 - 0.5 * p(x) * h) / den, (2 - q(x) * h * h) / den, h * h * f(x) / den};
}

vd sweep(double a, double b, double h,
         const Condition &left, const Condition &right) {
    cout << "Sweep Method: forward pass\n";
    printHeader("| xi            | Pi            | Qi            | ai            | bi            | di");

    const int n = round((b - a) / h);
    vd P(n), Q(n), y(n + 1);

    P[0] = -left.c1 / (left.c0 * h - left.c1);
    Q[0] = left.value * h / (left.c0 * h - left.c1);
    printRow(0, {a, P[0], Q[0]});

    for (int i = 1; i < n; i++) {
        double x = a + i * h;
        Coef c = coefs(x, h);
        double den = c.a * P[i - 1] - c.b;
        P[i] = -1 / den;
        Q[i] = (c.d - c.a * Q[i - 1]) / den;
        printRow(i, {x, P[i], Q[i], c.a, c.b, c.d});
    }

    y[n] = (right.value * h + right.c1 * Q[n - 1])
           / (right.c0 * h + right.c1 * (1 - P[n - 1]));
    for (int i = n - 1; i >= 0; i--)
        y[i] = P[i] * y[i + 1] + Q[i];

    cout << "\nSweep Method: backward pass\n";
    printHeader("| xi            | yi");
    for (int i = n; i >= 0; i--)
        printRow(i, {a + i * h, y[i]});

    cout << '\n';
    return y;
}

void check(double a, double h,
           const Condition &left, const Condition &right, const vd &y) {
    const int n = y.size() - 1;
    double r0 = left.c0 * y[0] + left.c1 * (y[1] - y[0]) / h - left.value;
    double rn = right.c0 * y[n] + right.c1 * (y[n] - y[n - 1]) / h - right.value;

    cout << "Check: residuals of the difference system\n";
    printHeader("| xi            | residual");

    printRow(0, {a, r0});
    for (int i = 1; i < n; i++) {
        Coef c = coefs(a + i * h, h);
        printRow(i, {a + i * h, c.a * y[i - 1] - c.b * y[i] + y[i + 1] - c.d});
    }
    printRow(n, {a + n * h, rn});

    cout << '\n';
}

int main() {
    freopen("11.in", "r", stdin);
    freopen("11.out", "w", stdout);

    double l, h;
    cin >> X0 >> Y0 >> l >> h;

    double a, b, hb;
    Condition left, right;
    cin >> a >> b >> hb;
    cin >> left.c0 >> left.c1 >> left.value;
    cin >> right.c0 >> right.c1 >> right.value;

    cout << "Task 1: Cauchy Problem\n";
    cout << "y' = y - x, y(" << X0 << ") = " << Y0 << '\n';
    cout << "[" << X0 << ", " << X0 + l << "], h = " << h << "\n\n";

    polyline(l, h);
    polyline(l, h / 2);
    runge(l, h);

    cout << "Task 2: Boundary Value Problem\n";
    cout << defaultfloat << "y'' + 2x y' - y = 0.4\n";
    cout << "[" << a << ", " << b << "], h = " << hb << '\n';
    printCondition("a", left);
    printCondition("b", right);
    cout << '\n';

    vd y = sweep(a, b, hb, left, right);
    check(a, hb, left, right, y);

    return 0;
}
