#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <iomanip>

using namespace std;

typedef vector<double> vd;

// Все массивы нумеруются с 1, как в методичке; элемент [0] не используется.
struct Spline {
    vd x, a, b, c, d;
    int n;
};

void printRow(int i, const vd &vals) {
    cout << left << setw(3) << i << right;
    for (double v: vals)
        cout << " | " << setw(13) << fixed << setprecision(9) << v;
    cout << '\n';
}

void printHeader(const string &cols) {
    cout << "i   " << cols << '\n';
    cout << string(4 + cols.size(), '-') << '\n';
}

// Прогонка для системы A_i x_{i-1} + B_i x_i + C_i x_{i+1} = D_i, i = 1..n, A_1 = C_n = 0
vd sweep(const vd &A, const vd &B, const vd &C, const vd &D) {
    const int n = B.size() - 1;
    vd p(n + 1), q(n + 1), res(n + 1);

    cout << "Sweep method: forward pass\n";
    printHeader("| Ai            | Bi            | Ci            | Di            | pi            | qi");

    p[1] = -C[1] / B[1];
    q[1] = D[1] / B[1];
    printRow(1, {A[1], B[1], C[1], D[1], p[1], q[1]});

    for (int i = 2; i <= n; i++) {
        double den = A[i] * p[i - 1] + B[i];
        p[i] = -C[i] / den;
        q[i] = (D[i] - A[i] * q[i - 1]) / den;
        printRow(i, {A[i], B[i], C[i], D[i], p[i], q[i]});
    }

    res[n] = q[n];
    for (int i = n - 1; i >= 1; i--)
        res[i] = p[i] * res[i + 1] + q[i];

    cout << "\nSweep method: backward pass\n";
    printHeader("| ci");
    for (int i = n; i >= 1; i--)
        printRow(i, {res[i]});

    cout << '\n';
    return res;
}

Spline build(const vd &x, const vd &y) {
    const int n = x.size() - 1;
    vd h(n);
    for (int i = 1; i < n; i++)
        h[i] = x[i + 1] - x[i];

    // Система (1.19) методички для c_i: c_1 = 0, (1.18) для i = 2..n-1 (не n-2!), c_n = 0
    vd A(n + 1), B(n + 1), C(n + 1), D(n + 1);
    B[1] = 1;
    for (int i = 2; i <= n - 1; i++) {
        A[i] = h[i - 1];
        B[i] = 2 * (h[i - 1] + h[i]);
        C[i] = h[i];
        D[i] = 3 * ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1]);
    }
    B[n] = 1;

    Spline s;
    s.n = n;
    s.x = x;
    s.c = sweep(A, B, C, D);
    s.a = s.b = s.d = vd(n);

    // (1.8), (1.14)-(1.17) методички; при c_n = 0 (1.14), (1.16) дают и (1.15), (1.17)
    for (int i = 1; i <= n - 1; i++) {
        s.a[i] = y[i];
        s.d[i] = (s.c[i + 1] - s.c[i]) / (3 * h[i]);
        s.b[i] = (y[i + 1] - y[i]) / h[i] - (s.c[i + 1] + 2 * s.c[i]) * h[i] / 3;
    }

    cout << "Spline coefficients\n";
    printHeader("| xi            | hi            | ai            | bi            | ci            | di");
    for (int i = 1; i <= n - 1; i++)
        printRow(i, {x[i], h[i], s.a[i], s.b[i], s.c[i], s.d[i]});
    cout << '\n';

    return s;
}

// S_i(x) и ее производные, k - порядок производной
double S(const Spline &s, int i, double x, int k = 0) {
    double t = x - s.x[i];
    if (k == 0) return s.a[i] + s.b[i] * t + s.c[i] * t * t + s.d[i] * t * t * t;
    if (k == 1) return s.b[i] + 2 * s.c[i] * t + 3 * s.d[i] * t * t;
    return 2 * s.c[i] + 6 * s.d[i] * t;
}

// Формула (2.4) через вторые производные m_i = 2 c_i
double S24(const Spline &s, const vd &y, int i, double x) {
    double h = s.x[i + 1] - s.x[i], u = x - s.x[i], v = x - s.x[i + 1];
    double mi = 2 * s.c[i], mi1 = 2 * s.c[i + 1];
    return mi * u / (6 * h) * (h * h - u * u) + mi / 2 * u * v
           + mi1 * u / (6 * h) * (u * u - h * h)
           + y[i + 1] * u / h - y[i] * v / h;
}

int segment(const Spline &s, double X) {
    int i = 1;
    while (i < s.n - 1 && X > s.x[i + 1])
        i++;
    return i;
}

void check(const Spline &s, const vd &y) {
    const int n = s.n;
    cout << "Check: conditions (1.2), (1.5)-(1.7) at the nodes\n";
    printHeader("| xi            | S(xi) - yi    | jump S'       | jump S''");

    printRow(1, {s.x[1], S(s, 1, s.x[1]) - y[1], 0, 0});
    for (int i = 2; i <= n - 1; i++)
        printRow(i, {s.x[i],
                     max(fabs(S(s, i - 1, s.x[i]) - y[i]), fabs(S(s, i, s.x[i]) - y[i])),
                     S(s, i - 1, s.x[i], 1) - S(s, i, s.x[i], 1),
                     S(s, i - 1, s.x[i], 2) - S(s, i, s.x[i], 2)});
    printRow(n, {s.x[n], S(s, n - 1, s.x[n]) - y[n], 0, 0});

    cout << "S''(x1) = " << S(s, 1, s.x[1], 2) << ", S''(xn) = " << S(s, n - 1, s.x[n], 2) << "\n\n";
}

int main() {
    freopen("11.in", "r", stdin);
    freopen("11.out", "w", stdout);

    int n;
    cin >> n;
    vd x(n + 1), y(n + 1);
    for (int i = 1; i <= n; i++)
        cin >> x[i] >> y[i];
    double X;
    cin >> X;

    cout << "Table: n = " << n << '\n';
    printHeader("| xi            | yi");
    for (int i = 1; i <= n; i++)
        printRow(i, {x[i], y[i]});
    cout << "X = " << X << "\n\n";

    Spline s = build(x, y);
    check(s, y);

    int i = segment(s, X);
    double t = X - x[i];
    if (X < x[1] || X > x[n])
        cout << "Warning: X is outside [x1, xn], extrapolation\n";
    cout << "X lies in [x" << i << ", x" << i + 1 << "] = [" << x[i] << ", " << x[i + 1] << "]\n";
    cout << "t = X - x" << i << " = " << t << '\n';
    cout << "S(X) = a + b t + c t^2 + d t^3 = "
         << s.a[i] << " + " << s.b[i] * t << " + " << s.c[i] * t * t << " + " << s.d[i] * t * t * t << '\n';
    cout << "S(X)        = " << S(s, i, X) << '\n';
    cout << "S(X) by 2.4 = " << S24(s, y, i, X) << '\n';

    return 0;
}
