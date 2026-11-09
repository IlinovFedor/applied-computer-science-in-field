#include <iostream>
#include <iomanip>
#include <cmath>

using namespace std;

double f(double x) {
    return x * x / sqrt(x * x + 4.0);
}

double F(double x) {
    double r = sqrt(x * x + 4.0);
    return 0.5 * x * r - 2.0 * log(x + r);
}

double trapezoidal(double a, double b, int n) {
    double h = (b - a) / n;
    double sum = 0.0;

    cout << "n = " << n << ", h = " << fixed << setprecision(6) << h << "\n";
    cout << "i     | xi         | f(xi)        | ci  | sum\n";
    cout << "------+------------+--------------+-----+------------\n";

    for (int i = 0; i <= n; i++) {
        double x = a + i * h;
        double fx = f(x);
        double c = 1.0;
        if (i == 0 || i == n) {
            c = 0.5;
        }
        sum += c * fx;

        cout << left << setw(5) << i << " | "
             << fixed << setprecision(6) << setw(10) << x << " | "
             << setprecision(8) << setw(12) << fx << " | "
             << setprecision(1) << setw(3) << c << " | "
             << setprecision(8) << sum << "\n";
    }

    double result = h * sum;
    cout << "I(" << n << ") = h * sum = " << setprecision(6) << h << " * "
         << setprecision(8) << sum << " = " << setprecision(10) << result << "\n";
    return result;
}

double simpson(double a, double b, int n) {
    double h = (b - a) / n;
    double sum = 0.0;

    cout << "n = " << n << ", h = " << fixed << setprecision(6) << h << "\n";
    cout << "i     | xi         | f(xi)        | ci  | sum\n";
    cout << "------+------------+--------------+-----+------------\n";

    for (int i = 0; i <= n; i++) {
        double x = a + i * h;
        double fx = f(x);
        int c;
        if (i == 0 || i == n) {
            c = 1;
        } else if (i % 2 == 1) {
            c = 4;
        } else {
            c = 2;
        }
        sum += c * fx;

        cout << left << setw(5) << i << " | "
             << fixed << setprecision(6) << setw(10) << x << " | "
             << setprecision(8) << setw(12) << fx << " | "
             << setw(3) << c << " | "
             << setprecision(8) << sum << "\n";
    }

    double result = h / 3.0 * sum;
    cout << "I(" << n << ") = h/3 * sum = " << setprecision(6) << h << "/3 * "
         << setprecision(8) << sum << " = " << setprecision(10) << result << "\n";
    return result;
}

double gauss(double a, double b, int n, const double t[], const double c[]) {
    double mid = (a + b) / 2.0;
    double half = (b - a) / 2.0;
    double sum = 0.0;
    double sumC = 0.0;

    cout << "x_i = " << fixed << setprecision(2) << mid << " + " << half << " * t_i\n";
    cout << "i | Ci       | ti        | xi         | f(xi)        | Ci*f(xi)\n";
    cout << "--+----------+-----------+------------+--------------+------------\n";

    for (int i = 0; i < n; i++) {
        double x = mid + half * t[i];
        double fx = f(x);
        sum += c[i] * fx;
        sumC += c[i];

        cout << i + 1 << " | "
             << fixed << setprecision(6) << setw(8) << c[i] << " | "
             << showpos << setw(9) << t[i] << noshowpos << " | "
             << setw(10) << x << " | "
             << setprecision(8) << setw(12) << fx << " | "
             << c[i] * fx << "\n";
    }

    double result = half * sum;
    cout << "sum Ci = " << setprecision(6) << sumC << "\n";
    cout << "sum Ci*f(xi) = " << setprecision(8) << sum << "\n";
    cout << "I = (b-a)/2 * sum = " << setprecision(2) << half << " * " << setprecision(8) << sum
         << " = " << setprecision(10) << result << "\n";
    return result;
}

int main() {
    double a = -0.8, b = 1.4;
    double eps = 1e-5;
    int n0 = 10;

    if (freopen("in.txt", "r", stdin) != nullptr) {
        if (cin >> a >> b) {
            cin >> eps >> n0;
        }
    }

    if (freopen("out.txt", "w", stdout) == nullptr) {
        return 1;
    }

    cout << "LAB 4: NUMERICAL INTEGRATION (VAR 11)\n";
    cout << "I = integral from " << a << " to " << b << " of x^2 / sqrt(x^2 + 4) dx\n";
    cout << "eps = " << eps << ", n0 = " << n0 << "\n\n";

    double trap, trapRunge;
    int trapN, trapSteps = 0;
    {
        cout << "[1. TRAPEZOIDAL RULE]\n";
        int n = n0;
        double prev = trapezoidal(a, b, n);
        double curr;

        while (true) {
            n *= 2;
            trapSteps++;
            cout << "\n";
            curr = trapezoidal(a, b, n);
            double diff = fabs(curr - prev);
            cout << "|I(" << n << ") - I(" << n / 2 << ")| = " << scientific << setprecision(3) << diff;
            if (diff <= eps) {
                cout << " <= eps, stop\n";
                break;
            }
            cout << " > eps, continue\n";
            prev = curr;
        }

        trap = curr;
        trapN = n;
        trapRunge = curr + (curr - prev) / 3.0;
        cout << "\nRunge: I = I(" << n << ") + (I(" << n << ") - I(" << n / 2 << ")) / 3\n";
        cout << "  = " << fixed << setprecision(10) << curr << " + (" << curr << " - " << prev << ") / 3\n";
        cout << "  = " << trapRunge << "\n\n";
    }

    double simp, simpRunge;
    int simpN, simpSteps = 0;
    {
        cout << "[2. SIMPSON'S RULE]\n";
        int n = n0;
        if (n % 2 != 0) {
            n++;
        }
        double prev = simpson(a, b, n);
        double curr;

        while (true) {
            n *= 2;
            simpSteps++;
            cout << "\n";
            curr = simpson(a, b, n);
            double diff = fabs(curr - prev);
            cout << "|I(" << n << ") - I(" << n / 2 << ")| = " << scientific << setprecision(3) << diff;
            if (diff <= eps) {
                cout << " <= eps, stop\n";
                break;
            }
            cout << " > eps, continue\n";
            prev = curr;
        }

        simp = curr;
        simpN = n;
        simpRunge = curr + (curr - prev) / 15.0;
        cout << "\nRunge: I = I(" << n << ") + (I(" << n << ") - I(" << n / 2 << ")) / 15\n";
        cout << "  = " << fixed << setprecision(10) << curr << " + (" << curr << " - " << prev << ") / 15\n";
        cout << "  = " << simpRunge << "\n\n";
    }

    cout << "[3. GAUSS QUADRATURE]\n";
    const double t4[] = {-0.861136, -0.339981, 0.339981, 0.861136};
    const double c4[] = {0.347855, 0.652145, 0.652145, 0.347855};
    const double t5[] = {-0.90618, -0.53847, 0.0, 0.53847, 0.90618};
    const double c5[] = {0.23693, 0.47863, 0.56889, 0.47863, 0.23693};
    cout << "n = 4:\n";
    double g4 = gauss(a, b, 4, t4, c4);
    cout << "\nn = 5:\n";
    double g5 = gauss(a, b, 5, t5, c5);
    cout << "\n";

    cout << "[4. COMPARISON]\n";
    double exact = F(b) - F(a);
    cout << "F(x) = x/2 * sqrt(x^2 + 4) - 2 * ln(x + sqrt(x^2 + 4))\n";
    cout << "Exact I = F(b) - F(a) = " << fixed << setprecision(10) << exact << "\n\n";

    cout << "Method            | n   | I            | Runge est | |I - exact|\n";
    cout << "------------------+-----+--------------+-----------+------------\n";
    cout << "Trapezoidal       | " << setw(3) << trapN << " | " << fixed << setprecision(10) << trap << " | "
         << scientific << setprecision(3) << fabs(trapRunge - trap) << " | " << fabs(trap - exact) << "\n";
    cout << "Trapezoidal+Runge | " << setw(3) << trapN << " | " << fixed << setprecision(10) << trapRunge << " | "
         << "-         | " << scientific << setprecision(3) << fabs(trapRunge - exact) << "\n";
    cout << "Simpson           | " << setw(3) << simpN << " | " << fixed << setprecision(10) << simp << " | "
         << scientific << setprecision(3) << fabs(simpRunge - simp) << " | " << fabs(simp - exact) << "\n";
    cout << "Simpson+Runge     | " << setw(3) << simpN << " | " << fixed << setprecision(10) << simpRunge << " | "
         << "-         | " << scientific << setprecision(3) << fabs(simpRunge - exact) << "\n";
    cout << "Gauss             | " << setw(3) << 4 << " | " << fixed << setprecision(10) << g4 << " | "
         << "-         | " << scientific << setprecision(3) << fabs(g4 - exact) << "\n";
    cout << "Gauss             | " << setw(3) << 5 << " | " << fixed << setprecision(10) << g5 << " | "
         << "-         | " << scientific << setprecision(3) << fabs(g5 - exact) << "\n";
    cout << "\nDoublings: trapezoidal " << trapSteps << ", Simpson " << simpSteps << "\n";

    return 0;
}
