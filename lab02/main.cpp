#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <string>

using namespace std;

struct Poly {
    double a3, a2, a1, a0;

    double f(double x) const {
        return ((a3 * x + a2) * x + a1) * x + a0;
    }

    double df(double x) const {
        return (3.0 * a3 * x + 2.0 * a2) * x + a1;
    }

    double d2f(double x) const {
        return 6.0 * a3 * x + 2.0 * a2;
    }
};

struct SummaryRow {
    string name;
    string init;
    double root;
    int steps;
    double fval;
};

int main() {
    Poly p = {1.0, -0.2, 0.3, -1.2};
    double a = 1.0, b = 2.0;
    double eps = 1e-6;

    if (freopen("in.txt", "r", stdin) != nullptr) {
        if (cin >> p.a3 >> p.a2 >> p.a1 >> p.a0) {
            cin >> a >> b >> eps;
        }
    }

    if (freopen("out.txt", "w", stdout) == nullptr) {
        return 1;
    }

    vector<SummaryRow> summary;

    cout << "LAB 2: NONLINEAR EQUATIONS (VAR 11)\n";
    cout << "f(x) = " << p.a3 << "*x^3 + (" << p.a2 << ")*x^2 + " << p.a1 << "*x + (" << p.a0 << ") = 0\n";
    cout << "Interval: [" << a << ", " << b << "], eps = " << eps << "\n\n";

    {
        cout << "[1. BISECTION METHOD]\n";
        cout << "n   | an         | bn         | cn         | f(cn)      | bn - an\n";
        cout << "----+------------+------------+------------+------------+------------\n";

        double an = a, bn = b;
        int n = 0;
        double cn = (an + bn) / 2.0;

        while (true) {
            n++;
            cn = (an + bn) / 2.0;
            double fcn = p.f(cn);
            double diff = bn - an;

            cout << left << setw(3) << n << " | "
                 << fixed << setprecision(6)
                 << setw(10) << an << " | "
                 << setw(10) << bn << " | "
                 << setw(10) << cn << " | "
                 << setw(10) << fcn << " | "
                 << setw(10) << diff << "\n";

            if (diff < eps || abs(fcn) < eps) {
                break;
            }

            if (p.f(an) * fcn < 0) {
                bn = cn;
            } else {
                an = cn;
            }
        }
        cout << "\n";
        summary.push_back({"1. Bisection", "[1, 2]", cn, n, p.f(cn)});
    }

    {
        cout << "[2. CHORD METHOD]\n";
        cout << "Fixed point b = " << b << ", x0 = a = " << a << "\n";
        cout << "n   | xn         | f(xn)      | |xn+1 - xn|\n";
        cout << "----+------------+------------+------------\n";

        double fb = p.f(b);
        double xn = a;
        int n = 0;

        while (true) {
            double fxn = p.f(xn);
            double x_next = xn - (fxn / (fb - fxn)) * (b - xn);
            double diff = abs(x_next - xn);

            cout << left << setw(3) << n << " | "
                 << fixed << setprecision(6)
                 << setw(10) << xn << " | "
                 << setw(10) << fxn << " | "
                 << setw(10) << diff << "\n";

            n++;
            xn = x_next;

            if (diff < eps || abs(p.f(xn)) < eps) {
                cout << left << setw(3) << n << " | "
                     << fixed << setprecision(6)
                     << setw(10) << xn << " | "
                     << setw(10) << p.f(xn) << " | "
                     << setw(10) << 0.0 << "\n";
                break;
            }
        }
        cout << "\n";
        summary.push_back({"2. Chords", "x0=1, b=2", xn, n, p.f(xn)});
    }

    {
        cout << "[3. NEWTON METHOD]\n";
        cout << "x0 = b = " << b << "\n";
        cout << "n   | xn         | f(xn)      | f'(xn)     | |xn+1 - xn|\n";
        cout << "----+------------+------------+------------+------------\n";

        double xn = b;
        int n = 0;

        while (true) {
            double fxn = p.f(xn);
            double dfxn = p.df(xn);
            double x_next = xn - fxn / dfxn;
            double diff = abs(x_next - xn);

            cout << left << setw(3) << n << " | "
                 << fixed << setprecision(6)
                 << setw(10) << xn << " | "
                 << setw(10) << fxn << " | "
                 << setw(10) << dfxn << " | "
                 << setw(10) << diff << "\n";

            n++;
            xn = x_next;

            if (diff < eps || abs(p.f(xn)) < eps) {
                cout << left << setw(3) << n << " | "
                     << fixed << setprecision(6)
                     << setw(10) << xn << " | "
                     << setw(10) << p.f(xn) << " | "
                     << setw(10) << p.df(xn) << " | "
                     << setw(10) << 0.0 << "\n";
                break;
            }
        }
        cout << "\n";
        summary.push_back({"3. Newton", "x0=2", xn, n, p.f(xn)});
    }

    {
        cout << "[4. COMBINED METHOD (CHORD & TANGENT)]\n";
        cout << "a0 = " << a << ", b0 = " << b << "\n";
        cout << "n   | an         | bn         | bn - an    | f(an)      | f(bn)\n";
        cout << "----+------------+------------+------------+------------+------------\n";

        double an = a, bn = b;
        int n = 0;

        while (true) {
            double fan = p.f(an);
            double fbn = p.f(bn);
            double dfbn = p.df(bn);
            double diff = bn - an;

            cout << left << setw(3) << n << " | "
                 << fixed << setprecision(6)
                 << setw(10) << an << " | "
                 << setw(10) << bn << " | "
                 << setw(10) << diff << " | "
                 << setw(10) << fan << " | "
                 << setw(10) << fbn << "\n";

            if (diff < eps) {
                break;
            }

            double a_next = an - (fan / (fbn - fan)) * (bn - an);
            double b_next = bn - fbn / dfbn;

            n++;
            an = a_next;
            bn = b_next;
        }
        double root = (an + bn) / 2.0;
        cout << "\n";
        summary.push_back({"4. Combined", "a0=1, b0=2", root, n, p.f(root)});
    }

    {
        cout << "[5. SIMPLE ITERATION METHOD]\n";
        double k = 12.0;
        double q = 1.0 - p.df(a) / k;
        cout << "k = " << k << ", q = " << fixed << setprecision(4) << q << ", x0 = " << a << "\n";
        cout << "n   | xn         | phi(xn)    | f(xn)      | |xn+1 - xn|\n";
        cout << "----+------------+------------+------------+------------\n";

        double xn = a;
        int n = 0;

        while (true) {
            double fxn = p.f(xn);
            double x_next = xn - fxn / k;
            double diff = abs(x_next - xn);

            cout << left << setw(3) << n << " | "
                 << fixed << setprecision(6)
                 << setw(10) << xn << " | "
                 << setw(10) << x_next << " | "
                 << setw(10) << fxn << " | "
                 << setw(10) << diff << "\n";

            n++;
            xn = x_next;

            if (diff < eps) {
                cout << left << setw(3) << n << " | "
                     << fixed << setprecision(6)
                     << setw(10) << xn << " | "
                     << setw(10) << xn - p.f(xn) / k << " | "
                     << setw(10) << p.f(xn) << " | "
                     << setw(10) << 0.0 << "\n";
                break;
            }
        }
        cout << "\n";
        summary.push_back({"5. Iteration", "x0=1, k=12", xn, n, p.f(xn)});
    }

    cout << "========================================================================\n";
    cout << "SUMMARY TABLE\n";
    cout << "========================================================================\n";
    cout << "Method       | Initial    | Root (xn)  | Steps | f(xn)\n";
    cout << "-------------+------------+------------+-------+------------------------\n";
    for (const auto &row : summary) {
        cout << left << setw(12) << row.name << " | "
             << setw(10) << row.init << " | "
             << fixed << setprecision(6) << setw(10) << row.root << " | "
             << setw(5) << row.steps << " | "
             << scientific << setprecision(2) << row.fval << "\n";
    }
    cout << "========================================================================\n";

    return 0;
}
