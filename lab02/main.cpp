#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <iomanip>

using namespace std;

typedef vector<vector<double> > vvd;
typedef vector<double> vd;

struct Result {
    string name;
    string init;
    double root;
    int steps;
};

vd P, dP, d2P;

vvd readFile(const char *fileName) {
    freopen(fileName, "r", stdin);
    vvd m;

    string fileLine;
    while (getline(cin, fileLine)) {
        stringstream ss(fileLine);

        vd line;
        double num;
        while (ss >> num)
            line.push_back(num);

        m.push_back(line);
    }

    return m;
}

vd derivative(const vd &c) {
    const int n = c.size() - 1;
    vd d;
    for (int i = 0; i < n; i++)
        d.push_back(c[i] * (n - i));
    return d;
}

double horner(const vd &c, double x) {
    double res = 0;
    for (double ci: c)
        res = res * x + ci;
    return res;
}

double f(double x) {
    return horner(P, x);
}

double df(double x) {
    return horner(dP, x);
}

double d2f(double x) {
    return horner(d2P, x);
}

void printPoly(const char *name, const vd &c) {
    const int n = c.size() - 1;
    cout << name << " =";
    for (int i = 0; i <= n; i++) {
        cout << (c[i] < 0 ? " - " : (i == 0 ? " " : " + "));
        if (abs(c[i]) != 1 || i == n)
            cout << defaultfloat << abs(c[i]);
        if (n - i > 1) cout << "x^" << n - i;
        else if (n - i == 1) cout << "x";
    }
    cout << '\n';
}

void printRow(int n, const vd &vals) {
    cout << left << setw(3) << n << right;
    for (double v: vals)
        cout << " | " << setw(13) << fixed << setprecision(9) << v;
    cout << '\n';
}

void printHeader(const string &cols) {
    cout << "n   " << cols << '\n';
    cout << string(4 + cols.size(), '-') << '\n';
}

bool checkInterval(double a, double b) {
    cout << fixed << setprecision(6);
    cout << "f(a)   = " << f(a) << ", f(b)   = " << f(b) << '\n';
    cout << "f'(a)  = " << df(a) << ", f'(b)  = " << df(b) << '\n';
    cout << "f''(a) = " << d2f(a) << ", f''(b) = " << d2f(b) << '\n';

    if (f(a) * f(b) >= 0) {
        cout << "f(a) * f(b) >= 0: root is not separated\n";
        return false;
    }
    if (df(a) * df(b) <= 0 || d2f(a) * d2f(b) <= 0) {
        cout << "f' or f'' changes sign on [a, b]\n";
        return false;
    }
    cout << "f(a) * f(b) < 0, f' and f'' keep sign on [a, b]\n\n";
    return true;
}

double bisection(double a, double b, double eps, int &steps) {
    cout << "Task 1: Bisection Method\n";
    printHeader("| an            | bn            | cn            | f(cn)         | bn - an");

    double an = a, bn = b, cn = (an + bn) / 2;
    int n = 0;
    printRow(n, {an, bn, cn, f(cn), bn - an});
    while (bn - an >= eps && f(cn) != 0) {
        if (f(an) * f(cn) < 0)
            bn = cn;
        else
            an = cn;
        cn = (an + bn) / 2;
        n++;
        printRow(n, {an, bn, cn, f(cn), bn - an});
    }

    steps = n;
    cout << "Result: " << fixed << setprecision(9) << cn << "\n\n";
    return cn;
}

double chord(double a, double b, double eps, int &steps, bool &fixedB) {
    cout << "Task 2: Chord Method\n";
    fixedB = f(b) * d2f(b) > 0;
    double xn = fixedB ? a : b;
    cout << "f(" << (fixedB ? "b" : "a") << ") * f'' > 0: fixed end "
         << (fixedB ? "b = " : "a = ") << (fixedB ? b : a)
         << ", x0 = " << xn << '\n';
    printHeader("| xn            | f(xn)         | |xn - xn-1|");

    int n = 0;
    printRow(n, {xn, f(xn)});
    double diff;
    do {
        double fxn = f(xn);
        double xNext;
        if (fixedB)
            xNext = xn - fxn / (f(b) - fxn) * (b - xn);
        else
            xNext = a - f(a) / (fxn - f(a)) * (xn - a);

        diff = abs(xNext - xn);
        xn = xNext;
        n++;
        printRow(n, {xn, f(xn), diff});
    } while (diff >= eps);

    steps = n;
    cout << "Result: " << fixed << setprecision(9) << xn << "\n\n";
    return xn;
}

double newton(double a, double b, double eps, int &steps, double &x0) {
    cout << "Task 3: Newton Method\n";
    x0 = f(a) * d2f(a) > 0 ? a : b;
    cout << "f(x0) * f''(x0) > 0: x0 = " << x0 << '\n';
    printHeader("| xn            | f(xn)         | f'(xn)        | |xn - xn-1|");

    double xn = x0;
    int n = 0;
    printRow(n, {xn, f(xn), df(xn)});
    double diff;
    do {
        double xNext = xn - f(xn) / df(xn);
        diff = abs(xNext - xn);
        xn = xNext;
        n++;
        printRow(n, {xn, f(xn), df(xn), diff});
    } while (diff >= eps);

    steps = n;
    cout << "Result: " << fixed << setprecision(9) << xn << "\n\n";
    return xn;
}

double combined(double a, double b, double eps, int &steps) {
    cout << "Task 4: Combined Chord and Newton Method\n";
    bool newtonA = f(a) * d2f(a) > 0;
    cout << (newtonA ? "f(a) * f'' > 0: Newton from a, chord from b\n"
                     : "f(b) * f'' > 0: chord from a, Newton from b\n");
    printHeader("| xn_low        | xn_high       | high - low    | f(low)        | f(high)");

    double lo = a, hi = b;
    int n = 0;
    printRow(n, {lo, hi, hi - lo, f(lo), f(hi)});
    while (abs(hi - lo) >= eps) {
        double flo = f(lo), fhi = f(hi);
        double loNext, hiNext;
        if (newtonA) {
            loNext = lo - flo / df(lo);
            hiNext = hi - fhi / (fhi - flo) * (hi - lo);
        } else {
            loNext = lo - flo / (fhi - flo) * (hi - lo);
            hiNext = hi - fhi / df(hi);
        }
        lo = loNext;
        hi = hiNext;
        n++;
        printRow(n, {lo, hi, hi - lo, f(lo), f(hi)});
    }

    steps = n;
    double root = (lo + hi) / 2;
    cout << "Result: (low + high) / 2 = " << fixed << setprecision(9) << root << "\n\n";
    return root;
}

double iteration(double a, double b, double eps, int &steps, double &k) {
    cout << "Task 5: Simple Iteration Method\n";
    double dfa = df(a), dfb = df(b);
    double Q = max(abs(dfa), abs(dfb));
    k = 8;
    double q = max(abs(1 - dfa / k), abs(1 - dfb / k));
    double stop = eps * (1 - q) / q;

    cout << fixed << setprecision(6);
    cout << "Q = max|f'| = " << Q << ", k = " << k << '\n';
    cout << "phi(x) = x - f(x) / k\n";
    cout << "phi'(a) = " << 1 - dfa / k << ", phi'(b) = " << 1 - dfb / k << '\n';
    cout << "phi(a) = " << a - f(a) / k << ", phi(b) = " << b - f(b) / k << '\n';
    cout << "q = max|phi'| = " << q << '\n';
    if (q >= 1) {
        cout << "Convergence condition NOT satisfied.\n\n";
        steps = 0;
        return NAN;
    }
    cout << "Stop: |xn - xn-1| <= eps * (1 - q) / q = " << scientific << setprecision(6) << stop << '\n';
    printHeader("| xn            | f(xn)         | |xn - xn-1|");

    double xn = a;
    int n = 0;
    printRow(n, {xn, f(xn)});
    double diff;
    do {
        double xNext = xn - f(xn) / k;
        diff = abs(xNext - xn);
        xn = xNext;
        n++;
        printRow(n, {xn, f(xn), diff});
    } while (diff > stop);

    steps = n;
    cout << "Result: " << fixed << setprecision(9) << xn << "\n\n";
    return xn;
}

string fmt(double v) {
    stringstream ss;
    ss << defaultfloat << v;
    return ss.str();
}

int main() {
    auto data = readFile("11.in");
    freopen("11.out", "w", stdout);

    P = data[0];
    double a = data[1][0], b = data[1][1];
    double eps = data[2][0];
    dP = derivative(P);
    d2P = derivative(dP);

    printPoly("f(x)", P);
    printPoly("f'(x)", dP);
    printPoly("f''(x)", d2P);
    cout << "[a, b] = [" << a << ", " << b << "], eps = " << eps << "\n\n";

    if (!checkInterval(a, b))
        return 0;

    vector<Result> res;
    int steps;

    double x = bisection(a, b, eps, steps);
    res.push_back({"Bisection", "a=" + fmt(a) + ", b=" + fmt(b), x, steps});

    bool fixedB;
    x = chord(a, b, eps, steps, fixedB);
    res.push_back({"Chord", fixedB ? "x0=" + fmt(a) + ", b=" + fmt(b) + " fixed"
                                   : "x0=" + fmt(b) + ", a=" + fmt(a) + " fixed", x, steps});

    double x0;
    x = newton(a, b, eps, steps, x0);
    res.push_back({"Newton", "x0=" + fmt(x0), x, steps});

    x = combined(a, b, eps, steps);
    res.push_back({"Combined", "low=" + fmt(a) + ", high=" + fmt(b), x, steps});

    double k = 6;
    x = iteration(a, b, eps, steps, k);
    res.push_back({"Iteration", "x0=" + fmt(a) + ", k=" + fmt(k), x, steps});

    cout << "Summary\n";
    cout << left << setw(10) << "Method" << " | " << setw(22) << "a, b, x0"
         << " | " << setw(11) << "xn" << " | " << setw(3) << "n" << " | f(xn)\n";
    cout << string(70, '-') << '\n';
    for (const auto &r: res)
        cout << left << setw(10) << r.name << " | " << setw(22) << r.init << " | "
             << fixed << setprecision(9) << r.root << " | " << setw(3) << r.steps << " | "
             << scientific << setprecision(3) << f(r.root) << '\n';

    return 0;
}
