#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <cmath>
#include <iomanip>

using namespace std;

typedef vector<vector<double> > vvd;
typedef vector<double> vd;

const double EPS = 1e-9;
const double EPS_ITER = 1e-5;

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

void printMatrix(const vvd &matrix) {
    const size_t n = matrix.size();
    for (const auto &row: matrix) {
        for (size_t j = 0; j < row.size(); j++) {
            if (row.size() > n && j + 1 == row.size())
                cout << "| ";
            cout << setw(10) << fixed << setprecision(6) << row[j] << ' ';
        }
        cout << "\n";
    }
    cout << '\n';
}

bool findMajor(const vvd &matrix,
               int k,
               int &majorRow,
               int &majorCol,
               double &majorVal) {
    const int n = matrix.size();
    majorVal = 0;
    bool found = false;

    for (int i = k; i < n; i++)
        for (int j = k; j < n; j++)
            if (abs(matrix[i][j]) > EPS &&
                abs(matrix[i][j]) > abs(majorVal)) {
                majorVal = matrix[i][j];
                majorRow = i;
                majorCol = j;
                found = true;
            }

    return found;
}

void swapRows(vvd &matrix, int r1, int r2) {
    if (r1 != r2)
        swap(matrix[r1], matrix[r2]);
}

void swapCols(vvd &matrix, int c1, int c2) {
    if (c1 != c2) {
        for (auto &row: matrix)
            swap(row[c1], row[c2]);
    }
}

void eliminate(vvd &matrix, int k) {
    const int n = matrix.size();
    double diag = matrix[k][k];
    for (int j = k; j <= n; j++)
        matrix[k][j] /= diag;
    matrix[k][k] = 1.0;

    cout << "Row " << k << " normalized:\n";
    printMatrix(matrix);

    for (int i = k + 1; i < n; i++) {
        double factor = matrix[i][k];
        if (abs(factor) > EPS) {
            for (int j = k; j <= n; j++)
                matrix[i][j] -= factor * matrix[k][j];
            matrix[i][k] = 0.0;
        }
    }

    printMatrix(matrix);
}

vd backSubstitution(const vvd &matrix, const vector<int> &perm, int rank) {
    const int n = matrix.size();
    vd x_curr(n, 0.0);
    for (int i = rank - 1; i >= 0; i--) {
        double sum = matrix[i][n];
        for (int j = i + 1; j < n; j++)
            sum -= matrix[i][j] * x_curr[j];
        x_curr[i] = sum;
    }

    vd x_orig(n, 0.0);
    for (int i = 0; i < n; i++)
        x_orig[perm[i]] = x_curr[i];
    return x_orig;
}

vd task1(vvd &matrix, bool &infinite) {
    const int n = matrix.size();
    infinite = false;

    vector<int> perm(n);
    for (int i = 0; i < n; i++)
        perm[i] = i;

    int rank = 0;
    for (int k = 0; k < n; k++) {
        cout << "Step: " << (k + 1) << '\n';

        int majorRow = k, majorCol = k;
        double majorVal = 0;
        if (!findMajor(matrix, k, majorRow, majorCol, majorVal)) {
            for (int i = k; i < n; i++)
                if (abs(matrix[i][n]) > EPS) return vd();
            infinite = true;
            break;
        }

        cout << "Major element: a[" << majorRow << "][" << majorCol << "] = "
             << fixed << setprecision(6) << majorVal << '\n';

        if (majorRow != k) {
            cout << "Swap row " << k << " <-> row " << majorRow << '\n';
            swapRows(matrix, k, majorRow);
        }
        if (majorCol != k) {
            cout << "Swap column " << k << " (x" << perm[k] + 1 << ") <-> column "
                 << majorCol << " (x" << perm[majorCol] + 1 << ")\n";
            swapCols(matrix, k, majorCol);
            swap(perm[k], perm[majorCol]);
        }

        eliminate(matrix, k);
        rank++;
    }

    if (rank < n)
        infinite = true;

    return backSubstitution(matrix, perm, rank);
}

bool isDominant(const vvd &m) {
    int n = m.size();
    for (int i = 0; i < n; i++) {
        double off = 0;
        for (int j = 0; j < n; j++)
            if (i != j) off += abs(m[i][j]);
        if (abs(m[i][i]) <= off) return false;
    }
    return true;
}

vvd makeDominant(const vvd &m) {
    if (isDominant(m)) return m;
    int n = m.size();
    vvd res = m;

    for (int i = 0; i < n; i++) {
        bool found = false;
        for (int w0 = -1; w0 <= 1 && !found; w0++) {
            for (int w1 = -1; w1 <= 1 && !found; w1++) {
                for (int w2 = -1; w2 <= 1 && !found; w2++) {
                    if (w0 == 0 && w1 == 0 && w2 == 0) continue;
                    vd row(n + 1, 0);
                    int w[3] = {w0, w1, w2};
                    for (int r = 0; r < n; r++)
                        for (int c = 0; c <= n; c++)
                            row[c] += w[r] * m[r][c];

                    double off = 0;
                    for (int j = 0; j < n; j++)
                        if (i != j) off += abs(row[j]);

                    if (abs(row[i]) > off) {
                        res[i] = row;
                        found = true;
                    }
                }
            }
        }
    }
    return res;
}

double normOct(const vvd &B) {
    double res = 0;
    for (int j = 0; j < B.size(); j++) {
        double colSum = 0;
        for (int i = 0; i < B.size(); i++)
            colSum += abs(B[i][j]);
        res = max(res, colSum);
    }
    return res;
}

double normCub(const vvd &B) {
    double res = 0;
    for (int i = 0; i < B.size(); i++) {
        double rowSum = 0;
        for (int j = 0; j < B.size(); j++)
            rowSum += abs(B[i][j]);
        res = max(res, rowSum);
    }
    return res;
}

vd task2(const vvd &matrix) {
    int n = matrix.size();
    cout << "Task 2: Simple Iteration Method\n";

    vvd m = makeDominant(matrix);
    cout << "Transformed matrix (diagonal dominance):\n";
    printMatrix(m);

    vvd B(n, vd(n, 0));
    vd c(n, 0);
    for (int i = 0; i < n; i++) {
        c[i] = m[i][n] / m[i][i];
        for (int j = 0; j < n; j++)
            if (i != j)
                B[i][j] = -m[i][j] / m[i][i];
    }

    cout << "Matrix B:\n";
    printMatrix(B);
    cout << "Vector c:\n";
    for (double val : c) cout << val << ' ';
    cout << "\n\n";

    double nOct = normOct(B);
    double nCub = normCub(B);
    cout << "Octahedral norm ||B||_1   = " << nOct << "\n";
    cout << "Cubic norm      ||B||_inf = " << nCub << "\n";

    if (nOct < 1.0 || nCub < 1.0) {
        cout << "Norm < 1.\n\n";
    } else {
        cout << "Convergence condition NOT satisfied.\n\n";
    }

    vd x_prev = c;
    vd x_curr(n);

    int step = 0;
    while (true) {
        step++;
        double maxDiff = 0;

        for (int i = 0; i < n; i++) {
            x_curr[i] = c[i];
            for (int j = 0; j < n; j++)
                x_curr[i] += B[i][j] * x_prev[j];

            maxDiff = max(maxDiff, abs(x_curr[i] - x_prev[i]));
        }

        cout << "Iter " << step << ": ";
        for (double val : x_curr) cout << val << ' ';
        cout << "| diff = " << maxDiff << "\n";

        if (maxDiff < EPS_ITER)
            break;

        x_prev = x_curr;
    }

    cout << "\nResult task 2:\n";
    for (double val : x_curr) cout << val << ' ';
    cout << "\n";

    return x_curr;
}

int main() {
    auto matrix = readFile("input.txt");
    freopen("out.txt", "w", stdout);

    cout << "Original matrix\n";
    printMatrix(matrix);

    cout << "Task 1: Gauss Method\n";
    auto matrixForTask1 = matrix;

    bool infinite = false;
    auto xs1 = task1(matrixForTask1, infinite);
    if (xs1.empty()) {
        cout << "No solutions\n";
        return 0;
    }

    if (infinite) {
        cout << "Infinite solutions\n";
    } else {
        cout << "\nResult task 1:\n";
        for (double val : xs1)
            cout << fixed << setprecision(6) << val << ' ';
        cout << "\n\n";
    }

    task2(matrix);

    return 0;
}
