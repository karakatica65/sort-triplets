#include "src/sort_algorithms.h"
#include <iostream>
#include <vector>
#include <iomanip>
#include <omp.h>
#include <cmath>
#include "src/sort_algorithms.h"

using namespace std;

double now() { return omp_get_wtime(); }

bool almost_equal(double a, double b, double rel_eps = 1e-9, double abs_eps = 1e-12) {
    return fabs(a - b) <= max(rel_eps * max(fabs(a), fabs(b)), abs_eps);
}

/// Заголовок таблицы
void print_header() {
    cout << left << setw(10) << "N"
         << setw(10) << "Threads"
         << setw(15) << "RefTime(s)"
         << setw(15) << "ParTime(s)"
         << setw(12) << "Speedup"
         << setw(10) << "Equal?"
         << "\n";
    cout << string(72, '-') << "\n";
}

/// Один тест
void run_test(size_t N, int threads, int seed = 12345) {
    Vec input = generate_random(N, 0.25, seed);

    // Reference
    double t0 = now();
    auto [ref, ref_diag] = reference_sort_and_calc(input);
    double tref = now() - t0;

    // Parallel
    t0 = now();
    auto [sorted, diag_sum] = parallelMultiwayMergesort(input, threads);
    double tpar = now() - t0;

    bool eq = equalVec(ref, sorted);
    bool eq_diag = almost_equal(diag_sum, ref_diag, 1e-14, 1e-14);

    double speedup = tref / tpar;

    cout << left << setw(10) << N
         << setw(10) << threads
         << setw(15) << fixed << setprecision(6) << tref
         << setw(15) << tpar
         << setw(12) << speedup
         << setw(10) << (eq * eq_diag ? "YES" : "NO")
         << "\n";
}

int main(int argc, char** argv) {
    if (argc != 3) {
        cout << "Usage: " << argv[0] << " <N_list> <P_list>\n";
        cout << "Example: " << argv[0] << " \"100000 200000 500000\" \"1 2 4 8\"\n";
        return 1;
    }

    // Парсим список N
    vector<size_t> Ns;
    {
        string s = argv[1];
        string cur;
        for (char c : s) {
            if (c == ' ') { if (!cur.empty()) Ns.push_back(stoull(cur)); cur.clear(); }
            else cur += c;
        }
        if (!cur.empty()) Ns.push_back(stoull(cur));
    }

    // Парсим список P
    vector<int> Ps;
    {
        string s = argv[2];
        string cur;
        for (char c : s) {
            if (c == ' ') { if (!cur.empty()) Ps.push_back(stoi(cur)); cur.clear(); }
            else cur += c;
        }
        if (!cur.empty()) Ps.push_back(stoi(cur));
    }

    print_header();

    int seed = int(omp_get_wtime());

    for (size_t N : Ns) {
        for (int p : Ps) {
            omp_set_num_threads(p);
            run_test(N, p, seed);
        }
    }

    return 0;
}
