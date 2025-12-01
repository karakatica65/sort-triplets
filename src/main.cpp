#include <iostream>
#include <string>
#include <cmath>
#include <omp.h>
#include "sort_algorithms.h"

using namespace std;

double now() { return omp_get_wtime(); }

void usage(char** argv) {
    cout << "Usage: " << argv[0] << " [--n N] [--threads T] [--seed S]\n";
}

int main(int argc, char** argv) {
    int64_t N = 1000000; int threads = omp_get_max_threads(); int seed = int(now());
    for (int i=1;i<argc;++i) {
        string s = argv[i];
        if (s=="--n") N = atoll(argv[++i]);
        else if (s=="--threads") threads = atoi(argv[++i]);
        else if (s=="--seed") seed = atoi(argv[++i]);
        else { usage(argv); return 1; }
    }
    omp_set_num_threads(threads);
    cout << "threads=" << threads << " N=" << N << " seed=" << seed << "\n";

    Vec input = generate_random(N, 0.25, seed);
    double t0 = now();
    auto [sorted, diag_sum] = parallelMultiwayMergesort(input, threads);
    double tref = now() - t0;
    cout << "Time: " << tref << " s. diag sum " << diag_sum << "\n";

    return 0;
}