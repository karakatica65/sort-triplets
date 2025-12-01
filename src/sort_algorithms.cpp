#include "sort_algorithms.h"
#include <algorithm>
#include <random>
#include <omp.h>
#include <cmath>
#include <iostream>
#include <queue>
#include <tuple>
#include <numeric>
#include <functional>

using namespace std;


bool Trip::operator<(Trip const& o) const {
    return val < o.val;
}
bool Trip::key_equal(Trip const& o) const { return row == o.row && col == o.col; }
bool Trip::is_diag() const { return row == col; }

Vec generate_random(int64_t n, double duplicate_fraction, int seed) {
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<int64_t> idx(0, n/2 + 1000);
    std::uniform_real_distribution<double> val(-1000.0, 1000.0);
    Vec a; a.reserve(n);
    for (int64_t i = 0; i < n; ++i) {
        int64_t base = (rng() % 1000) < (int)(duplicate_fraction*1000) ? idx(rng) : i;
        int64_t row = base % 100000;
        int64_t col = (base * 31 + (rng() % 100)) % 100000;
        a.push_back({row, col, val(rng)});
    }
    return a;
}

void printTriplets(const std::vector<Trip> &v) {
    for (const auto &t : v) {
        std::cout << t.row << " " << t.col << " " << t.val << "\n";
    }
}

bool equalVec(const std::vector<Trip>& a, const std::vector<Trip>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i].val != b[i].val)
            return false;
    }
    return true;
}

std::pair<Vec,double> reference_sort_and_calc(const Vec& input) {
    Vec a = input;
    sort(a.begin(), a.end());
    double sum_diag = 0;
    for (size_t i=0;i<a.size();++i) {
        if (a[i].is_diag()) {sum_diag += a[i].val; }
    }
    return {a, sum_diag};
}

// msSelect + parallelMultiwayMergesort implementation
// Требует: #include <queue>, <tuple>, <numeric>, <functional>, <random>

// Helper: compute number of elements < v and <= v in range [l,r] of S
static inline std::pair<size_t,size_t> counts_less_and_lesseq(
    const Vec &S, size_t l, size_t r, const Trip &v)
{
    // if empty range
    if (l > r) return {0,0};
    auto begin_it = S.begin() + (ptrdiff_t)l;
    auto end_it = S.begin() + (ptrdiff_t)r + 1; // one past
    auto it_lo = std::lower_bound(begin_it, end_it, v);   // first >= v
    auto it_up = std::upper_bound(begin_it, end_it, v);   // first > v
    size_t less = (size_t)(it_lo - begin_it);
    size_t lesseq = (size_t)(it_up - begin_it);
    return {less, lesseq};
}

// msSelect: select value v such that global rank crossing all sequences is k (0-based).
// S: vector of p sorted sequences (each Vec). k in [0, total-1].
// Returns Trip pivot value (an element from sequences).
Trip msSelect(const std::vector<Vec*> &Sptr, size_t k) {
    int p = (int)Sptr.size();
    // l_i and r_i per sequence (inclusive indices)
    std::vector<size_t> l(p), r(p);
    size_t total = 0;
    for (int i=0;i<p;++i) {
        l[i] = 0;
        r[i] = (Sptr[i]->size()==0) ? 0 : Sptr[i]->size()-1;
        total += Sptr[i]->size();
    }
    if (total == 0) throw std::runtime_error("msSelect: empty total");
    if (k >= total) k = total - 1;

    // rng for pivot picking
    std::mt19937_64 rng((uint64_t)123456789);
    // Work until we find pivot satisfying totalLess <= k < totalLessEq
    while (true) {
        // pick random sequence j that is non-empty in its current interval
        std::vector<int> avail;
        avail.reserve(p);
        for (int j=0;j<p;++j) if (l[j] <= r[j]) avail.push_back(j);
        if (avail.empty()) {
            // fallback: choose any element (shouldn't happen)
            for (int j=0;j<p;++j) if (!Sptr[j]->empty()) return (*Sptr[j])[0];
            throw std::runtime_error("msSelect: no available elements");
        }
        std::uniform_int_distribution<int> dist(0, (int)avail.size()-1);
        int j = avail[dist(rng)];
        size_t mid = (l[j] + r[j]) >> 1;
        Trip v = (*Sptr[j])[mid];

        // compute global counts
        size_t totalLess = 0, totalLessEq = 0;
        std::vector<size_t> localLess(p), localLessEq(p);
        for (int i=0;i<p;++i) {
            if (l[i] > r[i]) { localLess[i]=0; localLessEq[i]=0; continue; }
            auto pr = counts_less_and_lesseq(*Sptr[i], l[i], r[i], v);
            localLess[i] = pr.first;
            localLessEq[i] = pr.second;
            totalLess += pr.first;
            totalLessEq += pr.second;
        }

        if (totalLess <= k && k < totalLessEq) {
            // v is the k-th element (within multiplicities)
            return v;
        } else if (k < totalLess) {
            // need smaller values: shrink r_i to position of first >= v minus one
            for (int i=0;i<p;++i) {
                if (l[i] > r[i]) continue;
                size_t new_r_idx = l[i] + (localLess[i] == 0 ? 0 : localLess[i] - 1);
                if (new_r_idx < r[i]) r[i] = new_r_idx;
                else r[i] = std::min(r[i], new_r_idx);
            }
        } else { // k >= totalLessEq
            // need larger values: move l_i to position of first > v
            for (int i=0;i<p;++i) {
                if (l[i] > r[i]) continue;
                size_t new_l_idx = l[i] + localLessEq[i];
                if (new_l_idx <= r[i]) l[i] = new_l_idx;
                else l[i] = r[i] + 1; // empty
            }
        }

        // termination safety: if ranges become very small, pick smallest available element
        size_t remaining = 0;
        for (int i=0;i<p;++i) if (l[i] <= r[i]) remaining += (r[i]-l[i]+1);
        if (remaining <= 64) {
            // collect all remaining elements, sort locally and return k-th
            std::vector<Trip> small; small.reserve(remaining);
            for (int i=0;i<p;++i) if (l[i] <= r[i]) {
                for (size_t t=l[i]; t<=r[i]; ++t) small.push_back((*Sptr[i])[t]);
            }
            std::sort(small.begin(), small.end());
            return small[ std::min(k, (size_t)small.size()-1) ];
        }
    }
}

// parallelMultiwayMergesort: sorts d (Vec) using p processors (threads).
std::pair<Vec,double> parallelMultiwayMergesort(const Vec &d, int p) {
    size_t n = d.size();
    if (n == 0) return {{}, 0.0};
    if (p <= 1) {
        Vec out = d;
        std::sort(out.begin(), out.end());
        double diag = 0.0;
        for (auto &t : out) if (t.is_diag()) diag += t.val;
        return {std::move(out), diag};
    }

    // 1) split into p local sequences and sort each in parallel
    std::vector<Vec> S(p);
    size_t base = n / p;
    size_t rem = n % p;
    size_t pos = 0;
    for (int i=0;i<p;++i) {
        size_t len = base + (i < (int)rem ? 1 : 0);
        S[i].reserve(len);
        for (size_t t=0;t<len;++t) S[i].push_back(d[pos++]);
    }

    #pragma omp parallel for schedule(dynamic,1) num_threads(p)
    for (int i=0;i<p;++i) {
        std::sort(S[i].begin(), S[i].end());
    }

    // 2) compute splitters v_1..v_{p-1}
    std::vector<Trip> splitters; splitters.reserve((size_t)std::max(0,p-1));
    // prepare vector of pointers for msSelect
    std::vector<Vec*> Sptr(p);
    for (int i=0;i<p;++i) Sptr[i] = &S[i];

    for (int t=1; t<p; ++t) {
        size_t k = (size_t)t * (n / p);
        if (k >= n) k = n-1;
        Trip splitter = msSelect(Sptr, k);
        splitters.push_back(splitter);
    }

    // 3) partition each S[i] into p subsequences based on splitters
    // parts[i][j] = subsequence j produced from S[i]
    std::vector<std::vector<Vec>> parts(p, std::vector<Vec>(p));
    #pragma omp parallel for schedule(dynamic,1) num_threads(p)
    for (int i=0;i<p;++i) {
        size_t start_idx = 0;
        for (int s=0; s < (int)splitters.size(); ++s) {
            // find first element > splitter s
            auto it = std::upper_bound(S[i].begin() + (ptrdiff_t)start_idx, S[i].end(), splitters[s]);
            size_t end_idx = (size_t)(it - S[i].begin());
            if (end_idx > start_idx) {
                parts[i][s].insert(parts[i][s].end(), S[i].begin() + (ptrdiff_t)start_idx, S[i].begin() + (ptrdiff_t)end_idx);
            }
            start_idx = end_idx;
        }
        // remaining elements go to last part (index p-1)
        if (start_idx < S[i].size()) {
            parts[i][p-1].insert(parts[i][p-1].end(), S[i].begin() + (ptrdiff_t)start_idx, S[i].end());
        }
    }

    // 4) for each output block j (0..p-1) perform k-way merge of parts[0..p-1][j]
    std::vector<size_t> block_size(p, 0);
    for (int j=0;j<p;++j) {
        size_t ssum = 0;
        for (int i=0;i<p;++i) ssum += parts[i][j].size();
        block_size[j] = ssum;
    }
    std::vector<size_t> offsets(p+1,0);
    for (int j=0;j<p;++j) offsets[j+1] = offsets[j] + block_size[j];
    Vec out(n);
    double diag_sum = 0.0;

    // merge each block in parallel
    #pragma omp parallel for schedule(dynamic,1) num_threads(p) reduction(+:diag_sum)
    for (int j=0;j<p;++j) {
        // min-heap: (value, source_seq_index, index_in_that_part)
        using HeapItem = std::tuple<Trip,int,size_t>;
        struct Cmp {
            bool operator()(HeapItem const &a, HeapItem const &b) const {
                return std::get<0>(b) < std::get<0>(a);
            }
        };
        std::priority_queue<HeapItem, std::vector<HeapItem>, Cmp> pq;
        // initialize pq with first element of each part
        for (int i=0;i<p;++i) {
            if (!parts[i][j].empty()) {
                pq.emplace(parts[i][j][0], i, 0);
            }
        }
        size_t out_pos = offsets[j];
        while (!pq.empty()) {
            auto [val, src, idx_in_part] = pq.top(); pq.pop();
            out[out_pos++] = val;
            if (val.is_diag()) diag_sum += val.val;
            size_t next_idx = idx_in_part + 1;
            if (next_idx < parts[src][j].size()) {
                pq.emplace(parts[src][j][next_idx], src, next_idx);
            }
        }
    }

    return {std::move(out), diag_sum};
}
