#pragma once
#include <vector>
#include <cstdint>

struct Trip {
    int64_t row;
    int64_t col;
    double val;
    bool operator<(Trip const& o) const;
    bool key_equal(Trip const& o) const;
    bool is_diag() const;
};

using Vec = std::vector<Trip>;

// Reference
std::pair<Vec,double> reference_sort_and_calc(const Vec& input);

// Utilities
Vec generate_random(int64_t n, double duplicate_fraction = 0.2, int seed = 12345);
void printTriplets(const std::vector<Trip> &v);
bool equalVec(const std::vector<Trip>& a, const std::vector<Trip>& b);

// Core
std::pair<Vec,double> parallelMultiwayMergesort(const Vec &d, int p);
Trip msSelect(const std::vector<Vec*> &Sptr, std::size_t k);