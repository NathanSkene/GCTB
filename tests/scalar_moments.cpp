#include "../scr/scalar_moments.hpp"
#include <iostream>
#include <stdexcept>

static void check(bool ok) {
    if (!ok) throw std::runtime_error("scalar moment check failed");
}

static ScalarMoments draws(std::initializer_list<double> values) {
    ScalarMoments m;
    for (double x : values) m.add(x);
    return m;
}

int main() {
    const auto pop = BetweenChains::population;
    const auto sample = BetweenChains::sample;
    // Two draws per chain. Within variance 1. Chain means 2 and 6.
    // Their population variance is 4, their sample variance is 8.
    for (double total : {0., 1500000.}) {
        std::vector<ScalarMoments> chains{
            draws({total-1, total-3}), draws({total-5, total-7})};
        const auto a = summarizeScalarChains(chains, pop);
        const auto b = summarizeScalarChains(chains, sample);
        check(a.mean == total - 4 && a.variance == 4.5 && b.variance == 8.5);
        check(a.rhat == std::sqrt(4.5) && b.rhat == std::sqrt(8.5));
    }
    ScalarMoments large, small;
    for (int i = 0; i < 1000; ++i) {
        small.add(i % 5);
        large.add(1500000 - i % 5);
    }
    check(std::abs(large.mean - 1499998) < 1e-8);
    check(std::abs(large.variance() - 2) < 1e-8);
    check(std::abs(small.variance() - large.variance()) < 1e-8);

    const auto fixed = draws({4, 4});
    const auto different = draws({5, 5});
    check(summarizeScalarChains({fixed, fixed}, pop).rhat == 1);
    check(std::isinf(summarizeScalarChains({fixed, different}, pop).rhat));
    check(std::isnan(summarizeScalarChains({fixed}, pop).rhat));
    check(std::isnan(summarizeScalarChains({draws({1}), draws({2})}, pop).rhat));
    check(std::isnan(summarizeScalarChains({fixed, draws({2})}, pop).rhat));
    check(std::isnan(summarizeScalarChains({}, pop).rhat));
    std::cout << "Scalar moments and chain diagnostics passed\n";
}
