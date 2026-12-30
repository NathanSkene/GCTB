#ifndef GCTB_SCALAR_MOMENTS_HPP
#define GCTB_SCALAR_MOMENTS_HPP

#include <cmath>
#include <limits>
#include <vector>

// Report-only scalar accumulators. Large nearly constant counts can lose
// their entire variance in E[X^2] - E[X]^2, even with hundreds of draws.
struct ScalarMoments {
    unsigned count = 0;
    double mean = 0;
    double m2 = 0;

    void add(double value) {
        const double delta = value - mean;
        mean += delta / ++count;
        m2 += delta * (value - mean);
    }

    double variance() const {
        return count ? m2 / count : std::numeric_limits<double>::quiet_NaN();
    }
};

struct ScalarChainSummary {
    double mean, variance, rhat;
};

// Preserve GCTB's two existing between-chain variance conventions.
enum class BetweenChains { population, sample };

inline ScalarChainSummary summarizeScalarChains(const std::vector<ScalarMoments>& chains,
                                                BetweenChains convention) {
    const double missing = std::numeric_limits<double>::quiet_NaN();
    if (chains.empty() || !chains.front().count) return {missing, missing, missing};
    const unsigned n = chains.front().count;
    ScalarMoments means;
    double within = 0;
    for (const auto& chain : chains) {
        if (chain.count != n) return {missing, missing, missing};
        means.add(chain.mean);
        within += chain.variance();
    }
    within /= chains.size();
    if (chains.size() == 1) return {means.mean, within, missing};
    const double between = means.m2 / (chains.size() - (convention == BetweenChains::sample));
    const double variance = (n - 1.0) / n * within + between;
    double rhat = missing;
    if (n > 1 && std::isfinite(variance) && std::isfinite(within)) {
        if (within > 0) rhat = std::sqrt(variance / within);
        else if (within == 0)
            rhat = between == 0 ? 1.0 : std::numeric_limits<double>::infinity();
    }
    return {means.mean, variance, rhat};
}

#endif
