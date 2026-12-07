#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <deque>
#include <limits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

struct Anchor {
    int64_t q;
    int64_t t;
    int64_t key;
    int64_t span;
    double weight;
    int32_t original;
};

int64_t floor_div(int64_t value, int64_t divisor) {
    int64_t quotient = value / divisor;
    const int64_t remainder = value % divisor;
    if (remainder < 0)
        --quotient;
    return quotient;
}

int64_t target_axis(const Anchor& anchor, bool reverse, int64_t target_length, int64_t k) {
    return reverse ? target_length - (anchor.t + k) : anchor.t;
}

int64_t covered_span(const std::vector<Anchor>& ordered, const std::vector<int32_t>& chain,
                     bool query, int64_t k) {
    std::vector<std::pair<int64_t, int64_t>> spans;
    spans.reserve(chain.size());
    for (int32_t index : chain) {
        const int64_t start = query ? ordered[index].q : ordered[index].t;
        spans.emplace_back(start, start + k);
    }
    std::sort(spans.begin(), spans.end());
    int64_t total = 0;
    int64_t start = spans[0].first;
    int64_t end = spans[0].second;
    for (size_t i = 1; i < spans.size(); ++i) {
        if (spans[i].first <= end) {
            end = std::max(end, spans[i].second);
        } else {
            total += end - start;
            start = spans[i].first;
            end = spans[i].second;
        }
    }
    return total + end - start;
}

int disjoint_witnesses(const std::vector<Anchor>& ordered, const std::vector<int32_t>& chain,
                       bool reverse, int64_t target_length, int64_t k, int64_t minimum) {
    int count = 0;
    int64_t qend = -1;
    int64_t tend = -1;
    std::unordered_set<int64_t> keys;
    for (int32_t index : chain) {
        const Anchor& anchor = ordered[index];
        const int64_t span = anchor.span != 0 ? anchor.span : k;
        const int64_t t = reverse ? target_length - anchor.t - span : anchor.t;
        if (anchor.q >= qend && t >= tend && keys.find(anchor.key) == keys.end()) {
            ++count;
            keys.insert(anchor.key);
            qend = anchor.q + span;
            tend = t + span;
            if (count >= minimum)
                return count;
        }
    }
    return count;
}

struct PairHash {
    size_t operator()(const std::pair<int64_t, int64_t>& value) const noexcept {
        const uint64_t a = static_cast<uint64_t>(value.first);
        const uint64_t b = static_cast<uint64_t>(value.second);
        uint64_t mixed = a + 0x9e3779b97f4a7c15ULL;
        mixed ^= b + 0x9e3779b97f4a7c15ULL + (mixed << 6) + (mixed >> 2);
        return static_cast<size_t>(mixed);
    }
};

int cross_shape_region_count(const std::vector<Anchor>& ordered, const std::vector<int32_t>& chain,
                             bool reverse, int64_t target_length, int64_t k,
                             int64_t chain_predecessors, uint64_t shape_bit) {
    if (chain.size() < 2)
        return 0;
    using Cell = std::pair<int64_t, int64_t>;
    std::unordered_map<Cell, std::vector<int32_t>, PairHash> spaced_bins;
    for (int32_t index : chain) {
        const Anchor& anchor = ordered[index];
        if ((static_cast<uint64_t>(anchor.key) & shape_bit) == 0)
            continue;
        const int64_t axis = target_axis(anchor, reverse, target_length, k);
        auto& bucket = spaced_bins[{floor_div(anchor.q, k), floor_div(axis, k)}];
        if (static_cast<int64_t>(bucket.size()) < chain_predecessors)
            bucket.push_back(index);
    }
    std::vector<Cell> centers;
    for (int32_t index : chain) {
        const Anchor& anchor = ordered[index];
        if ((static_cast<uint64_t>(anchor.key) & shape_bit) != 0)
            continue;
        const int64_t axis = target_axis(anchor, reverse, target_length, k);
        int32_t match = -1;
        for (int dq = -1; dq <= 1 && match < 0; ++dq) {
            for (int dt = -1; dt <= 1 && match < 0; ++dt) {
                const Cell cell{floor_div(anchor.q, k) + dq, floor_div(axis, k) + dt};
                const auto found = spaced_bins.find(cell);
                if (found == spaced_bins.end())
                    continue;
                for (int32_t other_index : found->second) {
                    const Anchor& other = ordered[other_index];
                    if (std::llabs(anchor.q - other.q) < k &&
                        std::llabs(axis - target_axis(other, reverse, target_length, k)) < k) {
                        match = other_index;
                        break;
                    }
                }
            }
        }
        if (match < 0)
            continue;
        const Anchor& other = ordered[match];
        const Cell center{floor_div(anchor.q + other.q, 2),
                          floor_div(axis + target_axis(other, reverse, target_length, k), 2)};
        bool near = false;
        for (const Cell& previous : centers) {
            if (std::llabs(center.first - previous.first) < 2 * k &&
                std::llabs(center.second - previous.second) < 2 * k) {
                near = true;
                break;
            }
        }
        if (near)
            continue;
        centers.push_back(center);
        if (centers.size() >= 2)
            return 2;
    }
    return static_cast<int>(centers.size());
}

}  // namespace

extern "C" int
lia_sensitive_chains(const int64_t* query_pos, const int64_t* target_pos, const int64_t* keys,
                     const int64_t* spans, const double* weights, const uint8_t* strands,
                     int32_t anchor_count, int64_t target_length, int64_t k, int64_t block_gap,
                     int64_t structural_min_size, int64_t block_diagonal_tolerance,
                     int64_t chain_predecessors, int64_t maximum_chains, int64_t minimum_anchors,
                     int32_t* chain_offsets, int32_t offset_capacity, int32_t* flat_indices,
                     int32_t flat_capacity, int32_t* flat_count) {
    if (!query_pos || !target_pos || !keys || !spans || !weights || !strands || !chain_offsets ||
        !flat_indices || !flat_count || anchor_count < 0 || k <= 0 || block_gap < 0 ||
        structural_min_size < 0 || block_diagonal_tolerance < 0 || chain_predecessors < 0 ||
        maximum_chains < 0 || minimum_anchors < 0)
        return -1;
    if (offset_capacity < 1 || flat_capacity < 0)
        return -2;

    const int64_t local_gap =
        std::max<int64_t>(4 * k, std::min(block_gap, std::max(structural_min_size, 32 * k)));
    const int64_t tolerance = std::max(k, block_diagonal_tolerance);
    const uint64_t shape_bit = uint64_t{1} << (2 * k);
    int32_t chain_count = 0;
    int32_t output_count = 0;
    chain_offsets[0] = 0;

    for (int strand_value = 0; strand_value <= 1; ++strand_value) {
        const bool reverse = strand_value == 1;
        std::vector<Anchor> ordered;
        ordered.reserve(anchor_count);
        for (int32_t i = 0; i < anchor_count; ++i) {
            if (strands[i] == static_cast<uint8_t>(strand_value))
                ordered.push_back({query_pos[i], target_pos[i], keys[i], spans[i], weights[i], i});
        }
        std::stable_sort(
            ordered.begin(), ordered.end(), [&](const Anchor& left, const Anchor& right) {
                if (left.q != right.q)
                    return left.q < right.q;
                const int64_t left_axis = target_axis(left, reverse, target_length, k);
                const int64_t right_axis = target_axis(right, reverse, target_length, k);
                if (left_axis != right_axis)
                    return left_axis < right_axis;
                return left.key < right.key;
            });
        const int32_t n = static_cast<int32_t>(ordered.size());
        if (n == 0)
            continue;

        std::vector<int32_t> predecessors(n, -1);
        std::vector<int32_t> lengths(n, 1);
        std::vector<double> scores(n);
        std::vector<int32_t> children(n, 0);
        std::unordered_map<int64_t, std::deque<int32_t>> buckets;
        for (int32_t i = 0; i < n; ++i)
            scores[i] = static_cast<double>(k) * ordered[i].weight;

        for (int32_t index = 0; index < n; ++index) {
            const Anchor& anchor = ordered[index];
            const int64_t axis = target_axis(anchor, reverse, target_length, k);
            const int64_t diagonal = axis - anchor.q;
            const int64_t first_bin = floor_div(diagonal - tolerance, tolerance);
            const int64_t last_bin = floor_div(diagonal + tolerance, tolerance);
            std::vector<int32_t> candidates;
            for (int64_t bin = first_bin; bin <= last_bin; ++bin) {
                auto& bucket = buckets[bin];
                while (!bucket.empty() && anchor.q - ordered[bucket.front()].q > local_gap)
                    bucket.pop_front();
                size_t begin = 0;
                if (chain_predecessors != 0 &&
                    bucket.size() > static_cast<size_t>(chain_predecessors))
                    begin = bucket.size() - static_cast<size_t>(chain_predecessors);
                for (size_t j = begin; j < bucket.size(); ++j)
                    candidates.push_back(bucket[j]);
            }
            std::sort(candidates.begin(), candidates.end(), std::greater<int32_t>());
            candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
            for (int32_t previous_index : candidates) {
                const Anchor& previous = ordered[previous_index];
                const int64_t delta_query = anchor.q - previous.q;
                const int64_t delta_target =
                    axis - target_axis(previous, reverse, target_length, k);
                if (delta_query <= 0 || delta_target <= 0 || delta_query > local_gap ||
                    delta_target > local_gap || std::llabs(delta_query - delta_target) > tolerance)
                    continue;
                const double gap_penalty =
                    0.20 +
                    0.20 * std::log1p(static_cast<double>(std::llabs(delta_query - delta_target)));
                const double candidate_score =
                    scores[previous_index] + static_cast<double>(k) * anchor.weight - gap_penalty;
                const int32_t candidate_length = lengths[previous_index] + 1;
                if (candidate_length > lengths[index] ||
                    (candidate_length == lengths[index] &&
                     (candidate_score > scores[index] || (candidate_score == scores[index] &&
                                                          previous_index < predecessors[index])))) {
                    scores[index] = candidate_score;
                    lengths[index] = candidate_length;
                    predecessors[index] = previous_index;
                }
            }
            if (predecessors[index] >= 0)
                ++children[predecessors[index]];
            buckets[floor_div(diagonal, tolerance)].push_back(index);
        }

        std::vector<int32_t> leaves;
        for (int32_t i = 0; i < n; ++i)
            if (children[i] == 0)
                leaves.push_back(i);
        std::stable_sort(leaves.begin(), leaves.end(), [&](int32_t left, int32_t right) {
            if (lengths[left] != lengths[right])
                return lengths[left] > lengths[right];
            if (scores[left] != scores[right])
                return scores[left] > scores[right];
            if (ordered[left].q != ordered[right].q)
                return ordered[left].q < ordered[right].q;
            return ordered[left].t < ordered[right].t;
        });
        std::vector<uint8_t> used(n, 0);
        for (int32_t leaf : leaves) {
            std::vector<int32_t> chain;
            for (int32_t cursor = leaf; cursor >= 0; cursor = predecessors[cursor])
                chain.push_back(cursor);
            std::reverse(chain.begin(), chain.end());
            std::unordered_set<int64_t> independent_keys;
            int64_t target_min = std::numeric_limits<int64_t>::max();
            int64_t target_max = std::numeric_limits<int64_t>::min();
            for (int32_t index : chain) {
                independent_keys.insert(ordered[index].key);
                target_min = std::min(target_min, ordered[index].t);
                target_max = std::max(target_max, ordered[index].t);
            }
            const int64_t query_span = ordered[chain.back()].q + k - ordered[chain.front()].q;
            const int64_t target_span = target_max + k - target_min;
            const int64_t query_covered = covered_span(ordered, chain, true, k);
            const int64_t target_covered = covered_span(ordered, chain, false, k);
            const int64_t support_mass = std::min(query_covered, target_covered);
            const int64_t independent_support = support_mass / k;
            bool has_shape0 = false;
            bool has_shape1 = false;
            for (int32_t index : chain) {
                if ((static_cast<uint64_t>(ordered[index].key) & shape_bit) != 0)
                    has_shape1 = true;
                else
                    has_shape0 = true;
            }
            if (independent_support < minimum_anchors || !has_shape0 || !has_shape1)
                continue;
            if (support_mass < 4 * k &&
                cross_shape_region_count(ordered, chain, reverse, target_length, k,
                                         chain_predecessors, shape_bit) < 2 &&
                disjoint_witnesses(ordered, chain, reverse, target_length, k, minimum_anchors) <
                    minimum_anchors)
                continue;
            if (std::min(query_span, target_span) < 2 * k)
                continue;
            int64_t unused = 0;
            for (int32_t index : chain)
                unused += used[index] == 0;
            if (unused * 2 < static_cast<int64_t>(chain.size()))
                continue;
            if (chain_count + 2 > offset_capacity ||
                output_count + static_cast<int32_t>(chain.size()) > flat_capacity)
                return -3;
            for (int32_t index : chain)
                flat_indices[output_count++] = ordered[index].original;
            ++chain_count;
            chain_offsets[chain_count] = output_count;
            for (int32_t index : chain)
                used[index] = 1;
            if (chain_count >= maximum_chains) {
                *flat_count = output_count;
                return chain_count;
            }
        }
    }
    *flat_count = output_count;
    return chain_count;
}
