#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

struct SearchOptions {
    int min_order = 6;
    int max_order = 34;
    std::optional<int> max_degree;
};

struct SearchResult {
    std::int64_t maximum_distance = -1;
    std::vector<std::vector<int>> maximizing_sequences;
    std::uint64_t examined_sequences = 0;
};

class TreeSearch {
public:
    explicit TreeSearch(const SearchOptions& options)
        : min_order(options.min_order),
          max_order(options.max_order),
          max_excess(
              std::min(max_order - 2,
                       options.max_degree.value_or(max_order - 1) - 1)),
          degrees(max_order),
          adjusted_degrees(max_order),
          prefix_sums(max_order + 1, 0),
          results(max_order + 1) {}

    void run() {
        enumerate_partitions(0, 0, max_excess, 0, 0);
    }

    const SearchResult& result(int order) const {
        return results[order];
    }

private:
    int min_order;
    int max_order;
    int max_excess;

    std::vector<int> degrees;
    std::vector<int> adjusted_degrees;
    std::vector<std::int64_t> prefix_sums;
    std::vector<SearchResult> results;

    std::int64_t leaf_pair_sum(int order, int nonleaves) const {
        if (nonleaves == 0) {
            return 1;  // The tree of order two.
        }

        std::int64_t sum = 0;

        for (int i = 0; i < nonleaves; ++i) {
            // A leaf at index j has adjusted degree 1-j.
            int last_leaf = std::min(order - 1, adjusted_degrees[i]);

            if (last_leaf < nonleaves) {
                break;
            }

            std::int64_t count = last_leaf - nonleaves + 1;
            sum += count * (adjusted_degrees[i] + 1LL)
                 - count * (nonleaves + std::int64_t(last_leaf)) / 2;
        }

        return sum;
    }

    int positive_prefix_length(int nonleaves, int new_adjusted) const {
        int left = 0;
        int right = nonleaves;

        // Locate the prefix with positive sums against the new entry.
        while (left < right) {
            int middle = left + (right - left) / 2;

            if (adjusted_degrees[middle] + new_adjusted > 0) {
                left = middle + 1;
            } else {
                right = middle;
            }
        }

        return left;
    }

    void record_result(int order, int nonleaves,
                       std::int64_t zagreb_excess,
                       std::int64_t nonleaf_pair_sum) {
        std::int64_t distance = order + zagreb_excess
            - 2 * (nonleaf_pair_sum + leaf_pair_sum(order, nonleaves));

        SearchResult& current = results[order];
        ++current.examined_sequences;

        if (distance < current.maximum_distance) {
            return;
        }

        if (distance > current.maximum_distance) {
            current.maximum_distance = distance;
            current.maximizing_sequences.clear();
        }

        std::vector<int> sequence(order, 1);
        std::copy_n(degrees.begin(), nonleaves, sequence.begin());
        current.maximizing_sequences.push_back(std::move(sequence));
    }

    void enumerate_partitions(int excess_sum, int nonleaves,
                              int max_part, std::int64_t zagreb_excess,
                              std::int64_t nonleaf_pair_sum) {
        int order = excess_sum + 2;

        if (order >= min_order) {
            record_result(order, nonleaves, zagreb_excess, nonleaf_pair_sum);
        }

        int largest_part = std::min(max_part, max_order - order);

        for (int part = largest_part; part >= 1; --part) {
            int degree = part + 1;
            int new_adjusted = degree - nonleaves;
            int positive_count = positive_prefix_length(nonleaves, new_adjusted);

            degrees[nonleaves] = degree;
            adjusted_degrees[nonleaves] = new_adjusted;
            prefix_sums[nonleaves + 1] = prefix_sums[nonleaves] + new_adjusted;

            std::int64_t new_pair_sum = nonleaf_pair_sum
                + prefix_sums[positive_count]
                + std::int64_t(positive_count) * new_adjusted;

            // Increasing a degree from 1 to part+1 adds part*(part+2).
            std::int64_t new_zagreb_excess = zagreb_excess
                + std::int64_t(part) * (part + 2LL);

            enumerate_partitions(excess_sum + part, nonleaves + 1,
                                 part, new_zagreb_excess, new_pair_sum);
        }
    }
};

void print_search_result(int order, const SearchResult& result) {
    std::cout << "Number of vertices: " << order << '\n'
              << "Maximum squared distance: " << result.maximum_distance << '\n'
              << "Examined sequences: " << result.examined_sequences << '\n'
              << "Maximizing sequences:\n";

    for (const std::vector<int>& degrees : result.maximizing_sequences) {
        std::cout << "    [";

        for (std::size_t i = 0; i < degrees.size(); ++i) {
            if (i > 0) {
                std::cout << ", ";
            }
            std::cout << degrees[i];
        }

        std::cout << "]\n";
    }

    std::cout << '\n';
}

int parse_integer(const std::string& text) {
    std::size_t position = 0;
    int value = std::stoi(text, &position);

    if (position != text.size()) {
        throw std::invalid_argument("Expected an integer: " + text);
    }

    return value;
}

SearchOptions parse_options(int argc, char* argv[]) {
    SearchOptions options;

    for (int i = 1; i < argc; ++i) {
        std::string option = argv[i];

        if (i + 1 >= argc) {
            throw std::invalid_argument("Missing value for " + option);
        }

        int value = parse_integer(argv[++i]);

        if (option == "--min-order") {
            options.min_order = value;
        } else if (option == "--max-order") {
            options.max_order = value;
        } else if (option == "--max-degree") {
            options.max_degree = value;
        } else {
            throw std::invalid_argument("Unknown option: " + option);
        }
    }

    if (options.min_order < 2 || options.max_order < options.min_order) {
        throw std::invalid_argument("Require 2 <= min-order <= max-order.");
    }

    int minimum_degree_bound = options.max_order == 2 ? 1 : 2;

    if (options.max_degree && *options.max_degree < minimum_degree_bound) {
        throw std::invalid_argument(
            "The maximum-degree bound excludes some requested orders.");
    }

    return options;
}

void print_usage() {
    std::cout << "Usage: threshold_distance [--min-order N] [--max-order N]"
              << " [--max-degree D]\n";
}

int main(int argc, char* argv[]) {
    if (argc == 2 && std::string(argv[1]) == "--help") {
        print_usage();
        return 0;
    }

    try {
        SearchOptions options = parse_options(argc, argv);
        TreeSearch search(options);

        search.run();

        for (int n = options.min_order; n <= options.max_order; ++n) {
            print_search_result(n, search.result(n));
        }
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }

    return 0;
}
