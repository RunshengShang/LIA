#include "tile_free.hpp"
#include <climits>
#include <iostream>
#include <random>
#include <stdexcept>
#include <utility>

using Intervals = std::vector<std::pair<int, int>>;
void check(bool ok) {
    if (!ok)
        throw std::runtime_error("free-interval equivalence failed");
}

int main() {
    std::mt19937 rng(736441);
    for (const int n : {0, 1, 8191, 8192, 8193, 16387, 50003}) {
        for (int rep = 0; rep < 12; ++rep) {
            rawsynteny::TileFree free(n);
            std::vector<char> allowed(n, true);
            for (int k = 0; k < 900; ++k) {
                const int a = n ? int(rng() % (n + 1)) : 0;
                const int b = a + std::min(n - a, int(rng() % (k % 5 ? 41 : 2 * 8192)));
                Intervals expected, seen;
                for (int i = a; i < b;) {
                    if (!allowed[i]) {
                        ++i;
                        continue;
                    }
                    const int start = i++;
                    while (i < b && allowed[i])
                        ++i;
                    expected.emplace_back(start, i);
                }
                check(free.possible(a, b) == !expected.empty());
                auto capture = [&](int x, int y) { seen.emplace_back(x, y); };
                if (k % 3) {
                    free.take(a, b, capture);
                    std::fill(allowed.begin() + a, allowed.begin() + b, false);
                } else
                    free.visit(a, b, capture);
                check(seen == expected);
                check(free.empty() ==
                      (std::find(allowed.begin(), allowed.end(), true) == allowed.end()));
            }
        }
    }
    rawsynteny::TileFree big(INT_MAX);
    Intervals seen;
    big.take(INT_MAX - 17000, INT_MAX, [&](int a, int b) { seen.emplace_back(a, b); });
    check(seen == Intervals{{INT_MAX - 17000, INT_MAX}});
    check(!big.possible(INT_MAX - 17000, INT_MAX));
    std::cout << "Tile interval equivalence passed\n";
}
