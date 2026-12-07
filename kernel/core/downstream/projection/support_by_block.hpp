#pragma once

#include "locus_support.hpp"

namespace rawsynteny {

// Coordinates come from a validated native Piece, in forward genomic space.
inline int class_of_piece(const Catalog& catalog, std::size_t pair_id, int q_start,
                          int t_physical_start, int paired, bool reverse) {
    const projection::Block block{q_start,
                                  q_start + paired,
                                  t_physical_start,
                                  t_physical_start + paired,
                                  paired,
                                  reverse,
                                  0,
                                  0,
                                  0,
                                  0};
    return catalog.class_of(pair_id, block);
}

}  // namespace rawsynteny
