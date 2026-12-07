#pragma once
// The chromosome scan advances along the target. A few adjacent target rows
// stay active while seed extensions cross a tile boundary. Each active row
// has direct query-bin lookup. Dormant rows store only their occupied cells.
class TileVoteAccumulator {
    struct Cell {
        int generation = -1;
        unsigned index = 0;
    };
    struct Cache {
        int row = -1, generation = 0;
        std::vector<Cell> query;
    };
    std::array<Cache, 4> cache;
    std::vector<std::vector<unsigned>> rows;
    std::vector<std::pair<Tile, Support>> votes;

  public:
    TileVoteAccumulator(size_t nq, size_t nt) : rows(2 * (nt / tile_size + 1)) {
        for (auto& c : cache)
            c.query.resize(nq / tile_size + 1);
    }
    Support& operator[](const Tile& tile) {
        int row = 2 * tile.tbin + int(tile.reverse);
        auto& c = cache[tile.tbin % cache.size()];
        if (c.row != row) {
            c.row = row;
            ++c.generation;
            for (unsigned i : rows[row])
                c.query[votes[i].first.qbin] = {c.generation, i};
        }
        Cell& cell = c.query[tile.qbin];
        if (cell.generation != c.generation) {
            cell = {c.generation, static_cast<unsigned>(votes.size())};
            rows[row].push_back(cell.index);
            votes.emplace_back(tile, Support{});
        }
        return votes[cell.index].second;
    }
    std::map<Tile, Support> qualifying(size_t& total) const {
        total = votes.size();
        std::map<Tile, Support> out;
        for (const auto& entry : votes)
            if (entry.second.sites >= 2 || entry.second.strongest >= 90)
                out.insert(entry);
        return out;
    }
};
