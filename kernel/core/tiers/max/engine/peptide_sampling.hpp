#pragma once
namespace peptide_sampling {
template <class Emit> inline void sample(uint64_t key, int pos, Emit& emit) {
    uint64_t hash = (key ^ (key >> 19)) * 0x9e3779b97f4a7c15ULL;
    if ((hash >> 63) == 0)
        emit(uint32_t(hash >> 26), pos);
}
// Sampling one half of the hashes makes a scalar branch hard to predict.
// A rejected word overwrites the same scratch slot as the next word.
template <class Emit> struct Batch {
    struct Word {
        uint32_t hash;
        int pos;
    };
    Emit& emit;
    Word words[64];
    unsigned used = 0;
    explicit Batch(Emit& f) : emit(f) {
    }
    void flush() {
        for (unsigned i = 0; i < used; ++i)
            emit(words[i].hash, words[i].pos);
        used = 0;
    }
    void push(uint64_t key, int pos) {
        uint64_t hash = (key ^ (key >> 19)) * 0x9e3779b97f4a7c15ULL;
        words[used] = {uint32_t(hash >> 26), pos};
        used += unsigned((hash >> 63) == 0);
        if (used == 64)
            flush();
    }
};
inline constexpr bool require_center() {
    return true;
}
}  // namespace peptide_sampling
