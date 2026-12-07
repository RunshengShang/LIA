// A negative bit is conclusive. Positive probes still use the original
// frequency-capped index, in its original order.
class PresenceBits {
    std::vector<uint64_t> words;
    uint32_t mask = 0;

  public:
    void allocate(size_t entries, unsigned max_bits) {
        if (entries < 32768 || std::getenv("LIA_SCHED_NO_FILTER"))
            return;
        uint64_t bits = 65536;
        while (bits < 8ull * entries && bits < (1ull << max_bits))
            bits *= 2;
        words.resize(bits / 64);
        mask = uint32_t(bits - 1);
    }
    void insert(uint32_t key) {
        if (!words.empty())
            words[(key & mask) >> 6] |= uint64_t(1) << (key & 63);
    }
    bool possible(uint32_t key) const {
        return words.empty() || (words[(key & mask) >> 6] & (uint64_t(1) << (key & 63)));
    }
};
