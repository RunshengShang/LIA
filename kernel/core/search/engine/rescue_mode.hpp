#define LIA_HAVE_FIXED_EXTENSION 1
#define LIA_HAVE_ANCHORED_WINDOWS 1
#pragma once
#include <engine/firstpass_search.hpp>
#include <cstdint>
#include <string>

namespace native_alignment {
enum class Mode { legacy, none, band, fixed, windows };
inline Mode mode = Mode::legacy;

inline void configure(const std::string& search, const std::string& arm) {
    if (!search.empty() && search != "first-pass" && search != "full")
        throw std::invalid_argument("Expected --search-mode first-pass or full");
    if (arm.empty() && search != "full") {
        if (!search.empty())
            lia_search::configure(search);
        return;
    }
    if (search == "first-pass" && arm != "none")
        throw std::invalid_argument("First-pass has no rescue stage");
    if (arm.empty() || arm == "band")
        mode = Mode::band;
    else if (arm == "none")
        mode = Mode::none;
#if LIA_HAVE_FIXED_EXTENSION
    else if (arm == "fixed")
        mode = Mode::fixed;
#endif
#if LIA_HAVE_ANCHORED_WINDOWS
    else if (arm == "windows")
        mode = Mode::windows;
#endif
    else
        throw std::invalid_argument("Unknown or unavailable --rescue-mode: " + arm);
    // Search options and alignment selection for the
    // mouse run, shared across the four arms including the no-rescue control.
    for (const auto* key :
         {"LIA_FIRSTPASS_AFFINE", "LIA_FIRSTPASS_OPEN_SEEDS", "LIA_FIRSTPASS_LAZY_QRC"}) {
        if (setenv(key, "1", 1))
            throw std::runtime_error("Cannot configure the LIA1.0.0 engine");
    }
    if (setenv("LIA_FIRSTPASS_TUNE", "engine", 1))
        throw std::runtime_error("Cannot configure selection");
    lia_search::configure("first-pass");
    if (setenv("LIA_DISABLE_BAND_SEARCH", mode == Mode::band ? "0" : "1", 1))
        throw std::runtime_error("Cannot configure the native band stage");
}

struct BandCounts {
    std::uint64_t windows[2]{}, proposals[2]{};
};
inline thread_local BandCounts* band_counts = nullptr;
class CountBands {
    BandCounts* previous;

  public:
    explicit CountBands(BandCounts* counts) : previous(band_counts) {
        band_counts = counts;
    }
    ~CountBands() {
        band_counts = previous;
    }
};
}  // namespace native_alignment
