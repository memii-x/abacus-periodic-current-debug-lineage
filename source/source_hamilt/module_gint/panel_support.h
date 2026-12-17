#pragma once

#include <cstddef>
#include <cstdint>

namespace ModuleGint
{
// Spatial AO tiles with 13 or 27 columns use pitches of 16 or 32.
// The padded length is a multiple of 16 and never exceeds five quarters
// of the native length. Rounding BOTH ends down therefore preserves room
// for the tile, and gives float and double panels a common aligned map.
struct PanelLayout
{
    static std::size_t offset(std::size_t i)
    {
        return (i + i / 4) & ~std::size_t(15);
    }

    // The owner allocates at least 15 extra elements before selecting the
    // first 64-byte boundary. The returned pointer never owns the storage.
    template<class Real>
    static Real* start(Real* base)
    {
        const auto bytes = reinterpret_cast<std::uintptr_t>(base) % 64;
        return base + ((64 - bytes) % 64) / sizeof(Real);
    }
};

// The mixed panel dispatcher admits at most 125 points. An intersection
// describes support only, never the numerical value of the orbital.
class PanelSupport
{
  public:
    void insert(int row)
    {
        words_[row / 64] |= 1ULL << (row % 64);
    }

    void overlap(const PanelSupport& other, int& first, int& count) const
    {
        const auto low = words_[0] & other.words_[0];
        const auto high = words_[1] & other.words_[1];
        if (!(low | high))
        {
            first = 0;
            count = 0;
            return;
        }
        first = low ? begin(low) : 64 + begin(high);
        count = (high ? 64 + end(high) : end(low)) - first;
    }

  private:
    static int begin(unsigned long long word)
    {
#if defined(__GNUC__) || defined(__clang__)
        return __builtin_ctzll(word);
#else
        int n = 0;
        while (!(word & 1)) { word >>= 1; ++n; }
        return n;
#endif
    }

    static int end(unsigned long long word)
    {
#if defined(__GNUC__) || defined(__clang__)
        return 8 * sizeof(word) - __builtin_clzll(word);
#else
        int n = 0;
        while (word) { word >>= 1; ++n; }
        return n;
#endif
    }

    unsigned long long words_[2] = {};
};
} // namespace ModuleGint
