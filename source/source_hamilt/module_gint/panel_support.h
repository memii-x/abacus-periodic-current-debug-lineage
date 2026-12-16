#pragma once

namespace ModuleGint
{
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
