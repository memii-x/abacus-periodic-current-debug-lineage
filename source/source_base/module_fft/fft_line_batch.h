#ifndef MODULE_BASE_FFT_LINE_BATCH_H
#define MODULE_BASE_FFT_LINE_BATCH_H

#include <cmath>

namespace ModuleBase
{
// Zero uses the existing whole-batch FFTW plan. Make this decision once
// per local direction, independently of the collective transpose.
inline int fft_line_batch(int length, int lines, int threads, int preferred, bool forced)
{
    if (threads <= 1 || length < 1 || preferred <= 0 || lines <= preferred) { return 0; }
    if (forced) { return preferred; }

    // Approximate FFT work in point-stages. Below this startup crossover
    // even a two-way split can cost more than the entire short transform.
    const double work = double(lines) * length * std::log2(double(length));
    if (work < 8192.0) { return 0; }

    // Fewer than one full wave plus a tail: divide evenly instead of
    // scheduling one more wave for a single short tail. Four complex
    // doubles keep each subarray at the original plan's alignment mod 64.
    if (lines / preferred <= threads)
    {
        const int per_thread = lines / threads + (lines % threads != 0);
        const int width = (per_thread + 3) / 4 * 4;
        return width < lines ? width : 0;
    }
    return preferred;
}
} // namespace ModuleBase
#endif
