#ifndef MODULE_RT_RT_PER_K_H
#define MODULE_RT_RT_PER_K_H

#include <exception>

namespace module_rt
{
// Keep the catch site outside the OpenMP outlined loop with classic Intel C++.
// The slot is resolved by the caller before entering the potentially throwing work.
template<class Work>
#if defined(__INTEL_COMPILER)
__attribute__((noinline))
#endif
void run_k_task(std::exception_ptr& issue, const Work& work) noexcept
{
    try
    {
        work();
    }
    catch (...)
    {
        issue = std::current_exception();
    }
}
} // namespace module_rt
#endif
