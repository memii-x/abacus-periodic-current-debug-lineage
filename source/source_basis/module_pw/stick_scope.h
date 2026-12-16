#pragma once
#include <cstddef>
#include <memory>
#include <vector>

namespace ModulePW
{
// One run owns a workspace, not a previous transform or a basis map.
class StickScope
{
  public:
    explicit StickScope(bool enabled) : previous_(slot()) { slot() = enabled ? this : nullptr; }
    ~StickScope() { slot() = previous_; }
    StickScope(const StickScope&) = delete;
    StickScope& operator=(const StickScope&) = delete;
    static StickScope* current() { return slot(); }

    // Align every rank segment without padding individual sticks.
    static std::size_t pitch(int sticks, int nz)
    {
        return (std::size_t(sticks)*nz + 3)/4*4;
    }

    // Two equal slots for each rank. A complete transfer of the other
    // slot, including its barrier, precedes any reuse.
    static std::size_t local_pitch(int max_sticks, int nz, std::size_t page)
    {
        const std::size_t bytes = (std::size_t(max_sticks)*nz+4)*16;
        return ((bytes + page-1)/page)*page;
    }

    bool local = false;
    std::vector<int> shifts;
    int gathers = 0;
    int staged = 0;
    std::shared_ptr<void> storage;
    std::size_t bytes = 0;
    bool unavailable = false;
    int forward = 0;
    int backward = 0;
    int checks = 0;
    int mismatch = 0;

  private:
    static StickScope*& slot()
    {
        static thread_local StickScope* value = nullptr;
        return value;
    }
    StickScope* previous_;
};
}
