#pragma once
#include <cstddef>
#include <memory>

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
