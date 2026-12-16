#ifndef MODULE_RT_POSITION_SCOPE_H
#define MODULE_RT_POSITION_SCOPE_H

#include "source_lcao/module_rt/td_info.h"
#include <array>
#include <memory>
#include <utility>
#include <vector>

namespace module_rt
{
// The operator and the current writer meet on the driver thread. Only this
// electronic step owns the unphased position blocks. A nested step hides them.
class PositionScope
{
  public:
    using Bank = hamilt::HContainer<double>;
    using Axes = std::array<std::unique_ptr<Bank>, 3>;

    PositionScope(const TD_info* owner, int step) : owner_(owner), step_(step)
    {
        previous_ = slot();
        slot() = this;
    }
    ~PositionScope() { slot() = previous_; }
    PositionScope(const PositionScope&) = delete;
    PositionScope& operator=(const PositionScope&) = delete;

    static PositionScope* current(TD_info* owner)
    {
        auto* active = slot();
        if (!active || !owner || owner != active->owner_ || owner->get_istep() != active->step_)
        {
            return nullptr;
        }
        return active;
    }

    template <typename T>
    void publish(const hamilt::HContainer<T>& overlap, Axes&& axes)
    {
        graph_ = overlap.get_ijr_info();
        overlap_ = &overlap;
        layout_ = overlap.get_paraV();
        axes_ = std::move(axes);
    }

    template <typename T>
    bool take(const hamilt::HContainer<T>& overlap, const Parallel_Orbitals* layout, Axes& result)
    {
        if (!overlap_) { return false; }
        const bool match = overlap_ == &overlap && layout_ == layout && overlap.get_paraV() == layout
                           && graph_ == overlap.get_ijr_info();
        overlap_ = nullptr;
        if (match) { result = std::move(axes_); }
        else { axes_ = Axes{}; }
        return match;
    }

  private:
    static PositionScope*& slot()
    {
        static thread_local PositionScope* active = nullptr;
        return active;
    }

    const TD_info* owner_;
    int step_;
    PositionScope* previous_ = nullptr;
    const void* overlap_ = nullptr;
    const Parallel_Orbitals* layout_ = nullptr;
    std::vector<int> graph_;
    Axes axes_;
};
} // namespace module_rt
#endif
