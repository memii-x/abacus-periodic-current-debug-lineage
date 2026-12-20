#pragma once

#include <functional>
#include <limits>
#include <utility>

namespace module_charge
{
// One force evaluation owns at most one pending backup. The solver
// grants permission at an accepted interior step or a paired checkpoint.
class ChargeWriteScope
{
  public:
    ChargeWriteScope() : ChargeWriteScope(false) {}
    explicit ChargeWriteScope(bool automatic) : previous_(owner()), automatic_(automatic) { owner() = this; }
    ~ChargeWriteScope() { owner() = previous_; }
    ChargeWriteScope(const ChargeWriteScope&) = delete;
    ChargeWriteScope& operator=(const ChargeWriteScope&) = delete;

    static bool gather(int spins, int ranks, int count)
    {
        // Miller indices need three entries per plane wave in the collective.
        // Noncollinear components use a synchronous gather in the PW pool.
        // The asynchronous checkpoint is still restricted to one component.
        return owner() && owner()->automatic_ && (spins == 1 || spins == 2 || spins == 4) && ranks > 1
            && count > 0 && count <= std::numeric_limits<int>::max() / 3;
    }

    class Permit
    {
      public:
        explicit Permit(bool enabled) : Permit(enabled, false) {}
        Permit(bool enabled, bool paired) : saved_(allowed()), scope_(owner())
        {
            allowed() = enabled ? scope_ : nullptr;
            if (scope_)
            {
                previous_ = scope_->checkpoint_;
                scope_->checkpoint_ = paired;
            }
        }
        ~Permit()
        {
            if (scope_) { scope_->checkpoint_ = previous_; }
            allowed() = saved_;
        }
        Permit(const Permit&) = delete;
        Permit& operator=(const Permit&) = delete;
      private:
        ChargeWriteScope* saved_;
        ChargeWriteScope* scope_;
        bool previous_ = false;
    };

    bool checkpoint() const { return checkpoint_; }

    static ChargeWriteScope* available()
    {
        auto* active = allowed();
        return active && active == owner() && !active->join_ ? active : nullptr;
    }

    // A force can span multiple electronic steps. A new write can
    // replace the previous backup even outside a Permit.
    static bool before_backup()
    {
        return !owner() || owner()->finish();
    }

    void accept(std::function<bool()> join) { join_ = std::move(join); }

    bool finish()
    {
        std::function<bool()> work;
        work.swap(join_);
        return !work || work();
    }

  private:
    static ChargeWriteScope*& owner()
    {
        static thread_local ChargeWriteScope* scope = nullptr;
        return scope;
    }
    static ChargeWriteScope*& allowed()
    {
        static thread_local ChargeWriteScope* scope = nullptr;
        return scope;
    }
    ChargeWriteScope* previous_;
    const bool automatic_;
    bool checkpoint_ = false;
    std::function<bool()> join_;
};
}
