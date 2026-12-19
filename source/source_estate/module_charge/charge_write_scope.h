#pragma once

#include <functional>
#include <limits>
#include <utility>

namespace module_charge
{
// One force evaluation owns at most one pending backup. The solver
// grants permission only at an interior accepted electronic step.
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
        return owner() && owner()->automatic_ && (spins == 1 || spins == 2) && ranks > 1
            && count > 0 && count <= std::numeric_limits<int>::max() / 3;
    }

    class Permit
    {
      public:
        explicit Permit(bool enabled) : saved_(allowed()) { allowed() = enabled ? owner() : nullptr; }
        ~Permit() { allowed() = saved_; }
        Permit(const Permit&) = delete;
        Permit& operator=(const Permit&) = delete;
      private:
        ChargeWriteScope* saved_;
    };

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
    std::function<bool()> join_;
};
}
