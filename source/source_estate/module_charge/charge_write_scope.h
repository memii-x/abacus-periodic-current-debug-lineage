#pragma once

#include <functional>
#include <utility>

namespace module_charge
{
// One force evaluation owns at most one pending backup. The solver
// grants permission only at an interior accepted electronic step.
class ChargeWriteScope
{
  public:
    ChargeWriteScope() : previous_(owner()) { owner() = this; }
    ~ChargeWriteScope() { owner() = previous_; }
    ChargeWriteScope(const ChargeWriteScope&) = delete;
    ChargeWriteScope& operator=(const ChargeWriteScope&) = delete;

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
    std::function<bool()> join_;
};
}
