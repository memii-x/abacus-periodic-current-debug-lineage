#pragma once

#ifdef __MPI
#include "zone_current.h"
#include <utility>

namespace module_rt
{
// One driver thread owns the last accepted, unphased scalar H(R) and S(R).
// Consumers borrow the storage. No pointers to the host matrices survive.
class EndpointBanks
{
  public:
    enum class Use { Current, Force, History };
    enum class Kind { H, S };

    explicit EndpointBanks(bool enabled) : previous_(slot()) { slot() = enabled ? this : nullptr; }
    ~EndpointBanks() { slot() = previous_; }
    EndpointBanks(const EndpointBanks&) = delete;
    EndpointBanks& operator=(const EndpointBanks&) = delete;

    static EndpointBanks* active() { return slot(); }

    void save(Kind kind, const ZoneLayout<double>& mapping, std::vector<ZoneScalar>& values, int step);

    template<class T>
    static bool take(Kind kind, Use use, const hamilt::HContainer<T>& local,
                     const Parallel_Orbitals& layout, CurrentBank& target);

    static void restore(Kind kind, CurrentBank& source)
    {
        auto& entry = slot()->get(kind);
        entry.bank = std::move(source);
    }

  private:
    struct Entry
    {
        int step = -1;
        std::vector<int> keys;
        std::vector<double> local;
        CurrentBank bank;
    };
    Entry h_, s_;
    EndpointBanks* previous_;
    Entry& get(Kind kind) { return kind == Kind::H ? h_ : s_; }
    static EndpointBanks*& slot()
    {
        static thread_local EndpointBanks* value = nullptr;
        return value;
    }
};
} // namespace module_rt
#endif
