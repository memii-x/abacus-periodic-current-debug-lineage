#ifndef MODULE_RT_K_OWNER_H
#define MODULE_RT_K_OWNER_H

#ifdef __MPI
#include <complex>
#include <iosfwd>
#include <memory>
#include <vector>

class Parallel_Orbitals;

namespace module_rt
{
struct EndpointMatrices;
class ResidentK;

enum class KOwnerMode { Off, Whole, Check, Dense, DenseCheck, Invalid };
KOwnerMode k_owner_mode(const char* request);

// Occupation views and dimensions of the current full-k sweep.
// The host keeps both tables alive through the last report.
struct KOwnerGrid
{
    int basis;
    int bands;
    int nk;
    const std::vector<std::vector<int>>& selected;
    const std::vector<std::vector<double>>& weights;
};

// One instance per SCF trial. Input H/S blocks are borrowed only during push.
// Occupied output columns and energies must remain addressable until the
// end of the sweep for dense mode and the end of the batch otherwise.
// Empty/inactive columns are never modified.
class KOwnerBatch
{
  public:
    KOwnerBatch(Parallel_Orbitals& layout, const KOwnerGrid& grid,
                KOwnerMode mode, double dt_fs, bool eligible, std::ofstream& log);
    ~KOwnerBatch();
    // Called by every rank just after construction, before packing the first k.
    void use_resident(ResidentK& state);
    void push(int ik, const EndpointMatrices& stage, const EndpointMatrices& endpoint,
              const std::complex<double>* old_h, const std::complex<double>* old_s,
              const std::complex<double>* previous, std::complex<double>* current, double* energy);
    void report(int step, int iteration) const;

  private:
    struct Storage;
    std::unique_ptr<Storage> storage_;
};
} // namespace module_rt
#endif
#endif
