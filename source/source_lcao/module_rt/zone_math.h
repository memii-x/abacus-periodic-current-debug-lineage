#ifndef MODULE_RT_ZONE_MATH_H
#define MODULE_RT_ZONE_MATH_H

#include "zone_map.h"
#include "zone_plane.h"
#include "k_owner_dense.h"
#include <memory>

namespace module_rt
{
struct FixedSewingStep;
namespace zone_sampling { struct Sample; }
using ZoneBlocks = std::vector<ZoneScalar>;

// Coefficients and energies for this rank's consecutive k points only.
struct ZoneTrial
{
    // Keep the complex density private until the trial is accepted.
    bool keep_density = false;
    ZoneBlocks density;
    ZoneBlocks coefficients;
    std::vector<double> energies;
    std::vector<double> pauli;
    int series_hits = 0;
    int recovered_k = 0;
    double max_defect_squared = 0.0;
    int plane_points = 0;
};

struct ZoneOperators
{
    const ZoneBlocks& h;
    const ZoneBlocks& s;
    const ZoneBlocks& old_h;
    const ZoneBlocks& old_s;
};

struct ZoneGeometry
{
    const ZoneMap& h;
    const ZoneMap& s;
    const ZoneMap& old_h;
    const ZoneMap& old_s;
    const ZoneMap& density;
};

struct ZonePhases
{
    ZoneVector a1;
    ZoneVector a2;
    ZoneVector a3;
    double lat0;
    ZoneVector stage;
    ZoneVector arrival;
    std::shared_ptr<const FixedSewingStep> frame;
};

struct ZoneDimensions
{
    int n;
    int occupied;
    int first_k;
    double dt_au;
    std::vector<ZoneVector> points;
    std::vector<double> weights;
    // Optional local-k positive prefixes. occupied is the exchange stride
    // in bands, not the number of physical columns at every k.
    std::vector<std::vector<double>> band_weights;
};

// No MPI or host wavefunction cursors here. Stores neither the current
// potential nor the next trial's result. The caller owns the underlying maps.
class ZoneMath
{
  public:
    ZoneMath(const ZoneDimensions& shape, const ZoneGeometry& graphs, const ZonePhases& fields);
    ZoneMath(const ZoneDimensions& shape, const ZoneGeometry& graphs, const ZonePhases& fields,
             bool series, bool planes, ZoneBlocks* workspace = nullptr);
    void release_plane(ZoneBlocks& workspace)
    {
        // All consumers of transformed matrices have finished. Retire
        // the plane together with its backing store. A later evaluation
        // can still use the complete direct fold and the same interval.
        if (plane_)
        {
            plane_->release_to(workspace);
            plane_.reset();
        }
    }
    void propose(const ZoneOperators& op, const ZoneBlocks& previous, ZoneTrial& out);

    // Return physical columns and band energies. The host restores each full star.
    void propose_representatives(const ZoneOperators& op, const ZoneBlocks& previous, ZoneTrial& out);

    const ZoneVector& arrival() const { return fields_.arrival; }
    const std::vector<ZoneVector>& local_points() const { return shape_.points; }

    // Bind once after transporting the left endpoint, never across time steps.
    void bind_interval(const ZoneBlocks& s, const ZoneBlocks& old_h, const ZoneBlocks& old_s,
                       ZoneBlocks previous, bool fixed_right);
    void propose_interval(const ZoneBlocks& h, ZoneTrial& out);
    // The connection belongs to this electronic interval only.
    void set_connection(ZoneBlocks values);
    void set_midpoint_connection(const ZoneMap& support, ZoneBlocks values);
    std::size_t interval_elements() const;
    int scalar_metrics() const;
    bool direct_scalar() const
    {
        return !plane_ && !shape_.points.empty() && graphs_.h.kind() == ZoneBasis::Scalar;
    }
    void probe(const ZoneBlocks& h, const ZoneBlocks& anchor, const zone_sampling::Sample& sample,
               std::vector<double>& out);

  private:
    friend class ZoneMathRecoveryTest;
    struct Table
    {
        std::vector<ZoneBlocks> pairs;
    };
    struct Buffer
    {
        ZoneBlocks packed;
        ZoneBlocks output;
        std::vector<double> phase;
    };
    struct Fold
    {
        const ZoneMap& graph;
        const Table& phases;
        const ZoneBlocks& values;
        int slot;
    };
    template<std::size_t N>
    void fold_batch(const Fold (&jobs)[N], const int* ids, bool add);
    void fold_current(const ZoneBlocks& h);
    void fold_metrics(const ZoneBlocks& s, const ZoneBlocks& old_h, const ZoneBlocks& old_s);
    void sweep(const ZoneBlocks& h, const ZoneOperators* full, const ZoneBlocks& previous,
               ZoneTrial& out, bool form_density);
    double retry_point(int local, const ZoneBlocks& current_h, DenseKWorkspace& point, double* energy) const;
    void solve(const ZoneBlocks& previous, ZoneTrial& out, const ZoneBlocks* current_h, bool form_density);
    void add_density(ZoneBlocks& total, const int* ids, double* scalar);
    void real_density(const ZonePair& pair, const ZoneScalar* phase, Buffer& work, double* result) const;
    ZoneDimensions shape_;
    ZoneGeometry graphs_;
    ZonePhases fields_;
    const bool use_series_;
    const bool arena_;
    std::unique_ptr<ZonePlane> plane_;
    int start_ = 0;
    int count_ = 0;
    int square_ = 0;
    int columns_ = 0;
    int threads_ = 1;
    std::vector<DenseKWorkspace> points_;
    std::vector<Buffer> scratch_;
    std::vector<DenseInterval> interval_;
    ZoneBlocks left_;
    ZoneBlocks connection_;
    std::unique_ptr<ZoneMap> midpoint_graph_;
    Table midpoint_phase_;
    Table stage_h_;
    Table stage_s_;
    Table arrival_h_;
    Table arrival_s_;
    Table left_h_;
    Table left_s_;
    Table density_;
};
} // namespace module_rt
#endif
