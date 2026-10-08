#ifndef ENDPOINT_POTENTIAL_DIAGNOSTICS_H
#define ENDPOINT_POTENTIAL_DIAGNOSTICS_H

#include "source_base/vector3.h"
#include <iosfwd>
#include <string>
#include <vector>

struct Input_para;
namespace ModuleBase { class matrix; }
namespace hamilt { template <typename T> class HContainer; }

namespace ModuleRT
{
struct EndpointPotentialFrame
{
    int step = 0;
    int iteration = 0;
    double time_fs = 0.0;
    ModuleBase::Vector3<double> a_state_ha;
};

struct EndpointPotentialDelta
{
    int spin = 0;
    double potential_max_ry = 0.0;
    double local_hr_max_ry = 0.0;
};

// The caller supplies the production scalar grid projector explicitly. This
// seam allows orchestration tests without claiming grid-integration evidence.
typedef void (*EndpointPotentialProjector)(const double*, hamilt::HContainer<double>*);

const char* endpoint_potential_scope_rejection(const Input_para& input,
    int xc_type, bool exact_exchange, bool ultrasoft, bool fixed_ions);
void require_endpoint_potential_condition(bool valid, const char* message);
void prepare_endpoint_potential_output(std::ofstream& output, const std::string& path, bool writer);

template <typename TR>
std::vector<EndpointPotentialDelta> collect_endpoint_potential_delta(
    const ModuleBase::matrix& delta_potential, bool delta_exists, int nspin, int local_grid_count,
    const std::vector<hamilt::HContainer<TR>*>& generator_layouts, EndpointPotentialProjector projector);

// output==nullptr on non-writer ranks. Validation and I/O failure gates remain
// collective; only the writer touches the stream.
void write_endpoint_potential_delta(std::ostream* output, const EndpointPotentialFrame& frame,
    const std::vector<EndpointPotentialDelta>& values);
}
#endif
