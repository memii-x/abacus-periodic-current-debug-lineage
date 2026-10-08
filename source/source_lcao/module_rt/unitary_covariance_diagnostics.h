#ifndef UNITARY_COVARIANCE_DIAGNOSTICS_H
#define UNITARY_COVARIANCE_DIAGNOSTICS_H

#include "source_cell/klist.h" // Owns the nested UnitaryStarMap interface.
#include "unitary_full_state.h"
#include <iosfwd>
#include <string>

class Parallel_2D;
namespace ModuleSymmetry { class Symmetry; class Symmetry_rotation_k; }

namespace ModuleRT
{
struct UnitaryCovarianceFrame
{
    UnitaryStateIdentity source;
    double time_fs = 0.0;
};

struct UnitaryCovarianceRecord
{
    std::string kind;
    std::string status;
    std::string channel;
    int representative = -1;
    int member = -1;
    int operation_a = -1;
    int operation_b = -1;
    int star_size = 0;
    int legal_count = 0;
    int cached_count = 0;
    int eligible_members = 0;
    int total_representatives = 0;
    int sampled_representatives = 0;
    bool measured = false;
    double max_abs = 0.0;
    double frobenius = 0.0;
    double reference_frobenius = 0.0;
    double relative_frobenius = 0.0;
};

bool sample_unitary_covariance(int step, int iteration, UnitaryStateLayer layer, int stride);

// Pure deterministic route selection. Legal alternatives are the non-base
// operations of one chosen member, using full_point * operation -> rep modulo G.
std::vector<UnitaryCovarianceRecord> plan_unitary_covariance(
    const K_Vectors::UnitaryStarMap& mapping,
    const std::vector<ModuleBase::Matrix3>& operations, double tolerance,
    const std::vector<std::vector<int>>& little_groups,
    const std::vector<std::vector<int>>& cached_operations);

std::vector<UnitaryCovarianceRecord> collect_unitary_covariance(
    const UnitaryCovarianceFrame& frame,
    const std::vector<std::vector<std::complex<double>>>& representative_density,
    int nspin, const K_Vectors::UnitaryStarMap& mapping,
    const ModuleSymmetry::Symmetry& symmetry,
    const ModuleSymmetry::Symmetry_rotation_k& sewing, const Parallel_2D& layout);

// Exactly one writer within layout.comm(); other ranks pass nullptr.
void prepare_unitary_covariance_output(std::ofstream& output, const std::string& path,
    bool writer, const Parallel_2D& layout);
void write_unitary_covariance(std::ostream* output, const UnitaryCovarianceFrame& frame,
    const std::vector<UnitaryCovarianceRecord>& records, const Parallel_2D& layout);
}
#endif
