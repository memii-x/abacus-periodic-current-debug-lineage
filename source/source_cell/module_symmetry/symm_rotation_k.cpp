#include "symm_rotation_k.h"
#include "field_symmetry.h"
#include "source_base/constants.h"
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <utility>
#include <limits>
#include "source_base/parallel_reduce.h"
#include "source_base/parallel_global.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/tool_title.h"
#include "source_base/timer.h"

namespace ModuleSymmetry
{
    std::vector<TC> Symmetry_rotation_k::get_bvk_cells(const TC& period)
    {
        std::vector<TC> cells;
        cells.reserve(static_cast<size_t>(period[0]) * period[1] * period[2]);
        for (int ix = 0; ix < period[0]; ++ix) {
            for (int iy = 0; iy < period[1]; ++iy) {
                for (int iz = 0; iz < period[2]; ++iz) {
                    cells.push_back({ix, iy, iz});
        } } }
        return cells;
    }

    void Symmetry_rotation_k::cal_Ms(const K_Vectors& kv,
        const UnitCell& ucell, const Parallel_2D& pv, const int nspin)
    {
        this->unitary_sewing_key_ = UnitarySewingKey();
        this->cal_Ms_impl(kv, ucell, pv, nspin, nullptr);
        ++this->sewing_generation_;
    }

    void Symmetry_rotation_k::invalidate_unitary_sewing_cache()
    {
        this->unitary_sewing_key_ = UnitarySewingKey();
        this->Ms_.clear();
        this->little_groups_.clear();
        this->irs_.return_lattice_.clear();
        this->irs_.invmap_.clear();
        ++this->sewing_generation_;
    }

    Symmetry_rotation_k::UnitarySewingKey Symmetry_rotation_k::make_unitary_sewing_key(
        const K_Vectors& kv, const UnitCell& ucell, const Parallel_2D& pv,
        const int nspin, const std::vector<int>& permitted_operations) const
    {
        UnitarySewingKey key;
        const auto append_point = [&key](const ModuleBase::Vector3<double>& point) {
            key.reals.push_back(point.x);
            key.reals.push_back(point.y);
            key.reals.push_back(point.z);
        };
        const auto append_matrix = [&key](const ModuleBase::Matrix3& matrix) {
            const double entries[9] = {matrix.e11,matrix.e12,matrix.e13,matrix.e21,matrix.e22,matrix.e23,
                                       matrix.e31,matrix.e32,matrix.e33};
            key.reals.insert(key.reals.end(), entries, entries + 9);
        };
        const auto append_ints = [&key](const std::vector<int>& values) {
            key.integers.push_back(values.size());
            key.integers.insert(key.integers.end(), values.begin(), values.end());
        };
        key.integers = {nspin, ucell.nat, ucell.ntype, ucell.lmax, this->abfs_Lmax_,
            ucell.symm.nrotk, ucell.symm.nrotk_anti, ucell.symm.magnetic_nspin4,
            pv.get_global_row_size(), pv.get_global_col_size(), pv.get_block_size(), pv.get_dim0(), pv.get_dim1(),
            kv.para_k.kpar, kv.para_k.my_pool, kv.para_k.nks_np, kv.get_nks()};
        key.reals = {ucell.lat0, ucell.symm.epsilon};
        append_matrix(ucell.latvec);
        append_ints(permitted_operations);
        append_ints(kv.para_k.startk_pool);
        append_ints(kv.ik2iktot);
        for (int op = 0; op < ucell.symm.nrotk; ++op)
        {
            append_matrix(ucell.symm.gmatrix[op]);
            append_matrix(ucell.symm.kgmatrix[op]);
            append_point(ucell.symm.gtrans[op]);
            for (int atom = 0; atom < ucell.nat; ++atom)
            {
                key.integers.push_back(ucell.symm.get_rotated_atom(op,atom));
            }
        }
        for (int op = 0; op < ucell.symm.nrotk_anti; ++op)
        {
            append_matrix(ucell.symm.gmatrix_anti[op]);
            append_point(ucell.symm.gtrans_anti[op]);
            for (int atom = 0; atom < ucell.nat; ++atom)
            {
                key.integers.push_back(ucell.symm.get_rotated_atom_anti(op,atom));
            }
        }
        for (int atom = 0; atom < ucell.nat; ++atom)
        {
            key.integers.push_back(ucell.st.iat2it[atom]);
            key.integers.push_back(ucell.st.iat2ia[atom]);
        }
        for (int type = 0; type < ucell.ntype; ++type)
        {
            const Atom& atom = ucell.atoms[type];
            key.integers.push_back(atom.na);
            key.integers.push_back(atom.taud.size());
            key.integers.push_back(atom.nw);
            key.integers.push_back(atom.stapos_wf);
            append_ints(atom.iw2l);
            append_ints(atom.iw2n);
            append_ints(atom.iw2m);
            append_ints(atom.l_nchi);
            key.reals.push_back(atom.Rcut);
            for (const auto& position : atom.taud) { append_point(position); }
        }
        key.integers.push_back(kv.kvec_d.size());
        for (const auto& point : kv.kvec_d) { append_point(point); }
        key.integers.push_back(kv.kstars.size());
        for (const auto& star : kv.kstars)
        {
            key.integers.push_back(star.size());
            for (const auto& member : star)
            {
                key.integers.push_back(member.first);
                append_point(member.second);
            }
        }
        key.shared_integer_count = key.integers.size();
        const int local_metadata[5] = {pv.get_row_size(), pv.get_col_size(), pv.get_coord_row(),
                                      pv.get_coord_col(), this->rotmat_Slm_version_};
        key.integers.insert(key.integers.end(), local_metadata, local_metadata + 5);
#ifdef __MPI
        key.integers.insert(key.integers.end(), pv.desc, pv.desc + 9);
#endif
        return key;
    }

    void Symmetry_rotation_k::cal_Ms_for_operations(const K_Vectors& kv,
        const UnitCell& ucell, const Parallel_2D& pv, const int nspin,
        const std::vector<int>& permitted_operations)
    {
        std::vector<int> star_operations;
        for (const auto& star : kv.kstars)
        {
            for (const auto& member : star)
            {
                star_operations.push_back(member.first);
            }
        }
        const bool valid = FieldSymmetry::valid_unitary_star_operations(
            ucell.symm.nrotk, nspin, permitted_operations, star_operations);
        int invalid = !valid;
        invalid |= ucell.symm.nrotk > 48 || ucell.symm.nrotk_anti < 0 || ucell.symm.nrotk_anti > 48
            || ucell.nat <= 0 || ucell.ntype <= 0 || ucell.atoms == nullptr
            || ucell.st.iat2it == nullptr || ucell.st.iat2ia == nullptr || kv.para_k.kpar != 1;
        Parallel_Reduce::reduce_max(invalid);
        if (invalid)
        {
            throw std::invalid_argument("RT sewing has invalid unitary subgroup or k-star operation ids");
        }
        // Caller supplies analyzed geometry and consistent metadata on all
        // ranks. This cache compares local construction dependencies exactly.
        const UnitarySewingKey key = this->make_unitary_sewing_key(kv, ucell, pv, nspin, permitted_operations);
        for (const double value : key.reals)
        {
            invalid |= !std::isfinite(value);
        }
        Parallel_Reduce::reduce_max(invalid);
        if (invalid) { throw std::invalid_argument("RT sewing has nonfinite construction metadata"); }
#ifdef __MPI
        const int sizes[2] = {static_cast<int>(key.shared_integer_count), static_cast<int>(key.reals.size())};
        int minimum_sizes[2];
        int maximum_sizes[2];
        Parallel_Reduce::reduce_comm(sizes, minimum_sizes, 2, MPI_MIN, MPI_COMM_WORLD);
        Parallel_Reduce::reduce_comm(sizes, maximum_sizes, 2, MPI_MAX, MPI_COMM_WORLD);
        if (minimum_sizes[0] != maximum_sizes[0] || minimum_sizes[1] != maximum_sizes[1])
        {
            throw std::invalid_argument("RT sewing has rank-inconsistent geometry/map sizes");
        }
        std::vector<int> minimum_integers(sizes[0]);
        std::vector<int> maximum_integers(sizes[0]);
        std::vector<double> minimum_reals(sizes[1]);
        std::vector<double> maximum_reals(sizes[1]);
        Parallel_Reduce::reduce_comm(key.integers.data(), minimum_integers.data(), sizes[0], MPI_MIN, MPI_COMM_WORLD);
        Parallel_Reduce::reduce_comm(key.integers.data(), maximum_integers.data(), sizes[0], MPI_MAX, MPI_COMM_WORLD);
        Parallel_Reduce::reduce_comm(key.reals.data(), minimum_reals.data(), sizes[1], MPI_MIN, MPI_COMM_WORLD);
        Parallel_Reduce::reduce_comm(key.reals.data(), maximum_reals.data(), sizes[1], MPI_MAX, MPI_COMM_WORLD);
        if (minimum_integers != maximum_integers || minimum_reals != maximum_reals)
        {
            throw std::invalid_argument("RT sewing has rank-inconsistent geometry/map values");
        }
#endif
        int rebuild = !(key == this->unitary_sewing_key_) || this->Ms_.empty();
        Parallel_Reduce::reduce_max(rebuild);
        if (!rebuild) { return; }
        // A rank-local invalidation advances only its clock. A collective
        // rebuild must publish one generation for the coupled full state.
        unsigned long long generation = this->sewing_generation_;
#ifdef __MPI
        unsigned long long collective_generation = 0;
        Parallel_Reduce::reduce_comm(&generation, &collective_generation, 1, MPI_MAX, MPI_COMM_WORLD);
        generation = collective_generation;
#endif
        if (generation >= std::numeric_limits<std::size_t>::max())
        {
            throw std::overflow_error("RT sewing generation exhausted");
        }
        // Invalidate the hit key before work; a failed rebuild cannot claim a hit.
        this->unitary_sewing_key_ = UnitarySewingKey();
        try
        {
            this->irs_.prepare_kspace_sewing(ucell.symm, ucell.atoms, ucell.st);
            this->cal_Ms_impl(kv, ucell, pv, nspin, &permitted_operations);
        }
        catch (...)
        {
            this->invalidate_unitary_sewing_cache();
            throw;
        }
        this->unitary_sewing_key_ = this->make_unitary_sewing_key(kv, ucell, pv, nspin, permitted_operations);
        this->sewing_generation_ = static_cast<std::size_t>(generation + 1);
    }

    void Symmetry_rotation_k::cal_Ms_impl(const K_Vectors& kv,
        const UnitCell& ucell, const Parallel_2D& pv, const int nspin,
        const std::vector<int>* permitted_operations)
    {
        ModuleBase::TITLE("Symmetry_rotation_k", "cal_Ms_impl");
        ModuleBase::timer::start("Symmetry_rotation_k", "cal_Ms_impl");

        this->nspin_ = nspin;
        this->nsym_ = ucell.symm.nrotk;
        this->nanti_ = ucell.symm.nrotk_anti;
        this->magnetic_nspin4_ = ucell.symm.magnetic_nspin4;
        this->eps_ = ucell.symm.epsilon;
        if (this->irs_.invmap_.empty() || permitted_operations != nullptr)
        {
            this->irs_.invmap_.resize(ucell.symm.nrotk);
            ucell.symm.gmatrix_invmap(ucell.symm.gmatrix, ucell.symm.nrotk, this->irs_.invmap_.data());
        }
        // 1. calculate the rotation matrix in real spherical harmonics representation for each symmetry operation: [T_l (isym)]_mm'
        const int nop_tot = this->nsym_ + this->nanti_;
        std::vector<ModuleBase::Matrix3> gmatc(nop_tot);
        for (int i = 0;i < nsym_;++i) { gmatc[i] = this->irs_.direct_to_cartesian(ucell.symm.gmatrix[i], ucell.latvec); }
        for (int j = 0;j < this->nanti_;++j)
        { gmatc[nsym_ + j] = this->irs_.direct_to_cartesian(ucell.symm.gmatrix_anti[j], ucell.latvec); }
        this->cal_rotmat_Slm(gmatc.data(), std::max(this->abfs_Lmax_, ucell.lmax), nop_tot);

        // 1.5 (nspin=4) the SU(2) spin-1/2 rotation U(isym) for each symmetry operation. The AO
        // rotation matrix M becomes the spinor operator T(isym) (x) U(isym) so that the same
        // gemm D(k)=M^dagger D(k_ibz) M rotates both the orbital and the spin part at once.
        // For an antiunitary element Theta*g only the spatial part g enters M here; the Theta
        // (sigma_y (.)^* sigma_y) is applied afterwards in restore_dm.
        std::vector<SpinRotation::Su2> spin_U(nop_tot, SpinRotation::Su2{ 1.0, 0.0, 0.0, 1.0 });
        if (this->nspin_ == 4)
        {
            for (int i = 0;i < nop_tot;++i) { spin_U[i] = SpinRotation::so3_to_su2(gmatc[i]); }
        }
        this->spin_U_ = spin_U;  // keep for restore_HR_nspin4 (real-space EXX H(R) spin mixing)

        // 2. calculate the rotation matrix in AO-representation for each ibz_kpoint and symmetry operation: M(k, isym)
        int nks_ibz = kv.kstars.size(); // kv.nks = 2 * kv.nks_ibz when nspin=2
        this->Ms_.assign(nks_ibz, {});
        this->little_groups_.assign(nks_ibz, {});

        // (k-point pools, KPAR>1) kv.kvec_d only holds the k-points owned by this pool, so
        // kv.kvec_d[ik_ibz] is only valid for ik_ibz < kv.para_k.nks_np and is otherwise either
        // out of range or (after a caller's spin-doubling resize) a meaningless zero placeholder.
        // Gather the (small, size nks_ibz) global ibz-representative k-vector list once so every
        // pool builds the correct rotation matrix for every ibz k, not just the ones it owns.
#ifdef __MPI
        // inlined equivalent of Parallel_Kpoints::gatherkvec (avoided as a direct call so this
        // class does not pull in a link dependency on parallel_kpoints.cpp for every target that
        // links the "symmetry" library): every rank in the owning pool holds the same local
        // k-vectors, so only the pool root contributes to the MPI_Allreduce, matching gatherkvec.
        int world_rank = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
        const bool is_pool_root = (world_rank == kv.para_k.get_startpro_pool(kv.para_k.my_pool));
        std::vector<ModuleBase::Vector3<double>> kvec_d_ibz_global(nks_ibz, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
        for (int i = 0; i < kv.para_k.nks_np; ++i)
        {
            if (is_pool_root) { kvec_d_ibz_global[i + kv.para_k.startk_pool[kv.para_k.my_pool]] = kv.kvec_d[i]; }
        }
        MPI_Allreduce(MPI_IN_PLACE, kvec_d_ibz_global.data(), 3 * nks_ibz, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#else
        const std::vector<ModuleBase::Vector3<double>>& kvec_d_ibz_global = kv.kvec_d;
#endif

        // A k-star contains only one operation per distinct k point. The other
        // operations fixing k (modulo a reciprocal lattice vector) must still
        // be averaged: a finite-grid SCF density need not respect this little group.
        for (int ik_ibz = 0; ik_ibz < nks_ibz; ++ik_ibz)
        {
            std::set<int> needed;
            for (const std::pair<const int, ModuleBase::Vector3<double>>& member : kv.kstars[ik_ibz])
            {
                const int op = (!this->magnetic_nspin4_ && member.first >= nsym_)
                                   ? member.first - nsym_ : member.first;
                needed.insert(op);
            }
            for (int op = 0; op < nsym_; ++op)
            {
                if (permitted_operations != nullptr
                    && std::find(permitted_operations->begin(), permitted_operations->end(), op)
                           == permitted_operations->end())
                {
                    continue;
                }
                const ModuleBase::Vector3<double> delta = kvec_d_ibz_global[ik_ibz] * ucell.symm.kgmatrix[op] - kvec_d_ibz_global[ik_ibz];
                if (std::abs(delta.x - std::round(delta.x)) < this->eps_
                    && std::abs(delta.y - std::round(delta.y)) < this->eps_
                    && std::abs(delta.z - std::round(delta.z)) < this->eps_)
                {
                    this->little_groups_[ik_ibz].push_back(op);
                    needed.insert(op);
                }
            }
            for (const int op : needed)
            {
                this->Ms_[ik_ibz][op] = this->contruct_2d_rot_mat_ao(
                    ucell.symm, ucell.atoms, ucell.st, kvec_d_ibz_global[ik_ibz], op, pv, spin_U[op]);
            }
        }

        ModuleBase::timer::end("Symmetry_rotation_k", "cal_Ms_impl");
    }

    void Symmetry_rotation_k::validate_unitary_full_order(
        const K_Vectors& kv, const K_Vectors::UnitaryStarMap& mapping,
        const std::vector<std::vector<std::complex<double>>>& dm_k_ibz,
        const Parallel_2D& pv, const std::size_t local_block_size) const
    {
        const int channels = this->nspin_ == 2 ? 2 : 1;
        const std::size_t nk = kv.kstars.size();
        const std::size_t full_nk = mapping.full_points.size();
        int invalid = (this->nspin_ != 1 && this->nspin_ != 2)
            || pv.get_global_row_size() <= 0 || pv.get_global_row_size() != pv.get_global_col_size()
            || kv.para_k.kpar != 1 || nk == 0 || full_nk == 0
            || this->Ms_.size() != nk || kv.get_nks() != channels * nk
            || kv.get_nkstot() != kv.get_nks() || kv.ik2iktot.size() != channels * nk
            || dm_k_ibz.size() != channels * nk || mapping.star_sizes.size() != nk
            || mapping.representative_points.size() != nk
            || mapping.full_weights.size() != full_nk
            || mapping.representative_indices.size() != full_nk
            || mapping.member_operations.size() != full_nk
            || mapping.restoration_indices.size() != full_nk;
        const bool ids_valid = FieldSymmetry::valid_unitary_star_operations(
            this->nsym_, this->nspin_, mapping.permitted_operations, mapping.member_operations);
        invalid |= !ids_valid;
        if (!invalid)
        {
            std::vector<int> counts(nk, 0);
            std::vector<bool> packed_seen(full_nk, false);
            for (std::size_t i = 0; i < dm_k_ibz.size(); ++i)
            {
                invalid |= dm_k_ibz[i].size() != local_block_size;
                invalid |= kv.ik2iktot[i] != static_cast<int>(i);
                for (const auto& value : dm_k_ibz[i])
                {
                    invalid |= !std::isfinite(value.real()) || !std::isfinite(value.imag());
                }
            }
            for (std::size_t member = 0; member < full_nk; ++member)
            {
                const int representative = mapping.representative_indices[member];
                const int operation = mapping.member_operations[member];
                const int packed = mapping.restoration_indices[member];
                if (representative < 0 || representative >= static_cast<int>(nk)
                    || packed < 0 || packed >= static_cast<int>(full_nk))
                {
                    invalid = 1;
                    break;
                }
                invalid |= packed_seen[packed];
                packed_seen[packed] = true;
                ++counts[representative];
                const auto star_member = kv.kstars[representative].find(operation);
                const auto rotation = this->Ms_[representative].find(operation);
                if (star_member == kv.kstars[representative].end()
                    || rotation == this->Ms_[representative].end())
                {
                    invalid = 1;
                    break;
                }
                invalid |= rotation->second.size() != static_cast<std::size_t>(pv.get_local_size());
                for (const auto& value : rotation->second)
                {
                    invalid |= !std::isfinite(value.real()) || !std::isfinite(value.imag());
                }
                const double displacement = (star_member->second - mapping.full_points[member]).norm();
                invalid |= !std::isfinite(displacement) || displacement > this->eps_;
                invalid |= !std::isfinite(mapping.full_weights[member]) || mapping.full_weights[member] <= 0.0;
            }
            for (std::size_t representative = 0; representative < nk; ++representative)
            {
                invalid |= counts[representative] != mapping.star_sizes[representative]
                    || counts[representative] != static_cast<int>(kv.kstars[representative].size());
            }
        }
#ifdef __MPI
        // Reject on every rank before any distributed GEMM, even if just one
        // local matrix or map is malformed. Compare valid routing metadata
        // exactly across the BLACS communicator, not via a collision-prone hash.
        int collective_invalid = 0;
        Parallel_Reduce::reduce_comm(&invalid, &collective_invalid, 1, MPI_MAX, pv.comm());
        invalid = collective_invalid;
        if (!invalid)
        {
            const int dimensions[7] = {this->nspin_, static_cast<int>(nk), static_cast<int>(full_nk),
                this->nsym_, pv.get_global_row_size(), pv.desc[4], pv.desc[5]};
            int minimum[7];
            int maximum[7];
            Parallel_Reduce::reduce_comm(dimensions, minimum, 7, MPI_MIN, pv.comm());
            Parallel_Reduce::reduce_comm(dimensions, maximum, 7, MPI_MAX, pv.comm());
            for (int i = 0; i < 7; ++i)
            {
                invalid |= minimum[i] != maximum[i];
            }
            if (!invalid)
            {
                std::vector<int> route = mapping.representative_indices;
                route.insert(route.end(), mapping.member_operations.begin(), mapping.member_operations.end());
                route.insert(route.end(), mapping.star_sizes.begin(), mapping.star_sizes.end());
                std::vector<int> route_min(route.size());
                std::vector<int> route_max(route.size());
                const int route_size = route.size();
                Parallel_Reduce::reduce_comm(route.data(), route_min.data(), route_size, MPI_MIN, pv.comm());
                Parallel_Reduce::reduce_comm(route.data(), route_max.data(), route_size, MPI_MAX, pv.comm());
                invalid = route_min != route_max;
            }
        }
#endif
        if (invalid)
        {
            throw std::invalid_argument("RT full-order restoration: invalid or rank-inconsistent map/matrix");
        }
    }

    namespace
    {
    void reject_density_measurement(int invalid, const Parallel_2D& pv)
    {
#ifdef __MPI
        int collective = 0;
        Parallel_Reduce::reduce_comm(&invalid, &collective, 1, MPI_MAX, pv.comm());
        invalid = collective;
#endif
        if (invalid) { throw std::invalid_argument("Invalid or rank-inconsistent unitary density measurement"); }
    }
    double density_measurement_reduce(const double local, const bool maximum, const Parallel_2D& pv)
    {
        double result = local;
#ifdef __MPI
        const MPI_Op operation = maximum ? MPI_MAX : MPI_SUM;
        Parallel_Reduce::reduce_comm(&local, &result, 1, operation, pv.comm());
#endif
        return result;
    }
    }

    void Symmetry_rotation_k::validate_unitary_density_measurement(
        const std::vector<std::complex<double>>& density, const int representative,
        const int operation_a, const int operation_b, const int star_size,
        const bool stabilizer, const Parallel_2D& pv) const
    {
        const int n = pv.get_global_row_size();
        const int rows = pv.get_row_size();
        const int columns = pv.get_col_size();
        int invalid = n <= 0 || n != pv.get_global_col_size() || rows < 0 || columns < 0
            || pv.get_local_size() != static_cast<int64_t>(rows) * columns
            || density.size() != static_cast<size_t>(pv.get_local_size())
            || pv.get_block_size() <= 0 || pv.get_dim0() <= 0 || pv.get_dim1() <= 0
            || pv.get_coord_row() < 0 || pv.get_coord_row() >= pv.get_dim0()
            || pv.get_coord_col() < 0 || pv.get_coord_col() >= pv.get_dim1()
            || (this->nspin_ != 1 && this->nspin_ != 2) || this->nsym_ <= 0
            || star_size <= 0 || representative < 0 || representative >= static_cast<int>(this->Ms_.size())
            || this->little_groups_.size() != this->Ms_.size()
            || operation_a < 0 || operation_a >= this->nsym_ || operation_b < 0 || operation_b >= this->nsym_;
#ifdef __MPI
        // A valid participating communicator is an entry requirement; there is
        // no collective recovery possible using an invalid communicator itself.
        if (pv.comm() == MPI_COMM_NULL) { throw std::invalid_argument("Density measurement needs a valid layout communicator"); }
        int communicator_size = 0;
        int communicator_rank = 0;
        Parallel_Reduce::communicator_info(pv.comm(), communicator_size, communicator_rank);
        invalid |= communicator_size != pv.get_dim0() * pv.get_dim1()
            || pv.blacs_ctxt < 0 || pv.desc[0] != 1 || pv.desc[1] != pv.blacs_ctxt
            || pv.desc[2] != n || pv.desc[3] != n
            || pv.desc[4] != pv.get_block_size() || pv.desc[5] != pv.get_block_size()
            || pv.desc[6] != 0 || pv.desc[7] != 0 || pv.desc[8] != std::max(1, rows);
#endif
        std::vector<int> routing;
        if (!invalid)
        {
            const auto& matrices = this->Ms_[representative];
            const auto& little = this->little_groups_[representative];
            invalid |= little.empty() || matrices.find(operation_a) == matrices.end()
                || matrices.find(operation_b) == matrices.end();
            if (stabilizer) { invalid |= std::find(little.begin(), little.end(), operation_a) == little.end(); }
            for (const int operation : little)
            { invalid |= operation < 0 || operation >= this->nsym_ || matrices.find(operation) == matrices.end(); }
            routing = little;
            for (const auto& matrix : matrices)
            {
                routing.push_back(matrix.first);
                invalid |= matrix.first < 0 || matrix.first >= this->nsym_ || matrix.second.size() != density.size();
                for (const auto& value : matrix.second)
                { invalid |= !std::isfinite(value.real()) || !std::isfinite(value.imag()); }
            }
            for (const auto& value : density)
            { invalid |= !std::isfinite(value.real()) || !std::isfinite(value.imag()); }
            // Production operation-cache keys retain the exact creation layout.
            // The existing synthetic injection seam has no geometry key.
            if (!this->unitary_sewing_key_.integers.empty())
            {
                const auto& key = this->unitary_sewing_key_;
                const size_t tail = key.shared_integer_count;
                invalid |= tail < 17 || key.integers.size() < tail + 5;
                if (!invalid)
                {
                    invalid |= key.integers[0] != this->nspin_ || key.integers[4] != this->abfs_Lmax_
                        || key.integers[8] != n || key.integers[9] != n
                        || key.integers[10] != pv.get_block_size() || key.integers[11] != pv.get_dim0()
                        || key.integers[12] != pv.get_dim1() || key.integers[tail] != rows
                        || key.integers[tail + 1] != columns || key.integers[tail + 2] != pv.get_coord_row()
                        || key.integers[tail + 3] != pv.get_coord_col()
                        || key.integers[tail + 4] != this->rotmat_Slm_version_;
#ifdef __MPI
                    invalid |= key.integers.size() != tail + 14;
                    if (!invalid)
                    { for (int i = 0; i < 9; ++i) { invalid |= key.integers[tail + 5 + i] != pv.desc[i]; } }
#endif
                }
            }
        }
        reject_density_measurement(invalid, pv);
#ifdef __MPI
        const int metadata[] = {representative, operation_a, operation_b, star_size, stabilizer,
            this->nspin_, this->nsym_, static_cast<int>(this->Ms_.size()), n, pv.get_block_size(),
            pv.get_dim0(), pv.get_dim1(), pv.desc[0], pv.desc[4], pv.desc[5],
            pv.desc[6], pv.desc[7], static_cast<int>(routing.size()),
            static_cast<int>(this->little_groups_[representative].size())};
        const int metadata_count = sizeof(metadata) / sizeof(metadata[0]);
        std::vector<int> minimum(metadata_count);
        std::vector<int> maximum(metadata_count);
        Parallel_Reduce::reduce_comm(metadata, minimum.data(), metadata_count, MPI_MIN, pv.comm());
        Parallel_Reduce::reduce_comm(metadata, maximum.data(), metadata_count, MPI_MAX, pv.comm());
        invalid = minimum != maximum;
        reject_density_measurement(invalid, pv);
        const unsigned long long generation = this->sewing_generation_;
        unsigned long long generation_min = 0;
        unsigned long long generation_max = 0;
        Parallel_Reduce::reduce_comm(&generation, &generation_min, 1, MPI_MIN, pv.comm());
        Parallel_Reduce::reduce_comm(&generation, &generation_max, 1, MPI_MAX, pv.comm());
        const int routing_count = routing.size();
        minimum.resize(routing_count);
        maximum.resize(routing_count);
        Parallel_Reduce::reduce_comm(routing.data(), minimum.data(), routing_count, MPI_MIN, pv.comm());
        Parallel_Reduce::reduce_comm(routing.data(), maximum.data(), routing_count, MPI_MAX, pv.comm());
        invalid = minimum != maximum || generation_min != generation_max;
        reject_density_measurement(invalid, pv);
#endif
    }

    Symmetry_rotation_k::UnitaryDensityResidual Symmetry_rotation_k::unitary_density_residual_norms(
        const std::vector<std::complex<double>>& first, const std::vector<std::complex<double>>& second,
        const std::vector<std::complex<double>>& reference, const Parallel_2D& pv) const
    {
        double local_max = 0.0;
        double reference_max = 0.0;
        int invalid = 0;
        for (size_t i = 0; i < reference.size(); ++i)
        {
            const std::complex<double> difference = first[i] - second[i];
            const double magnitude = std::hypot(difference.real(), difference.imag());
            const double reference_magnitude = std::hypot(reference[i].real(), reference[i].imag());
            invalid |= !std::isfinite(magnitude) || !std::isfinite(reference_magnitude);
            local_max = std::max(local_max, magnitude);
            reference_max = std::max(reference_max, reference_magnitude);
        }
        reject_density_measurement(invalid, pv);
        const double maximum = density_measurement_reduce(local_max, true, pv);
        const double reference_scale = density_measurement_reduce(reference_max, true, pv);
        double squares = 0.0;
        double reference_squares = 0.0;
        for (size_t i = 0; i < reference.size(); ++i)
        {
            if (maximum > 0.0)
            {
                const auto difference = (first[i] - second[i]) / maximum;
                squares += std::norm(difference);
            }
            if (reference_scale > 0.0)
            { reference_squares += std::norm(reference[i] / reference_scale); }
        }
        invalid = !std::isfinite(squares) || !std::isfinite(reference_squares);
        reject_density_measurement(invalid, pv);
        squares = density_measurement_reduce(squares, false, pv);
        reference_squares = density_measurement_reduce(reference_squares, false, pv);
        UnitaryDensityResidual result;
        result.max_abs = maximum;
        result.frobenius = maximum * std::sqrt(squares);
        result.reference_frobenius = reference_scale * std::sqrt(reference_squares);
        invalid = !std::isfinite(result.frobenius) || !std::isfinite(result.reference_frobenius)
            || (result.reference_frobenius == 0.0 && result.frobenius != 0.0);
        reject_density_measurement(invalid, pv);
        if (result.reference_frobenius > 0.0)
        { result.relative_frobenius = result.frobenius / result.reference_frobenius; }
        invalid = !std::isfinite(result.relative_frobenius);
        reject_density_measurement(invalid, pv);
        return result;
    }

    Symmetry_rotation_k::UnitaryDensityResidual Symmetry_rotation_k::measure_unitary_stabilizer_residual(
        const std::vector<std::complex<double>>& density, const int representative,
        const int operation, const int star_size, const Parallel_2D& pv) const
    {
        this->validate_unitary_density_measurement(density, representative, operation, operation, star_size, true, pv);
        const auto transformed = this->rotate_unitary_stored_dm(density, representative, operation, star_size, pv);
        std::vector<std::complex<double>> reference = density;
        for (auto& value : reference) { value /= star_size; }
        return this->unitary_density_residual_norms(transformed, reference, reference, pv);
    }

    Symmetry_rotation_k::UnitaryDensityResidual Symmetry_rotation_k::measure_unitary_operation_difference(
        const std::vector<std::complex<double>>& density, const int representative,
        const int operation_a, const int operation_b, const int star_size, const Parallel_2D& pv) const
    {
        this->validate_unitary_density_measurement(density, representative, operation_a, operation_b, star_size, false, pv);
        const auto first = this->rotate_unitary_stored_dm(density, representative, operation_a, star_size, pv);
        int invalid = 0;
        for (const auto& value : first)
        { invalid |= !std::isfinite(value.real()) || !std::isfinite(value.imag()); }
        reject_density_measurement(invalid, pv);
        const auto second = this->rotate_unitary_stored_dm(density, representative, operation_b, star_size, pv);
        std::vector<std::complex<double>> reference = density;
        for (auto& value : reference) { value /= star_size; }
        return this->unitary_density_residual_norms(first, second, reference, pv);
    }

    std::vector<std::complex<double>> Symmetry_rotation_k::rotate_unitary_stored_dm(
        const std::vector<std::complex<double>>& density, const int representative,
        const int operation, const int star_size, const Parallel_2D& pv) const
    {
        // Production DMK Q = conj(C) f C^T. The geometric/Fourier
        // convention gives C_full = M^dagger C_rep, hence
        // Q_full = M^T Q_rep conj(M) / star_size.
        const auto& rotation = this->Ms_[representative].at(operation);
        const int n = pv.get_global_row_size();
        const std::size_t local_size = pv.get_local_size();
        const std::size_t buffer_size = std::max<std::size_t>(local_size,1);
        std::vector<std::complex<double>> temporary(buffer_size,0.0);
        std::vector<std::complex<double>> output(buffer_size,0.0);
        const std::complex<double> dummy(0.0,0.0);
        const auto* m = rotation.empty() ? &dummy : rotation.data();
        const auto* q = density.empty() ? &dummy : density.data();
        const char transpose = 'T';
        const char notrans = 'N';
        const std::complex<double> one(1.0,0.0);
        const std::complex<double> zero(0.0,0.0);
        const double inverse_star = 1.0 / star_size;
        const std::complex<double> scale(inverse_star,0.0);
        const int first = 1;
        std::vector<std::complex<double>> conjugate_rotation(rotation.size());
        for (std::size_t i = 0; i < rotation.size(); ++i)
        { conjugate_rotation[i] = std::conj(rotation[i]); }
        const auto* mc = conjugate_rotation.empty() ? &dummy : conjugate_rotation.data();
#ifdef __MPI
        ScalapackConnector::gemm(transpose,notrans,n,n,n,one,m,first,first,pv.desc,
            q,first,first,pv.desc,zero,temporary.data(),first,first,pv.desc);
        ScalapackConnector::gemm(notrans,notrans,n,n,n,scale,temporary.data(),first,first,pv.desc,
            mc,first,first,pv.desc,zero,output.data(),first,first,pv.desc);
#else
        BlasConnector::gemm_cm(transpose,notrans,n,n,n,one,m,n,q,n,zero,temporary.data(),n);
        BlasConnector::gemm_cm(notrans,notrans,n,n,n,scale,temporary.data(),n,mc,n,zero,output.data(),n);
#endif
        output.resize(local_size);
        return output;
    }

    std::vector<std::vector<std::complex<double>>> Symmetry_rotation_k::restore_unitary_dm_full_order(
        const K_Vectors& kv, const K_Vectors::UnitaryStarMap& mapping,
        const std::vector<std::vector<std::complex<double>>>& dm_k_ibz,
        const Parallel_2D& pv) const
    {
        const std::size_t local_size = pv.get_local_size();
        this->validate_unitary_full_order(kv, mapping, dm_k_ibz, pv, local_size);
        const int channels = this->nspin_ == 2 ? 2 : 1;
        const std::size_t nk = kv.kstars.size();
        const std::size_t full_nk = mapping.full_points.size();
        std::vector<std::vector<std::complex<double>>> result;
        result.reserve(channels * full_nk);
        for (int spin = 0; spin < channels; ++spin)
        {
            for (std::size_t member = 0; member < full_nk; ++member)
            {
                const int representative = mapping.representative_indices[member];
                const int source = spin * nk + representative;
                const int star_size = mapping.star_sizes[representative];
                const int operation = mapping.member_operations[member];
                result.push_back(this->rotate_unitary_stored_dm(dm_k_ibz[source], representative,
                                                               operation, star_size, pv));
            }
        }
        return result;
    }

    std::vector<std::vector<std::complex<double>>> Symmetry_rotation_k::restore_unitary_wfc_full_order(
        const K_Vectors& kv, const K_Vectors::UnitaryStarMap& mapping,
        const std::vector<std::vector<std::complex<double>>>& coefficients,
        const Parallel_2D& pv, const Parallel_2D& coefficient_layout) const
    {
        const int nbasis = pv.get_global_row_size();
        const int nbands = coefficient_layout.get_global_col_size();
        int invalid = nbands <= 0 || coefficient_layout.get_global_row_size() != nbasis;
#ifdef __MPI
        invalid |= coefficient_layout.blacs_ctxt != pv.blacs_ctxt
            || coefficient_layout.desc[4] != pv.desc[4]
            || coefficient_layout.desc[5] != pv.desc[5]
            || coefficient_layout.desc[6] != pv.desc[6]
            || coefficient_layout.desc[7] != pv.desc[7];
        int collective_invalid = 0;
        Parallel_Reduce::reduce_comm(&invalid, &collective_invalid, 1, MPI_MAX, pv.comm());
        int minimum = 0;
        int maximum = 0;
        Parallel_Reduce::reduce_comm(&nbands, &minimum, 1, MPI_MIN, pv.comm());
        Parallel_Reduce::reduce_comm(&nbands, &maximum, 1, MPI_MAX, pv.comm());
        invalid = collective_invalid || minimum != maximum;
#endif
        if (invalid)
        {
            throw std::invalid_argument("RT WFC restoration: incompatible coefficient distribution");
        }
        const std::size_t local_size = coefficient_layout.get_local_size();
        this->validate_unitary_full_order(kv, mapping, coefficients, pv, local_size);
        const int channels = this->nspin_ == 2 ? 2 : 1;
        const int nk = kv.kstars.size();
        const char dagger = 'C';
        const char notrans = 'N';
        const std::complex<double> one(1.0, 0.0);
        const std::complex<double> zero(0.0, 0.0);
        const int first = 1;
        std::vector<std::vector<std::complex<double>>> result;
        result.reserve(channels * mapping.full_points.size());
        for (int spin = 0; spin < channels; ++spin)
        {
            for (std::size_t member = 0; member < mapping.full_points.size(); ++member)
            {
                const int representative = mapping.representative_indices[member];
                const int operation = mapping.member_operations[member];
                const int source = spin * nk + representative;
                const auto& rotation = this->Ms_[representative].at(operation);
                // ScaLAPACK can require a valid address even on an empty local
                // coefficient block. Padding is temporary storage, not an AO.
                std::vector<std::complex<double>> input = coefficients[source];
                const std::size_t buffer_size = std::max<std::size_t>(local_size, 1);
                input.resize(buffer_size, zero);
                std::vector<std::complex<double>> output(input.size(), zero);
#ifdef __MPI
                ScalapackConnector::gemm(dagger, notrans, nbasis, nbands, nbasis,
                    one, rotation.data(), first, first, pv.desc,
                    input.data(), first, first, coefficient_layout.desc,
                    zero, output.data(), first, first, coefficient_layout.desc);
#else
                BlasConnector::gemm_cm(dagger, notrans, nbasis, nbands, nbasis,
                    one, rotation.data(), nbasis, input.data(), nbasis, zero, output.data(), nbasis);
#endif
                output.resize(local_size);
                result.push_back(std::move(output));
            }
        }
        return result;
    }

    std::vector<std::vector<std::complex<double>>> Symmetry_rotation_k::restore_dm(const K_Vectors& kv,
        const std::vector<std::vector<std::complex<double>>>& dm_k_ibz, const Parallel_2D& pv)const
    {
        ModuleBase::TITLE("Symmetry_rotation_k", "restore_dm");
        ModuleBase::timer::start("Symmetry_rotation_k", "restore_dm");
        std::vector<std::vector<std::complex<double>>> dm_k_full;
        int nspin0 = this->nspin_ == 2 ? 2 : 1;
        // (k-point pools, KPAR>1) dm_k_ibz (module_dm::DensityMatrix::dmk) only ever holds
        // the irreducible k-points owned by THIS pool (_nk = kv.get_nks()/nspin, see
        // allocate_dm.cpp), never the global set -- so nk here must be the local count, and
        // kv.kstars (which is global, identical on every pool) must be indexed via the
        // local-to-global map kv.ik2iktot, not via the local loop variable directly.
        // This is safe: D(k) -> D(R) (or, for DFT+U, the occupation matrix built from it)
        // is a linear sum over k, so each pool returning only the stars of its own local
        // irreducible k-points, to be combined by the caller's existing cross-pool
        // reduction (e.g. compute_occ_from_dmr's Parallel_Reduce::reduce_all), gives the
        // exact same total as if every pool held the full global k-set -- no pool needs
        // (or has to pay for gathering) the complete global D(k) at any point.
        int nk = kv.get_nks() / nspin0;
        const int nks_ibz_global = static_cast<int>(this->little_groups_.size());

        // (nspin=4) Sigma_y = I (x) sigma_y for the time-reversal spin flip; k-independent, build once.
        std::vector<std::complex<double>> sigma_y;
        if (this->nspin_ == 4) { sigma_y = this->set_sigma_y_2d(pv); }

        for (int is = 0;is < nspin0;++is)
        {
            for (int ik_local = 0;ik_local < nk;++ik_local)
            {
                const int ik_ibz = kv.ik2iktot[ik_local + is * nk] % nks_ibz_global;
                // P_k D = |G_k|^{-1} sum_g M_g^T D M_g^*. This preserves
                // Hermiticity and makes restoration independent of the chosen
                // star representative; rotating just one arbitrary D does not.
                const std::vector<int>& little_group = this->little_groups_.at(ik_ibz);
                assert(!little_group.empty());
                std::vector<std::complex<double>> projected = dm_k_ibz[ik_local + is * nk];
                if (little_group.size() > 1)
                {
                    std::fill(projected.begin(), projected.end(), 0.0);
                    for (const int op : little_group)
                    {
                        const std::vector<std::complex<double>> rotated = this->rot_matrix_ao(
                            dm_k_ibz[ik_local + is * nk], ik_ibz, little_group.size(), op, pv);
                        for (size_t i = 0; i < projected.size(); ++i)
                        {
                            projected[i] += rotated[i];
                        }
                    }
                }
                for (const std::pair<const int, ModuleBase::Vector3<double>>& isym_kvd : kv.kstars[ik_ibz])
                {
                    if (isym_kvd.first == 0)
                    {
                        double factor = 1.0 / static_cast<double>(kv.kstars[ik_ibz].size());
                        std::vector<std::complex<double>> dm_scaled(pv.get_local_size());
                        for (int i = 0;i < pv.get_local_size();++i) { dm_scaled[i] = factor * projected[i]; }
                        dm_k_full.push_back(dm_scaled);
                    }
                    else if (isym_kvd.first < nsym_)
                    { //space group operations
                        dm_k_full.push_back(this->rot_matrix_ao(projected, ik_ibz, kv.kstars[ik_ibz].size(), isym_kvd.first, pv));
                    }
                    else
                    {    // antiunitary elements: Theta * (spatial operation)
                        // D(Theta*g k_ibz) = sigma_y [D(g k_ibz)]^* sigma_y with D(g k_ibz) = M^dagger D M.
                        // For nspin=4, first do the (non-conjugated) spatial rotation, then the spin flip;
                        // for nspin<4 (Theta=K) the original TRS_conj path already gives the conjugate.
                        //
                        // Which spatial operation the index denotes depends on the regime, matching
                        // how the k-reduction filled kgmatrix[] (see K_Vectors::reduce_by_symmetry):
                        //  - nspin=4 magnetic (Shubnikov): index j+nsym_ is the antiunitary element
                        //    Theta*gmatrix_anti[j]; its Ms is stored under the RAW key j+nsym_.
                        //  - otherwise (grey group / nspin<4): index i+nsym_ is Theta*gmatrix[i],
                        //    i.e. the unitary operation i, whose Ms is stored under key i.
                        const int isym_M = this->magnetic_nspin4_ ? isym_kvd.first : (isym_kvd.first - nsym_);
                        if (this->nspin_ == 4)
                        {
                            // m=0: gray group: the space-group part of anti-unitary elements are the same of the unitary elements, isym_M < nsym_
                            // m!=0: Shubnikov group: using different space-group part of anti-unitary elements stored in gmatrix_anti with isym_M >= nsym_
                            dm_k_full.push_back(this->trs_spin_rotate(
                                this->rot_matrix_ao(projected, ik_ibz, kv.kstars[ik_ibz].size(), isym_M, pv, false),
                                sigma_y, pv, 1.0));
                        }
                        else
                        {
                            dm_k_full.push_back(this->rot_matrix_ao(projected, ik_ibz, kv.kstars[ik_ibz].size(), isym_M, pv, true));
                        }
                    }
                }
            }
        }
        ModuleBase::timer::end("Symmetry_rotation_k", "restore_dm");
        return dm_k_full;
    }
    std::vector<std::vector<double>> Symmetry_rotation_k::restore_dm(const K_Vectors& kv,
        const std::vector<std::vector<double>>& dm_k_ibz, const Parallel_2D& pv)const
    {
        return dm_k_ibz;// do nothing for gamma_only
    }

    // calculate Wigner D matrix
    double Symmetry_rotation_k::wigner_d(const double beta, const int l, const int m1, const int m2) const
    {
        auto factorial = [](int n) -> int {
            int result = 1;
            for (int i = 1;i <= n;++i) { result *= i;
}
            return result;
            };
        double result = 0.0;
        for (int i = std::max(0, m2 - m1);i <= std::min(l - m1, l + m2);++i) {
            result += std::pow(-1, i) * std::sqrt(factorial(l + m1) * factorial(l - m1) * factorial(l + m2) * factorial(l - m2))
            * std::pow(std::cos(beta / 2), 2 * l + m2 - m1 - 2 * i) * std::pow(-std::sin(beta / 2), m1 - m2 + 2 * i)
            / (factorial(i) * factorial(l - m1 - i) * factorial(l + m2 - i) * factorial(i - m2 + m1));
}
        return result;
    }

    std::complex<double> Symmetry_rotation_k::wigner_D(const TCdouble& euler_angle, const int l, const int m1, const int m2, const bool inv) const
    {
        std::complex<double> prefac(inv ? std::pow(-1, l) : 1, 0);
        return std::exp(-ModuleBase::IMAG_UNIT * static_cast<double>(m1) * euler_angle.x)
            * std::exp(-ModuleBase::IMAG_UNIT * static_cast<double>(m2) * euler_angle.z)
            * wigner_d(euler_angle.y, l, m1, m2) * prefac;
    }

    // c^l_{m1, m2}=<Y_l^m1|S_l^m2>
    std::complex<double> Symmetry_rotation_k::ovlp_Ylm_Slm(const int l, const int m1, const int m2) const
    {
        if (m1 == m2)
        {
            if (m1 == 0) { return 1.0;
}
            if (m1 > 0) { return 1 / std::sqrt(2);
}
            if (m1 < 0) { return std::pow(-1, m1) * ModuleBase::IMAG_UNIT / std::sqrt(2);
}
        }
        else if (m1 == -m2)
        {
            if (m1 > 0) { return -ModuleBase::IMAG_UNIT / std::sqrt(2);
}
            if (m1 < 0) { return std::pow(-1, m1) / std::sqrt(2);
}
        }
        return 0.0;
    }

    // reference: https://github.com/minyez/abf_trans/blob/f9e68e68069a94610d89e077bfe6e8ffac0b097d/src/rotate.cpp#L118
    // because the atom position here is row vector, the original gmatrix(eular angle) is transposed.
    // gmatc: the rotation matrix under the basis of cartesian coordinates
    // gmatc should be a rotation matrix, i.e. det(gmatc)=1
    TCdouble Symmetry_rotation_k::get_euler_angle(const ModuleBase::Matrix3& gmatc) const
    {
        double threshold = this->eps_;
        double alpha = 0.0, beta = 0.0, gamma = 0.0;
        if (std::fabs(gmatc.e32) > threshold || std::fabs(gmatc.e31) > threshold) // sin(beta) is not zero
        {
            // use the 2-angle elements to get alpha and gamma
            alpha = std::atan2(gmatc.e32, gmatc.e31);
            if (alpha < 0) { alpha += 2 * ModuleBase::PI;
}
            gamma = std::atan2(gmatc.e23, -gmatc.e13);
            if (gamma < 0) { gamma += 2 * ModuleBase::PI;
}
            // use the larger one of 2-angle elements to calculate beta
            if (std::fabs(gmatc.e32) > std::fabs(gmatc.e31)) {
                beta = std::atan2(gmatc.e32 / std::sin(alpha), gmatc.e33);
            } else {
                beta = std::atan2(gmatc.e31 / std::cos(alpha), gmatc.e33);
}
        }
        else
        {//sin(beta)=0, beta = 0 or pi, only (alpha+gamma) or (alpha-gamma) is important. now assign this to alpha.
            alpha = std::atan2(gmatc.e12, gmatc.e11);
            if (alpha < 0) { alpha += 2 * ModuleBase::PI;
}
            // if beta=0, gmatc.e11=cos(alpha+gamma), gmatc.e21=sin(alpha+gamma)
            // if beta=pi, gmatc.e11=cos(pi+alpha-gamma), gmatc.e21=sin(pi+alpha-gamma)
            if (gmatc.e33 > 0)
            {
                beta = 0;
                gamma = 0;  //alpha+gamma=alpha => gamma=0
            }
            else
            {
                beta = ModuleBase::PI;
                gamma = ModuleBase::PI;// pi+alpha-gamma=alpha  => gamma=pi
            }
        }
        return TCdouble(alpha, beta, gamma);
    }

    // in: the real value of m in range {-l, -l+1, ..., 0, ..., l-1, l}
    // out: the index of the orbital in a fixed {n， l}, i.e. the index in array [0, 1, -1, 2, -2, ...]
    inline int m2im_k(int m)
    {
        return (m > 0 ? 2 * m - 1 : -2 * m);
    }

    /// T_mm' = [c^\dagger D c]_mm'
    void Symmetry_rotation_k::cal_rotmat_Slm(const ModuleBase::Matrix3* gmatc, const int lmax, const int nop)
    {
        ++this->rotmat_Slm_version_;
        const int nop_tot = (nop < 0) ? this->nsym_ : nop;
        this->rotmat_Slm_.resize(nop_tot);
        // c matrix is independent on isym
        std::vector<ModuleBase::ComplexMatrix> c_mm(lmax + 1);
        for (int l = 0;l <= lmax;++l) {
            c_mm[l].create(2 * l + 1, 2 * l + 1);
}
        for (int l = 0;l <= lmax;++l) {
            for (int m1 = -l;m1 <= l;++m1) {
                for (int m2 = -l;m2 <= l;++m2) {
                    c_mm[l](m2im_k(m1), m2im_k(m2)) = ovlp_Ylm_Slm(l, m1, m2);
}
}
}

        for (int isym = 0;isym < nop_tot;++isym)
        {
            // if R is a reflection operation, calculate D^l(R)=(-1)^l*D^l(IR), so the euler angle of (IR) is needed.
            TCdouble euler_angle = get_euler_angle(gmatc[isym].Det() > 0 ?
                gmatc[isym] : gmatc[isym] * ModuleBase::Matrix3(-1, 0, 0, 0, -1, 0, 0, 0, -1));

            this->rotmat_Slm_[isym].resize(lmax + 1);
            for (int l = 0;l <= lmax;++l)
            {// wigner D matrix
                ModuleBase::ComplexMatrix D_mm(2 * l + 1, 2 * l + 1);
                for (int m1 = -l;m1 <= l;++m1) {
                    for (int m2 = -l;m2 <= l;++m2) {
                        D_mm(m2im_k(m1), m2im_k(m2)) = wigner_D(euler_angle, l, m1, m2, (gmatc[isym].Det() < 0));
}
}
                this->rotmat_Slm_[isym][l] = transpose(c_mm[l], true) * D_mm * c_mm[l];
            }
        }
    }

    void Symmetry_rotation_k::set_block_to_mat2d(const int starti, const int startj, const ModuleBase::ComplexMatrix& block,
        std::vector<std::complex<double>>& obj_mat, const Parallel_2D& pv, const bool trans) const
    {   // caution: ComplaxMatrix is row-major(col-continuous), but obj_mat is col-major(row-continuous)
        for (int j = 0;j < block.nr;++j) {//outside dimension
            for (int i = 0;i < block.nc;++i) { //inside dimension
                if (pv.in_this_processor(starti + i, startj + j))
                {
                    int index = pv.global2local_col(startj + j) * pv.get_row_size() + pv.global2local_row(starti + i);
                    obj_mat[index] = trans ? block(i, j) : block(j, i);
                }
}
}
    }

    void Symmetry_rotation_k::set_block_to_mat2d(const int starti, const int startj, const ModuleBase::ComplexMatrix& block,
        std::vector<double>& obj_mat, const Parallel_2D& pv, const bool trans) const
    {   // caution: ComplaxMatrix is row-major(col-continuous), but obj_mat is col-major(row-continuous)
        for (int j = 0;j < block.nr;++j) {//outside dimension
            for (int i = 0;i < block.nc;++i) { //inside dimension
                if (pv.in_this_processor(starti + i, startj + j))
                {
                    int index = pv.global2local_col(startj + j) * pv.get_row_size() + pv.global2local_row(starti + i);
                    obj_mat[index] = trans ? block(i, j).real() : block(j, i).real();
                }
}
}
    }

    // 2d-block parallized rotation matrix in AO-representation, denoted as M.
    // finally we will use D(k)=M(R, k)^\dagger*D(Rk)*M(R, k) to   D(k) from D(Rk) in cal_Ms.
    std::vector<std::complex<double>> Symmetry_rotation_k::contruct_2d_rot_mat_ao(const Symmetry& symm, const Atom* atoms, const Statistics& cell_st,
        const TCdouble& kvec_d_ibz, int isym, const Parallel_2D& pv, const SpinRotation::Su2& spin_U) const
    {
        const bool soc = (this->nspin_ == 4);
        const int npol = soc ? 2 : 1;  // spinor: global AO index is spin-fast interleaved, I = npol*iw_orb + s
        std::vector<std::complex<double>> M_isym(pv.get_local_size(), 0.0);
        // isym >= symm.nrotk addresses the antiunitary coset (spatial part gmatrix_anti[isym-nrotk]),
        // whose atom map lives in a separate table.
        const int nrotk_u = symm.nrotk;
        auto rotated_atom = [&symm, nrotk_u](const int is, const int iat) -> int
            {
                return (is < nrotk_u) ? symm.get_rotated_atom(is, iat)
                                      : symm.get_rotated_atom_anti(is - nrotk_u, iat);
            };
        for (int iat1 = 0;iat1 < cell_st.nat;++iat1)
        {
            int it = cell_st.iat2it[iat1];  // it1=it2
            int ia1 = cell_st.iat2ia[iat1];
            int iat2 = rotated_atom(isym, iat1); //iat2=rot(iat1)
            int ia2 = cell_st.iat2ia[iat2];
            // cal phase factor from return lattice:     exp(-ik_ibz*O)
            double arg = -2 * ModuleBase::PI * kvec_d_ibz * this->irs_.return_lattice_[iat1][isym];
            std::complex<double>phase_factor = std::complex<double>(std::cos(arg), std::sin(arg));
            int iw1start = atoms[it].stapos_wf + ia1 * atoms[it].nw;
            int iw2start = atoms[it].stapos_wf + ia2 * atoms[it].nw;
            int iw = 0;
            while (iw < atoms[it].nw)
            {
                int l = atoms[it].iw2l[iw];
                int nm = 2 * l + 1;
                //caution: the order of m in orbitals may be different from increasing
                if (!soc)
                {
                    set_block_to_mat2d(iw2start + iw, iw1start + iw,
                        phase_factor * this->rotmat_Slm_[isym][l], M_isym, pv, true);
                }
                else
                {
                    // M = T(isym) (x) U(isym): scatter phase * T_l(m,m') * U(a,b) to the interleaved
                    // spinor positions (row = rotated atom/spin, col = original atom/spin). For nspin=4
                    // stapos_wf already carries the npol factor, so the per-atom offset is ia*nw*npol
                    // and the within-atom spinor index is (iw_orb)*npol + spin (spin is the fast index).
                    const int base2 = atoms[it].stapos_wf + ia2 * atoms[it].nw * npol;
                    const int base1 = atoms[it].stapos_wf + ia1 * atoms[it].nw * npol;
                    const ModuleBase::ComplexMatrix& Tl = this->rotmat_Slm_[isym][l];
                    for (int m = 0;m < nm;++m)
                    {
                        for (int mp = 0;mp < nm;++mp)
                        {
                            const std::complex<double> t = phase_factor * Tl(m, mp);
                            for (int a = 0;a < npol;++a)
                            {
                                for (int b = 0;b < npol;++b)
                                {
                                    const int gi = base2 + (iw + m) * npol + a;
                                    const int gj = base1 + (iw + mp) * npol + b;
                                    if (pv.in_this_processor(gi, gj))
                                    {
                                        const int index = pv.global2local_col(gj) * pv.get_row_size() + pv.global2local_row(gi);
                                        // M(isym) = T_l (x) U is the spinor rep, with U = so3_to_su2 placed as-is:
                                        //   M[(m,a),(m',b)] = phase * T_l(m,m') * U_{ab},   U_{ab} = spin_U[a*npol + b].
                                        // Both T_l (rotmat_Slm) and U are ANTI-homomorphisms here (row-vector / R^T convention:
                                        // rotmat_Slm(g)=R_orb(g)^{-1}, so3_to_su2 likewise), so this M is a consistent rep
                                        //  and rot_matrix_ao's stored-DM rotation M^T D M^* is exact for ALL ops.
                                        M_isym[index] = t * spin_U[a * npol + b];
                                    }
                                }
                            }
                        }
                    }
                }
                iw += nm;
            }
        }
        return M_isym;
    }

    // D(k) = M^T(R, k) D(k_ibz) M^*(R, k), if D(k) is col-maj
    // D^T(k) = M^\dagger(R, k) D^T(k_ibz) M(R, k), if D(k) is row-maj
    // Ds from RI_2D_Comm are row-maj
    // the link  ik_ibz-isym-ik can be found in kstars.
    std::vector<std::complex<double>> Symmetry_rotation_k::rot_matrix_ao(const std::vector<std::complex<double>>& DMkibz,
        const int ik_ibz, const int kstar_size, const int isym, const Parallel_2D& pv, const bool TRS_conj) const
    {
        std::vector<std::complex<double>> DMk(pv.nloc, 0.0);
        std::vector<std::complex<double>> DMkibz_M(pv.nloc, 0.0);    // intermediate result
        const char dagger = 'C';
        const char transpose = 'T';
        const char notrans = 'N';
        std::complex<double> alpha(1.0, 0.0);
        const std::complex<double> beta(0.0, 0.0);
        const int nbasis = pv.get_global_row_size();
        const int i1 = 1;
        if (TRS_conj)
        {
            // D^T* = M^T [M^T (D^T)^T]^\dagger
#ifdef __MPI
            ScalapackConnector::gemm(transpose, transpose, nbasis, nbasis, nbasis,
                alpha, this->Ms_[ik_ibz].at(isym).data(), i1, i1, pv.desc, DMkibz.data(), i1, i1, pv.desc,
                beta, DMkibz_M.data(), i1, i1, pv.desc);
#else
            // without MPI, pv holds the whole (non-block-cyclic) dense matrix locally,
            // so the 2D-block-cyclic pdgemm/pzgemm degenerates to a plain col-major gemm.
            BlasConnector::gemm_cm(transpose, transpose, nbasis, nbasis, nbasis,
                alpha, this->Ms_[ik_ibz].at(isym).data(), nbasis, DMkibz.data(), nbasis,
                beta, DMkibz_M.data(), nbasis);
#endif
            alpha.real(1.0 / static_cast<double>(kstar_size));
#ifdef __MPI
            ScalapackConnector::gemm(transpose, dagger, nbasis, nbasis, nbasis,
                alpha, this->Ms_[ik_ibz].at(isym).data(), i1, i1, pv.desc, DMkibz_M.data(), i1, i1, pv.desc,
                beta, DMk.data(), i1, i1, pv.desc);
#else
            BlasConnector::gemm_cm(transpose, dagger, nbasis, nbasis, nbasis,
                alpha, this->Ms_[ik_ibz].at(isym).data(), nbasis, DMkibz_M.data(), nbasis,
                beta, DMk.data(), nbasis);
#endif
        }
        else
        {
            // Physical DM rotation D(k) = M^dagger D(k_ibz) M, with M = T (x) U is the anti-homomorphism rep in row-major convention.
            // ABACUS stores the DM transposed (S = D^T), for which this becomes S(gk) = M^T S(k_ibz) M^* = (conj M)^dagger S (conj M)
            // For nspin<4 the orbital-only M is real, so Mc = M and this is bit-identical to the old M^dagger D M.
            const std::vector<std::complex<double>>& Mref = this->Ms_[ik_ibz].at(isym);
            std::vector<std::complex<double>> Mc(Mref.size());
            for (size_t i = 0; i < Mref.size(); ++i) { Mc[i] = std::conj(Mref[i]); }
#ifdef __MPI
            ScalapackConnector::gemm(dagger, notrans, nbasis, nbasis, nbasis,
                alpha, Mc.data(), i1, i1, pv.desc, DMkibz.data(), i1, i1, pv.desc,
                beta, DMkibz_M.data(), i1, i1, pv.desc);
#else
            BlasConnector::gemm_cm(dagger, notrans, nbasis, nbasis, nbasis,
                alpha, Mc.data(), nbasis, DMkibz.data(), nbasis,
                beta, DMkibz_M.data(), nbasis);
#endif
            alpha.real(1.0 / static_cast<double>(kstar_size));
#ifdef __MPI
            ScalapackConnector::gemm(notrans, notrans, nbasis, nbasis, nbasis,
                alpha, DMkibz_M.data(), i1, i1, pv.desc, Mc.data(), i1, i1, pv.desc,
                beta, DMk.data(), i1, i1, pv.desc);
#else
            BlasConnector::gemm_cm(notrans, notrans, nbasis, nbasis, nbasis,
                alpha, DMkibz_M.data(), nbasis, Mc.data(), nbasis,
                beta, DMk.data(), nbasis);
#endif
        }
        return DMk;
    }

    std::vector<std::complex<double>> Symmetry_rotation_k::set_sigma_y_2d(const Parallel_2D& pv) const
    {
        std::vector<std::complex<double>> sigma_y(pv.get_local_size(), 0.0);
        const int nlocal = pv.get_global_row_size();    // = 2*nao for nspin=4
        // sigma_y = [[0, -i], [i, 0]] on the interleaved spin index (I = 2*iorb + spin)
        const std::complex<double> sy[2][2] = { {std::complex<double>(0.0, 0.0), std::complex<double>(0.0, -1.0)},
                                                {std::complex<double>(0.0, 1.0), std::complex<double>(0.0, 0.0)} };
        for (int iorb = 0; 2 * iorb < nlocal; ++iorb)
        {
            for (int a = 0; a < 2; ++a)
            {
                const int b = 1 - a;    // only the off-diagonal spin entries are non-zero
                const int gi = 2 * iorb + a;
                const int gj = 2 * iorb + b;
                if (pv.in_this_processor(gi, gj))
                {
                    const int index = pv.global2local_col(gj) * pv.get_row_size() + pv.global2local_row(gi);
                    sigma_y[index] = sy[a][b];
                }
            }
        }
        return sigma_y;
    }

    std::vector<std::complex<double>> Symmetry_rotation_k::trs_spin_rotate(const std::vector<std::complex<double>>& X,
        const std::vector<std::complex<double>>& sigma_y, const Parallel_2D& pv, const double scale) const
    {
        // stored (transposed 2d-block) form of  D_new = sigma_y * conj(D) * sigma_y  is
        // Sigma_y * conj(X) * Sigma_y  (Sigma_y^T = -Sigma_y, the two minus signs cancel).
        const char notrans = 'N';
        const int nbasis = pv.get_global_row_size();
        const int i1 = 1;
        const std::complex<double> one(1.0, 0.0);
        const std::complex<double> beta(0.0, 0.0);
        std::vector<std::complex<double>> Xc(X.size());
        for (size_t i = 0; i < X.size(); ++i) { Xc[i] = std::conj(X[i]); }
        std::vector<std::complex<double>> tmp(pv.get_local_size(), 0.0);
        std::vector<std::complex<double>> out(pv.get_local_size(), 0.0);
        // tmp = Sigma_y * conj(X)
#ifdef __MPI
        ScalapackConnector::gemm(notrans, notrans, nbasis, nbasis, nbasis,
            one, sigma_y.data(), i1, i1, pv.desc, Xc.data(), i1, i1, pv.desc,
            beta, tmp.data(), i1, i1, pv.desc);
#else
        // without MPI, pv holds the whole (non-block-cyclic) dense matrix locally,
        // so the 2D-block-cyclic pzgemm degenerates to a plain col-major gemm.
        BlasConnector::gemm_cm(notrans, notrans, nbasis, nbasis, nbasis,
            one, sigma_y.data(), nbasis, Xc.data(), nbasis,
            beta, tmp.data(), nbasis);
#endif
        // out = scale * tmp * Sigma_y
#ifdef __MPI
        ScalapackConnector::gemm(notrans, notrans, nbasis, nbasis, nbasis,
            std::complex<double>(scale, 0.0), tmp.data(), i1, i1, pv.desc, sigma_y.data(), i1, i1, pv.desc,
            beta, out.data(), i1, i1, pv.desc);
#else
        BlasConnector::gemm_cm(notrans, notrans, nbasis, nbasis, nbasis,
            std::complex<double>(scale, 0.0), tmp.data(), nbasis, sigma_y.data(), nbasis,
            beta, out.data(), nbasis);
#endif
        return out;
    }
}
