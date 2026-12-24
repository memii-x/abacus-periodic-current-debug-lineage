#include "write_wfc_nao.h"
#include "wfc_nao_tar.h"
#include <memory>
#include <future>

#include "source_io/module_parameter/parameter.h"
#include "source_base/memory_recorder.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_base/parallel_2d.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/global_variable.h"
#include "source_base/global_function.h"
#include "source_base/module_out/binstream.h"
#include "source_base/module_out/filename.h"

#ifdef __MPI
#include "source_base/parallel_reduce.h"
#endif
#ifdef _OPENMP
#include <omp.h>
#endif
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <cstdio>
#include <cstring>
#include <vector>

namespace
{
// Keep the native stream layout, including the interleaved real and imaginary
// parts. Bound memory for large basis sets and check each block before reuse.
class ComplexWfcBuffer
{
  public:
    ComplexWfcBuffer() : data_(512 * 1024) {}

    template <class Sink, class T>
    void append(Sink& output, const T& value)
    {
        if (data_.size() - used_ < sizeof(T))
        {
            flush(output);
        }
        std::memcpy(data_.data() + used_, &value, sizeof(T));
        used_ += sizeof(T);
    }

    template <class Sink>
    void flush(Sink& output)
    {
        if (used_ != 0)
        {
            const int length = static_cast<int>(used_);
            output.write(data_.data(), length);
            used_ = 0;
        }
    }

  private:
    std::vector<char> data_;
    std::size_t used_ = 0;
};
} // namespace

namespace ModuleIO
{

void wfc_nao_write2file(const std::string& name,
                        const double* ctot,
                        const int nlocal,
                        const int ik,
                        const ModuleBase::matrix& ekb,
                        const ModuleBase::matrix& wg,
                        const bool& writeBinary,
                        const bool& append_flag)
{
    ModuleBase::TITLE("ModuleIO", "wfc_nao_write2file");
    ModuleBase::timer::start("ModuleIO", "wfc_nao_write2file");

    int nbands = ekb.nc;

    if (writeBinary)
    {
        Binstream ofs;
        if (append_flag)
        {
            ofs.open(name, "a");
        }
        else
        {
            ofs.open(name, "w");
        }
        if (!ofs)
        {
            ModuleBase::WARNING_QUIT("ModuleIO::wfc_nao_write2file", "Can't write local orbital wave functions.");
        }

        ofs << nbands;
        ofs << nlocal;

        for (int i = 0; i < nbands; i++)
        {
            ofs << i + 1;
            ofs << ekb(ik, i);
            ofs << wg(ik, i);

            for (int j = 0; j < nlocal; j++)
            {
                ofs << ctot[i * nlocal + j];
            }
        }
        ofs.close();
    }
    else
    {
        std::ofstream ofs;
        if (append_flag)
        {
            ofs.open(name.c_str(), std::ofstream::app);
        }
        else
        {
            ofs.open(name.c_str());
        }
        if (!ofs)
        {
            ModuleBase::WARNING_QUIT("ModuleIO::wfc_nao_write2file", "Can't write local orbital wave functions.");
        }
        ofs << nbands << " (number of bands)" << std::endl;
        ofs << nlocal << " (number of orbitals)";
        ofs << std::setprecision(8);
        ofs << std::scientific;

        for (int i = 0; i < nbands; i++)
        {
            // +1 to mean more clearly.
            // band index start from 1.
            ofs << "\n" << i + 1 << " (band)";
            ofs << "\n" << ekb(ik, i) << " (Ry)";
            ofs << "\n" << wg(ik, i) << " (Occupations)";
            for (int j = 0; j < nlocal; j++)
            {
                if (j % 5 == 0)
                {
                    ofs << "\n";
                }
                ofs << ctot[i * nlocal + j] << " ";
            }
        }
        ofs << std::endl;
        ofs.close();
    }

    ModuleBase::timer::end("ModuleIO", "wfc_nao_write2file");
    return;
}

template <class Sink>
static void write_complex_record(Sink& ofs,
                                 ComplexWfcBuffer& buffer,
                                 const std::complex<double>* ctot,
                                 const int nlocal,
                                 const int ik,
                                 const ModuleBase::Vector3<double>& kvec_c,
                                 const ModuleBase::matrix& ekb,
                                 const ModuleBase::matrix& wg)
{
    const int nbands = ekb.nc;
    const int k_number = ik + 1;
    buffer.append(ofs, k_number);
    buffer.append(ofs, kvec_c.x);
    buffer.append(ofs, kvec_c.y);
    buffer.append(ofs, kvec_c.z);
    buffer.append(ofs, nbands);
    buffer.append(ofs, nlocal);

    for (int i = 0; i < nbands; ++i)
    {
        const int band_number = i + 1;
        const double energy = ekb(ik, i);
        const double occupation = wg(ik, i);
        buffer.append(ofs, band_number);
        buffer.append(ofs, energy);
        buffer.append(ofs, occupation);
        const std::size_t offset = static_cast<std::size_t>(i) * nlocal;
        for (int j = 0; j < nlocal; ++j)
        {
            const auto& coefficient = ctot[offset + j];
            const double real = coefficient.real();
            const double imag = coefficient.imag();
            buffer.append(ofs, real);
            buffer.append(ofs, imag);
        }
    }
    buffer.flush(ofs);
}

static bool write_complex_file(const std::string& name,
                                const std::complex<double>* ctot,
                                const int nlocal,
                                const int& ik,
                                const ModuleBase::Vector3<double>& kvec_c,
                                const ModuleBase::matrix& ekb,
                                const ModuleBase::matrix& wg,
                                const bool& writeBinary,
                                const bool& append_flag)
{
    const int nbands = ekb.nc;
    auto flags = std::ios::out;
    if (append_flag) { flags |= std::ios::app; }
    if (writeBinary) { flags |= std::ios::binary; }
    std::ofstream ofs(name.c_str(), flags);
    if (!ofs) { return false; }
    if (writeBinary)
    {
        ComplexWfcBuffer buffer;
        write_complex_record(ofs, buffer, ctot, nlocal, ik, kvec_c, ekb, wg);
    }
    else
    {
        ofs << std::setprecision(PARAM.inp.scf_algorithm == "hg_it" ? 25 : 8);
        ofs << ik + 1 << " (index of k points)" << std::endl;
        ofs << kvec_c.x << " " << kvec_c.y << " " << kvec_c.z << std::endl;
        ofs << nbands << " (number of bands)" << std::endl;
        ofs << nlocal << " (number of orbitals)";
        ofs << std::scientific;

        for (int i = 0; i < nbands; i++)
        {
            // +1 to mean more clearly.
            // band index start from 1.
            ofs << "\n" << i + 1 << " (band)";
            ofs << "\n" << ekb(ik, i) << " (Ry)";
            ofs << "\n" << wg(ik, i) << " (Occupations)";
            for (int j = 0; j < nlocal; j++)
            {
                if (j % 5 == 0)
                {
                    ofs << "\n";
                }
                ofs << ctot[i * nlocal + j].real() << " " << ctot[i * nlocal + j].imag() << " ";
            }
        }
        ofs << std::endl;
    }
    ofs.close();
    return bool(ofs);
}

void wfc_nao_write2file_complex(const std::string& name,
                                const std::complex<double>* ctot,
                                const int nlocal,
                                const int& ik,
                                const ModuleBase::Vector3<double>& kvec_c,
                                const ModuleBase::matrix& ekb,
                                const ModuleBase::matrix& wg,
                                const bool& writeBinary,
                                const bool& append_flag)
{
    ModuleBase::TITLE("ModuleIO", "wfc_nao_write2file_complex");
    ModuleBase::timer::start("ModuleIO", "wfc_nao_write2file_complex");
    if (!write_complex_file(name, ctot, nlocal, ik, kvec_c, ekb, wg, writeBinary, append_flag))
    {
        ModuleBase::WARNING_QUIT("ModuleIO::wfc_nao_write2file_complex", "Cannot write " + name);
    }
    ModuleBase::timer::end("ModuleIO", "wfc_nao_write2file_complex");
}


template <typename T>
void write_wfc_nao(const int out_type,
        const bool out_app_flag,
        const psi::Psi<T>& psi,
        const ModuleBase::matrix& ekb,
        const ModuleBase::matrix& wg,
        const std::vector<ModuleBase::Vector3<double>>& kvec_c,
        const std::vector<int> &ik2iktot,
        const int nkstot,
        const Parallel_Orbitals& pv,
        const int nspin,
        const int istep)
{
    if (!out_type)
    {
        return;
    }
    const auto& globalv = PARAM.globalv;
    std::string wfc_dir;
    if (out_app_flag)
    {
        wfc_dir = globalv.global_out_dir;
    }
    else
    {
        wfc_dir = globalv.global_wfc_dir;
    }
    write_wfc_nao_to_dir(wfc_dir, out_type, out_app_flag, psi, ekb, wg, kvec_c,
                         ik2iktot, nkstot, pv, nspin, istep);
}

template <typename T>
void write_wfc_nao_to_dir(const std::string& dir,
                         const int out_type,
                         const bool out_app_flag,
                         const psi::Psi<T>& psi,
                         const ModuleBase::matrix& ekb,
                         const ModuleBase::matrix& wg,
                         const std::vector<ModuleBase::Vector3<double>>& kvec_c,
                         const std::vector<int>& ik2iktot,
                         const int nkstot,
                         const Parallel_Orbitals& pv,
                         const int nspin,
                         const int istep)
{
    write_wfc_nao_to_dir(dir, out_type, out_app_flag, psi, ekb, wg, kvec_c,
                         ik2iktot, nkstot, pv, nspin, istep, false);
}

template <typename T>
void write_wfc_nao_to_dir(const std::string& dir,
                         const int out_type,
                         const bool out_app_flag,
                         const psi::Psi<T>& psi,
                         const ModuleBase::matrix& ekb,
                         const ModuleBase::matrix& wg,
                         const std::vector<ModuleBase::Vector3<double>>& kvec_c,
                         const std::vector<int>& ik2iktot,
                         const int nkstot,
                         const Parallel_Orbitals& pv,
                         const int nspin,
                         const int istep,
                         const bool ordinary_grid)
{
    const auto* publication = wfc_tar::FrameOutput::current();
    if (!out_type || (publication && publication->protected_generation(istep)))
    {
        return;
    }
    ModuleBase::TITLE("ModuleIO", "write_wfc_nao_to_dir");
    ModuleBase::timer::start("ModuleIO", "write_wfc_nao_to_dir");
    int myid = 0;
    int nbands = 0;
    int nlocal = 0;

    // If using MPI, the nbasis and nbands in psi is the value on local rank, 
    // so get nlocal and nbands from pv->desc_wfc[2] and pv->desc_wfc[3]
#ifdef __MPI
    MPI_Comm_rank(pv.comm(), &myid);
    nlocal = pv.desc_wfc[2];
    nbands = pv.desc_wfc[3];
#else
    nlocal = psi.get_nbasis();
    nbands = psi.get_nbands();
#endif

    bool gamma_only = (std::is_same<T, double>::value);
    bool writeBinary = (out_type == 2);
    Parallel_2D pv_glb;
    int blk_glb = std::max(nlocal, nbands);
    // Keep one native gather per k. Only the root owns the file metadata
    // and the buffers. Worker threads never call MPI, timers or WARNING_QUIT.
    const int nk = psi.get_nk();
    const std::size_t stride = static_cast<std::size_t>(nbands) * nlocal;
    const char* zone = std::getenv("ABACUS_RT_ZONE");
    const char* request = std::getenv("ABACUS_RT_WFC");
    const bool automatic = zone && std::strcmp(zone, "auto") == 0;
    const bool tar = request && std::strcmp(request, "tar") == 0;
    // A collinear file carries a global record number but a spin-local name.
    // As for loose output, the two complete channels follow one another.
    const bool spin_layout = nspin == 1 || nspin == 4 || (nspin == 2 && nkstot % 2 == 0);
    const bool binary_generation = spin_layout && !gamma_only && writeBinary && !out_app_flag && istep >= 0;
    const auto bytes = wfc_tar::record_size(nlocal, nbands);
    const bool archive = binary_generation && ordinary_grid && automatic && tar && bytes
                         && wfc_tar::full_grid(ik2iktot, nk, nkstot);
    int batch = 1;
#ifdef __MPI
    pv_glb.set(nlocal, nbands, blk_glb, pv.blacs_ctxt);
#ifdef _OPENMP
    const bool enabled = (request && !tar) ? std::strcmp(request, "batch") == 0 : automatic;
    if (enabled && !gamma_only && !out_app_flag && nk > 1 && stride > 0
        && ik2iktot.size() == static_cast<std::size_t>(nk) && std::is_sorted(ik2iktot.begin(), ik2iktot.end())
        && std::adjacent_find(ik2iktot.begin(), ik2iktot.end()) == ik2iktot.end())
    {
        const std::size_t slots = (32u * 1024 * 1024 / sizeof(T)) / stride;
        const int writers = static_cast<int>(std::min<std::size_t>(8, slots));
        batch = std::max(1, std::min(std::min(nk, omp_get_max_threads()), writers));
    }
    if (!gamma_only && !out_app_flag && nk > 1)
    {
        Parallel_Reduce::reduce_comm_in_place(&batch, 1, MPI_MIN, pv.comm());
    }
#endif
#endif
    int failed = 0;
    auto* frame = wfc_tar::FrameOutput::current();
    bool overlap = archive && frame && frame->available();
    std::shared_ptr<wfc_tar::Writer> output;
    std::unique_ptr<ComplexWfcBuffer> buffer;
    if (binary_generation)
    {
        if (myid == 0)
        {
            try
            {
                const auto existing = wfc_tar::inspect(dir, istep, archive);
                failed = existing == wfc_tar::Storage::Conflict
                         || (!archive && existing == wfc_tar::Storage::Archive);
                if (archive && !failed)
                {
                    output = std::make_shared<wfc_tar::Writer>();
                    buffer.reset(new ComplexWfcBuffer());
                    const std::string filename = wfc_tar::path(dir, istep);
                    failed = !output->open(filename);
                }
            }
            catch (...)
            {
                failed = 1;
            }
        }
#ifdef __MPI
        // Prevent mismatched environment settings from splitting the collective sequence.
        int votes[] = {failed, archive, !archive, !overlap};
        Parallel_Reduce::reduce_comm_in_place(votes, 4, MPI_MAX, pv.comm());
        overlap = votes[3] == 0;
        failed = votes[0] || (votes[1] && votes[2]);
#endif
        if (failed)
        {
            if (output) { output->cancel(); }
            ModuleBase::WARNING_QUIT("ModuleIO::write_wfc_nao_to_dir",
                                     "Conflicting layouts or cannot prepare WFC generation in " + dir);
        }
    }
    std::vector<T> ctot(myid == 0 ? stride * batch : 0);
    ModuleBase::Memory::record("ModuleIO::write_wfc_nao::glb", sizeof(T) * ctot.size());
    for (int ik = 0; ik < nk; ++ik)
    {
        psi.fix_k(ik);
#ifdef __MPI
        T* destination = myid == 0 ? ctot.data() + (ik % batch) * stride : nullptr;
        Cpxgemr2d(nlocal,
                  nbands,
                  psi.get_pointer(),
                  1,
                  1,
                  const_cast<int*>(pv.desc_wfc),
                  destination,
                  1,
                  1,
                  pv_glb.desc,
                  pv_glb.blacs_ctxt);
#else
        for (int ib = 0; ib < nbands; ib++)
        {
            for (int i = 0; i < nlocal; i++)
            {
                ctot[ib * nlocal + i] = psi(ib,i);
            }
        }    
#endif

        if (archive)
        {
            // Keep all gathers in order after I/O failure. Only rank zero touches the stream.
            if (myid != 0 || failed || ((ik + 1) % batch != 0 && ik + 1 != nk))
            {
                continue;
            }
            const int first = ik - ik % batch;
            try
            {
                for (int k = first; k <= ik && !failed; ++k)
                {
                    const auto name = filename_output("", "wf", "nao", k, ik2iktot, nspin, nkstot,
                                                      out_type, false, false, istep);
                    if (!output->begin(name, bytes))
                    {
                        failed = 1;
                        break;
                    }
                    const auto offset = (k - first) * stride;
                    const auto* block = reinterpret_cast<const std::complex<double>*>(ctot.data() + offset);
                    write_complex_record(*output, *buffer, block, nlocal, k, kvec_c[k], ekb, wg);
                    failed = !output->end();
                }
            }
            catch (...)
            {
                failed = 1;
            }
            continue;
        }
        if (batch > 1)
        {
            if (myid != 0 || ((ik + 1) % batch != 0 && ik + 1 != nk)) { continue; }
            const int first = ik - ik % batch;
            const int count = ik - first + 1;
            std::vector<std::string> names(count);
            for (int j = 0; j < count; ++j)
            {
                names[j] = filename_output(dir, "wf", "nao", first + j, ik2iktot, nspin, nkstot,
                                           out_type, false, false, istep);
            }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(count) reduction(max:failed)
#endif
            for (int j = 0; j < count; ++j)
            {
                const auto* block = reinterpret_cast<const std::complex<double>*>(ctot.data() + j * stride);
                try
                {
                    if (!write_complex_file(names[j], block, nlocal, first + j, kvec_c[first + j],
                                            ekb, wg, writeBinary, false))
                    {
                        failed = 1;
                    }
                }
                catch (...) { failed = 1; }
            }
            continue;
        }
        if (myid == 0)
        {
            std::string fn = filename_output(dir,"wf","nao",ik,ik2iktot,nspin,nkstot,
              out_type,out_app_flag,gamma_only,istep);

            bool append_flag = (istep > 0 && out_app_flag);
            if (std::is_same<double, T>::value)
            {
                wfc_nao_write2file(fn,
                                   reinterpret_cast<double*>(ctot.data()),
                                   nlocal,
                                   ik,
                                   ekb,
                                   wg,
                                   writeBinary,
                                   append_flag);
            }
            else
            {
                wfc_nao_write2file_complex(fn,
                                           reinterpret_cast<std::complex<double>*>(ctot.data()),
                                           nlocal,
                                           ik,
                                           kvec_c[ik],
                                           ekb,
                                           wg,
                                           writeBinary,
                                           append_flag);
            }
        }
    }
    if (overlap && !failed)
    {
        // Only rank zero owns the archive. Nothing passed to the worker
        // refers to MPI, the orbitals, the field or the solver.
        try
        {
            if (myid == 0)
            {
                auto closed = std::make_shared<std::future<bool>>();
                try
                {
                    *closed = std::async(std::launch::async, [output]() { return output->close_part(); });
                }
                catch (const std::system_error&)
                {
                    failed = !output->close_part();
                }
                frame->on_archive([closed, output]() {
                    return (!closed->valid() || closed->get()) && output->commit();
                });
            }
            else { frame->on_archive([]() { return true; }); }
        }
        catch (...) { failed = 1; }
    }
    else if (archive && myid == 0 && !failed)
    {
        failed = !output->publish();
    }
    if (archive || batch > 1)
    {
#ifdef __MPI
        Parallel_Reduce::reduce_comm_in_place(&failed, 1, MPI_MAX, pv.comm());
#endif
        if (failed)
        {
            // A failed producer may not have handed the writer to a worker.
            if (output && (!overlap || !frame->pending())) { output->cancel(); }
            ModuleBase::WARNING_QUIT("ModuleIO::write_wfc_nao_to_dir", "Wavefunction write failed in " + dir);
        }
        if (myid == 0 && archive)
        {
            std::cout << "RT_WFC_TAR k=" << nk << " batch=" << batch << " step=" << istep << " overlap=" << overlap << '\n';
        }
        else if (myid == 0)
        {
            std::cout << "RT_WFC_BATCH k=" << nk << " writers=" << batch << " binary=" << writeBinary << '\n';
        }
    }
    ModuleBase::timer::end("ModuleIO", "write_wfc_nao_to_dir");
}

template void write_wfc_nao<double>(const int out_type,
        const bool out_app_flag,
        const psi::Psi<double>& psi,
        const ModuleBase::matrix& ekb,
        const ModuleBase::matrix& wg,
        const std::vector<ModuleBase::Vector3<double>>& kvec_c,
        const std::vector<int> &ik2iktot,
        const int nkstot,
        const Parallel_Orbitals& pv,
        const int nspin,
        const int istep);

template void write_wfc_nao<std::complex<double>>(const int out_type,
        const bool out_app_flag,
        const psi::Psi<std::complex<double>>& psi,
        const ModuleBase::matrix& ekb,
        const ModuleBase::matrix& wg,
        const std::vector<ModuleBase::Vector3<double>>& kvec_c,
        const std::vector<int> &ik2iktot,
        const int nkstot,
        const Parallel_Orbitals& pv,
        const int nspin,
        const int istep);

template void write_wfc_nao_to_dir<double>(const std::string& dir,
                                          const int out_type,
                                          const bool out_app_flag,
                                          const psi::Psi<double>& psi,
                                          const ModuleBase::matrix& ekb,
                                          const ModuleBase::matrix& wg,
                                          const std::vector<ModuleBase::Vector3<double>>& kvec_c,
                                          const std::vector<int>& ik2iktot,
                                          const int nkstot,
                                          const Parallel_Orbitals& pv,
                                          const int nspin,
                                          const int istep);

template void write_wfc_nao_to_dir<std::complex<double>>(const std::string& dir,
                                                        const int out_type,
                                                        const bool out_app_flag,
                                                        const psi::Psi<std::complex<double>>& psi,
                                                        const ModuleBase::matrix& ekb,
                                                        const ModuleBase::matrix& wg,
                                                        const std::vector<ModuleBase::Vector3<double>>& kvec_c,
                                                        const std::vector<int>& ik2iktot,
                                                        const int nkstot,
                                                        const Parallel_Orbitals& pv,
                                                        const int nspin,
                                                        const int istep);

template void write_wfc_nao_to_dir<double>(const std::string& dir,
                                          const int out_type,
                                          const bool out_app_flag,
                                          const psi::Psi<double>& psi,
                                          const ModuleBase::matrix& ekb,
                                          const ModuleBase::matrix& wg,
                                          const std::vector<ModuleBase::Vector3<double>>& kvec_c,
                                          const std::vector<int>& ik2iktot,
                                          const int nkstot,
                                          const Parallel_Orbitals& pv,
                                          const int nspin,
                                          const int istep,
                                          const bool ordinary_grid);

template void write_wfc_nao_to_dir<std::complex<double>>(const std::string& dir,
                                                        const int out_type,
                                                        const bool out_app_flag,
                                                        const psi::Psi<std::complex<double>>& psi,
                                                        const ModuleBase::matrix& ekb,
                                                        const ModuleBase::matrix& wg,
                                                        const std::vector<ModuleBase::Vector3<double>>& kvec_c,
                                                        const std::vector<int>& ik2iktot,
                                                        const int nkstot,
                                                        const Parallel_Orbitals& pv,
                                                        const int nspin,
                                                        const int istep,
                                                        const bool ordinary_grid);

} // namespace ModuleIO
