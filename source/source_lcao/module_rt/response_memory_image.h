#ifndef MODULE_RT_RESPONSE_MEMORY_IMAGE_H
#define MODULE_RT_RESPONSE_MEMORY_IMAGE_H

#include <complex>
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace ModuleRT
{
// Fingerprints identify the complete physical initialization and actual local
// layout, not just matrix sizes. No communicator or owner address is captured.
struct ResponseMemoryIdentity
{
    std::string backend_commit;
    std::string backend_abi;
    std::string material_fingerprint;
    std::string layout_fingerprint;
    std::uint64_t mpi_size = 1;
    std::uint64_t mpi_rank = 0;
    std::uint64_t pool_size = 1;
    std::uint64_t pool_rank = 0;
};

struct ResponseMemoryState
{
    bool accepted_scf = false;
    std::int64_t ionic_step = 0;
    std::int64_t electronic_step = 0;
    double time_au = 0.0;
};

enum class ResponseMemoryScalar : std::uint64_t
{
    real64 = 1,
    complex128 = 2,
    int64 = 3
};

class ResponseMemoryBuilder;
class ResponseMemoryImage;

class ResponseMemoryField
{
  public:
    const std::string& name() const;
    const std::vector<std::uint64_t>& shape() const;
    ResponseMemoryScalar scalar() const;
    std::size_t count() const;
    void copy_real64(double* destination, std::size_t count) const;
    void copy_complex128(std::complex<double>* destination, std::size_t count) const;
    void copy_int64(std::int64_t* destination, std::size_t count) const;

  private:
    std::string name_;
    std::vector<std::uint64_t> shape_;
    ResponseMemoryScalar scalar_ = ResponseMemoryScalar::real64;
    std::size_t count_ = 0;
    std::vector<unsigned char> bytes_;
    friend class ResponseMemoryBuilder;
    friend class ResponseMemoryImage;
};

// Targets borrow caller-owned numerical arrays only. Objects/handles/pointers
// are never serialized. The caller must prevent concurrent mutation of targets.
class ResponseMemoryTarget
{
  public:
    static ResponseMemoryTarget real64(const std::string& name,
                                      const std::vector<std::uint64_t>& shape,
                                      double* destination,
                                      std::size_t count);
    static ResponseMemoryTarget complex128(const std::string& name,
                                          const std::vector<std::uint64_t>& shape,
                                          std::complex<double>* destination,
                                          std::size_t count);
    static ResponseMemoryTarget int64(const std::string& name,
                                     const std::vector<std::uint64_t>& shape,
                                     std::int64_t* destination,
                                     std::size_t count);

  private:
    std::string name_;
    std::vector<std::uint64_t> shape_;
    ResponseMemoryScalar scalar_ = ResponseMemoryScalar::real64;
    void* destination_ = nullptr;
    std::size_t count_ = 0;
    friend class ResponseMemoryImage;
};

// Owns immutable value buffers. Each fork constructs its own mutable targets.
// All exposed observers are const; the builder is the only construction path.
class ResponseMemoryImage
{
  public:
    const ResponseMemoryIdentity& identity() const;
    const ResponseMemoryState& state() const;
    const std::vector<ResponseMemoryField>& fields() const;
    const ResponseMemoryField& field(const std::string& name) const;
    void validate_identity(const ResponseMemoryIdentity& expected) const;
    void restore_fields(const ResponseMemoryIdentity& expected,
                        const std::vector<ResponseMemoryTarget>& targets) const;
    std::size_t encoded_size() const;
    std::vector<unsigned char> encode() const;
    static ResponseMemoryImage decode(const void* bytes, std::size_t size);

  private:
    ResponseMemoryImage();
    ResponseMemoryIdentity identity_;
    ResponseMemoryState state_;
    std::vector<ResponseMemoryField> fields_;
    std::map<std::string, std::size_t> field_index_;
    std::size_t encoded_bytes_ = 0;
    void append_field(ResponseMemoryField&& field);
    friend class ResponseMemoryBuilder;
};

class ResponseMemoryBuilder
{
  public:
    ResponseMemoryBuilder(const ResponseMemoryIdentity& identity, const ResponseMemoryState& state);
    void add_real64(const std::string& name,
                    const std::vector<std::uint64_t>& shape,
                    const double* values,
                    std::size_t count);
    void add_complex128(const std::string& name,
                       const std::vector<std::uint64_t>& shape,
                       const std::complex<double>* values,
                       std::size_t count);
    void add_int64(const std::string& name,
                   const std::vector<std::uint64_t>& shape,
                   const std::int64_t* values,
                   std::size_t count);
    ResponseMemoryImage finish() const;

  private:
    ResponseMemoryImage image_;
    ResponseMemoryField make_field(const std::string& name,
                                   const std::vector<std::uint64_t>& shape,
                                   ResponseMemoryScalar scalar,
                                   const void* values,
                                   std::size_t count) const;
};
}
#endif
