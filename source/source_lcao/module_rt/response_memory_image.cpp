#include "response_memory_image.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <utility>

namespace
{
const std::size_t max_fields = 1024 * 1024;
const std::size_t max_dimensions = 16;
const std::size_t max_name_bytes = 1024;
const std::size_t max_identity_bytes = 64 * 1024 * 1024;
const std::uint64_t max_wire_bytes = std::numeric_limits<std::size_t>::max();
// A zero-dimensional, zero-byte record is not valid, but this conservative
// lower bound still safely bounds record count before any per-record allocation.
const std::size_t min_field_bytes = 8 + 1 + 8 + 8 + 8 + 8;
const unsigned char magic[8] = {'A', 'B', 'R', 'S', 'P', 'M', '0', '1'};

std::size_t multiply(std::size_t a, std::size_t b)
{
    if (b != 0 && a > std::numeric_limits<std::size_t>::max() / b)
    {
        throw std::overflow_error("response memory size overflow");
    }
    return a * b;
}

std::size_t element_count(const std::vector<std::uint64_t>& shape)
{
    if (shape.size() > max_dimensions)
    {
        throw std::invalid_argument("too many response memory dimensions");
    }
    std::size_t count = 1;
    for (const std::uint64_t dimension : shape)
    {
        if (dimension > std::numeric_limits<std::size_t>::max())
        {
            throw std::overflow_error("response memory dimension overflow");
        }
        count = multiply(count, static_cast<std::size_t>(dimension));
    }
    return count;
}

std::size_t add_size(std::size_t first, std::size_t second)
{
    if (second > std::numeric_limits<std::size_t>::max() - first)
    {
        throw std::overflow_error("response memory encoded size overflow");
    }
    const std::size_t result = first + second;
    if (result > max_wire_bytes)
    {
        throw std::overflow_error("response memory wire budget exceeded");
    }
    return result;
}

void validate_text(const std::string& value, std::size_t maximum)
{
    if (value.empty() || value.size() > maximum || value.find('\0') != std::string::npos)
    {
        throw std::invalid_argument("invalid response memory identifier");
    }
}

void validate_identity_value(const ModuleRT::ResponseMemoryIdentity& identity)
{
    validate_text(identity.backend_commit, max_identity_bytes);
    validate_text(identity.backend_abi, max_identity_bytes);
    validate_text(identity.material_fingerprint, max_identity_bytes);
    validate_text(identity.layout_fingerprint, max_identity_bytes);
    if (identity.mpi_size == 0 || identity.mpi_rank >= identity.mpi_size
        || identity.pool_size == 0 || identity.pool_rank >= identity.pool_size
        || identity.pool_size > identity.mpi_size)
    {
        throw std::invalid_argument("invalid response memory rank layout");
    }
}

std::size_t identity_wire_size(const ModuleRT::ResponseMemoryIdentity& identity)
{
    // Envelope, schema, text lengths, ranks, accepted-state metadata, field count.
    std::size_t size = 24 + 8 + 4 * 8 + 4 * 8 + 4 * 8 + 8;
    size = add_size(size, identity.backend_commit.size());
    size = add_size(size, identity.backend_abi.size());
    size = add_size(size, identity.material_fingerprint.size());
    return add_size(size, identity.layout_fingerprint.size());
}

std::size_t field_wire_size(const std::string& name,
                            const std::vector<std::uint64_t>& shape,
                            std::size_t bytes)
{
    // Name length, scalar type, ndim, element count and byte count.
    std::size_t size = 5 * 8;
    size = add_size(size, name.size());
    const std::size_t dimensions = multiply(shape.size(), 8);
    size = add_size(size, dimensions);
    return add_size(size, bytes);
}

void validate_state(const ModuleRT::ResponseMemoryState& state)
{
    if (!state.accepted_scf || state.ionic_step != 0 || state.electronic_step != 0 || state.time_au != 0.0)
    {
        throw std::invalid_argument("response memory requires accepted t=0 ground state");
    }
}

std::size_t scalar_bytes(ModuleRT::ResponseMemoryScalar scalar)
{
    if (scalar == ModuleRT::ResponseMemoryScalar::complex128)
    {
        return 16;
    }
    if (scalar == ModuleRT::ResponseMemoryScalar::real64 || scalar == ModuleRT::ResponseMemoryScalar::int64)
    {
        return 8;
    }
    throw std::invalid_argument("unknown response memory scalar type");
}

void append_u64(std::vector<unsigned char>& output, std::uint64_t value)
{
    for (unsigned int byte = 0; byte < 8; ++byte)
    {
        output.push_back(static_cast<unsigned char>((value >> (8 * byte)) & 255));
    }
}

std::uint64_t load_u64(const unsigned char* bytes)
{
    std::uint64_t result = 0;
    for (unsigned int byte = 0; byte < 8; ++byte)
    {
        result |= static_cast<std::uint64_t>(bytes[byte]) << (8 * byte);
    }
    return result;
}

void append_double(std::vector<unsigned char>& output, double value)
{
    if (!std::isfinite(value))
    {
        throw std::invalid_argument("nonfinite response memory value");
    }
    std::uint64_t bits = 0;
    std::memcpy(&bits, &value, sizeof(bits));
    append_u64(output, bits);
}

double load_double(const unsigned char* bytes)
{
    const std::uint64_t bits = load_u64(bytes);
    double value = 0.0;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

void append_text(std::vector<unsigned char>& output, const std::string& value)
{
    append_u64(output, value.size());
    output.insert(output.end(), value.begin(), value.end());
}

std::uint64_t checksum(const unsigned char* bytes, std::size_t count)
{
    std::uint64_t value = UINT64_C(14695981039346656037);
    for (std::size_t index = 0; index < count; ++index)
    {
        value ^= bytes[index];
        value *= UINT64_C(1099511628211);
    }
    return value;
}

class Cursor
{
  public:
    Cursor(const unsigned char* bytes, std::size_t size) : bytes_(bytes), size_(size) {}

    const unsigned char* take(std::size_t count)
    {
        if (count > size_ - offset_)
        {
            throw std::invalid_argument("truncated response memory payload");
        }
        const unsigned char* result = bytes_ + offset_;
        offset_ += count;
        return result;
    }

    std::uint64_t u64()
    {
        const unsigned char* bytes = take(8);
        return load_u64(bytes);
    }

    std::string text(std::size_t maximum)
    {
        const std::uint64_t count = u64();
        if (count == 0 || count > maximum)
        {
            throw std::invalid_argument("invalid response memory text length");
        }
        const unsigned char* bytes = take(static_cast<std::size_t>(count));
        const std::string result(reinterpret_cast<const char*>(bytes), static_cast<std::size_t>(count));
        validate_text(result, maximum);
        return result;
    }

    bool done() const { return offset_ == size_; }
    std::size_t remaining() const { return size_ - offset_; }

  private:
    const unsigned char* bytes_;
    std::size_t size_;
    std::size_t offset_ = 0;
};

void validate_copy(ModuleRT::ResponseMemoryScalar actual,
                   ModuleRT::ResponseMemoryScalar expected,
                   std::size_t actual_count,
                   const void* destination,
                   std::size_t count)
{
    if (actual != expected || actual_count != count || (count != 0 && destination == nullptr))
    {
        throw std::invalid_argument("response memory target type, count or pointer mismatch");
    }
}
}

namespace ModuleRT
{
static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559,
              "response memory requires IEEE binary64");
static_assert(sizeof(std::int64_t) == 8, "response memory requires int64");

const std::string& ResponseMemoryField::name() const { return name_; }
const std::vector<std::uint64_t>& ResponseMemoryField::shape() const { return shape_; }
ResponseMemoryScalar ResponseMemoryField::scalar() const { return scalar_; }
std::size_t ResponseMemoryField::count() const { return count_; }

void ResponseMemoryField::copy_real64(double* destination, std::size_t count) const
{
    validate_copy(scalar_, ResponseMemoryScalar::real64, count_, destination, count);
    for (std::size_t index = 0; index < count; ++index)
    {
        destination[index] = load_double(bytes_.data() + 8 * index);
    }
}

void ResponseMemoryField::copy_complex128(std::complex<double>* destination, std::size_t count) const
{
    validate_copy(scalar_, ResponseMemoryScalar::complex128, count_, destination, count);
    for (std::size_t index = 0; index < count; ++index)
    {
        const double real = load_double(bytes_.data() + 16 * index);
        const double imag = load_double(bytes_.data() + 16 * index + 8);
        destination[index] = std::complex<double>(real, imag);
    }
}

void ResponseMemoryField::copy_int64(std::int64_t* destination, std::size_t count) const
{
    validate_copy(scalar_, ResponseMemoryScalar::int64, count_, destination, count);
    for (std::size_t index = 0; index < count; ++index)
    {
        const std::uint64_t bits = load_u64(bytes_.data() + 8 * index);
        std::memcpy(destination + index, &bits, sizeof(bits));
    }
}

ResponseMemoryTarget ResponseMemoryTarget::real64(const std::string& name,
                                                 const std::vector<std::uint64_t>& shape,
                                                 double* destination,
                                                 std::size_t count)
{
    ResponseMemoryTarget result;
    result.name_ = name;
    result.shape_ = shape;
    result.scalar_ = ResponseMemoryScalar::real64;
    result.destination_ = destination;
    result.count_ = count;
    return result;
}

ResponseMemoryTarget ResponseMemoryTarget::complex128(const std::string& name,
                                                     const std::vector<std::uint64_t>& shape,
                                                     std::complex<double>* destination,
                                                     std::size_t count)
{
    ResponseMemoryTarget result;
    result.name_ = name;
    result.shape_ = shape;
    result.scalar_ = ResponseMemoryScalar::complex128;
    result.destination_ = destination;
    result.count_ = count;
    return result;
}

ResponseMemoryTarget ResponseMemoryTarget::int64(const std::string& name,
                                                const std::vector<std::uint64_t>& shape,
                                                std::int64_t* destination,
                                                std::size_t count)
{
    ResponseMemoryTarget result;
    result.name_ = name;
    result.shape_ = shape;
    result.scalar_ = ResponseMemoryScalar::int64;
    result.destination_ = destination;
    result.count_ = count;
    return result;
}

ResponseMemoryImage::ResponseMemoryImage() {}
const ResponseMemoryIdentity& ResponseMemoryImage::identity() const { return identity_; }
const ResponseMemoryState& ResponseMemoryImage::state() const { return state_; }
const std::vector<ResponseMemoryField>& ResponseMemoryImage::fields() const { return fields_; }

const ResponseMemoryField& ResponseMemoryImage::field(const std::string& name) const
{
    const auto found = field_index_.find(name);
    if (found != field_index_.end())
    {
        return fields_[found->second];
    }
    throw std::invalid_argument("missing response memory field: " + name);
}

void ResponseMemoryImage::validate_identity(const ResponseMemoryIdentity& expected) const
{
    validate_identity_value(expected);
    if (identity_.backend_commit != expected.backend_commit || identity_.backend_abi != expected.backend_abi
        || identity_.material_fingerprint != expected.material_fingerprint
        || identity_.layout_fingerprint != expected.layout_fingerprint || identity_.mpi_size != expected.mpi_size
        || identity_.mpi_rank != expected.mpi_rank || identity_.pool_size != expected.pool_size
        || identity_.pool_rank != expected.pool_rank)
    {
        throw std::invalid_argument("response memory identity mismatch; redistribution is unsupported");
    }
}

void ResponseMemoryImage::restore_fields(const ResponseMemoryIdentity& expected,
                                         const std::vector<ResponseMemoryTarget>& targets) const
{
    validate_identity(expected);
    validate_state(state_);
    if (targets.size() != fields_.size())
    {
        throw std::invalid_argument("response memory restore requires the complete field set");
    }
    std::vector<const ResponseMemoryField*> sources;
    std::vector<std::pair<std::uintptr_t, std::uintptr_t>> spans;
    std::vector<bool> selected(fields_.size(), false);
    sources.reserve(targets.size());
    spans.reserve(targets.size());
    for (const ResponseMemoryTarget& target : targets)
    {
        const auto found = field_index_.find(target.name_);
        if (found == field_index_.end())
        {
            throw std::invalid_argument("missing response memory restore field: " + target.name_);
        }
        const ResponseMemoryField& source = fields_[found->second];
        validate_copy(source.scalar_, target.scalar_, source.count_, target.destination_, target.count_);
        if (source.shape_ != target.shape_ || selected[found->second])
        {
            throw std::invalid_argument("response memory restore shape or duplicate target mismatch");
        }
        const std::size_t width = scalar_bytes(target.scalar_);
        std::size_t storage_width = width;
        if (target.scalar_ == ResponseMemoryScalar::complex128)
        {
            storage_width = sizeof(std::complex<double>);
        }
        const std::size_t bytes = multiply(target.count_, storage_width);
        const std::uintptr_t begin = reinterpret_cast<std::uintptr_t>(target.destination_);
        if (bytes > std::numeric_limits<std::uintptr_t>::max() - begin)
        {
            throw std::overflow_error("response memory target address overflow");
        }
        const std::uintptr_t end = begin + bytes;
        selected[found->second] = true;
        sources.push_back(&source);
        if (bytes != 0)
        {
            spans.push_back(std::make_pair(begin, end));
        }
    }
    std::sort(spans.begin(), spans.end());
    for (std::size_t index = 1; index < spans.size(); ++index)
    {
        if (spans[index].first < spans[index - 1].second)
        {
            throw std::invalid_argument("overlapping response memory targets");
        }
    }
    // Validation and allocations end above. Every following copy is bounded,
    // non-allocating, and cannot fail for this immutable, validated image.
    for (std::size_t index = 0; index < targets.size(); ++index)
    {
        const ResponseMemoryTarget& target = targets[index];
        const ResponseMemoryField& source = *sources[index];
        if (target.scalar_ == ResponseMemoryScalar::real64)
        {
            source.copy_real64(static_cast<double*>(target.destination_), target.count_);
        }
        else if (target.scalar_ == ResponseMemoryScalar::complex128)
        {
            source.copy_complex128(static_cast<std::complex<double>*>(target.destination_), target.count_);
        }
        else
        {
            source.copy_int64(static_cast<std::int64_t*>(target.destination_), target.count_);
        }
    }
}

std::size_t ResponseMemoryImage::encoded_size() const
{
    return encoded_bytes_;
}

void ResponseMemoryImage::append_field(ResponseMemoryField&& value)
{
    const std::size_t record = field_wire_size(value.name_, value.shape_, value.bytes_.size());
    const std::size_t total = add_size(encoded_bytes_, record);
    const auto inserted = field_index_.emplace(value.name_, fields_.size());
    if (!inserted.second)
    {
        throw std::invalid_argument("duplicate response memory field");
    }
    try
    {
        fields_.push_back(std::move(value));
    }
    catch (...)
    {
        field_index_.erase(inserted.first);
        throw;
    }
    encoded_bytes_ = total;
}

std::vector<unsigned char> ResponseMemoryImage::encode() const
{
    validate_identity_value(identity_);
    validate_state(state_);
    if (fields_.empty())
    {
        throw std::invalid_argument("response memory image has no fields");
    }
    std::vector<unsigned char> body;
    append_u64(body, 1);
    append_text(body, identity_.backend_commit);
    append_text(body, identity_.backend_abi);
    append_text(body, identity_.material_fingerprint);
    append_text(body, identity_.layout_fingerprint);
    append_u64(body, identity_.mpi_size);
    append_u64(body, identity_.mpi_rank);
    append_u64(body, identity_.pool_size);
    append_u64(body, identity_.pool_rank);
    append_u64(body, 1);
    append_u64(body, 0);
    append_u64(body, 0);
    append_double(body, state_.time_au);
    append_u64(body, fields_.size());
    for (const ResponseMemoryField& value : fields_)
    {
        append_text(body, value.name_);
        append_u64(body, static_cast<std::uint64_t>(value.scalar_));
        append_u64(body, value.shape_.size());
        for (const std::uint64_t dimension : value.shape_)
        {
            append_u64(body, dimension);
        }
        append_u64(body, value.count_);
        append_u64(body, value.bytes_.size());
        body.insert(body.end(), value.bytes_.begin(), value.bytes_.end());
    }
    const std::size_t total = add_size(body.size(), 24);
    if (total != encoded_bytes_)
    {
        throw std::logic_error("response memory encoded size disagrees with validated field budget");
    }
    std::vector<unsigned char> output(magic, magic + 8);
    append_u64(output, total);
    const std::uint64_t digest = checksum(body.data(), body.size());
    append_u64(output, digest);
    output.insert(output.end(), body.begin(), body.end());
    return output;
}

ResponseMemoryImage ResponseMemoryImage::decode(const void* bytes, std::size_t size)
{
    if (bytes == nullptr || size < 24 || size > max_wire_bytes)
    {
        throw std::invalid_argument("short response memory payload");
    }
    const unsigned char* input = static_cast<const unsigned char*>(bytes);
    if (std::memcmp(input, magic, 8) != 0 || load_u64(input + 8) != size)
    {
        throw std::invalid_argument("response memory signature or length mismatch");
    }
    const std::uint64_t digest = checksum(input + 24, size - 24);
    if (load_u64(input + 16) != digest)
    {
        throw std::invalid_argument("response memory checksum mismatch");
    }
    Cursor cursor(input + 24, size - 24);
    if (cursor.u64() != 1)
    {
        throw std::invalid_argument("unsupported response memory schema");
    }
    ResponseMemoryImage result;
    result.identity_.backend_commit = cursor.text(max_identity_bytes);
    result.identity_.backend_abi = cursor.text(max_identity_bytes);
    result.identity_.material_fingerprint = cursor.text(max_identity_bytes);
    result.identity_.layout_fingerprint = cursor.text(max_identity_bytes);
    result.identity_.mpi_size = cursor.u64();
    result.identity_.mpi_rank = cursor.u64();
    result.identity_.pool_size = cursor.u64();
    result.identity_.pool_rank = cursor.u64();
    validate_identity_value(result.identity_);
    const std::uint64_t accepted = cursor.u64();
    const std::uint64_t ionic_step = cursor.u64();
    const std::uint64_t electronic_step = cursor.u64();
    const unsigned char* time_bytes = cursor.take(8);
    result.state_.accepted_scf = accepted == 1;
    result.state_.time_au = load_double(time_bytes);
    if (accepted != 1 || ionic_step != 0 || electronic_step != 0)
    {
        throw std::invalid_argument("response memory is not accepted t=0 state");
    }
    validate_state(result.state_);
    result.encoded_bytes_ = identity_wire_size(result.identity_);
    const std::uint64_t field_count = cursor.u64();
    const std::size_t actual_record_budget = cursor.remaining() / min_field_bytes;
    if (field_count == 0 || field_count > max_fields || field_count > actual_record_budget)
    {
        throw std::invalid_argument("invalid response memory field count");
    }
    for (std::uint64_t index = 0; index < field_count; ++index)
    {
        ResponseMemoryField value;
        value.name_ = cursor.text(max_name_bytes);
        if (result.field_index_.count(value.name_) != 0)
        {
            throw std::invalid_argument("duplicate response memory field");
        }
        value.scalar_ = static_cast<ResponseMemoryScalar>(cursor.u64());
        const std::size_t width = scalar_bytes(value.scalar_);
        const std::uint64_t dimensions = cursor.u64();
        if (dimensions > max_dimensions)
        {
            throw std::invalid_argument("invalid response memory dimensions");
        }
        for (std::uint64_t dimension = 0; dimension < dimensions; ++dimension)
        {
            value.shape_.push_back(cursor.u64());
        }
        value.count_ = element_count(value.shape_);
        const std::uint64_t count = cursor.u64();
        const std::uint64_t byte_count = cursor.u64();
        const std::size_t expected_bytes = multiply(value.count_, width);
        if (count != value.count_ || byte_count != expected_bytes)
        {
            throw std::invalid_argument("response memory field length mismatch");
        }
        const unsigned char* data = cursor.take(expected_bytes);
        if (value.scalar_ != ResponseMemoryScalar::int64)
        {
            for (std::size_t offset = 0; offset < expected_bytes; offset += 8)
            {
                const double number = load_double(data + offset);
                if (!std::isfinite(number))
                {
                    throw std::invalid_argument("nonfinite response memory field");
                }
            }
        }
        value.bytes_.assign(data, data + expected_bytes);
        result.append_field(std::move(value));
    }
    if (!cursor.done() || result.encoded_bytes_ != size)
    {
        throw std::invalid_argument("trailing response memory data");
    }
    return result;
}

ResponseMemoryBuilder::ResponseMemoryBuilder(const ResponseMemoryIdentity& identity,
                                             const ResponseMemoryState& state)
{
    validate_identity_value(identity);
    validate_state(state);
    image_.identity_ = identity;
    image_.state_ = state;
    image_.encoded_bytes_ = identity_wire_size(identity);
}

ResponseMemoryField ResponseMemoryBuilder::make_field(const std::string& name,
                                                      const std::vector<std::uint64_t>& shape,
                                                      ResponseMemoryScalar scalar,
                                                      const void* values,
                                                      std::size_t count) const
{
    validate_text(name, max_name_bytes);
    const std::size_t elements = element_count(shape);
    if (elements != count || (count != 0 && values == nullptr) || image_.fields_.size() >= max_fields)
    {
        throw std::invalid_argument("response memory field shape, pointer or count mismatch");
    }
    if (image_.field_index_.count(name) != 0)
    {
        throw std::invalid_argument("duplicate response memory field: " + name);
    }
    ResponseMemoryField value;
    value.name_ = name;
    value.shape_ = shape;
    value.scalar_ = scalar;
    value.count_ = count;
    const std::size_t width = scalar_bytes(scalar);
    const std::size_t bytes = multiply(count, width);
    const std::size_t record_bytes = field_wire_size(name, shape, bytes);
    add_size(image_.encoded_bytes_, record_bytes);
    value.bytes_.reserve(bytes);
    return value;
}

void ResponseMemoryBuilder::add_real64(const std::string& name,
                                      const std::vector<std::uint64_t>& shape,
                                      const double* values,
                                      std::size_t count)
{
    ResponseMemoryField value = make_field(name, shape, ResponseMemoryScalar::real64, values, count);
    for (std::size_t index = 0; index < count; ++index)
    {
        append_double(value.bytes_, values[index]);
    }
    image_.append_field(std::move(value));
}

void ResponseMemoryBuilder::add_complex128(const std::string& name,
                                          const std::vector<std::uint64_t>& shape,
                                          const std::complex<double>* values,
                                          std::size_t count)
{
    ResponseMemoryField value = make_field(name, shape, ResponseMemoryScalar::complex128, values, count);
    for (std::size_t index = 0; index < count; ++index)
    {
        append_double(value.bytes_, values[index].real());
        append_double(value.bytes_, values[index].imag());
    }
    image_.append_field(std::move(value));
}

void ResponseMemoryBuilder::add_int64(const std::string& name,
                                    const std::vector<std::uint64_t>& shape,
                                    const std::int64_t* values,
                                    std::size_t count)
{
    ResponseMemoryField value = make_field(name, shape, ResponseMemoryScalar::int64, values, count);
    for (std::size_t index = 0; index < count; ++index)
    {
        std::uint64_t bits = 0;
        std::memcpy(&bits, values + index, sizeof(bits));
        append_u64(value.bytes_, bits);
    }
    image_.append_field(std::move(value));
}

ResponseMemoryImage ResponseMemoryBuilder::finish() const
{
    if (image_.fields_.empty())
    {
        throw std::invalid_argument("response memory image must contain numerical fields");
    }
    return image_;
}
}
