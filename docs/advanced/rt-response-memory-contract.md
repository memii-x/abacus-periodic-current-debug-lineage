# RT response numerical image and native memory transport

This is an engineering contract for the experimental response backend. Passing
these tests proves numerical-image isolation and native IPC behavior. It does
not prove that an ABACUS ground state has been captured completely, that its
first RT step agrees with the direct SCF path, or that any response is accepted
scientifically. No new INPUT parameter is introduced by these modules.

## Ownership and initialization boundary

`ModuleRT::ResponseMemoryBuilder` copies explicitly named numerical fields into
an owning `ResponseMemoryImage`. Supported values are IEEE binary64, complex
pairs of binary64, and signed 64-bit integers. The image contains no solver
object, pointer, communicator, BLACS handle, stream, or numerical-library owner.
The image only exposes const observers. Modifying the original buffers, the
encoded return value, or a restored branch cannot modify its mother image.

Capture is restricted to an explicitly accepted SCF state at ionic step zero,
electronic step zero, and time zero. Trial SCF, finite-time RT states, nonfinite
values, duplicate fields, invalid rank identities, inconsistent lengths and
overflowing dimensions are rejected. Empty local arrays are represented by a
zero dimension; an empty shape denotes a scalar with one element.

The format retains hard budgets of 64 GiB per encoded image, one million fields,
sixteen dimensions per field, 1024 bytes per field name, and 64 MiB per identity
record. These accommodate full `12^3` field enumeration and detailed local H/S
topology records. Decode additionally bounds declared field count by the actual
remaining byte length before creating field records. Checked size accounting
rejects fields beyond the wire budget before allocating their numerical buffer.
`encoded_size()` reports this exact byte count without constructing a second
encoding. Names use indexed lookup; restore overlap checks sort destination
spans, avoiding quadratic work on thousands of numerical fields.

The solver adapter remains responsible for choosing the complete field set and
proving its physical initialization semantics. The numerical image cannot infer
missing potential, density, occupied-set or history state from a `psi` field.

## Identity and restore transaction

The adapter supplies these complete identities:

| Identity | Required meaning |
| --- | --- |
| `backend_commit` | Exact source version of the producer and consumer. |
| `backend_abi` | Explicit version of the supported solver/field contract. |
| `material_fingerprint` | Structure and atom order, species/pseudopotential/orbital content, functional, spin and occupations, and other physical initialization settings. |
| `layout_fingerprint` | Actual k ordering and weights, AO row/column ownership, block-cyclic/grid descriptors, FFT dimensions/local ownership, and other local array layout. |
| MPI/pool size and rank | Actual rank identity within the same supported decomposition. |

Fingerprints may be complete canonical records or digests of those records.
Nonempty arbitrary labels satisfy the storage format but do not establish
physical identity. The caller must construct them from actual initialized
metadata. A consumer must compare independently constructed expected identities,
not adopt identities read from the image as its expectation.

`restore_fields` checks the complete target set, exact names/types/shapes,
backend/material/layout/rank identity, lengths and pairwise destination overlap
before writing any target. Its final copy phase performs no allocation. The
caller supplies live writable arrays with the stated capacity and prevents
concurrent target mutation. A solver may instead populate private staging
buffers with `field(name).copy_*`, validate additional solver invariants, then
commit that state through its own transaction. No MPI redistribution is supplied
or silently attempted. Different propagation layouts require an explicit,
separately validated future adapter.

## Native shared memory lifecycle

```text
producer process: capture values -> response_shm_publish(name, image)
controller: advertise completed name and rank identity
branch process: response_shm_read(name, independent_expected_identity, max_bytes)
branch process: create private mutable solver arrays and restore
controller/producer: after all consumers finish -> response_shm_unlink(name)
```

`response_shm_publish` uses Linux `shm_open(O_CREAT|O_EXCL)` and a native shared
mapping. It never replaces an existing name. After writing it protects its
mapping as read only and removes object write permissions. Consumers open with
`O_RDONLY` and map with `PROT_READ`. The completed name must only be advertised
after publish returns. Successful objects survive producer exit until explicit
unlink; failed publication cleans up only the object it just created. Unlink is
idempotent when the object is already absent. The controller owns stale-object
cleanup after failed jobs, and must not guess another run's name.

Names have one leading slash and otherwise only ASCII letters, digits,
underscore, hyphen and dot. A controller can use
`/abacus_rtresponse_<run_id>_rank_<rank>`. Each MPI rank transfers its own
numerical image in the same actual decomposition. All application-level
collective ordering and group isolation remain the driver's responsibility.

The two-argument read overload limits an object to 64 GiB. The three-argument
overload takes an explicit per-rank wire-byte budget and checks `fstat` before
mapping or decoding. The wire budget is not a process peak-memory estimate:
the current implementation uses temporary C++ encoding buffers, an owning
decoded image and shared pages, in addition to each branch's private solver
arrays. A planner should budget roughly three to four image sizes of transient
overhead until a measured peak is available. No Python conversion or transfer
of large arrays is involved.

The versioned memory envelope contains explicit lengths, scalar tags, shapes
and an integrity checksum, with portable little-endian integer/binary64 records.
Complex values are encoded as real/imaginary components, independently of
`std::complex` object layout. The checksum detects accidental damage and is not
an authenticity/security mechanism. The producer/controller are trusted, and
must not truncate or modify an advertised object concurrently with a consumer.
No disk-readback API or fork of a running MPI solver is implemented here.
Unsupported platforms return an explicit error.

## Focused verification

The production source and tests compile independently with C++11 and
`-Wall -Wextra -Werror -pedantic`. The CMake targets are
`MODULE_LCAO_response_memory_image_test` and
`MODULE_LCAO_response_shared_memory_test`. The latter is Linux only and links
the POSIX realtime library for older glibc versions.

The focused suite contains twelve numerical-image cases and four native-memory
cases. Two helper cases are deliberately skipped in the parent suite and each
executed by a separately started native process: one reads and mutates its
private branch; the other publishes and exits before the parent reads. These
are standalone numerical tests without MPI, SCF, RT or physical propagation.
They do not establish production readiness of the solver adapter.
The scalability fixture enumerates `3*12^3 + 4096` named scalar records with a
256 KiB layout string, then checks decode, exact restoration and atomic rejection
of a late duplicate target. It exercises format scaling only, using mock values.
