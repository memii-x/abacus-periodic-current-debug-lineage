# Scalar input-density checkpoint publication

The last accepted SCF input and the charge-extrapolation history are needed to
reproduce the Hamiltonian on restart. They differ from the density obtained by
contracting the saved orbitals. Keep the existing RTD2 and RTD3 record layouts
and the exact input fields. The change here concerns when their bytes are written.

## Ownership and ordering

The existing ordinary single-pool moving scalar PBE checkpoint path may offer a
`FrameOutput` when the electronic and ionic checkpoints coincide, the last
electronic substep has converged, and the packed WFC writer is selected.
No work is posted during replay. The two-spin RTD4 writer stays synchronous.

1. Each rank votes on the availability of a frame and root-side staging before
   any field gather. A veto uses the existing single-field synchronous buffer.
   A failure preparing even the required header is reported to the pool before
   it can enter a mismatched gather.
2. The root writes the original metadata to a step-specific partial file.
   The calling thread gathers the fields in their original order. A snapshot
   owns these immutable doubles and the private stream. Extra root storage
   over the synchronous path is at most two grids of doubles. No new history
   fields or restart options are needed.
3. One worker writes and closes the stream without MPI or access to live
   solver fields. If a thread cannot be created, the caller writes the same
   bytes. The root callback owns the snapshot. Destruction waits for an
   outstanding write and removes an unpublished temporary file on normal
   stack unwinding.
4. With a deferred archive, the force calculation may proceed while writing.
   The caller then joins the snapshot and renames the private file. All ranks
   check success before advancing the shared charge backup, the packed
   wavefunctions and the field clock. If the WFC writer did not defer, join
   the snapshot after SCF output and before writing the field clock.
   A failed callback prevents further publication through this frame.

These are ordered publications of individual files. There is no atomic
multi-file transaction or guarantee against a process kill or power loss.
Check that the ionic and electronic markers agree, read the corresponding
step-specific files, and verify the resumed trajectory. An isolated partial
file for a later step does not authorize using that step.

## Verification

`FramePublication` tests ordering, passive ranks and refusal after a failed
write. Compare synchronous and asynchronous histories byte by byte within
one run, then test readback with a changed MPI layout. A fault injection
after a prior valid checkpoint must prevent advancement to the failed step.
Use a separate diagnostic build for injected I/O failures.
