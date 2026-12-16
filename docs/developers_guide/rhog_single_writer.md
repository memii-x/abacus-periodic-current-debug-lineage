# Optional density file writer

`ABACUS_RT_RHOG=single` makes rank zero in each writing PW domain gather
Miller indices and one complex spin component at a time in the original
rank order. It opens the existing file once, retains the native integer
element counts around each record and broadcasts completion. This process
environment option affects every call to the shared charge writer in the
process, including kinetic density. It does not change the output cadence.
An unset option selects the former rank-by-rank append loop. Both paths
return an agreed failure on header-open errors. Callers that ignore the
return code continue to rely on their warning stream.

See `ReadRhogTest.SingleWriterMatchesRankOrderAndReportsOpenFailure` for the
byte comparison and coordinated open-error test.
