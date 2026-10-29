# Complete field-preserving subgroup integration candidate

This candidate integrates the published lineage from private main
`06e679f01ca1727939663c2da08d580c960c60b4` through
`8000ac010b7302ec7cd41fc34aef1d6249d9c555`. It includes the fixed-sewing
subgroup implementation, its current/Berry/density/force consumers, read-only
grid and state diagnostics, and the subsequent identity-map ordering/star
fixes, restoration workspace reuse and identical-waveform grouping.

The follow-up scope also includes `td_scf_thr` and leading-band Berry
compatibility. These are explicit additions rather than claims that only the
subgroup selector changed. Restricted input guards remain in place, and the
fixed-sewing frame and expensive diagnostics remain disabled by default.

The integration cleanup reads the existing `inp` parameter reference when
checking the electric-field flags in Input_Conv; it does not add a new global
input dependency or alter this condition. Historical Markdown trailing spaces
are removed. No propagation formula, default field, or material input is changed
by this cleanup.

Native response continuation, later controller changes, and the separate
quasistatic compensation lineage are outside this batch. In particular, this
candidate does not add fixed-frame restart, EXX, stress or moving-ion support.
See `rt_complete_field_subgroup.md` and the input parameter descriptions for
the supported frame and consumer restrictions.

Code integration and engineering checks do not certify general material
convergence, long-time forces, universal acceleration or agreement with
experiment. Input/source/binary/run identities for historical calculations
remain unchanged. Final candidate checks are recorded by the integrating
project and must not be inferred from earlier stage test reports.
