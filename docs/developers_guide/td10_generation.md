# TD10 moving PBE restart

An ordinary moving NVE endpoint stores the accepted SCF input before the
charge predictor shifts. The host and k owners must make the same decision
about this data. The spatial input checks remain in force even when automatic
kernel selection is disabled. Scalar fixed and Gaussian occupations use RTD2
and RTD3. Two collinear fixed-occupation channels use RTD4. Rebuild both
Hamiltonian banks from the restored input before refreshing the potential.

For legacy checkpoints an absent companion gives an explicit
`RT_INPUT_LEGACY` warning. An incompatible companion is an error. Test
one parent with automatic and host propagation, with the same moving basis,
field and force convention. Compare the join and two subsequent force frames,
including each atomic component, total current and the frozen weights.

## Publishing a complete ordinary NVE generation

For eligible MPI runs with binary, non-appended WFC and an integrated field,
only a newly accepted, positive electronic step coincident with an MD save
can publish a generation. An intermediate electronic dump may update
`Restart_td.txt` and the ordinary charge backup. Both are mutable and
neither is authoritative for a versioned restart.

The final marker is `Restart_md.txt`. Its first line contains
`md_step temperature RT_PBE_1 q stride nspin connection force charge_bytes`.
The first two tokens are readable by the existing MD reader. Legacy markers
put the temperature on a separate line. Three data rows follow the new
header with the TD field clock and both vector potentials. The connection
scale is 0 or 1. Force mode 0 subtracts the mean, 1 keeps raw forces on
request, and 2 keeps the mean under the external-field default.

After electronic output and force completion, both Verlet kicks and the
ordered structure write, the root checks the RTD identity and clock. It
copies the ordinary charge backup into
`Restart_g<q>-CHARGE-DENSITY.restart` and checks its byte count. This adds
one file copy per paired save, not per SCF iteration. With `out_chg=-1`
the count is zero and the helper uses atomic initialization before replaying
the mandatory RTD input. The existing indexed WFC, RTD and STRU files keep
their formats. Only then does a same-directory rename replace the marker.
In-place replay leaves the committed WFC and structure alone. A cold start
must use a different output directory if a committed generation exists.

The contract assumes a single writer and atomic same-directory rename.
It does not cover power loss or arbitrary in-place data corruption. A
failed later save may leave unreferenced payload files. Check q=5 followed
by an interruption at q=6 with stride 5 and electronic output every step.
Also fail the next charge copy, field marker or structure write and verify
that both direct readback and `td10-restart --check` still select q=5.
Changing the moving connection or force convention must fail before replay.

Stage an old moving PBE parent with `td10-restart` in a separate directory.
The solver rejects in-place migration before charge or clock output can
overwrite the only complete legacy state. Once a generation is committed,
in-place continuation can use the immutable charge and embedded clock.
