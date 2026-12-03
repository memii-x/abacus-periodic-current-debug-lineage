# Frozen CoF2 SOC + U

This engineering case compares full and reduced k grids for a [001] field and a [110] bias ramp without a pump. It also compares six continuous propagation steps with a native checkpoint after three steps. Both full and reduced calculations use the fixed sewing frame.

Run `bash prepare.sh /path/to/assets /path/to/cases` with the fully relativistic Dojo PBE Co and F potentials and matching DZP orbitals named in STRU. Use two MPI ranks and one OpenMP thread per calculation. Run `z-prefix` before `z-join` and link all its `OUT.CoF2/RT_HS_ENDPOINT_3_*.bin` files into `z-join/checkpoint/` before launching continuation. Record the executable's exit code in `case.exit` in each case directory. Run `python compare.py /path/to/cases` with Python 3.10 or later. The comparison uses the accepted native occupation matrices and complete FFT magnetization slabs at every step.
