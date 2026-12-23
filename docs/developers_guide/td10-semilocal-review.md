# TD10 CPU semilocal routing candidate

Experimental integration on top of 816d9881c. This branch is for verification.
The launcher estimates the layout. Actual selection belongs to the solver.
Check the effective functional and occupations, exchange and kinetic-energy
operators, symmetry representation, and the consumers of each accepted state.
A generic matrix solve does not authorize a PBE-specific XC implementation.
The moving RT_PBE_1 format still lacks functional identity and stays PBE-only.

The grid candidate redistributes supported integration panels independently
of the global FFT. Each spin channel needs its own mapped field and the
inverse redistribution of its density. Test donors and receivers separately.
Paired FFT work for the regularized noncollinear functional requires checking
energy and its derivatives, including vanishing magnetization and cutoff
branches. Do not infer accuracy from iteration counts or timing.

Validate against the unmodified solver on identical inputs before use.
Check total and transverse current separately for each velocity operator,
Berry polarization, force and restart. A difference between current
operators alone cannot identify its cause. Record full and reduced meshes,
the selected route, and both setup and propagation times.
