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
