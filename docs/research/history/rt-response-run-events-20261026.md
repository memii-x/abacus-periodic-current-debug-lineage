# 本轮涉及的运行事件与重试链

按主题及冻结输入/条目归拢。除注明独立复核的记录外，以下是待审原文，不是当前调度状态或科学验收。不得据历史授权启动新作业。当前只读状态见 [10/26查询](../audits/2026-10-26-scheduler.json)。

<a id="20260924-213354-multi-occupied-static-cn-test-401"></a>
## R04 / 20260924-213354-multi-occupied-static-cn-test.md #401

处置：refinement；provisional/open。原文 SHA256 `49fac622f4dfe96ed503be599bf8142c7a4a0431ae2f306d2c0c118e3a7307cd`。

- [evidence] @run Post-compaction checkpoint recorded 2026-10-23: the preceding zero-field 53972 analysis used the existing lattice-direction Berry unwrapping parser before Cartesian projection. For 377 samples through 15.04 fs, max absolute DeltaP x/y/z = 1.33459355e-11 / 1.49501939e-11 / 1.69224824e-9 C/m2; raw Pz quantum jumps are not physical drift. Source was the downloaded zero/berry_pol.log and current_tot_comm.txt in the system temporary hse53971_72 directory, with submissions/mos2-shg-metric-repair-20261006/hse_zero_dt004/STRU and analysis/mos2-main-acceptance-20261006/analyze.py. This records the preceding analysis, not a new scheduler check or HSE force acceptance. Updates: raw Pz caveat in the 53971/53972 summary.

<a id="20260929-132432-dojo-atlas-response-extraction-preview-97"></a>
## E03 / 20260929-132432-dojo-atlas-response-extraction-preview.md #97

处置：supersession；provisional/open。原文 SHA256 `c0116e17cc8e53b6f945ba7254887ad222d22cbd6ef9ea4d7813c1469afd7441`。

- [repro] @run jobs=54421AlPdt.01,54422AlPdt.02,54423AlAsdt.01,54424AlAsdt.02 on125; purpose=matched tight-DZP nonlinear polarization/force amplitude fits and timestep extrapolation; parameters=PBEsol/Dojo/DZP,K16,SCF/TD1e-10,positiveyzresultant.016/.032/.048V/A eachgroup,AlPwindow23-31fs/AlAs25-33fs,81plateauforce/Berryframes,.1fscadence,checkpoint7.5fs+final,subgroupspredicted4096to2176,foursharedmothers across12branches,2MPIx16OMPbranch/max2,64CPUs/node. dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/alp-alas-dzp-tight-platform-20261024/{AlP_dt001,AlP_dt002,AlAs_dt001,AlAs_dt002}. Native224103ed0/aec5a15f8; controller5b16aa059 separatelypublished/43filehashchecked. SixteenfinalINPUTs/nativeparser andprojectpreflightready,bash/testonlypassed; initialbatchstatus4queued,scientificunassessed. Evidence:submissions/alp-alas-yz-cross-pbesol-dojo-k16-20260924/tight-dzp-restart-20261024/{README.md,submission-receipt.json,preflight-result.json,monitor-jobs.json}. No old jobs changed. Updates: earlier preparation checkpoint; finalduration31/33fs supersedes36/38 and26/28proposals. Sparse recovery retains schedules but repeated recovery-of-recovery remains unsupported; no automatic resubmission authorized.

<a id="20260929-132432-dojo-atlas-response-extraction-preview-98"></a>
## E03 / 20260929-132432-dojo-atlas-response-extraction-preview.md #98

处置：refinement；provisional/open。原文 SHA256 `ce98a81eeac4e4c85e18d9b604dacc927f09fbb72e27052f0b99132752b3c867`。

- [repro] @run User-authorized parallel amendment for125jobs54421-54424: verified allPENDING/RunTime0/Restarts0/noexecution,heldallfour,changed only branchOMP16->10 andmax_concurrent2->3,thenreleased. Three2MPIx10OMPbranches=60CPU; mother2MPIx32OMP unchanged,64CPUallocations. SamejobIDs,allscientificINPUT/script/source/binary/sampling/7.5fscheckpoint hashesunchanged; prepared digests and currentreceiptsupdated,priorparallel2packagesarchived. Subsequentbatchstatus4queued. Evidence:submissions/alp-alas-yz-cross-pbesol-dojo-k16-20260924/tight-dzp-restart-20261024/{parallel3-amendment.json,README.md,history/parallel2-before-amend-20261024/}. Updates: preceding54421-24 recordtwo-concurrent32CPUbranch configuration. No scientific rerun or new job IDs.

<a id="20260929-132432-dojo-atlas-response-extraction-preview-99"></a>
## E03 / 20260929-132432-dojo-atlas-response-extraction-preview.md #99

处置：refinement；provisional/open。原文 SHA256 `7b7fd37d41d7120f3baa24e935dbf8e6a0a47cd8c79472a4befad975504d8554`。

- [evidence] @run Read-only three-DZP concurrency memory assessment:12564core nodes total~251.4GiB; running singleTZDP54381AlP(176AO,8MPI) ownworkerPSS42.12GiB,54382AlAs(252AO,8MPI)73.54GiB; snapshots6.32/13.16GiB separate. Actual newDZP104/152AO,2MPIperbranch; dominantAO-square fractions~.35/.36 support feasibilityof3branches but are not whole-memory bounds; new3-branch peaknotmeasured. Shortoverlap diagnostic steps only readproc; no sciencejob or resourcechanged. Evidence:submissions/alp-alas-yz-cross-pbesol-dojo-k16-20260924/tight-dzp-restart-20261024/memory-check-20261024.json.

<a id="20261014-150608-two-upstream-pr-patches-awaiting-user-review-83"></a>
## R02 / 20261014-150608-two-upstream-pr-patches-awaiting-user-review.md #83

处置：refinement；provisional/open。原文 SHA256 `dcd5950686477a00bd0b7f8592a00b4e48572e6de937fcd37d53b455d96ea477`。

- [evidence] @run On 2026-10-19 the user authorized a paired MoS2 HSE/hybrid-gauge restart comparison and selected the resource-bearing host. Host235/Maui backfill reported 84 processors available; 125 had no idle CPUs, so 235 was selected. Both variants use the same normalized endpoint-overlap baseline, DZP/53 basis, Gamma 12x12x1, 60 Ry, 20 bands, scf_thr=1e-7, erf field, current and Berry polarization output, and the immutable job54147_step350 14 fs checkpoint. Private source commits: normalized84267935595cb1771043576cb8580d30d1fc1b8f, RI-image repair484dca6d380393f944307f9379ae311447a60837. Build jobs728129/728130 completed on cu08/cu07 with exit0; binary SHA256 are113c16c98d5b1a753ca8226ddd0160ca32a56e7179520f6d2352527fbcc7c029 and9e5513c43fc54d7c8a1dc151d2c41e02220fdf60ef453bcc188c2a4d6ba5659c. Evidence: submissions/hse-bvk-mos2-comparison-20261019/preflight-final4.json and remote /home/zya/opt/abacus-patched/hse-bvk-mos2-comparison-20261019.

<a id="20261014-150608-two-upstream-pr-patches-awaiting-user-review-84"></a>
## R02 / 20261014-150608-two-upstream-pr-patches-awaiting-user-review.md #84

处置：refinement；provisional/open。原文 SHA256 `899dcd516ea3662481adfa2ebe0345236349f73184d8b8e66f46f842c606cd96`。

- [evidence] @run Initial paired runtime jobs728131/728132 were submitted on235 with3x28-core nodes and4 MPI x16 OMP, then completed in about7 seconds with exit_status255 and SIGKILL. The logs show the MPI launcher placed ranks on the wrong hardware layout; ABACUS warned total thread number64 exceeded the28-core availability. No scientific trajectory was produced; checkpoint replicas were created and verified before launch. Preserve failed logs as diagnostic evidence only.

<a id="20261014-150608-two-upstream-pr-patches-awaiting-user-review-87"></a>
## R02 / 20261014-150608-two-upstream-pr-patches-awaiting-user-review.md #87

处置：refinement；provisional/open。原文 SHA256 `e315b50ca032b2e872aa194c08d686106a0c9277f03084639cc25d8f6150ec7a`。

- [evidence] @run job=728139.mu01 (A normalized baseline),728140.mu01 (B plus RI-image repair); purpose=MoS2 HSE/hybrid-gauge paired14->15fs continuation from unchanged job54147 checkpoint; parameters=DZP53,K12x12x1,60Ry,20bands,scf_thr1e-7,dt.04fs,erf y field,current+polarization,one40-core node per case,4MPIx10OMP; dir=/home/zya/work/hse_bvk_mos2_comparison_20261019/{A,B}/run_004 on235. Both RUNNING at startup snapshot oncu16/cu17; layouts verified and53-basis initialization confirmed, not scientific acceptance. Receipt: submissions/hse-bvk-mos2-comparison-20261019/retry_004_submission_receipt.json; raw snapshot:data/hse-bvk-mos2-comparison-20261019/startup-004/receipt.json.

<a id="20261014-150608-two-upstream-pr-patches-awaiting-user-review-91"></a>
## R02 / 20261014-150608-two-upstream-pr-patches-awaiting-user-review.md #91

处置：refinement；provisional/open。原文 SHA256 `ae241ca6999086eb53a007d7c0b09b5c03f020603c33a16f64465294b8d80450`。

- [repro] @run job=728145.mu01 (A normalized baseline),728146.mu01 (B plus RI-image repair); purpose=authorized retry005 of the paired MoS2 HSE/hybrid-gauge14->15fs continuation; parameters=same DZP53,K12x12x1,60Ry,20bands,scf_thr1e-7,dt.04fs,field,J+P,one40-core node/case,4MPIx10OMP; dir=/home/zya/work/hse_bvk_mos2_comparison_20261019/{A,B}/run_005 on235. Both contain the identical private fixed-ion no-unused-force harness, commits A74915f448d5e204e5a0fcc05065052712b1b1860/B62238e026eeaff0008ffa79a1ba1b184c114c59e; pushed full refs verified, worktrees clean. Build728143/728144 and focused MD/input tests passed; dual GNU/Intel runtime probes confirmed10 disjoint physical CPUs per rank. Earlier build728141/728142 failed only when Conda GTest was selected; isolated compiler-matched static GTest resolved it. Native batch preflight2ready and compute-node check-input/checkpoint/hash checks passed. Evidence: submissions/hse-bvk-mos2-comparison-20261019/retry_005_submission_receipt.json; data/hse-bvk-mos2-comparison-20261019/fixed-ion-build/. Updates: attempt004; A728139 cancelled, B728140 had already failed. Actual ABACUS worker affinity and trajectory still require inspection; no material acceptance yet.

<a id="20261014-150608-two-upstream-pr-patches-awaiting-user-review-93"></a>
## R02 / 20261014-150608-two-upstream-pr-patches-awaiting-user-review.md #93

处置：supersession；provisional/open。原文 SHA256 `78b5e4b279ad5add2b2dec252470e5c8637bcabd0e6a598eb279c6a3a250a152`。

- [evidence] @run Retry005 terminal inspection: A728145 application exit0,26 converged SCF endpoints, Berry26 samples14.00->15.00fs,current25 samples, program total1412s; B728146 exit255 before propagation with the same unsupported-force guard, Berry empty. Both effective INPUT.info files have md_out_force1 and cal_force1 despite dump_force0. Root cause is omitted md_out_force0: this independent output flag defaults true, so the common fixed-ion harness intentionally preserves force calculation. Direct reset unit tests covered md_out_forcefalse, but final preparation checked only generic check-input success, missing effective INPUT normalization. No RI-image trajectory exists and no A/B physics conclusion is possible. Need explicitly disable md_out_force and verify effective cal_force0 before any separately authorized retry; original checkpoint remains preserved. Evidence: data/hse-bvk-mos2-comparison-20261019/final-check-005/outcome.json and raw logs/INPUT.info. Supersedes: preceding claim that the no-force launch was resolved.

<a id="20261014-150608-two-upstream-pr-patches-awaiting-user-review-94"></a>
## R02 / 20261014-150608-two-upstream-pr-patches-awaiting-user-review.md #94

处置：refinement；provisional/open。原文 SHA256 `b7a7016c10054c5f736c6bd4daca58412c24be222c5111e8e32bdcd25a6ec217`。

- [repro] @run job=728190.mu01; purpose=user-authorized retry006 of RI-image-repaired B only, retaining successful A728145 as control; parameters=same MoS2 DZP53,HSE/hybrid gauge,K12x12x1,60Ry,20bands,scf_thr1e-7,dt.04fs,14->15fs,J+P,one40-core cu17 node,4MPIx10OMP; only md_out_force0 and fresh read_file_dir changed; dir=/home/zya/work/hse_bvk_mos2_comparison_20261019/B/run_006 on235. Same pushed clean source62238e026eeaff0008ffa79a1ba1b184c114c59e and binaryf07369e5f1d15ac78fcd6168c39d117cb8564ccbe7ec05230914856f6273ddcd; private full ref reverified. Native single-case preflight ready, Bash/input/hash/checkpoint checks passed; runtime guard now requires effective INPUT.info cal_force0,md_out_force0,cal_stress0,fixed_atoms1,J+P before proceeding. Evidence: submissions/hse-bvk-mos2-comparison-20261019/retry_006_submission_receipt.json. No A rerun, public PR/main unchanged; actual launch and material acceptance pending.

<a id="20261014-150608-two-upstream-pr-patches-awaiting-user-review-96"></a>
## R02 / 20261014-150608-two-upstream-pr-patches-awaiting-user-review.md #96

处置：refinement；provisional/open。原文 SHA256 `c59edac6de59f563081774cc7980d79e2c31804b13e00581886962781675f6cc`。

- [evidence] @run B retry006 job728190 application exit0,26 SCF endpoints converged,26 Berry samples14.00->15.00fs and25 current samples; total940s. Effective cal_force0/md_out_force0 verified; immutable checkpoint verification passed after completion. No force guard abort, raw observables collected. A728145 already complete; paired physics comparison remains pending, no RI-boundary material acceptance inferred. Evidence: data/hse-bvk-mos2-comparison-20261019/terminal-006/outcome.json and raw logs/observables. Updates: preceding running status.

<a id="20261014-235820-alp-alas-nonlinear-signed-jp-closure-and-orienta-1"></a>
## R05 / 20261014-235820-alp-alas-nonlinear-signed-jp-closure-and-orienta.md #1

处置：refinement；provisional/open。原文 SHA256 `e445211291b2876b7b20391d80a2d3fafafa7102e4f0abcb3375751dd822630d`。

- [repro] @run jobs=54381(AlP),54382(AlAs) on125; purpose=user-authorized one TZDP positive1E reduced cross-field case per material; parameters=original geometry/PP/radii/Gamma16^3,AlP176AO/AlAs252AO,simultaneous+y/+z,total.016V/angstrom,eachcomponent.016/sqrt2,originalrate/t0,dt.01fs,33.1/34.8fs,SCF/TD1e-10,order2/gdir0,8MPIx8OMP,mother recomputed per material,predicted4096->2176,native checkpoint500+final,force.10fs,J/P.01fs; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/alp-alas-tzdp-reduced-20261022/{AlP_p1E,AlAs_p1E}. Reused607babec6/cb180310ef, no new source build, no extra zero/negative/mirror tasks or cancellations. Native4checks,bash,preflight,test-only passed; bothPENDING at2026-10-22T15:51:41Z. No re-relax; fixed m0,0,0 representation normalized without geometry change. Threshold/source/reduction differ from old full-k1e-7 family, not pure basis convergence. Evidence: submissions/alp-alas-tzdp-reduced-125-20261022/{README.md,submission-receipt.json}. Native checkpoint OUTPUT enabled; recovery limitations are recorded in submissions/linbo3-tzdp-reduced-125-20261022/restart-audit.md.

<a id="20261016-140631-full-k-and-reduced-sewing-restoration-workspace--5"></a>
## R03 / 20261016-140631-full-k-and-reduced-sewing-restoration-workspace-.md #5

处置：refinement；provisional/open。原文 SHA256 `bd2dee25060b5d0d4b2d9515e1ca118ac8dcce4184e8c55e9886fd65084bef13`。

- [evidence] @run Usercancelledproposednewinitial-thresholdcontrol BEFOREupload/submission;preparedINPUTonlyretainedsubmissions/alas-initial-threshold-20261022. Existinghistorical53611(PBEsol/Dojo2693557all1e-7) comparedwith54302(new6bbeinitial1e-10/TD1e-7)and54300(all1e-10),sameSTRU/KPTbytewise,actualfieldpointwise,dt.02/Gamma10³/16.8fs. AlFySTDmaxold1.914e-6,newrelaxed2.095e-6,newstrict1.858e-9eV/A;Fz5.493e-7/6.530e-7/1.525e-9: historicalandnewrelaxedbothoscillateatsimilaramplitude,NOTpointwiseequivalent. NewrelaxedvsoldJxRMS/peak~.0213%;Pxendpoint~+.5693%. Cross-versionordinary/fixedframe,Berryorder,occupationselectionchangespreventisolatinginitialSCFcausality. Newstrict/relaxedmatchedpairremainsdirectTDthresholdtest. Evidence: analysis/alas-initial-threshold-20261022/{README.md,summary.json,F_Al1_detail.png,compare_history.py};7historicalrawSHArecorded,reusedcanonicaldata/systematic-pbesol-dojo-rt-20260922/AlAs_E1e5_x,rawnative841/169clockscheckedandpairedNPZRMSindependentlyverified. NoSCI/source/remoteactions;1CPUleasef47378b5releasedafterexit.

<a id="20261016-140631-full-k-and-reduced-sewing-restoration-workspace--6"></a>
## R03 / 20261016-140631-full-k-and-reduced-sewing-restoration-workspace-.md #6

处置：supersession；provisional/open。原文 SHA256 `7d4881b218d6e839fddc44df265e22cf8a6d49759990c3b3e6edca8a978ce2ea`。

- [evidence] @run Collected64SHAverifiedsmallfiles54300--54303(AlAsEx1e5V/m,Gamma10³,dt.02,fixedframe6bbe/fda741) allcomplete16.8fs/841J-P/169F. Thresholdonly54302-54300(initialboth1e-10,TD1e-7vs1e-10) Jx/Px RMSrelativewhole-responsepeak .01488%/.001108%; AlforceRMSmaxxyz7.206e-7/2.100e-6/6.543e-7eV/A,maxFy5.724e-6,lateoscillationsremain,Asmuchsmoother. Strictsame72³symmetry54301-54300 Jx/Px RMSrelative .0007631%/.000007645%,Fmax6.014e-9eV/A; weaktransversefull~1e-9/reduced~1e-12retained. Grid54303actual80Ry64³notexplicitnxchange;Fxmax9.755e-9vs100Ry72³reduced. Allinitial11rounds;840propsteps totalrounds1375/1329/1319/1352,notalloneround. Programtotals21767/16483/21552/16407s:strictfull/reduced1.321x,relaxedTDonly~.99%faster(single-node-layoutobservation). Nativeclocks/nointerpolation/smoothing/time/branchshifts,peratomcorrectedMD_dumpnotrawforceparts;nozeroorDMKclaim. Evidence: analysis/alas-threshold-20261022/{README.md,summary.json,checks.json,plots};data/alas-threshold-54300-54303-20261022/collection.json. NoSCIrerun/source/jobmutation;1CPUanalysislease01cb28f4releasedafterexit. Updates: previouscomplete-but-unanalysedthresholdstatus.

<a id="20261016-140631-full-k-and-reduced-sewing-restoration-workspace--7"></a>
## R03 / 20261016-140631-full-k-and-reduced-sewing-restoration-workspace-.md #7

处置：supersession；provisional/open。原文 SHA256 `b5d1e73f8e1a3353cd56d0870da8636742febf2110b5ffeba62c828e40e38d1f`。

- [evidence] @run 2026-10-22 12:12+08 read-only125 refresh supersedes yesterdayRUNNING/PENDING:54292--54298 allFAILED/app255/SIGKILL9, allfullAlP finalBerry16.48fs atlabel1650,AlAsfullfield/zero12.15fs atlabel1217,reducedAlPfield54298 reaches22.97fs atlabel2299. All7sacctMaxRSS~241--242GiB; repeatablematerial/path endpoints andmemoryceiling suggestgrowth/boundary,notproofLP64/OOM.54299zeroAlPreducedstillRUNNING16.86fs.54300--54303 allprogramFINISH/exit0 plusSlurmCOMPLETED0,finalBerry16.8fs/current841/forceMD168,readyforactualthresholdJPFanalysis. Nojobmutation. Evidence: analysis/full-field-subgroup/batch-status-20261022.md,check_batch_20261022.py;data/sewing-phase-timing-20261018/runtime-20261022.json.

<a id="20261016-140631-full-k-and-reduced-sewing-restoration-workspace--8"></a>
## R03 / 20261016-140631-full-k-and-reduced-sewing-restoration-workspace-.md #8

处置：refinement；provisional/open。原文 SHA256 `a735b5bda1c5bf93352866056b4034a3ec38c0943fd729a6a76094bfa0ec2982`。

- [evidence] @run User-authorized existing-output-only AlP oldK16 E/2E/3E quadratic+quartic fit2026-10-21: collected53703/53704 smalloutputs from125, reusedcanonical53702/zero53764,32rawSHAverified; all1156nativeJ/Ppoints0--23.1fs,same2693557/binary68628/structure/K16/PBEsol/dt.02,scienceINPUTonlyampdiff,SCF1e-7(occupationthreshold1e-8isnotSCF). Same22--23.10fs/56pointsperamp raw-P OLS using actualEy=Ez fields,matchedzero+owninitial,modelD=2eps0chi2e^2+Be^4 giveschi2=-53.0741175pm/V,q4ref=-.03510165pm/V;rawchi1E/2E/3Emeans-53.104295/-53.214734/-53.389411. ModelE4fractionat1E.0660percent/3E.5941percent,doesnotexplain39--42vs~53difference. Windows20--21/21--22/22--23.1give-53.10060/-53.08199/-53.07412;equal-chiweight-53.07017,pairfits-53.06753to-53.07502,sixth-sensitivity-53.06617(noindependentampDOF). P residualRMS3.83e-9/6.10e-9/1.14e-8C/m2;currentintegralchi2=-53.45205,~.71percentclosuremismatchretainednotrescaled. Conditionalpositive-amplitudepathfit,notstatic/newdt.01validation;nosubmit/rerun/sourceedit. Evidence: analysis/alp-k16-quadratic-quartic-20261021/{README.md,summary.json,quadratic_quartic_fit.png,fit.py,checks.json};data/alp-k16-amplitude-53703-53704-20261021/collection.json. Updates: oldK16higheramplitudeoutputsnotyetcollected boundary.

<a id="20261016-140631-full-k-and-reduced-sewing-restoration-workspace--10"></a>
## R03 / 20261016-140631-full-k-and-reduced-sewing-restoration-workspace-.md #10

处置：refinement；provisional/open。原文 SHA256 `b85a8e7500e25c7ba3824ff9df5691fd6562b3cb187b0fb2de4366d7b0a36d1f`。

- [evidence] @run 2026-10-21 actualmirror-sign audit:54296/54297bothRUNNING, collectedsmallappend-onlyprefixsnapshots; fieldP11.65fs/zeroP11.08fs so original54292/54293 comparison restricted0--11.08fs/1109nativepoints. Same6bbe/fda741,matchingINPUTsonlysuffixdiff,sameactualEyEz. Species-set check actualxmirror also equalsfullspatialinversion modulo1for this AlPcell. Matched-zero+owninitial P andrawmatchedJ:chi_eff original-50.5183099/mirror+50.5191640pm/V at11.08, signed sum.0008541(.00169percentmagnitude mismatch); Pxoddresidualmax7.93397e-12/RMS1.83308e-12C/m2,max/origpeak1.6907e-5; Jxoddmax/origpeak9.1355e-8. Py/PzandJy/Jzremainunchangedatnumericallevel. Actualsignreversalevidence,notpurechi2/static/plateauacceptance,donotcomparethis11.08valuewith16.48endpointasidenticaltime. Evidence: analysis/full-field-subgroup/alp-mirror-sign-20261021/{README.md,summary.json,mirror_sign.png,collect.py,analyze.py}; data/alp-mirror-sign-54296-54297-20261021/collection.json. No rerun/cancel/sourceedit.

<a id="20261016-140631-full-k-and-reduced-sewing-restoration-workspace--11"></a>
## R03 / 20261016-140631-full-k-and-reduced-sewing-restoration-workspace-.md #11

处置：refinement；provisional/open。原文 SHA256 `6795ea126b554258bc82dffc77e3b040eef1e364b5247bce351ef28a8af9ddbb`。

- [evidence] @run User-requested olddt.02 comparison now collected actual AlP K16field53702/zero53764 on125, source2693557 via original receipts/binary68628 (embeddedlogCommitunknown). Both1156nativeJ/Ppoints0--23.1fs, INPUT receiptSHA match;14rawfilesremote/localSHA match. Samephysicalfield exactly oncommon native.02fs timestamps, geometrysameexceptunusedmflags(fixed_atoms1). Same factor2chi convention, eachversionusesownzero/initial:16.48fsold-53.2441048/new-51.9907428pm/V,newmagnitude2.35399percentlower;14--16.48fs means-53.17097/-51.91612,pairedmean+1.254847/STD.0094499pm/V. Old23.1fsendpoint-53.091818 notsame-timecomparison. OldzeromaxPx2.2324e-8C/m2soactualmatchingzero used. Crossversion2693557->6bbe includesordinary->fixedframe, Berryfirst->order2, orthonormalization/occupation/symmetrychanges; notdt-onlycausalstudy,noRichardsonornewrerun. Evidence: analysis/full-field-subgroup/alp-partial-16p5fs-20261021/{dt002_comparison.md,dt002_comparison.json,chi_dt002_comparison.png,compare_dt002.py},data/alp-k16-dt002-53702-53764-20261021/collection.json. Updates: historical53764output-unverified gap for thisfocusedP-analysis only.

<a id="20261016-140631-full-k-and-reduced-sewing-restoration-workspace--12"></a>
## R03 / 20261016-140631-full-k-and-reduced-sewing-restoration-workspace-.md #12

处置：refinement；provisional/open。原文 SHA256 `d4a9448e2a6a638d7aca0bfbdcea5307e196208f5f4c9d3c7372c518cb046f49`。

- [evidence] @run User-requested chi_xyz estimate from same54292/54293 partial pair uses project P_x=2epsilon0 chi_xyz EyEz, matched-zero and own-initial subtraction at exact native E/P clocks. Endpoint16.48fs Berry chi_eff=-51.9907428pm/V, strict integratedJ proxy=-51.9360240; 14--16.48fs mean-51.9163/populationSTD.06945,16--16.48 mean-51.9878/STD.002478. Report as approximately-52pm/V positive-path rising-edge effective ratio, not accepted static tensor; STD is temporal variation not error bar, no sign flip/absolute-value literature matching or implicit factor convention changes. Field reaches84.9percent, only++/0 lacks independent higher-order/linear-leakage/dynamic/dt/k controls. Evidence: analysis/full-field-subgroup/alp-partial-16p5fs-20261021/{estimate_chi.py,chi_estimate.json,chi_effective.csv,chi_effective.png,report.md}. No new scientific calculations.

<a id="20261016-140631-full-k-and-reduced-sewing-restoration-workspace--13"></a>
## R03 / 20261016-140631-full-k-and-reduced-sewing-restoration-workspace-.md #13

处置：supersession；provisional/open。原文 SHA256 `62c449426483ecbd2fbbb1ec3b7bac5ad9bedcf8860dd1ed0bc74dc10c8aa83f`。

- [evidence] @run 2026-10-21 analyzed existing AlP full-k matched field54292/zero54293 only, source6bbe/binaryfda741: accepted J/P actually0--16.48fs(1649points), forces0--16.4fs(165frames/.1fs), field alone reaches16.49; current writer index=istep+1 so previous~16.49fs estimate corrected. Ey=Ez at16.48 is84.8963percent plateau, not plateau acceptance; both SCF/TD thresholds1e-7, not four tight-threshold cases. Zero forces<=2e-12eV/A; same-species instantaneous field-zero spread<=1.11e-10eV/A, smooth sampled forces with lastAlFy/Fz+.0211516315 andPnegative, Fx+/minus2.411826e-5. MD_dump includes native net-force removal, .1fs cannot exclude faster oscillations; no raw force-component attribution. Strict signed SI integralJ/DeltaP endpoints .99894753(x),.97202160(y/z), so2.79784percent main-direction closure mismatch remains despite smooth curves, not a symmetry error claim because both full-k. Propagation GE alloneiter, med27.02/26.09s,max28.68/27.56s; excludes accepted/current/Berry/force overhead. 31smallraw files remote/localSHAverified,no900MBlog/8GBeigcopy; no source edits/job actions. Evidence: analysis/full-field-subgroup/alp-partial-16p5fs-20261021/{report.md,index.html,overview.png,JP_closure.png,summary.json,collect.py,analyze.py}; data/alp-partial-54292-54293-20261021/collection.json. Updates: preceding failed-run time estimate; finite ramp data usable but no plateau/tensor/full-reduced scientific acceptance.

<a id="20261016-140631-full-k-and-reduced-sewing-restoration-workspace--14"></a>
## R03 / 20261016-140631-full-k-and-reduced-sewing-restoration-workspace-.md #14

处置：refinement；provisional/open。原文 SHA256 `8a02acd9d26f89a96d5548869eef914017669915d5608ef3fc7942f8fd478909`。

- [evidence] @run Failed54292/54293 resume-file check2026-10-21: bothretaincharge-density.restart,Restart_md.txt(contents160/0),STRUsandobservablelogs,butnoWFC/full-electronic-state/fieldcheckpoint found. RuntimeINPUT.info confirmsout_freq_td0,out_wfc_lcao0,restart_save0,md_restart0,atomicinit. Exact6bbe unitary_consumer_rejection rejectsmd_restart/init_wfc=file/restart_save/out_freq_td>0 forfixed-framefullaswellasreduced; laterliveworktree836938f native-restartcode mustnotbeprojectedbackonto6bbebatch. Cannotresumesametrajectoryat16.5fsfromdensity/eigenvaluesalone;partialobservablesremainusable. UserattributesSIGKILLto32bitmathlibrary,recordedashypothesisnotindependentlyverified. No sourceedit/rerun. Evidence: addedresume section inanalysis/full-field-subgroup/long-runtime-check-20261021.md,remoteINPUT.info/fileinventoryandgitshow6bbe:source/source_lcao/module_rt/unitary_full_state.cpp75ff.

<a id="20261016-140631-full-k-and-reduced-sewing-restoration-workspace--15"></a>
## R03 / 20261016-140631-full-k-and-reduced-sewing-restoration-workspace-.md #15

处置：refinement；provisional/open。原文 SHA256 `9700aba5265d8b891c0731ba78f8b53c14a9fcb9438a2e50d436863785de8ae8`。

- [evidence] @run 2026-10-21 15:49--15:51+08 read-only125 check of6bbe/fda741 batch54292--54303:5running54294--54298 alladvance between snapshots, recent100GE medians38.195/37.260/25.410/25.035/17.120s, observed propagationmax61.34s, no1000srows; current/Berry tailsfreshandfinite.54299--54303stillqueued.54292/54293FAILED after~20h, bothstep1650/current1649(~16.49fs), stdoutSIGKILL9allranks/app255 whileSlurmFAILED127 andstepCOMPLETED0conflict retained; MaxRSS253217908K/253847452K(~241--242GiB) near257428M budget suggests memorypressure butOOMunconfirmed. cu02kernelreadhostkeyverificationfailed; nosecuritybypass/cancel/retry. Bothshort54278/54279fourapplications independentlyexit0, notyetJPF/rhoaccepted. All12INPUT hashes/startedidentity matchreceipt; notnewa3ddgridversion. Evidence: analysis/full-field-subgroup/long-runtime-check-20261021.md and data/sewing-phase-timing-20261018/runtime-{audit,followup}-20261021.json. Updates: initialallqueuedstate; nextobtainkernel/cgroupfailureevidenceandauditstep1650memorywithoutassumingoldslowiterationrecurrence.

<a id="20261016-140631-full-k-and-reduced-sewing-restoration-workspace--105"></a>
## R03 / 20261016-140631-full-k-and-reduced-sewing-restoration-workspace-.md #105

处置：supersession；provisional/open。原文 SHA256 `f2b60ae29e11b1cdbea6e24111cf6656cf54f2801993d2d6b4ee59883998c6e9`。

- [evidence] @run AlP original +Ey+Ez 54292full4096 vs54298reduced2176 on6bbe/fda741: commonJ/P0--16.48fs1649samples,F0--16.4fs165frames. ActualremoteINPUT differs onlysuffix/td_kpoint_symmetry (localpreparedreducedduration differed,notactualrun);STRU/KPT,field/A/source/binary/layoutmatch. NativeJ maxabsdifference xyz7.386e-18/1.869e-17/2.248e-17; Pmax8.424e-15C/m2; per-atom correctedFmax~1e-12eV/A atprintedresolution. No visible growth of paired errors; notfullplatform orDMK/rho validation. Reusedcanonicalfullraw/NPZ, collected13smallreducedfiles withsingle-readSHA, independentlyverifiedrawJ/P/F/nativeclocks andallstats; nointerpolation/smoothing/initialoffsetremoval. Evidence: analysis/full-field-subgroup/alp-full-reduced-20261021/{README.md,summary.json,check.py,plots}, data/alp-full-reduced-54292-54298-20261021/collection.json. No science/source/jobactions;1CPUlease881bd4fa releasedafterexit.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-58"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #58

处置：refinement；provisional/open。原文 SHA256 `860039747598219bae24f4ac8d5a92ce2037920a7b6f0bbf68c17dd8683172f8`。

- [repro] @run User authorized local MoS2 v6 effect check plus .10/.20-fs extrapolation. Launched one-attempt batch at data/rt-response-mos2-v6-first-order-20261019/: h005-h010/native-01 then h010-h020/native-01, each oneSCF/twoRT to12.2fs, groups sequential/max_concurrent2, producer2MPIx6OMP then branches2MPIx3OMP each, 12CPU/12GiB, 1800s pergroup/3600s total, no retries. Scientific settings match previous MoS2 except first-order and requested h; PBE/SG15/DZP53,K12,scf1e-10, same gap1.67/eta1e-4 field K.42323141856,t0 6.49917954,amplitude1e-5/yz_balanced. Late window11.7–12.2fs has6common samples for firstpair and3 for second. Additional fixed-field .20fs spectrum audit lambda9.745002498e-5<=eta1e-4, Nyquist10.339169eV; no fieldchange. Source e54cb23f clean local/unpushed, binarySHAe8e5408d56dec1303f1fba2f3500e15d553a23be2bfc7d6479898df74edbc0dc. Six exact --check-input passed and one finalpreflight batch noerrors; launcher-only review explained. WSLbatchpid13, CPUleased2964b90-5bc3-4139-b1aa-aa8ad0c4656a; no schedulerID, scientific acceptanceunassessed. Evidence: batch launch-receipt.json, perrun run-context.json, submissions/rt-response-mos2-v6-first-order-20261019/ and analysis/rt-response-solver/mos2-v6-first-order-20261019/final-review.json.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-59"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #59

处置：refinement；provisional/open。原文 SHA256 `2fef9867662c2b9b1648e611c6755a3e65daf830fb89a4c108fa83b643a9384e`。

- [evidence] @run First controller launch was refused before CPU reservation/producer creation: actual safe Windows commit headroom12760797184bytes was slightly below configured12GiB; owned_sessions empty/no SCF orRT. No scientific retry occurred. Fresh admission-02 prepared with11GiB cap (unchanged10.25GiB conservative estimate/private4GiB/wire128MiB) and same scientific INPUT choices; six exact check-input/final batch preflight passed again, launcher review recorded. Actual first SCF now running under WSLbatchpid64/controller66 at data/rt-response-mos2-v6-first-order-20261019/admission-02/h005-h010/native-01; secondgroup scheduled after success. Same12CPUlease, no scientific retries authorized. Evidence: original control/execution.json no_worker_snapshot_created; new admission-02/launch-receipt.json and perrun contexts. Updates: previous launch record was admission only, not active scientific propagation.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-60"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #60

处置：refinement；provisional/open。原文 SHA256 `1c53882487964f175845fc9403407ccf38ffb42de92ce879faa3f5691df0cd76`。

- [evidence] @run MoS2 v6 admission-02 .05/.10 completed to12.2fs with cleanup complete; wall1076.210s, peak sampled5.503GiB, trueK144to78. Mo plateau yy=-.861139577e (ptp.000239862), zz=-.036140610e (ptp.225777102); fit yy=-.861394251, zz=-.042418008. Fine/coarse GE means6.454918/4.991803 exceed old none4.475410/4.729508; no predictor speedup claim. Secondpair refused before reservation/SCF because Windows commit had not recovered (7.27GiB safe vs11GiB envelope); registry empty, no scientific retry. User explicitly requested continue and simultaneous firstpair analysis; admission-03 re-prepared same .10/.20 physics and11GiB, three exact check-input and final preflight reviewed, launched once after safe headroom recovered11.65GiB. Evidence: analysis/rt-response-solver/mos2-v6-first-order-20261019/admission-02/h005-h010/diagnostics.json, data/rt-response-mos2-v6-first-order-20261019/admission-03/launch-receipt.json. Same12CPUlease; source unchanged e54cb23f, exploratory/unassessed.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-61"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #61

处置：refinement；provisional/open。原文 SHA256 `2f0cce18d64b9b882d9858ec32af141d86ba9aaa6e1d997507e59c04be2ca88c`。

- [evidence] @run Completed authorized MoS2 v6 two-pair batch: firstpair admission-02 h005-h010 wall1076.210s; secondpair admission-03 h010-h020 wall474.530s; each1SCF/2RT to12.2fs, all4exit0/finalprintedDRHO<=1e-10, actualK144to78, clocks and selectedforce inventory verified, independent Richardson closure. Mo plateau yy=-.861139577/-.861060317e, zz=-.036140610/-.084583595e; matched11.8,12.0,12.2 yy diff5.397016e-5e but zz diff.047266297e. Finepair sixpoint z ptp.225777102e: threepoint decimation misses alternating oscillation, so z remains unreliable. Repeated independent .10 rawforce max y1.324527e-10 vs z5.445741e-7eV/A; no same-v6-none control, no unique attribution to first-order. All owned processes gone/SHM names gone/registry empty/input-assets-launcher-binary hashes unchanged; clean source e54cb23f still unpushed/remote-unverified. Peak sampled5.503/5.489GiB (watchdog-only, not hard peak). Lease d2964b90 released, shared registeredCPU0. Evidence: analysis/rt-response-solver/mos2-v6-first-order-20261019/README.md, comparison.json, closure.json, plateau-comparison.png, source-identity.json. Updates: prior active secondgroup state.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-70"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #70

处置：refinement；provisional/open。原文 SHA256 `3d0253518ae41737dd097095ef0e2113c42fea9856e48030dc6d0c94932580b9`。

- [repro] @run User requested parallel strategy and explicit serial-vs-parallel test for one-direction/two-step case. Launched one fresh local serial-layout MoS2 .10/.20 pair to12.2fs at data/rt-response-mos2-serial-benchmark-20261019/native-01 (WSLshellpid31,2026-10-19T04:37:32Z), same e54cb23f backendSHAe8e5408d56dec1303f1fba2f3500e15d553a23be2bfc7d6479898df74edbc0dc and exact physics/source/assets/field/sampling as completed v6parallel admission03. Only3INPUT suffixes differ; exact check-input and finalpreflight passed/reviewed launcher warnings. Producer/eachserialbranch2MPIx6OMP,max_concurrent1,total12CPU,7GiB (safeheadroom7.64GiB vsestimated5.25), oneSCF2RT once/no automatic retry. Existing parallel reference474.530s each2MPIx3OMP; old residentproducer serial timing is not a matched control. CPUlease52db55a0-0f00-4dbf-be50-960f0bb4ae93 active; no schedulerID, exploratory/unassessed. Evidence: submissions/rt-response-mos2-serial-benchmark-20261019/, run launch-receipt.json/run-context.json, analysis/rt-response-solver/parallel-strategy-20261019/final-review.json. Read-only audit confirms FIFO dynamic empty-slot refill already exists, OMP fixed perworker and no live expansion; later strategy should reorder pending only, no runtime change yet.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-71"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #71

处置：refinement；provisional/open。原文 SHA256 `08781744df8d1d115b4ef4d5ff760dda03926f93f8e5342f7cc4be51a3633ce2`。

- [evidence] @run Same-science single-direction .10/.20fs serial-vs-parallel MoS2 benchmark completed to12.2fs without retries. New serial2MPIx6OMP/max1 execute634.678226s (RTspan596.320; branches424.705/171.180s), existing parallel2MPIx3OMP/max2 execute474.530299s (RTspan435.393; branches435.393/206.153s): parallel saves25.23percent wall in this one fresh-vs-existing comparison, not an interleaved/repeated benchmark. Sampled PSS peaks serial2.995699/parallel5.488718GiB; admission caps7/11GiB not reached. Assigned RTslot occupancy99.927/73.674percent is resource accounting, not measured actual processCPUtime. GE perstep serial5.07377/3.34426 vsparallel4.91803/3.44262; observed layout ratios are not pureOMP strong scaling. Mo late yy serial-.8610534849 vsparallel-.8610603173 (delta+6.8324e-6e), zz-.06823649 vs-.08458360 remains untrusted. ActualK144to78, all electronicsteps/samplelists/hash/physicsidentity/plan/binary closure pass. Run-context/supervisor completed_unassessed, all nativeworkers/supervisor/SHM/internalregistry gone, CPUlease52db55a0 released and sharedregisteredCPU0. Sourcee54cb23f03600a339a48e0e839ee0e4bf8c0972b clean/unpushed/remoteunverified; no sourcechange/build/extra science. Evidence: analysis/rt-response-solver/parallel-strategy-20261019/README.md, comparison.json, layout-timeline.png, serial-report.json; native run-context. Updates: prior active serial-launch record.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-85"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #85

处置：supersession；provisional/open。原文 SHA256 `6f7f52ba7c570a30a733815e7c1d0e6dac79aa3609b8252008e0d6d4516f4a95`。

- [evidence] @run 用户随后澄清要在125主节点mu01直接短跑而非排队；已取消Slurm作业54308（PENDING，未分配节点），在mu01以模块abacus/3.9.0加载依赖、使用已有beta10二进制3e07db...c00fc，4MPIx5OMP运行MoS2 direct-01。预检通过；实际进入SCF/第1电子传播步GE1-GE3后300s超时exit124，无数学库加载错误或立即崩溃。144K/53基组导致单GE约73-78s；工程证据未作科学验收。原始日志data/rt-response-mos2-server-smoke-20261019/direct-01，记录analysis/rt-response-solver/materials-64core-20261019/README.md与submission-manifest.json。STRU已补m 0 0 0固定离子且轨道路径修正。

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-107"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #107

处置：refinement；provisional/open。原文 SHA256 `a8c6c6e3f0c256f34aa916064105574f0c0b63d3b6c596ef897e4b09da0e82b1`。

- [repro] @run job=54319; purpose=Nb2O5 half-trajectory BEC test,2directions x .05/.10fs; parameters=eta1e-4,E0=5e-5V/A,kspacing.1,first-order,SCF/TD1e-10,producer8MPIx8OMP andbranches8MPIx4OMP/max2,one64CPU node,end6.6fs with10samples/nativeWFC restart; dir=125:/public/home/hlx/zya/runs/rt-response-materials-half-20261019/Nb2O5/run. Evidence: submissions/rt-response-materials-half-20261019/submission-receipt.json.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-108"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #108

处置：refinement；provisional/open。原文 SHA256 `99dc2999f32eb3044b7717bc60ccbe4051fa7c9030a1e660eba455e21f4261b4`。

- [repro] @run job=54320; purpose=VInSeO half-trajectory BEC test,2directions x .05/.10fs; parameters=STRU_ION_D,kspacing.1,eta1e-4,E0=5e-5V/A,first-order,SCF/TD1e-10,producer4MPIx16OMP andbranches4MPIx8OMP/max2,one64CPU node,end6.1fs with10samples/nativeWFC restart; dir=125:/public/home/hlx/zya/runs/rt-response-materials-half-20261019/VInSeO/run. Evidence: submissions/rt-response-materials-half-20261019/submission-receipt.json.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-109"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #109

处置：refinement；provisional/open。原文 SHA256 `48db74642ab0ebff297d0be65daae533f0c43d7807147475cebaa0bdf67b1b0c`。

- [repro] @run job=54321; purpose=Ba2TiO4 half-trajectory BEC test,2directions x .05/.10fs; parameters=eta1e-4,E0=5e-5V/A,kspacing.1,first-order,SCF/TD1e-10,producer4MPIx16OMP andbranches4MPIx8OMP/max2,one64CPU node,end2.9fs with10samples/nativeWFC restart; dir=125:/public/home/hlx/zya/runs/rt-response-materials-half-20261019/Ba2TiO4/run. Evidence: submissions/rt-response-materials-half-20261019/submission-receipt.json.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-114"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #114

处置：refinement；provisional/open。原文 SHA256 `43dc909b840e2d73e1125695ec6221f54484a5b0dedcb6e9629a7b9d42410264`。

- [repro] @run job=728213.mu01; purpose=235 actual native-memory Si2 continuous0.4fs vs0.2+native-resume0.4fs smoke and timing; parameters=.05/.10fs,2MPIx5OMP branches/max2,producer2MPIx10OMP,20physical CPUs within40-slot gold6248/cu18 PBS allocation,16GiB scheduler memory,8GiB controller cap,no automatic retry; dir=235:/home/zya/data/rt-response-native-restart-smoke-20261019/native-235-9d50af5b-01. At submission followup Q, node taken by728212; showstart estimates about1h,not guaranteed. Evidence: analysis/rt-response-solver/235-20261019/smoke-queue.txt and README.md; six INPUT native parser checks pass, one project preflight only manually reviewed launcher items.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-116"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #116

处置：supersession；provisional/open。原文 SHA256 `842491eedd72aba96a670335315b87801e6fa1b630aa9a52c5a64565956b3c15`。

- [repro] @run 125 walltime correction: partition64core reports MaxTime=UNLIMITED. User requested no practical runtime cap, so queued jobs54319/54320/54321 were verified PENDING, cancelled before start, and replaced by54322/54323/54324. Scripts now use#SBATCH --time=UNLIMITED and prepared manifests recompute prepared_id with timeout_seconds=315360000; scientific inputs, binary, sampling, resources unchanged. Receipt: submissions/rt-response-materials-half-20261019/resubmission-receipt.json. Old scheduler identities retained as CANCELLED, no results.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-117"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #117

处置：supersession；provisional/open。原文 SHA256 `8d220c926fb1329fff4922cd0124a6ff114a8b0228dc5b332d05d1dc4c55d85a`。

- [repro] @run 235 Ba2TiO4 walltime correction: queued728215 was removed before start and resubmitted as728216.mu01. PBS has no Slurm-style UNLIMITED syntax accepted here, so run.pbs uses720:00:00 (30 days) and prepared timeout_seconds=315360000; binary/input/scientific parameters unchanged. 728214 short smoke remains a separate two-hour job on cu18. Receipt: analysis/rt-response-solver/235-20261019/submission-receipt.json.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-121"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #121

处置：refinement；provisional/open。原文 SHA256 `1fa7bad88d7c7b6afd9f20b2dfa98fec8092e3ef16dc9135a33382951189fef9`。

- [repro] @run job=728219.mu01; purpose=Ba2TiO4 same-physics startup repair onhealthy235cu20; parameters=4MPIx5OMP branches/max2,producer4x10,40cores,128GiB PBS,720h walltime/controller315360000s,.05/.10fs to2.9fs,10samples,first-order/eta1e-4/E0=5e-5 unchanged; dir=235:/home/zya/runs/rt-response-bati-235-20261019/run-cu20-02. Explicituser requestedfix; old728216 cancelledbeforeABACUS,firstcu20attempt728218 exited126beforeABACUS due missinglibltdl.so.7. Task-only/bin/sh startup avoidsConda hook; existing masterlibltdl copied intoisolatedcompat-libs, hashes recorded; no system/globalconfig modified.5INPUT parser/preflight passed,physicsdiff onlysuffix. Evidence: analysis/rt-response-solver/235-20261019/repair-submission-receipt.json,repair-review-cu20-02.json,compat-libs.sha256.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-125"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #125

处置：refinement；provisional/open。原文 SHA256 `643703ec3ddf966427c3e6753ea25e508693e480ebf07e4b39e685bca7e5b6aa`。

- [repro] @run job=728220.mu01; purpose=235 SIGBUS engineering stack capture after728219 import-stage failure; parameters=same Ba2TiO4 scientific inputs except suffix,same2branch concurrency/40CPU,unchanged9d50af5b8 nativebinary wrapped withGDB stoppingonSIGBUS/SIGSEGV orinitialobserve_endpoint beforeRT; dir=235:/home/zya/runs/rt-response-bati-235-20261019/run-cu20-debug-01. Evidence: analysis/rt-response-solver/235-20261019/728220-debug-review.json; submissions/rt-response-235-20261019/material/prepare_sigbus_probe.py. Noformalresult claimed;125jobsunchanged.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-126"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #126

处置：supersession；provisional/open。原文 SHA256 `0511626b47a7d5ef1d4aefaa8f6ba147427a1234f4898c833ae8820ed26a329d`。

- [repro] @run job=728221.mu01; purpose=corrected235 SIGBUS capture, samephysics/nativebinary/concurrency as728219; dir=235:/home/zya/runs/rt-response-bati-235-20261019/run-cu20-debug-02. Earlier728220 exitedbeforeSCF(~1s) because diagnosticwrapper parsedkey-valueworkerrequestasJSON; fixedparserandrechecked5inputs/preflight beforefreshcapture. Evidence: analysis/rt-response-solver/235-20261019/sigbus-location.md,728221-debug-review.json. Updates:728220 diagnostic attempt; scientificacceptance unassessed.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-128"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #128

处置：refinement；provisional/open。原文 SHA256 `bc34f15bb6d7624b97056d716c3673139e673dddc64455332b10cead6af1cf9f`。

- [repro] @run job=728223.mu01; purpose=SIGBUS capture on235cu13 after728222 cu18 sha256sumD/nfs_wait_killable(beforeSCF,canceled); parameters=same Ba2TiO4physics/4MPI/max2,nativebinary unchanged,28physicalCPU producer4x7OMP/branches4x3OMP,PBS112GiB/controller96GiB,diagnosticonlywalltime1h(RerunableFalse) tofitreservation; dir=235:/home/zya/runs/rt-response-bati-235-20261019/run-cu13-debug-04. Evidence: analysis/rt-response-solver/235-20261019/728223-debug-review.json,728222-cu18-nfs-block.txt,sigbus-location.md. Formalmaterialtimelimits/125files unchanged; SIGBUSnotyetlocated.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-130"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #130

处置：refinement；provisional/open。原文 SHA256 `661e8941e189f470a7376d8162d1ef645637d2e61d3541eeaf6359f8e993db86`。

- [repro] @run job=728224.mu01; purpose=235cu13 cached-mother SIGBUS import probe,noelectronicSCF,same9d50af5b8 binary/physics/4MPI,branches4x3OMP/max2; dir=235:/home/zya/runs/rt-response-bati-235-20261019/run-cu13-debug-05. All8ranks reachedinitialobserve_endpoint,140to84 and140to140 native import/checks passed(16each,maxDMKrelative3.83e-12,gate1e-8),noSIGBUS/SIGSEGV. elapsed212.0655s,controllerfailed/PBSexit1 expected GDBbreakpointquit;RTstepsNOTtested,scienceunassessed;cleanupcomplete.728223 earlierfullbranchquitafter30s prematurelyterminatedreducedvalidation;newbarrier waitsforbothbranchesorfault. Evidence: analysis/rt-response-solver/235-20261019/728224-diagnostic-summary.json,sigbus-location.md. Original728219 SIGBUS exactcauseunresolved,environment/nodeissues confirmed;125untouched.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-132"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #132

处置：refinement；provisional/open。原文 SHA256 `ef5556ccda24db63eea68d5985f30e02525cf1e8c7a03aeaaa98d8bf25a6d4d2`。

- [repro] @run job=728225.mu01; purpose=user explicitlyrequiresactualRTadvancementafterpriorimport-onlystop; parameters=originalBa2TiO4/x-yz/.05-.10fs/end2.9fs/10samples/nativefinalcheckpoint,4MPIx5OMP/branch/max2,40CPU128GiBcu20,96GiBcontroller,720h/RerunableFalse,9d50nativebinaryunchanged; reuse728223persistedmother(noSCF),GDBfault-only/noobserve_endpointbreakpoints; dir=235:/home/zya/runs/rt-response-bati-235-20261019/run-cu20-cached-rt-01. Evidence: analysis/rt-response-solver/235-20261019/728225-cached-rt-review.json; submissions/rt-response-235-20261019/material/prepare_cached_rt.py. cu20freshread-onlyhealthuptime44min/nativeSHAreadOK/memory186GiBfree;cu13only15minbackfillwindowcannotfitfulltrajectory. MustverifyactualRTGE/convergence/observables beforeclaimingrunning;leavecompleteagreedtrajectoryrunningnormally.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-134"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #134

处置：refinement；provisional/open。原文 SHA256 `139c7f9e17b36f2c6ad33387c59a71734c76d058fcb9f4ce774f56757f20beb1`。

- [repro] @run job=728226.mu01; purpose=fullactualRTsame728225aftercu20hardwarefailure; parameters=Ba2TiO4/x-yz/.05-.10/end2.9fs,4MPIx5OMP/max2,40physicalCPU/128GiBPBS/96GiBcontroller,720h/RerunableFalse,immutablecachedmother/noSCF,fault-onlyGDB(nointentionalbreakpoints),scienceunchanged; dir=235:/home/zya/runs/rt-response-bati-235-20261019/run-cu18-cached-rt-01. cu18NFSrecheckednowfullnativeSHA/capabilityOK/noolduserprocesses/129dayuptime;copyfailedcu20attemptpreserved. Evidence: analysis/rt-response-solver/235-20261019/728226-cached-rt-review.json. ContinueuntilactualelectronicGE/convergence/observablesverified,thenletfullrequestedtrajectorycontinue.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-136"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #136

处置：refinement；provisional/open。原文 SHA256 `967ce068631e6d0f1ec04aba47cc67a1ded0d65c9e1ebb77c0e4c608f8728541`。

- [repro] @run job=728227.mu01; purpose=actualcompleteBa2TiO4RTfromcachedmotherwithnode-localruntimeavoidingcu18NFS/cu20MCE; parameters=unchanged9d50native292cbfd7,4MPIx5OMP/max2/40CPU,96GiBcontroller128GiBPBS,.05-.10to2.9fs/10samples/finalcheckpoint,720h,nointentionalbreakpoints; dir=235:/tmp/zya-rt235-local-20261020-01/run mirroredviaSSHto/home/zya/runs/rt-response-bati-235-20261019/run-cu18-local-rt-01/run. Evidence: analysis/rt-response-solver/235-20261019/728227-submission-receipt.json,728227-node-local-review.json. Compute-nodeSHA/import/lddpassedalllocalpaths;bashrcrestoredbyteexact. NextverifyactualRTconvergencenotimportonly.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-145"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #145

处置：refinement；provisional/open。原文 SHA256 `4b14c421db4be9d052568ca23e3e1e304bf1575f390cfbdcc0ab0ffa8d98bbdd`。

- [repro] @run job=728228.mu01; purpose=authorized235Ba2TiO4reruncoarse.10directionsfirstthen.05withhardenedcontroller; parameters=same9d50nativeSHA292cbfd7/unchangedscience/sourceID/motherreusednoSCF,4MPIx5OMP/max2/40CPU96GiBbudget128GiBPBS,2.9fs/10samples/finalcheckpoint,720h,noautoretry; dir=235:/tmp/zya-rt235-local-20261020-01/run-coarse-first-02 mirrored/home/zya/runs/rt-response-bati-235-20261019/run-cu18-coarse-first-02/run. Client0a8ec13c0ea61d7c6a8689e7dd7a5e1515f3d74e pushedfullrefequal/clean,519tests passed. Final5parser+preflightready,nodeclienthashverified/relayready;rootCPUleasef93...released. Evidence: analysis/rt-response-solver/235-20261019/728228-submission-receipt.json,728228-review.json,728228-preflight.json;prepare_coarse_first.py/coarse_first_bridge.py. Old728227finecanonlybeexplicitcrossrunearlyanalysis commonpoints(xmissing2.9).

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-153"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #153

处置：refinement；provisional/open。原文 SHA256 `231dd32cdb113e7a57f3400c46d4053b190182f085520d522249bdb904db8c3b`。

- [evidence] @run 235728228failedagainonmemorymonitor179414after1576.237s,cleanupcomplete37.877GiBsampledRSS. Bothcoarse29steps/2.90fs/10forceframesconverged; xnativefooter1562s/4rankexitnormal, yzfooterabsentcleanup-15;bothfineunlaunched. Prior728227fine/sourceID+STRU+fieldmatch,INPUTonlydt/nstep/suffix;crossruncommon-timeRichardson+fixedt0linearreflectiondiagnosticmaxchangefromfine.392/.398e,noFDvalidation/fulltensor. Trialrestoredensityx2.182s/iter,acceptedrestore2.383s/step;differentdirectionsconcurrentnotcontrolledspeedtest. Evidence: analysis/rt-response-solver/235-20261019/728228-report.md,728228-analysis.json,728228-force-response.png;raw data/rt-response-bati-235-20261020/728228/final. Noresubmit. Updates:prior728228runningentry.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-161"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #161

处置：refinement；provisional/open。原文 SHA256 `db214ba700536e05f7a1f4421067719d0bf20f53f61cfb88f03567ff363e1bee`。

- [repro] @run Submitted authorized235728238.mu01 replacing failed728228, original4branches x/yz,.10then.05fs,to2.9fs/10samples/checkpoint,40CPU4MPI5OMPmax2,96GiB/PBS128GiB720h,noautoreties. Nativeab9d4 source/bin9c2117f6dfbf8f22bed6f346b2652214327efd169b585f9b88fc1579888b6eb8; controller5dbcbe068fe64429ac46a2883e53d31e73a84f2e fullSHA pushed+verified clean,538tests pass including realpthreadsharedmm/noearlylease. FreshnativeSCF required, noGDB, oldmother preserved;5nativeparser/preflightready,allnodeclient/input/asset/nativehasheschecked. dir=/home/zya/runs/rt-response-bati-235-20261019/run-opt12-03/run,node=/tmp/zya-rt235-local-20261020-01/run-opt12-03. Evidence: analysis/rt-response-solver/235-20261019/728238-submission-receipt.json,728238-run.md. Stateat submissionQ, scienceunassessed;continueverifyactualRT/coarse-to-fine/cleanup.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-162"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #162

处置：refinement；provisional/open。原文 SHA256 `fa9e02fa92c30186ca630b49032f259502166763aa22de10263ddda9f64f727f`。

- [evidence] @run 235728238newnativeSCFcompleted605s,producerexited/detached,bothtwo.10fsbranchespassedrealRTfirstGE(numericalresidual<1e-10),notmeremotherexport. Nativeimportactualx84/140Kactive,DMK3.87e-12/DMR1.53e-12;yz140/140identitymaperrors0. Controllerpropagating/noerrors,measurementcomplete,sampledpeak36.09GiB(notstrictpeak),two.05fspendingbycoarse-firstasplanned. Evidence: analysis/rt-response-solver/235-20261019/728238-first-rt.json,728238-submission-receipt.json. Stillmustverifycoarsetofinehandoffandfullfourcompletion/resourcecleanup;scienceunassessed.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-163"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #163

处置：conflict；provisional/open。原文 SHA256 `bc2db04770227ab91ca765d1eb41ec36ced2144aab6f026185e68e48f376e540`。

- [conflict] @run 235728238failedwithPBSshell127afterxcoarsenativecompleted1337s/2.9fs/10frames: frozenPython NumPy delayedMKLload fatal libmkl_intel_thread.so.2 undefined omp_get_num_procs duringfirstcollector. Loaderexitbypassesfinally; execution.jsonpropagatingisstale,notsuccess,RSSregressionnotreported. Yzlast2.6fs,fineunstarted. Raw87files41MBpreserved data/rt-response-bati-235-20261020/728238/final. Rootcontinuesauthorizedsamephysicsrepair;agentspreservingnewab9mother/isolatingPythonMKL/probingcollectorandaddingearlylinalgchildcheck. Noautomaticretry/newjobyet;donotforgecompletedstateortrim4branchmanifest. Evidence: analysis/rt-response-solver/235-20261019/728238-runtime-failure.md. Updates: prior728238propagatingentry.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-167"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #167

处置：refinement；provisional/open。原文 SHA256 `17db407722c0b8ad294f4c27529736cdd0a3f1dbdfe9a99c4d9108c3ffd9efbd`。

- [repro] @run job=235:728239.mu01; purpose=complete original4branch Ba2TiO4 opt1/2 retry after728238 NumPyloader127; parameters=sameab9native9c2117/samephysics/sampling2.9fs/.10first/.05,x+yz,40CPU4MPI5OMPmax2/128GiBPBS96GiBcontroller720h; clientc499 fullSHApublished/clean, GNU beforePython, cachedab9mother SHA4files verified/noSCF; dir=/home/zya/runs/rt-response-bati-235-20261019/run-opt12-04,node=/tmp/zya-rt235-local-20261020-01/run-opt12-04. FiveINPUTonlysuffixdiff/parser+preflightready/allnodehashes+mathcheck; startupprobeok, motherdetached andbothcoarsebrancheslaunched. Evidence: analysis/rt-response-solver/235-20261019/728239-submission-receipt.json; data/rt-response-bati-235-20261020/optimized-04/preparation. Scienceunassessed; mustverifyrealRT/all4completion/cleanup.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-170"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #170

处置：refinement；provisional/open。原文 SHA256 `0285873e4c173ebd73f101567cd1e855057a62970a427e7afcc34278e506c2a1`。

- [evidence] @run 728239bothcoarse29steps2.9fscompleted/collectedexit0,nativefooterx1336s/yz1560s. Immediatefinehandoff succeeded,latestfineyz1.50fs/x1.35fs,noerrors; sampledpeak36.176GiB,currentmeasurementcomplete/pendingprocessesempty (2historicalpendingevents). Stillnotwholebatchcomplete. Evidence: analysis/rt-response-solver/235-20261019/728239-latest.json; statusrawdata/rt-response-bati-235-20261020/728239/status.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-173"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #173

处置：refinement；provisional/open。原文 SHA256 `c407e639be6d6c65cfca47da278bcdacdde3312bf92b6e601d137d1563c06cbf`。

- [evidence] @run 235728239COMPLETE:4branchesnative0/controllersuccesscompleted_unassessed/PBS0/relaydone0,controller3535.748983s(58m55.75),PBS3557s(59m17); x.1native1336s/yz.1 1560s/x.05 1943s/yz.05 2195s. Fullanalyzerpasses29/58propsteps,residual<=1e-10,10force+10P/current30or59finite/allnativecheckpoints. Finalreadonlyresourceauditok:ownedSIDsempty/snapshotSHMabsent/CPUregistryempty/allocationsreleased. Exitgracehad4historicalpendingRSSsamplesnotfatal;finalmonitorstrictpeakunproven. Motherorigin728238native605s,notgeneratedcurrent;SCF+cachedcontroller4140.748983s(1h9m.75),explicitcrossjobcostsumexcludesfailedRTnotfreshend-to-end. Userrequiresmothercostalwaysrecorded. Evidence: analysis/rt-response-solver/235-20261019/{728239-analysis.md,728239-analysis.json,728239-final-resource-audit.json,728239-timing.json,728239-run.md};raw137files159703455B data/.../728239/final. SamebatchrotationA/Brecomputed728239-rotation-platform.*,nomorecrossnativepairneeded;FDscienceunassessed. AlllocalCPUleasesreleased. Updates:prior728239running;goalruntime/full4/cleanup/timingachieved.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-174"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #174

处置：refinement；provisional/open。原文 SHA256 `6e368db47d99eb5cbfd23a831f2ff54d26c6535aecd297ab39bc0540ce5a1a03`。

- [evidence] @run Userauthorizes125queuedcontrollerrepair:54322Nb2O5/54323VInSeO/54324Ba2TiO4allPENDINGbefore/after,noresubmit/cancel/prioritychange. Newpublishedc499sourcecleaninstalled125:/public/home/hlx/zya/opt/rt-response-9d50af5b/controller-source-c499;allPybytesGitblobverified. Existingruntimeenvatomicbackup+conditionalPYTHONPATHonlythese3SLURM_JOB_ID,otheridentitiesoldpackageunchanged. Eachidentitymathprobeok(defaultIntelmath;noGNUoverride),native9d50/bin4cd1526/scientificINPUT/prepared/sbatchSHAunchanged. Compute-nodevalidationnotyetpossiblequeued. Evidence: analysis/rt-response-solver/125-controller-repair-20261020/{README.md,installation-receipt.json,validation.json,post-upgrade-queue.json}.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-176"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #176

处置：refinement；provisional/open。原文 SHA256 `c7b4e3297ce1ebf1024dcb5cf9902e08a915579a5a5b884813e3f629164d25a1`。

- [repro] @run job=235:728255.mu01; purpose=userauthorizedrealplatformcontinuationforfinalmethod/FDcomparison; parameters=sameab9native9c2117/clientc499,all4x/yz .1/.05,from728239nativeWFC2.9fsto5.3fs,lateforce/Berry6points4.8..5.3fs,40CPU4MPI5OMPmax2/128GiB720h,noSCFrepeat; dir=/home/zya/runs/rt-response-bati-235-20261019/run-opt12-cont-01,node/tmp/zya-rt235-local-20261020-01/run-opt12-cont-01. 4INPUTonlyrestart/end/suffixchanged,nativecheckpointallhashvalidated,preflightready. Ordinary--check-inputfailednoRestart_mdknownmodegap:source read_set_globalv explicitly workerStructureSource::InputFilebypassesMDrestart,notnativeworkerfailure;nofakeMDfile/sciencechange. ActualresumedRTstillmustverify. SubmittedQthenqstatRcu18/0-39. Evidence: analysis/rt-response-solver/235-20261019/continuation-plateau-20261020/submission-receipt.json andpreparelogs; submissions/.../prepare_opt12_continuation.py.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-177"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #177

处置：refinement；provisional/open。原文 SHA256 `7b09df858d0a071c802cde72efe3f896a6cafbc53ab246c618e474721d7de34e`。

- [evidence] @run 728255realresumeverifiedbothcoarse reached3.1fs>parent2.9/GEfinal<1e-10,noerrors,notjustnativefileinit. Joiningforce maxabsdelta x6.92603e-8/y z1.64286e-7eV/A vsparent2.9 (about.00139/.00329e upondivisionE,notnegligiblevsmethoddifference);retainboundarywarmupuncertaintyforplatformmethodcomparison,donotquietlycorrectoffset. Nativecommon_layout_verifiedfalse/importcheckedfalseexpectedresumeevidencevsSHMimport;mustusecontinuationlayout/checkpointgates. Final4/latewindow/FDcomparisonstillpending,scienceunassessed. Evidence: analysis/rt-response-solver/235-20261019/continuation-plateau-20261020/{latest.json,first-join-check.jsonl}.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-181"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #181

处置：refinement；provisional/open。原文 SHA256 `ca5d564408a8e036ff7b63b4b5c5c5088c01d5fcebe1b30ad1bc2168014c8eb8`。

- [repro] @run job=235:728265.mu01;purpose=Nb2O5originalcenterprotocolon235;parameters=98atoms1666AO392bands36fullK,8MPI2OMPmax2/prod8x5/40CPUcu21,180GiBPBS160GiBcontroller,6.6fs/.05-.1coarsefirst10samples/checkpoint,ab9native9c2117/c499,noautoreties;dir=/home/zya/runs/rt-response-two-materials-235-20261020/Nb2O5-03,node/tmp/zya-rt235-nb2o5-20261020-03/run. SourceIDchangeshonestlyassetpathrebase,newf1d0b55c...,physicsIDequal12554322;5parser/preflightready,INPUTdiffonlysuffix/pseudo_dir/orbital_dir(allassetsSHAequal). FreshSCFrequired;Qverified. Evidence: analysis/rt-response-solver/two-materials-235-20261020/Nb2O5/submission-receipt.json. Old125queuedjobsuntouched.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-182"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #182

处置：refinement；provisional/open。原文 SHA256 `5177af0dc56d89acdf6fe9dce6c645d1ced0079df29886c87c4d7eca54bc21d8`。

- [repro] @run job=235:728266.mu01;purpose=VInSeOoriginalcenterprotocolon235;parameters=24atoms412AO106bands160fullK,4MPI5OMPmax2/prod4x10/40CPUcu22,180GiBPBS160GiBcontroller,6.1fs/.05-.1coarsefirst10samples/checkpoint,ab9native9c2117/c499;dir=/home/zya/runs/rt-response-two-materials-235-20261020/VInSeO-03,node/tmp/zya-rt235-vinseo-20261020-03/run. 5parser/preflightready,samescienceexceptassetrootrebase+suffix,physicsIDequal12554323/sourceIDnew. Freshnode-localpython/mpi/lib/assets+archivehashverifiedbeforeworker,avoidcu20MCE. Qverified. Evidence: analysis/rt-response-solver/two-materials-235-20261020/VInSeO/submission-receipt.json;submissions/rt-response-235-two-materials-20261020/{prepare.py,node_driver.py}. EarlierNb01/02preparedonlyfailedidentityguardsretained,noscience.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-183"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #183

处置：supersession；provisional/open。原文 SHA256 `4a9d08dbe7318d81bd3736fe225ba8f5905ef5e204414c9a2461ed8b8923bc17`。

- [repro] @run UserretargetsVInSeOto235cu18abouttofinishBa728255. Verified728266Q,preparedfreshVInSeO-04/cu18samephysics/resources/5parser0/preflightnoerrors/scriptSHA0cca03842f1419d0c37d5c1a0d3788192dd7b5f506a71dca8ca11efc3f1f3423;cancelled728266beforestart/submitted728267.mu01Qcu18. dir=/home/zya/runs/rt-response-two-materials-235-20261020/VInSeO-04,node/tmp/zya-rt235-vinseo-20261020-04/run. Nb728265cu21unchanged. Evidence: analysis/rt-response-solver/two-materials-235-20261020/VInSeO-cu18/submission-receipt.json. Newhelperprepare_cu18.pyexplicituserexceptiontocu18guard,cu20stillforbidden;oldruncache/parentuntouched. Supersedes:728266VInSeOcu22queuedidentity.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-184"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #184

处置：supersession；provisional/open。原文 SHA256 `b1647cebe8fc591a1be8f33836451b35353d56c59c673cb29a36b3e6dbfaac53`。

- [evidence] @run 235:728255 continuation completed all four branches to5.3fs, completed_unassessed/errors[]/cleanup complete/PBS0/relay0; incremental3121.75339s, no new SCF. Collected127files156702965B to data/rt-response-bati-235-20261020/728255/final. Guarded analyze_plateau.py --with-asr passed: actual late4.8–5.3fs h2 FD MAE .000731821e/max .002289838e versus frozen A .000966953/.00412364 and B0.1 .00113482/.00456556. A nearer actual than B0.1; Ti1xy actual .0302227703 vs FD .02873695, mismatch remains. No restart-offset correction; maximum restart force difference2.30657e-7eV/A and yz-fine late drift .00863523e limit interpretation. Evidence: analysis/rt-response-solver/235-20261019/continuation-plateau-20261020/{REPORT.md,plateau-comparison.json,all-components.csv}. V728267 verified R/cu18; no .02fs launched.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-191"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #191

处置：refinement；provisional/open。原文 SHA256 `3366a5d355b1b997eed94d83799addf6bd2179769368e513c5516af414fb4044`。

- [repro] @run job=235:728269.mu01;purpose=single additional Ba2TiO4 yz dt.12 half path/checkpoint to diagnose Ti xy cancellation;parameters=unchanged5e5V/m/K1.026468381386/t02.660420610597/first-order/1e-10/Berry2/nativeab9,25steps3.0fs,11native samples incl middle5at2.4–2.88,4MPI10OMP/max1/40CPUcu18/96GiBcontroller128GiBPBS720h;dir=/home/zya/runs/rt-response-bati-235-20261019/run-opt12-dt012-yz-02,node/tmp/zya-rt235-local-20261020-01/run-opt12-dt012-yz-02. SubmittedQ behind V728267, no other dt/direction launched, no newSCF (protected728238samewire). Publishedcontroller0017f851890d322be6925b673a87918cded36c26 sourceclean and nodeSHAchecked; transfer via gitbundle due oldGit shallow/worktree/SSHlimitations, GitHub fullref verified locally. Preflight2ready/parser2zero,stage4rankwireSHA/math/libverified. ScriptSHA50508f1bc1471245027f7fa2407e765797bfdacefd2686ce9dd5c62570796c1e; selectedINPUTd3568af2fb57c670b63e14680443b08240792fa13d09ced9fc6c738d8b839f87. Evidence: analysis/rt-response-solver/235-20261019/dt012-yz-half-20261020/{README.md,submission-receipt.json,node-local-verification.json}. Relay PID235980 starts master with same bounded namespace;01 onlypreparationfailedmissingAPIarg/noSCF/noRT/noqsub,preserved. Generic bridge staging allowlist now derives bound RUN/OVERLAY instead of hardcoded04; originalcopiesunaffected.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-192"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #192

处置：refinement；provisional/open。原文 SHA256 `dd2904762c8ab8a25914ad7f4b5be5e999bb7c3100e5b4da5894c7800cf02eb6`。

- [evidence] @run V728267 currentlypropagating .1 x/yz, noerrors; speed snapshot last10GEgroups x5.635s/iteration,18.032s summedGE/step;yz7.99844s/iteration,25.595s summedGE/step,3.2iterationsaverage; excludesforce/Berry/startup. MotherSCF835.49s. Observationssnapshotx2.2/yz2.3fs, finitekernelcounts96/160 vsfull160. ETA1.5–2.5h fromstart tentative, notwalltimeguarantee; node/masterclockskewabout16min means don'tsubtractcrosshosttimestamps. Evidence: two-materials-235-20261020/VInSeO-cu18/speed-20261020-1838.json. Usergivenexactx/yzstdout+running_mdpaths; .12queuedbranchhasnotstarted.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-193"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #193

处置：supersession；provisional/open。原文 SHA256 `179039b5b28ed197d343f947a8d60d766589a5ff71ba6d563bb0e8be97b8acce`。

- [repro] @run User asks move .12half path to28CPU; 235:728269 confirmedQ/cancelledbeforestart, replaced by728270.mu01 oncu03 gold5120. Nativeab9/controller0017 unchanged;4MPI7OMP/max1/28CPU/prod4x7/controller96GiB/PBS112GiB720h, same .12/25steps3fs/field5e5/K/t0/11samples/checkpoint/source_id/physics_id as02. dir=/home/zya/runs/rt-response-bati-235-20261019/run-opt12-dt012-yz-03,nodecu03:/tmp/zya-rt235-local-20261020-01/run-opt12-dt012-yz-03. FrozenPython/MPI/lib/template+4rank728238cachedmother bytecopiedcu18->cu03, originalsretained,4wireSHA/nodebinary/math/ldd+2actualcu03--check-input0/projectpreflight2ready. ScriptSHA88c8def0e0f5e56d972fab3ae1558cff35202941a564609caedc68489d32384d. LatestRcu03/0-27,producerexit0/snapshotdetached/errors[],only selectedyz/.12worker running initialization; no newSCF. Oldrelay235980ownsession stopped,newrelay18806ready. Evidence: analysis/rt-response-solver/235-20261019/dt012-yz-cu03-20261020/{README.md,submission-receipt.json,node-local-verification.json,node-input-checks.json,base-copy.json};helpers prepare_dt012_single.py nowexplicitnode/label options,dt012_cu03_bridge.py,copy_dt012_base_cu03.py. Supersedes:728269 queuedcu18 identity.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-194"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #194

处置：refinement；provisional/open。原文 SHA256 `aee8fa6aeb4f17d508db2931803b2f920e804e39ea2f7e97af5692600944dcb1`。

- [evidence] @run VInSeO728267 remainsunchanged/propagating. Recent15complete .10electronsteps: xcounts[4,3,4,4,3,4,3,4,3,4,4,4,4,4,4],mean3.733,GEmean5.643s;yz[4,3,4,3,4,4,3,4,3,4,3,4,4,3,4],mean3.600,GEmean7.969s. Evolve markers49/47; slightincreasefromearly3.2, no runawayiteration tail observed; first-order+1e-10 retained. Countsalone don'tidentifycause or justify looseningthreshold.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-195"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #195

处置：refinement；provisional/open。原文 SHA256 `8e32bf7dfbaf8d40a7e51e6b6ec72fbbc99f4d69493e9c95e626c0c3c2ea9902`。

- [evidence] @run 728270 cu03 native startup prints140K/4processes/7threads=28 and td_dt=.12; INIT SCF63.354s is initialization marker, not new mother-SCF. Actual stdout reached STEP OF ELECTRON EVOLVE:2 aftercachedproducerexit0; controllerpropagating/errors[], no startup crash observed. Do not infer full-trajectory accuracy or final completion. cu03logpath documentedin newREADME; bashrc guard restored exact b47596b8... afterstagingandread-onlycheck.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-196"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #196

处置：refinement；provisional/open。原文 SHA256 `f8fe30159cfe2c374b95205794f3e806e3de393ffb8d0bb3a85991076ce77a65`。

- [evidence] @run VInSeO 235:728267 completed all four x/yz .05/.10fs branches (execution completed_unassessed/errors empty). Offline postprocess_vinseo.py using quarter-aware client reconstructs 24 atom BEC via Pm basis and initial-baseline h2 trajectory/field regression: FD MAE .002013754e/RMSE .004117009e/max .025459398e at V1/V2 yy (10.080381688 vs10.05492229e,.253203%). No ASR; RT max atom-sum residual .0174954e, FD2e-8e. Controller elapsed6787.202s includes mother; mother835.49s separately, branch elapsed sum11708.951s is not wall time. This processor does NOT implement center reflection; do not label this result a reflected-platform estimator. Evidence: analysis/rt-response-solver/two-materials-235-20261020/VInSeO-cu18/{REPORT.md,vinseo-postprocess.json,postprocess_vinseo.py}; raw mirror data/rt-response-two-materials-235-20261020/VInSeO-04/run.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-198"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #198

处置：refinement；provisional/open。原文 SHA256 `968a59788ef2d7ca364a2c2fa07125c7740313c543390912c318c0cdd66a904a`。

- [evidence] @run Read-only verified 235:728270.mu01 .12fs yz diagnostic completed_unassessed/errors[]/cleanup complete; branch completed/exit0,25steps3fs,branch2370.921758s/controller2373.911288s. No new .12 run or science acceptance. Evidence: canonical run-opt12-dt012-yz-03/run/control/execution.json; submissions/rt-response-e1e6-235-20261020/README.md.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-199"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #199

处置：refinement；provisional/open。原文 SHA256 `6379958b6776578a047afa0ebf2d02c1661856de0ee03607a19a3635bc8dba29`。

- [repro] @run job=235:728294.mu01; purpose=VInSeO doubled-field BEC control; parameters=E1e6V/m/.05-.10fs/x+yz/6.1fs/original10samplewindows+checkpoint,4MPI5OMP max2/prod4MPI10OMP/cu14 40CPU/PBS180GiB; dir=/home/zya/runs/rt-response-e1e6-235-20261020/VInSeO/run. NewSCF then four RT branches, unchanged native ab9 / published controller0017. All5native INPUT checks0, preflight noerrors(workdir reviewed), final diff only amplitude x2 plus suffix/assets relocation. Live PBS R/cu14 confirmed. Evidence: submissions/rt-response-e1e6-235-20261020/VInSeO/submission-receipt.json.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-200"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #200

处置：refinement；provisional/open。原文 SHA256 `52955b2bb3ad89659279cd86957b7f731254129864c109defef2db0eec3a8e58`。

- [repro] @run job=235:728295.mu01; purpose=Ba2TiO4 doubled-field BEC control; parameters=E1e6V/m/.05-.10fs/x+yz/2.9fs/original10samplewindows+checkpoint,4MPI5OMP max2/prod4MPI10OMP/cu16 40CPU/PBS180GiB; dir=/home/zya/runs/rt-response-e1e6-235-20261020/Ba2TiO4/run. NewSCF then four RT branches; same native ab9/client0017 and checks as V control. Live PBS R/cu16 confirmed. No existing jobs cancelled or changed. Evidence: submissions/rt-response-e1e6-235-20261020/Ba2TiO4/submission-receipt.json.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-201"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #201

处置：supersession；provisional/open。原文 SHA256 `5bb6597c5502f60bf01d4ab66db6fac99b6436733d23734f7eabb1d4270fd97e`。

- [repro] @run VInSeO E1e6 attempt728294 exited before producer start (no SCF/RT): memory-envelope160GiB exceeds Linux available after reserve145.5GiB; registry was not allocated, cleanupcomplete. No evidence of other response-controller conflict; generic error wording. User-authorized submission repaired in fresh VInSeO-02 with memory96GiB only (configuredpeak50GiB), no INPUT science change; new235:728296.mu01 R/cu14, node hash/math verification passed, mother initialization log present/errors[]. Ba728295 R/cu16 observed SCF GE8/errors[]. Source/native/client unchanged. Evidence: submissions/rt-response-e1e6-235-20261020/{README.md,VInSeO-02/submission-receipt.json}. Supersedes:728294 active-run identity above.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-204"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #204

处置：refinement；provisional/open。原文 SHA256 `9d8b5aacb93fcc29afb602df073c897e6d99da1455a739c6da50e0f7113ff8c2`。

- [repro] @run job=235:728297.mu01; purpose=authorized VInSeO yz h2/TD-threshold diagnosis; parameters=E5e5V/m,dt012 .12fs TD1e-10 to6.12fs then tight .05/.10fs TD1e-11 to6.1fs, scf_thr1e-10 unchanged,cu17 40CPU onePBS/180GiB,controller96GiB,first-order/Berry2/checkpoint; dir=/home/zya/runs/rt-response-vinseo-yz-diagnostics-235-20261020/{dt012,tight}/run. Only3yz branches selected via explicit --branch-id; staged x/.06 not authorized or executed. Two fresh SCF mothers because oldV completewire not retained; no existing runs changed. FiveINPUTnativeparser0/finalpreflightnoerrors; exact threshold overrides/inputhash/prepared_id bound in receipts. Publishedab9/0017 and native9c2117 unchanged. R/cu17 verified,dt012startup2613fileshashchecked/starting/errors[]/motherinitpresent,tightnotstarted. Evidence: submissions/rt-response-vinseo-yz-diagnostics-235-20261020/{README.md,submission-receipt.json,final-preflight.json}.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-207"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #207

处置：refinement；provisional/open。原文 SHA256 `e3aadc38ae51d3bc13dabb1d91afae74f2edb8f2b1425735df458e2acc1da280`。

- [evidence] @run Live20261021: Ba2TiO4 E1e6 235:728295 C, all4branches completed/exit0 to2.9fs,producer0/PBS0/cleanupcomplete/errors[],controller4447.011664s (~1h14m07s),mothernative605s. No scientific postprocess/acceptance yet. VInSeO E1e6 728296 stillpropagating .05fine afterboth.10complete;latestnative x1.85/yz2.55fs (snapshotonly). Evidence: analysis/rt-response-solver/status-20261021-completed-bati-vinseo012.json; canonical E1e6 Ba2TiO4/run/control/execution.json.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-208"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #208

处置：refinement；provisional/open。原文 SHA256 `3ec1594a9a44a44caa5baf5bbbd535828cf5818822e169d2ecede868470dfb40`。

- [evidence] @run 728297 dt012 phase VInSeO yz .12 completed51steps6.12fs,branchexit0/elapsed2005.406915s,controller2842.617898s/PBSchild0/cleanupcomplete/errors[]. Tightphase nowmotherSCF GE4,RTnotstarted,wrapperPBSstillR/cu17. No new jobs submitted. Evidence: analysis/rt-response-solver/status-20261021-completed-bati-vinseo012.json; canonical yzdiagnostics/dt012/run/control/execution.json.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-214"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #214

处置：supersession；provisional/open。原文 SHA256 `229a8d067fd86f5b76333c4d93b91851fed595663ce14c994377734c7a952116`。

- [repro] @run User-authorized VInSeO continuation submitted235:728315.mu01 (e1e6,4branches,cu14) and728316.mu01 (originalfield yz .12,1branch,cu17); continue native checkpoint6.1/6.12->12fs,no repeatedSCF,late11.5-12fs(6points pair/5points .12),same nativeab9/9c2117,parentfrozenclient,40CPU/PBS180GiB/noexplicitwalltime/controller96GiB. ActualINPUT diff onlyrestart/suffix/end controls; projectpreflight noerrors,launcherreviewmanualresolved; ordinaryMDparser missingRestart_md expected fixed-ionInputFile worker boundary. dir=/home/zya/runs/rt-response-vinseo-full-235-20261021/{e1e6,dt012};nodeparentstage/full-20261021-01. Original728267/cu18 preparation timedoutreadingcheckpoint, notsubmitted/notrerun. Evidence: samecanonical/submission-receipt.json;submissions/rt-response-vinseo-full-235-20261021/{node_continuation.py,e1e6/final-review.json,dt012/final-review.json}. Supersedes: above nojobs/networkblocked state for these2cases.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-215"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #215

处置：supersession；provisional/open。原文 SHA256 `dc25ff0623ec8bc1a3001680d1737e60f3c4ff4f279923c01fec2246d89b6618`。

- [repro] @run VInSeO originalfield continuation also submitted235:728317.mu01 (4branches,cu18); same12fs/late11.5-12/samescience/noSCF as728315. Original prepareSSHtimeout left completed node-side preparation, reviewed same artifacts rather than duplicate or rerun. All9finalINPUT reviewed; local mirrored submission receipts/scripts/INPUTs/preflight under submissions/rt-response-vinseo-full-235-20261021/{original,e1e6,dt012}. Latest728317Q,728315Q;728316R/cu17 controllerpropagating/errors[],nativeheader53 beyondparent51 proves actual continuation notjustinit. Queue script no explicitwalltime. Exactfreezeab9+9c2117 unchanged. UserVPN restored; no other jobs cancelled/modified. Evidence: samecase/submission-receipt.json and README.md. Supersedes: previous original notsubmitted andnetworkblocked state.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-221"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #221

处置：refinement；provisional/open。原文 SHA256 `eb8daa0d56fa3a6835b2e3ec56e97995a37434cfb0039b17ffbecfb9a8023850`。

- [repro] @run job=local:no-scheduler; purpose=user-authorized first-order/second-order x TD1e-10/1e-11 convergence comparison; parameters=MoS2 DZP53, Gamma4x4x1,Ex5e5V/m,dt.10,70RTsteps to7fs,2MPIx3OMP serial,each identical atomic SCF1e-10 (not shared snapshot),same published nativeab9/binary23afe248afff840d3a845baab66cbc8de1c08b321830cea576fc8784be1ac61d; dir=data/rt-charge-predictor-mos2-20261021. All4exit0,no retry,6CPUlease d15907b7-c3ba-424c-910c-18bf8b466146 released after verified exit. Final preflight4ready/native parser success; pinned check-input exits before MPI_Finalize so mpirun1 documented rather than claiming normal check exit0. Full INPUT hashes/case timings in execution.json; PP/orb hashes in identity.json. Evidence: submissions/rt-charge-predictor-mos2-20261021/{README.md,batch.json,preflight-final.json,native-input-review.json}.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-223"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #223

处置：refinement；provisional/open。原文 SHA256 `bf6a50be12adc437e63bb9925deb15204051098dc44b89dabb30cb345191a384`。

- [repro] @run job=local:no-scheduler; purpose=user-authorized multi-material half-strength prediction screening; parameters=MoS2/Si2/AlAs,second-order/first-order-half/first-order xTD1e-10/1e-11,18cases,dt.1,to2fs,Ex5e5V/m,rate1,t01.5,SCF1e-11,2MPIx3OMP serial; dir=data/rt-charge-damped-materials-20261021. Native source7ad4db84f701f3797e1e9a1dac2186aa3977439b pushed/refmatched/clean,explicit experimental chg_extrap=first-order-half,ordinary launch only,no default/restart-contract changes. New CE history test and existing CE suite pass;18nativeparseraccepted/projectpreflightready. Binary52cb2297614aacd62eef102c479deb296e7793b0753385d54cc56989dd2136b5. CPUlease6e8579b6-0713-4963-8c9f-732fb01c1905 active. Started serial local batch; no results yet. Evidence: submissions/rt-charge-damped-materials-20261021/{batch.json,binary-identity.json,preflight-final.json,native-input-checks.json}; analysis/rt-response-solver/charge-damped-materials-20261021/analyze.py.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-226"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #226

处置：refinement；provisional/open。原文 SHA256 `2263019f8e31a4e471319f7fbacb6043e7489c921b94e99b6a3f8f35ac030d10`。

- [evidence] @run Damped screening now complete: all18 accepted conditions exit0 with20RTsteps and final printedDRHO meeting selectedTDthreshold; finalINPUT hashes reverified. Original12MoS2/Si2 plus6AlAs execution-resume.json; interruptedAlAs retry02 preserved and sameINPUT retry03 completed, no other successful trajectory rerun. Successful wall sum1621.34s(27.02min), excludes compile/preflight/failed/interrupted attempts/waiting. All ABACUS/MPI/runner processes confirmed gone;6CPUlease6e8579b6-0713-4963-8c9f-732fb01c1905 released, registryempty. Evidence: analysis/rt-response-solver/charge-damped-materials-20261021/REPORT.md; data/rt-charge-damped-materials-20261021/{execution.json,execution-resume.json}. Updates: interrupted batch open record above.

<a id="20261018-201131-rt-response-solver-source-and-memory-backend-aud-230"></a>
## E01 / 20261018-201131-rt-response-solver-source-and-memory-backend-aud.md #230

处置：refinement；provisional/open。原文 SHA256 `fae74ae2cebb8071a2f685e5dd45e7fb15ee25a71e795ac7dd052a13641aab2e`。

- [evidence] @run Read-only125 check54322Nb2O5/54323VInSeO/54324Ba2TiO4: allCOMPLETED0:0; controllercompleted_unassessed/errorsnone/cleanupcomplete;12branchesexit0/end6.6,6.1,2.9fs respectively,observationsvalidated/nativeWFCrestartmarkerspresent. Collected141files70.8MB into data/rt-response-materials-half-20261019/125-completed withSHAinventory; no remote mutation. Walls14470.246/7840.231/4783.913s;mothernativeTOTAL2055/1595/1112s includes initialization/SCF/export/exit. Evidence: analysis/linear-response-convergence/bec-materials/REPORT.md.

<a id="20261019-184621-125-native-continuation-build-and-bounded-si2-re-3"></a>
## E01 / 20261019-184621-125-native-continuation-build-and-bounded-si2-re.md #3

处置：new；provisional/open。原文 SHA256 `126b8e45c6fc8e352c9f3e7f1e16244ae4dfddda40f7aff351d8705fb011e546`。

- [repro] @run One newly authorized125 main-node Si2 PBE Gamma2 restart smoke (no scheduler ID/no retries) completed continuous0.4fs, first0.2fs+native save, resumed to0.4fs for h=.05/.10fs, native field subgroup8-to4. Producer2MPIx10OMP then two branches each2MPIx5OMP; whole budget20CPU/8GiB, per-phase timeout600s. Only science-input change from parent's Si2 template was ks_solver=scalapack_gvx togenelpa; resource paths updated. Segments exited0 and cleaned, continuation SCF0/no producer, common clocks/E/A exactly equal. Force-response differences6.342325954e-10/6.743449990e-11eV/A; raw P differences7.689848758e-12/3.561595463e-13C/m2. Canonical raw /public/home/hlx/zya/data/rt-response-native-restart-smoke-20261019/native-125-9d50af5b-01; controller times16.930/14.531/8.688s. Evidence: analysis/rt-response-solver/native-continuation-20261019/server-smoke-comparison.json. This verifies short native continuation engineering with production mathematical libraries; material BEC/accuracy acceptance remains unassessed. No material jobs or sbatch calls were made by this subtask; root owns final material preflight/submission.

<a id="20261020-231311-mos2-frozen-state-exx-image-boundary-diagnostic-2"></a>
## R02 / 20261020-231311-mos2-frozen-state-exx-image-boundary-diagnostic.md #2

处置：new；provisional/open。原文 SHA256 `e9c6024824467a343143901b26467c5727f4737894923d89217c912473dfa020`。

- [repro] @run job=728268.mu01; purpose=single frozen-state first-EXX matrix dump for RI image-boundary A/B comparison; parameters=144 k points, A_right=(0,-0.08330838227607572,0) a.u., B image period 21x21x1 over physical mesh 12x12x1; dir=/home/zya/work/ri_frozen_diag_20261020/run_B2. Evidence: job-Bonly.meta and frozen-exx-matrix-diagnostic-20261020.md.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-4"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #4

处置：new；provisional/open。原文 SHA256 `ca648a7389b609192ac0b2e1f9ce7c0c57b791a479f6a996545155b84f4eca13`。

- [repro] @run User authorized matched DZP dt extension:125jobs54409/54410/54411 atdt.02fs and54412/54413/54414 atdt.05fs,eachhalf/one/two signed peaks .05/.10/.20V/A,12trajectories total. All SCF/TD1e-10,order2,gdir0,K16^3,8.7fs,originalfield/STRU/146AO retained; old.02fs/1e-7singleampnotreused. Exactcompleted.01backend/controller607babec6/cb180310ef reused; serverclean,hashchecked,607ancestoroflocallyverifiedGitHubbd4299d. Six64coreexclusive10dayallocations,no dependencies/extramemorycaps; mother2x32,concurrent±branches2x16each. Forceevery.1fs/denseJPnewdt; checkpoint500+final means onlyfinalbefore435/174steps. Final18nativeparser/projectpreflightready,bash-n/sbatch-test-onlypassed; testonly54403-08notjobs. dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-dzp-dt002-dt005-20261023/{dt002,dt005}_{half,one,two}. Evidence:submissions/linbo3-dzp-dt002-dt005-20261023/{README.md,preparation-receipt.json,submission-receipt.json,preflight-result.json}. No previousjobs/source/outputsmodified; scientificacceptanceunassessed.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-12"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #12

处置：new；provisional/open。原文 SHA256 `92ae52507ab44cc2d49298ca3e9f988912d369214af9af33ff8e72156122a473`。

- [repro] @run job=54399 on125; purpose=replacementLiNbO3TZDP+/-Ezpair aftercovariancefix; parameters=PBEsolDojo244AO,Gamma16^3/kspacing.05,dt.01fs/8.7fs,Ez+/-.1V/A,SCF/TD1e-10,order2,gdir0,reduced,fixedframe,force.1fs/denseJP,checkpoint500+final. One sharednative mother8MPIx3OMP andtwo concurrentbranches8MPIx1OMP,24CPU,2daywalltime; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-tzdp-covariance-fixed-20261023/signed. Final3casepreflightready/nativeparsers/hash/manualchecks passed. Source224103ed0,binaryaec5a15f8. ActualschedulerRUNNING by19:32CST; test-onlyID54398 was NOT a submittedjob. Evidence:submissions/linbo3-covariance-fix-20261023/signed-54399/submission-receipt.json andpreflight-result.json. Goalstillactive: need bothsignsimport+multipleRTsteps,not merelyrunningSCF.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-14"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #14

处置：new；provisional/open。原文 SHA256 `bfd26974dde6dc407fb739bee0cfbdd33ce69857420a3e40f8e237aecff60199`。

- [repro] @run job=728537.mu01 on235; purpose=independent negative replacement for54399OOM; parameters=sameLiNbO3TZDP244AO,Gamma16^3,dt.01fs/8.7fs,Ez-.1V/A,SCF/TD1e-10,order2,gdir0,reduced,force.1fs/denseJP,checkpoint500+final; layout8MPIx5OMP,cu18all40cores,48h,noextra memorylimit; dir=/home/zya/runs/linbo3-tzdp-negative-fixed-20261023/negative. Submittedonce and verifiedRUNNINGcu18/0-39 at20:48CST. Same exact125publishedbinary transferred,SHAaec5a15f8,capabilities224103ed0,lddallresolved usingexisting235 runtime; sourcearchive224103ed0 deployed forcontroller,not a formalGitcheckout. All6PP/orbitalhashesmatch125,2nativeparser/preflightcasesready. Evidence:submissions/linbo3-covariance-fix-20261023/negative-728537/{submission-receipt.json,preflight-result.json},prepare_negative235.py,submit_negative235.py. Freshmotherrequired; positive54399untouched. Next verifynegativeSCF/import andsustainedRTbothsigns. Goalactive.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-15"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #15

处置：new；provisional/open。原文 SHA256 `4e844b8eb6ed7660c2138769960920d892cae889c0777210b68228e11acb6cf3`。

- [repro] @run 728537 remained R but cput0/mem3MB/noexecution.json/noproducerlogs; SSHcu18 authenticated andacceptedexec butcommanddidnotfinish within10s. Userbashrc unconditionally sourcesoneAPIandcondahook, plausible startupdelay, not confirmedrootcause. Replaced only unstartedbatch after verifyingcput0/noexecution; preserved shell-start-728537 receipts. Newjob728538.mu01 is RUNNINGcu18/0-39 at20:52CST, same40cores8MPIx5OMP andsamepreparedscience; PBSshell/bin/sh and explicit existingruntimeenv instead of/bin/bash,rerun=n. Twofreshpreflightcasesready inpreflight-shell-result.json. Firstretryhelper stopped atoutput-exists beforeqdel; finish_shell_retry235.py completedqdel/qsubonce. Needverifyrealproducerlaunch; newjobR alone notacceptance. Positive54399 advancedthroughstep6/.06fs. Goalactive.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-17"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #17

处置：supersession；provisional/open。原文 SHA256 `4ba1fd48ddb46c3c1a683d7afa9de9215a1441c5bb67cd3056a58c27bf08a6ce`。

- [repro] @run job=728539.mu01 replacesunstarted728538,verifiedRUNNINGcu16/0-39 at20:56CST andactualnativeproducerstarted: plane-wave,charge,potentials logsnormal,8MPIx5OMP. Same science,source224103ed0,binaryaec5a15f8,negativeEz-.1V/A,10daywalltime,noextralimits. dir=/home/zya/runs/linbo3-tzdp-negative-fixed-20261023/negative. Retainednode-start-728538 receipts,2freshpreflightcasesready; retry_cu16.py verifiescput0/noexecution beforecancelandreplacessubmissiononce. Currentlocalreceiptnegative-728537/current-728539-receipt.json; preflight-cu16-result.json. inspect_signed.py nowalsoreportsall_requested_startups_verified forsinglebranchrun; both_startups_verified stillrequires2. Goalactive,waitthisliveSCFthenchecknegativeimportandRT; positive54399runningthroughatleaststep7/.07fs.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-18"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #18

处置：new；provisional/open。原文 SHA256 `77b36b89616dcb81ea2c51b267b0b2c8c4ab213808c5111e423ef17c7aed32aa`。

- [repro] @run User explicitly requested whole node despitequeue. Submittedpositive replacement54402 on125,exclusive64CPU,8MPIx8OMP forbothmother/branch,10daywalltime; samepublished224103ed0/aec5a15f8 andscience/sampling. dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-tzdp-positive-wholenode-20261023/signed. Twofinalpreflightcasesready/nativeparser/manualscriptchecks passed. Test-only54401 NOTsubmitted; actual54402PENDING. ForecastOct27 15:14:45 is schedulerestimateonly. Originalpositive54399retainedrunningduringqueue; replaceitafternewjobactuallystartsandvalidates,doNOTleavebothlongtrajectoriesduplicatingunnecessarily. Negative728539cu16unchanged. Evidence:submissions/linbo3-covariance-fix-20261023/positive-wholenode-54402/submission-receipt.json;prepare_signed.py --sign positive --exclusive --cpu-budget64 --mother-omp8 --branch-omp8. Goalactive,nowoweswhole-nodepositiveactualRTaswellasnegativeRT.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-23"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #23

处置：new；provisional/open。原文 SHA256 `a01ca2d9851a11fc30ebd2ea287053bc7eaec2bbbbdddf3c3cd00183d4270209`。

- [repro] @run 125whole-node54392andoldnegative54384verifiedPENDINGthenCANCELLEDwithgoalrepairauthorization;newdiagnostic54394 uses8MPIx3OMP/24CPU,unchangedscientificINPUT/STRU,kspacing,order2/dt.01/scf1e-10;dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-covariance-diagnostic-24core-20261023/p010. Preflight2ready,checksandreceiptpreserved;1hourwalltimeamendment(backfill)afterinitial2hscript. RUNNINGcu06by18:35CST,producerINITSCF110.46s,firstiterationstarted. DoNOTmarkgoalcompleteuntiloperatorsvalidated/fixedandRTactuallyadvances;negativeproductionreplacementstillowed. Evidence:submissions/linbo3-covariance-fix-20261023/attempt-24core/submission-receipt.json andprepare_24core.py.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-25"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #25

处置：new；provisional/open。原文 SHA256 `9b6dc51fa921664668866b930501f440160d13e8547f1e1d7712d59a48d8b822`。

- [repro] @run User authorized immediate repair after54380diagnosis. Published diagnosticcommitdbec4008e27cd0bb7dc839f9b1e026cd44b5121e oncodex/linbo3-covariance-fix-20261023;GitHubrefverified,local/serverclean; adds5numericH/Sresiduals andfirstfailingkroute/optoexception,retains1e-8gate. Build54390pendingPriority cancelled;125masterbuildexit0,3/3nativeCTestspass. Binaryc52f0fa6bee3928037377a8c8b8ac272da02233246cc93c27c3f37b6931b883c. Freshpositive diagnosticretry54392 on125,dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-covariance-diagnostic-20261023/p010; sameTZDP244AO,K16cubed,+Ez.1,dt.01,SCF/TD1e-10,order2,reduced8x8. Nativepreflight2ready; scientificINPUTunchangedexceptsuffix/resourcepath,STRUidentical. Postsubmitwalltimeamendedto1hourforboundedinitdiagnosis/backfill;prepared8.7fshorizonretained,notfullproductioncompletionpromise. Latest18:28CSTPENDING. ActualTZDPresidual/rootcauseandblockingfixremainOPEN. Old54384/otherjobsuntouched. Evidence:submissions/linbo3-covariance-fix-20261023/{README.md,submission-receipt.json,prepare_diagnostic.py}. Updates:priorno-repair-authorizedstate.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-27"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #27

处置：new；provisional/open。原文 SHA256 `89205cb6a27da2bd7d026eeee3f888fc2105eaffa528f966ed2d57420988a906`。

- [evidence] @run Live125read-only2026-10-23~18:00CST:DZP54370/54371/54372 schedulerCOMPLETED0:0; each force010/execution-result.json statecompleted_unassessed/errors[],both signed branches completedexit0 and871observations endpoints0-8.70fs. Six trajectories±.05/.10/.20V/A complete,not yet scientificchi acceptance. TZDPAlP54381/AlAs54382 RUNNING,branchobservations last.82/33.1fs and.32/34.8fs; logs continueSCFconverged, no schedulerstderr. Evidence: original verifiedreceipt roots under125Systematic_RT_systematic-test/linbo3-occupation-fixed-20261022/{half,one,two}/force010 andalp-alas-tzdp-reduced-20261022/{AlP_p1E,AlAs_p1E}.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-30"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #30

处置：new；provisional/open。原文 SHA256 `248683c8c8557d2219aa442548a9584923bb99af995e1b042538a50a24031971`。

- [repro] @run job=54380 on125; purpose=one additional LiNbO3 TZDP positive-z reduced basis check; parameters=+0.1V/angstrom,244AO,O9/Li10/Nb9au,K16^3,predicted816,dt.01fs/8.7fs,SCF/TD1e-10,order2/gdir0,8MPIx8OMP for mother/one branch,force.10fs,J/P.01fs,native checkpoint500+final; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-tzdp-reduced-20261022/p010. Existing607babec6/cb180310ef source/binary reused, new TZDP mother SCF required, no re-relax/zero/negative addition. Native checks2/2,bash,preflight,test-only passed; PENDING at2026-10-22T15:51:41Z. Evidence: submissions/linbo3-tzdp-reduced-125-20261022/{README.md,submission-receipt.json,layout-amendment.json}. Updates: user-selected8MPI before submission; no2MPI scientific job submitted.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-38"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #38

处置：new；provisional/open。原文 SHA256 `9deb2fa2695e328129dc19f86535b84f6d4291a2c9d82163249204ef593b2592`。

- [repro] @run job=728378.mu01 on235 PBS; purpose=LiNbO3 nonlinear±E/2; parameters=Ez±0.05V/angstrom,dt0.01fs,K16³,scf_thr=td_scf_thr=1e-10,order2,one cached mother SCF/two branches,checkpoint500; dir=/home/zya/runs/linbo3-nonlinear-symmetry-dt001-20261021/half. Evidence: submissions/linbo3-nonlinear-order2-dt001-235-20261021/submission-receipt.json.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-39"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #39

处置：new；provisional/open。原文 SHA256 `1933ad2ffae949feca2ebab44b28f574b63ef44f730267eaff69746e12599a23`。

- [repro] @run job=728379.mu01 on235 PBS; purpose=LiNbO3 nonlinear±E; parameters=Ez±0.10V/angstrom,otherwise728378,nodecu16; dir=/home/zya/runs/linbo3-nonlinear-symmetry-dt001-20261021/one. Evidence: submissions/linbo3-nonlinear-order2-dt001-235-20261021/submission-receipt.json.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-40"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #40

处置：new；provisional/open。原文 SHA256 `7e561f78f2b17925e0ffd521ccd9aaa4257cb1749b0a83984c6fa4be4bce1926`。

- [repro] @run job=728380.mu01 on235 PBS; purpose=LiNbO3 nonlinear±2E; parameters=Ez±0.20V/angstrom,otherwise728378,nodecu17; dir=/home/zya/runs/linbo3-nonlinear-symmetry-dt001-20261021/two. Evidence: submissions/linbo3-nonlinear-order2-dt001-235-20261021/submission-receipt.json.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-42"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #42

处置：new；provisional/open。原文 SHA256 `74041c1e7a9f70d59eacb2e773de7fba38c7cde786289cb6ef6d98d2aebc2234`。

- [repro] @run job=728382.mu01 on235 PBS; purpose=engineering probe for LiNbO3 nonlinear±E at cu18; parameters=Ez±0.10V/angstrom,dt0.01fs,K16³,scf_thr=td_scf_thr=1e-10,order2,one cached mother SCF/two branches,checkpoint500; dir=/home/zya/runs/linbo3-nonlinear-symmetry-dt001-20261021/probe. As of2026-10-22 00:01 CST, job_state=R on cu18/0-39, walltime=00:33:20,cput=03:19:57,mem=13441716kb; scheduler confirms node allocation, but no controller stdout/stderr, startup log, exit marker, or control files are visible from the login host. pbs.stderr contains only tar future-timestamp warnings from node clock skew; no scientific failure established.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-43"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #43

处置：new；provisional/open。原文 SHA256 `57cbfa3adcc7116c901cf35844846adc6447d5338fba04bcf4bb2b333483dde3`。

- [evidence] @run job=728382.mu01 completed exit_code=1 after walltime=00:55:58,cput=05:25:14,mem=25626900kb. Producer used 4096 k-points,4 MPI ranks×10 OpenMP threads,146 LCAO basis functions and reached GV17 with DRHO=1.57e-11, but response capture rejected the state on every rank: "Only a converged t=0 insulating ground state can be frozen". No RT branch ran; failure is a mother-state acceptance/freeze gate, not a completed scientific result.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-46"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #46

处置：new；provisional/open。原文 SHA256 `9fed1aa69f8abbb8371288c4d43974d9f280660009da3b83b35dedbf9ef7c9d5`。

- [repro] @run job=728385.mu01 on235 PBS; purpose=engineering one-step LiNbO3 ±0.10 V/angstrom probe of revised mother freeze/import and two RT branches; parameters=dt0.01fs,K16³,scf_thr=td_scf_thr=1e-10,order2,producer2×20,branches2×10; dir=/home/zya/runs/linbo3-nonlinear-symmetry-dt001-20261021/probe386. Submitted on cu18; outcome pending verification. Full ±E/2, ±E, ±2E replacement inputs are being prepared but have not been submitted.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-47"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #47

处置：new；provisional/open。原文 SHA256 `5873ad4176a6b021497f7284da543ec30d8d997160e2d73654faf62d4d8a2960`。

- [repro] @run job=728386.mu01 on235 PBS; purpose=LiNbO3 nonlinear ±E/2 replacement; parameters=Ez±0.05V/angstrom,dt0.01fs,K16³,scf_thr=td_scf_thr=1e-10,order2,one mother SCF/two branches,producer2×20/branches2×10,checkpoint500,afterok:728385.mu01; dir=/home/zya/runs/linbo3-nonlinear-symmetry-dt001-20261021/half386. Evidence: submissions/linbo3-nonlinear-order2-dt001-235-20261021/resubmission-receipt-fix386.json.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-48"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #48

处置：new；provisional/open。原文 SHA256 `4d7e6d4742ff8d3969a517f05a4dd59d2c0608ccf5574220782b1aca12c394b5`。

- [repro] @run job=728388.mu01 on235 PBS; purpose=LiNbO3 nonlinear ±E replacement; parameters=Ez±0.10V/angstrom,otherwise728386,nodecu16,afterok:728385.mu01; dir=/home/zya/runs/linbo3-nonlinear-symmetry-dt001-20261021/one386. Evidence: submissions/linbo3-nonlinear-order2-dt001-235-20261021/resubmission-receipt-fix386.json.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-49"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #49

处置：new；provisional/open。原文 SHA256 `8079be95bc388e93df0831da61dcf71751ebd6f0c0b3013db877a187732b957c`。

- [repro] @run job=728387.mu01 on235 PBS; purpose=LiNbO3 nonlinear ±2E replacement; parameters=Ez±0.20V/angstrom,otherwise728386,nodecu17,afterok:728385.mu01; dir=/home/zya/runs/linbo3-nonlinear-symmetry-dt001-20261021/two386. Evidence: submissions/linbo3-nonlinear-order2-dt001-235-20261021/resubmission-receipt-fix386.json.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-51"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #51

处置：new；provisional/open。原文 SHA256 `a5cb5da2dfe3bbbd356de9ac4eee302bdbc69833652ea55d868c6774638fa495`。

- [evidence] @run Read-only235 verification on2026-10-22: probe728385.mu01 failed exit1 after controller elapsed2503.88s; mother SCF converged atGV17,DRHO8.822127e-12 and supported LeadingBandManifold(34bands). Both producer ranks then reported `Ground-state image exceeds per-rank snapshot budget`; prepared max_snapshot_bytes=2147483648 per rank,2MPI. No snapshot was published and neither RT branch started. Controller final error `cannot measure live response process memory: 290343` followed native publication failure; cleanup complete. Evidence:235 /home/zya/runs/linbo3-nonlinear-symmetry-dt001-20261021/probe386/run/producer/producer.stderr.log, producer/OUT.response_ae18fe7f0127_producer/running_md.log, prepared.json, control/execution.json. Peak sampled aggregate RSS28,533,170,176bytes, so snapshot cap failure is not evidence of system RAM exhaustion. Jobs728386/728388/728387 have no startup/output records in their canonical directories; live and history qstat currently report unknown IDs, so exact child terminal scheduler states remain unverified. No repairs or resubmissions in this status turn.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-54"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #54

处置：new；provisional/open。原文 SHA256 `1fccff252afd849a4bc3d3a8b8108b1b42995c30c5bc2f812f430d776d55682d`。

- [repro] @run job=728407.mu01 on235PBS; purpose=one-step mother/import/two-RT-branches probe after removing server memory caps; parameters=Ez±0.10V/angstrom,dt0.01fs,K16³,scf_thr=td_scf_thr=1e-10,order2,producer2×20/branches2×10,nodecu18; dir=/home/zya/runs/linbo3-nonlinear-symmetry-dt001-20261021/probe_memfix. Initial scheduler verified R,cu18/0-39. Evidence: submissions/linbo3-nonlinear-order2-dt001-235-20261021/resubmission-receipt-server-memory-fix.json.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-55"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #55

处置：new；provisional/open。原文 SHA256 `8e5da48ac0dc48c650d68bd052ba445a40dade93af7362aee4d908327de5adab`。

- [repro] @run job=728408.mu01 on235PBS; purpose=LiNbO3 nonlinear±E/2 replacement; parameters=Ez±0.05V/angstrom,870steps,dt0.01fs,K16³,scf_thr=td_scf_thr=1e-10,order2,checkpoint500,producer2×20/branches2×10,nodecu14,afterok728407; dir=/home/zya/runs/linbo3-nonlinear-symmetry-dt001-20261021/half_memfix. Initial scheduler verified H with exact dependency. Evidence: same resubmission receipt.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-56"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #56

处置：new；provisional/open。原文 SHA256 `4c18c913139d33fe7bb1532aa2e14ed11c975f1c3e0c69cb9c255ee5c1b1ffbb`。

- [repro] @run job=728409.mu01 on235PBS; purpose=LiNbO3 nonlinear±E replacement; parameters=Ez±0.10V/angstrom,otherwise728408,nodecu16,afterok728407; dir=/home/zya/runs/linbo3-nonlinear-symmetry-dt001-20261021/one_memfix. Initial scheduler verified H with exact dependency. Evidence: same resubmission receipt.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-57"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #57

处置：new；provisional/open。原文 SHA256 `aec68f084628265ff90ad0c78526a34e459c77e158b7c0f0d52746c1dbe90c74`。

- [repro] @run job=728410.mu01 on235PBS; purpose=LiNbO3 nonlinear±2E replacement; parameters=Ez±0.20V/angstrom,otherwise728408,nodecu17,afterok728407; dir=/home/zya/runs/linbo3-nonlinear-symmetry-dt001-20261021/two_memfix. Initial scheduler verified H with exact dependency. Evidence: same resubmission receipt.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-60"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #60

处置：new；provisional/open。原文 SHA256 `318b1100badc1436428e51fcb1ef8d95c0f951b23f1ec622df334c8a6ee39890`。

- [repro] @run job=54343 on125Slurm; purpose=one-step mother/import/two-branch probe after server-memory repair and migration; parameters=Ez±0.10V/angstrom,dt0.01fs,K16³,scf_thr=td_scf_thr=1e-10,order2,producer2×32OMP/branches2×16OMP; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-nonlinear-symmetry-dt001-125-20261022/probe. Initial verified RUNNING,cu09. Evidence: submissions/linbo3-nonlinear-order2-dt001-125-20261022/submission-receipt.json.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-61"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #61

处置：new；provisional/open。原文 SHA256 `e161cf7763db1594f74fcae6e0b30e32bfb5eac603ed8e584e71b9cadc1c0330`。

- [repro] @run job=54344 on125Slurm; purpose=LiNbO3 nonlinear±E/2; parameters=Ez±0.05V/angstrom,870steps,dt0.01fs,K16³,scf_thr=td_scf_thr=1e-10,order2,checkpoint500,producer2×32/branches2×16,afterok54343; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-nonlinear-symmetry-dt001-125-20261022/half. Initial verified PENDING. Evidence: same125receipt.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-62"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #62

处置：new；provisional/open。原文 SHA256 `cb7b2234709b04006b36e02abf916b6178df79eb04915e3692b6a33ea64ae785`。

- [repro] @run job=54345 on125Slurm; purpose=LiNbO3 nonlinear±E; parameters=Ez±0.10V/angstrom,otherwise54344,afterok54343; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-nonlinear-symmetry-dt001-125-20261022/one. Initial verified PENDING. Evidence: same125receipt.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-63"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #63

处置：new；provisional/open。原文 SHA256 `106c98e57adfb02af2b5c0fb1d50c1aaa0967b7297008c0dfb8dabef6135a16b`。

- [repro] @run job=54346 on125Slurm; purpose=LiNbO3 nonlinear±2E; parameters=Ez±0.20V/angstrom,otherwise54344,afterok54343; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-nonlinear-symmetry-dt001-125-20261022/two. Initial verified PENDING. Evidence: same125receipt.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-65"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #65

处置：new；provisional/open。原文 SHA256 `372239950c1791f1eb66abfae03e337e3149e62e26f9b77704ecd93242aaf66d`。

- [repro] @run job=54347 on125Slurm; purpose=user-authorized4MPI mother+RT timing; parameters=same0b2fea180binary,K16³,dt0.01fs,thresholds1e-10,order2,Ez±0.1V/angstrom20steps,producer4×16OMP/two branches each4×8OMP; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-mpi-benchmark-20261022/mpi4. RUNNING cu06 at2026-10-22 15:30 CST. Evidence: submissions/linbo3-mpi-benchmark-125-20261022/submission-receipt.json.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-66"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #66

处置：new；provisional/open。原文 SHA256 `4ae2727a79be1ef082707959c036253387a54ffcbb6807a26e8266ec492ae62f`。

- [repro] @run job=54348 on125Slurm; purpose=user-authorized8MPI mother+RT timing; parameters=otherwise54347,producer8×8OMP/two branches each8×4OMP; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-mpi-benchmark-20261022/mpi8. RUNNING cu10 at2026-10-22 15:30 CST. First0.2fs only; remaining affinity/timing inspection, not full-ramp or scientific validation. Existing54343-54346 unchanged. Evidence: same benchmark receipt.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-68"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #68

处置：new；provisional/open。原文 SHA256 `eba0f9d4a5f501af59b884e1eb23bd61c1f9014db3f2292077ab26e22e3c6eb3`。

- [repro] @run job=54349 on125Slurm; purpose=genelpa replacement mother/one-step branch probe; parameters=onlysolver/suffix differ from54343,producer2×32/branches2×16,K16³,dt.01fs,thresholds1e-10,order2; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-genelpa-20261022/probe. Evidence: submissions/linbo3-genelpa-125-20261022/submission-receipt.json.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-69"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #69

处置：new；provisional/open。原文 SHA256 `202dc566c4ca85aa2f23f3c154786260505e8faed6e5891b5ef60f60b1b68b2d`。

- [repro] @run job=54350,54351,54352 on125Slurm; purpose=genelpa full±E/2,±E,±2E replacements; parameters=otherwise54344-54346,afterok54349,870steps; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-genelpa-20261022/{half,one,two}.18 native input/preflight checks passed; sameclean0b2fea180/d4fecec383 binary, scientific acceptance unassessed. Evidence: same genelpa receipt.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-70"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #70

处置：new；provisional/open。原文 SHA256 `c885d3d9c484bbda82c159821f1420bfc85a079c937e066571aedada7ae513ee`。

- [repro] @run job=54353,54354 on125Slurm; purpose=genelpa4/8MPI mother+20-step RT timing replacements; parameters=otherwise54347/54348,cu06/cu10 matched,4×16 or8×8 mother/each branch4×8 or8×4; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-genelpa-20261022/{mpi4,mpi8}. Evidence: same genelpa receipt.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-73"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #73

处置：supersession；provisional/open。原文 SHA256 `ef338b6116beb1109f453f296516a324f381213af9b5b687fa1cc9c6053fec1d`。

- [repro] @run job=54355 on125Slurm; purpose=continue8MPI benchmark as sequential runtime isolation oncu10; parameters=same0b2fea180/d4fecec383binary,6K4 single-SCF truncated controls varyingwait/MKL/OMP only,selectoneK16 single-SCF confirmation,then unchanged8MPI20step RT timing; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-runtime-diagnosis-20261022. Replaces54354 (cancelled, original data preserved); full54349-54352 and4MPI54353 unchanged.39native checks/preflight passed. Nonconverged single-SCF case exit1 is diagnostic truncation, not scientific acceptance. Evidence: submissions/linbo3-runtime-diagnosis-125-20261022/submission-receipt.json.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-74"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #74

处置：supersession；provisional/open。原文 SHA256 `2bd19ba5376e40652e2c00ff0cd86a3ef1a84e196fc78638e2607ef3e77267d1`。

- [repro] @run job=54356 on125Slurm; purpose=same-cu06/newbinary4MPIK16runtime confirmation then originally requested20step4MPIbenchmark; parameters=onlyWAITpolicy unset in truncatedSCF1control,MKL1,fixedframe1,4×16mother; laterRTbenchmarkoriginalPASSIVE. Replaces54353(cancelled,logsretained); full54349-54352unchanged.6nativechecks/preflightpassed; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-runtime-diagnosis-20261022. Evidence: submissions/linbo3-runtime-diagnosis-125-20261022/four-submission-receipt.json.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-80"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #80

处置：supersession；provisional/open。原文 SHA256 `d2004c6801f15b578203811362bddfbcf2aa5cc4716822a2c1ebcd1211e730d6`。

- [repro] @run jobs=54357(probe2MPI),54358(+-E/2),54359(+-E),54360(+-2E),54361(4MPI20steps),54362(8MPI20steps) on125; purpose=runtime-policy corrected replacements; parameters=same K16,dt.01fs,genelpa,thresholds1e-10,order2,gdir0,checkpoint500,full870steps,fullafterok54357. Both injectedPASSIVEs removed; native/scientific inputs unchanged except output suffix. 18nativechecks/preflightpassed; old54349-54352,54355,54356cancelled/logspreserved. dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-runtime-fixed-20261022/{probe,half,one,two,mpi4,mpi8}. Evidence: submissions/linbo3-runtime-fixed-125-20261022/submission-receipt.json and replacement-evidence.json.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-82"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #82

处置：supersession；provisional/open。原文 SHA256 `542b8282b9592b0c722ef851c5d2214e09a41682018df3a09bf2695088a6c351`。

- [evidence] @run Corrected formalclient livefirsttwoSCFs:54357 2MPI58.33/58.50s,54361 4MPI57.45/57.60s,54362 8MPI49.71/49.41s, versus priorforcedPASSIVE~492/330/287s. Actual/proc workers WAIT/BLOCKTIME absent,MKL1,disjoint32/16/8CPUperrank; errors[]. Threefulljobsqueuedafterokprobe; RT speed/mothercompletion stillunassessed at snapshot1792658495. Evidence: submissions/linbo3-runtime-fixed-125-20261022/live-1792658495.json. Updates: productionruntimefix notyetapplied; nowpublished/clientdeployed/retested.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-86"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #86

处置：new；provisional/open。原文 SHA256 `226a3069ab4c1f730832adccc805fcdd8e9a306aeb363b47db642c7d207ce205`。

- [repro] @run job=54369 on125; purpose=build607babec6 and native reduced-import tests; parameters32buildCPU,no memory caps; dir=/public/home/hlx/zya/opt/linbo3-sweep-607babec6-20261022. Clean worktree from locally pushed/remote-verified Git bundle; old source/binary/output untouched. Evidence: submissions/linbo3-occupation-fixed-125-20261022/build.sbatch. Build and scientific retries not yet complete.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-88"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #88

处置：supersession；provisional/open。原文 SHA256 `5160ac63b7139171c38381ed29f2274d444ad6e7215d497e7fa9097b16ba267e`。

- [repro] @run jobs54370half(+/-0.05),54371one(+/-0.10),54372two(+/-0.20),54373legacy(+0.05 only) on125; purpose=occupation-fixed nonlinear dt.01 sweep plus old-path full-k consistency; parametersK16,SCF/TD1e-10,order2,gdir0,8.7fs. Three groups2MPIperbranch/2concurrent, mother2x32; legacy4x16,td_fixed_sewing_frame0,td_kpoint_symmetry0,symmetry-1,ownSCF,binaryWF500 not native-memory continuation. All no dependencies/no manual memory/wait limits. dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-occupation-fixed-20261022/{half,one,two,legacy_p005}. Replaces CANCELLED54358-60 only; oldoutputs retained. At17:41CST first3RUNNING cu06/cu09/cu10,legacyPENDINGResources; RT acceptance not yet assessed. Evidence: submissions/linbo3-occupation-fixed-125-20261022/submission-receipt.json. Supersedes: blockedpending54358-60.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-89"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #89

处置：new；provisional/open。原文 SHA256 `9a513e91963b9fdbe5b18410e2ab8cb7ff89049192ee9ffe2bda8130858d335e`。

- [evidence] @run At2026-10-22 about18:17CST jobs54370-54372 have completed mother SCF/export and started all six RT branches; 54373 remains queued. Current half-group consecutive observation intervals 157.440/167.456s per electronic step, while GE iterations are about15s. Read-only stack sampling finds force_rt_overlap_kernel LU/inverse over full4096 k points, although propagated branches use816. Historical53756 dt.02 ran force every.10fs (88 calls,66.65s/call), whereas current dt.01 runs force eachstep. CPU/time-step/threshold differences prevent a matched algorithm speed ratio. Evidence: live branch observations.tsv mtimes and native stack in cal_force_accepted; historical local data/linbo3-polar-axis-order2-thr1e8-20260927/LiNbO3_plus_z/OUT.LiNbO3_plus_z_order2_ksp005/running_md.log.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-93"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #93

处置：new；provisional/open。原文 SHA256 `ff861f45583ca44b45a187a6983afafe16cd0379c0ee94c2aea9d824a020e4db`。

- [repro] @run job54370 retained oncu06, original batch PID24098 retained: old controller24123 receivedSIGTERM and completed cleanup; new controller started two2MPIx16OMP branches25144/25153 under half/force010, errors[]. Exact immutable mother bytes retained via same-inode SHM aliases totaling5,107,503,892bytes. Newrun_id/prepared_id differ, INPUT bytes unchanged, force samples0,10,...870, every-step J/P preserved. Original RT results retained. Evidence:125 /public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-occupation-fixed-20261022/half/force010/{handoff-installed.json,prepared.json,control/execution.json}; source/inputs/method in submissions/linbo3-force-cadence-handoff-125-20261022/README.md. First native imports/force endpoint still in progress; jobs54371/54372 not yet switched at this checkpoint. Updates: unapproved design proposal now approved, first live handoff performed.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-94"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #94

处置：new；provisional/open。原文 SHA256 `9fcaebae0d57a6bafb8a2c62b12f58500c638271676657c90f04ee3876b3260a`。

- [repro] @run jobs54371(one/cu09,batchPID16510) and54372(two/cu10,batchPID13731) now also retained and handed off to force010/ with unchanged scientific INPUTs; old controllers16533/13757 exited viaSIGTERM with cleanup complete, all four new native workers launched. First54370 signed pair verified common native layout/full4096->816 reduction, same mother inode/bytes after original SHM names disappeared, no initialSCF iterations, initial common observation-column max abs differences6.73e-14/4.00e-14 (mixed native units; not a physics error bound). All native threads retain disjoint16CPU masks, WAIT/BLOCKTIME absent. Job54373 pendinglegacy untouched. Evidence: same submission directory, pergroup handoff-installed.json and runtime-check.json. Updates: onlyhalf handed off; nowallthree retained with no new scheduler jobs.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-96"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #96

处置：new；provisional/open。原文 SHA256 `07f08f80d2b3557ca967766f61ec569386afb5e29f4dfa67815b38524706a105`。

- [evidence] @run Read-only node-local timing of54370-54372: sixforce010branches,11consecutive unsampled endpoints around0.11-0.18fs,mean44.2176s/electronicstep,range43.7939-44.7789s. Eachbranch2MPIx16OMP,twoconcurrent/node; recent10GErecords/branch allGE1 about15s/iteration. Compared with prehandoff samebatch157.440/167.456s withforceeachstep, a skipped-force step is3.56-3.79xfaster; NOT wholetrajectory speedup and no promise laterstrongfieldstaysoneiteration. Finaltiming uses same-node monotonic append detection(.2s),excludesinitialpartialintervals andsampledforceendpoints; preliminarylogin-nodeNFSmtimevaluesnotused. Allboundedreadonlyprobes exited0; no job/input/source/runtime mutations. Evidence: analysis/rt-response-solver/force-cadence-timing-20261022/{README.md,timing.json,measure.py}. Updates: prior15s value describesGEiterationonly,notfullnonforcestep.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-98"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #98

处置：new；provisional/open。原文 SHA256 `e358ec6da13c54fe2be460ba435b022fe8ab4d13b4c582ad3e377f85a8b316c5`。

- [evidence] @run Read-only partial physics check at 2026-10-22 around 23:20 CST of jobs54370-54372 force010 six branches: J/P cover about2.19-2.41fs, sampled force about2.1-2.4fs; finite values and contiguous current steps, no observed polarization jump. At common2fs, positive-field odd Pz=6.55531035e-5/1.31106234e-4/2.62212401e-4 C/m2 for half/one/two, even Pz=1.20662226e-9/4.83263431e-9/1.93338050e-8, approximately linear/quadratic amplitude scaling. Each atom Fz versus field through2fs has abs correlation>0.999953 after own-initial subtraction only; no zero subtraction or smoothing. Current converted by e/(a0^2*t_atomic)=2.3653370109433897e18; midpoint differential closure has D/J scale1.03248-1.03259, integral J is about3.15-3.17percent below deltaP at current endpoints. Shape/sign agree but strict amplitude closure and plateau/static nonlinear acceptance remain open. Evidence: existing remote force010 branches observations.tsv, OUT.*/current_tot.txt and berry_pol.log; no raw copies, figures or new scientific runs created.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-100"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #100

处置：new；provisional/open。原文 SHA256 `4e25e2afa9c9635269088fcb4fb5e01c8a0d7a682cb2b7a18e884b17de158dca`。

- [repro] @run job=728466.mu01 on235PBS; purpose=user-authorized bounded Si2 real reduced interruption-recovery versus continuous reference; parameters=Gamma2^3,dt.01fs,.4fs,8MPIx1OMP,SCF/TD1e-10,order2,gdir0,force.1fs/denseJP,checkpoint10; dir=/home/zya/runs/rt-recovery-native-20261023. Controller bd4299dfa5ba4a642f5ca68135ed1b594b9edd43 committed/pushed/fullGitHubSHAverified/clean; native607babec6/cb180310ef unchanged.536Python tests and4native INPUT/preflight checks passed; PBS allocation cu19/0-7 verified. Production jobs untouched. Evidence: submissions/rt-response-native-restart-smoke-20261019/recovery-20261023/submission-receipt.json. Engineering outcome pending.

<a id="20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period-102"></a>
## R05 / 20261021-223001-linbo3-nonlinear-dt001-symmetry-sweep-and-period.md #102

处置：new；provisional/open。原文 SHA256 `7f20a6d7418c5d7eda589f3f3bcc67876e20063babfef31044f1e941da5abacb`。

- [repro] @run job=54384 on125; purpose=user-authorized matching LiNbO3 TZDP negative polar-z field; parameters=Ez-0.1V/A,TZDP244AO,Gamma16^3,dt.01fs/8.7fs,SCF/TD1e-10,order2/gdir0,reduced,8MPIx8OMP,force.1fs/denseJP,checkpoint500+final; dir=/public/home/hlx/zya/work/Systematic_RT_systematic-test/linbo3-tzdp-reduced-20261022/m010. Positive54380 retained; new negative INPUT differs only amplitude sign/suffix,STRUKPTsame. Native607babec6/cb180310ef unchanged,controllerbd4299dfa explicit recovery available. Independent node-local motherSCF,not cross-node shared mother. Evidence: submissions/linbo3-tzdp-reduced-125-20261022/negative-m010/submission-receipt.json. No changes to ongoing DZP or existing TZDP jobs.

<a id="20261022-175346-cancel-unstarted235-nb2o5-job728265-1"></a>
## E01 / 20261022-175346-cancel-unstarted235-nb2o5-job728265.md #1

处置：supersession；supported。原文 SHA256 `dab507190d1f0864cab932036edc8fd9fe47bd6fede0a5d16dd972be5b9e9acf`。

- [decision] @run User cancelled235PBS728265.mu01 (Nb2O5-03) as no longer needed. Verified exact job name rtbecNb2O5-03, ownerzya and Q state before qdel; qdel exit0 at2026-10-22T09:53:33Z, subsequent qstat C with matchingmtime. Run never started; inputs/archive/files preserved; no retry. dir=/home/zya/runs/rt-response-two-materials-235-20261020/Nb2O5-03. Evidence: analysis/rt-response-solver/two-materials-235-20261020/Nb2O5/cancellation-20261022.json. Supersedes: prior pending/BatchHold description of728265.

<a id="20261022-195012-seven-dojo-bec-chi-reruns-on-235-2"></a>
## R01 / 20261022-195012-seven-dojo-bec-chi-reruns-on-235.md #2

处置：new；provisional/open。原文 SHA256 `17ed41bfccb545bc40a1caaa012a8d9e35c32aeeb1b0fed0c7de2aae2d77fda6`。

- [repro] @run Formal backend source 7a74fd91f9dfb03cda0f198fc94a167f89d14ff3 equals GitHub BEC ref; fresh clean server clone. Build job728443.mu01 on cu18 made no progress and cu18 SSH timed out while cu16 worked; canceled build only and resubmitted as728444.mu01 pinned cu16. No scientific jobs submitted yet. Builddir=/home/zya/opt/rt-bec-7a74fd91-20261022.

<a id="20261022-195012-seven-dojo-bec-chi-reruns-on-235-3"></a>
## R01 / 20261022-195012-seven-dojo-bec-chi-reruns-on-235.md #3

处置：new；provisional/open。原文 SHA256 `ab54eb98a138abfa0cb310e6d62f0e8ad3fa7ea12b8642b4d310e7da9e9fd087`。

- [repro] @run Submitted235 PBS NaCl728445,AlP728446,AlAs728447,GaP728448,MoS2728449,HfO2 728450,LiNbO3 728451 (all .mu01), one cu16:ppn40 per material. Root=/home/zya/runs/dojo-bec-chi-20261022/<material>. dt .05/.10 fs,5e5V/m,eta1e-4,first-order,scf/td_scf1e-10,Berry order2; half-path samples10 per trajectory. Individual immutable receipts and INPUT hashes: submissions/dojo-bec-chi-235-20261022/<material>/submission-receipt.json.

<a id="20261022-195012-seven-dojo-bec-chi-reruns-on-235-8"></a>
## R01 / 20261022-195012-seven-dojo-bec-chi-reruns-on-235.md #8

处置：new；provisional/open。原文 SHA256 `392d4553f0c9a77036f816f7e7afa6f307876954075f0ce80ef586cf03d2b707`。

- [repro] @run 235 job=728452.mu01; purpose=authorized cu18 startup retry only, no SCF or RT; parameters=cu18:ppn=40, /bin/sh, published 7a74fd91 binary capabilities probe; dir=/home/zya/runs/dojo-bec-chi-20261022/cu18-startup-retry-01. Evidence: submissions/dojo-bec-chi-235-20261022/cu18-startup-retry-01/probe.pbs.

<a id="20261022-195012-seven-dojo-bec-chi-reruns-on-235-10"></a>
## R01 / 20261022-195012-seven-dojo-bec-chi-reruns-on-235.md #10

处置：new；provisional/open。原文 SHA256 `73d619f585c1f8f3ec16578501d28653aeebf8979951bffdc103cbcacb6b42a0`。

- [repro] @run 235 job=728453.mu01; purpose=cu18 startup diagnostic using same node-local runtime as production; parameters=cu18:ppn=40, serial and 2 MPI capability queries only, no SCF/RT; dir=/home/zya/runs/dojo-bec-chi-20261022/cu18-startup-retry-02. Evidence: submissions/dojo-bec-chi-235-20261022/cu18-startup-retry-02/submission-receipt.json. Updates: 728452 shared-filesystem binary load timeout.

<a id="20261022-195012-seven-dojo-bec-chi-reruns-on-235-11"></a>
## R01 / 20261022-195012-seven-dojo-bec-chi-reruns-on-235.md #11

处置：new；provisional/open。原文 SHA256 `689cc8ba1fded1faef199ba7f28fdc7cbcaf88e9fa995675d59058f1ce2c84b2`。

- [evidence] @run 235 job=728453.mu01 completed exit 0, PBS walltime 95 seconds including staging. Node-local published binary SHA-256 matched; serial and 2 MPI capability queries passed (845 and 1690 bytes). This supports node-local startup on cu18, not SCF/RT correctness or performance acceptance. Shared-path probe failed while node-local probe passed; exact shared-path loading bottleneck not isolated. Existing seven scientific jobs unchanged. Evidence: submissions/dojo-bec-chi-235-20261022/cu18-startup-retry-02/pbs.stdout and capabilities.json. Updates: 728452 timeout.

<a id="20261022-195012-seven-dojo-bec-chi-reruns-on-235-13"></a>
## R01 / 20261022-195012-seven-dojo-bec-chi-reruns-on-235.md #13

处置：new；provisional/open。原文 SHA256 `6bb479b648d8142ba3234821e26ec81486cd04650e80a69535e2ce7c38d43511`。

- [repro] @run User authorized moving half remaining jobs to cu18. Held and verified never-started 728447/728449/728451, canceled them and replaced with AlAs=728454.mu01, MoS2=728455.mu01, LiNbO3=728456.mu01 on cu18:ppn=40. Parameters, inputs, binary and resource layout unchanged; shell follows successful /bin/sh node-local probe. AlP 728446 remains running cu16; GaP 728448 and HfO2 728450 remain cu16 queued. Nine final INPUT/script preflights had no errors; launcher/exit-marker review manually resolved using run_node.py and shell trap. Receipts: submissions/dojo-bec-chi-235-20261022/node-redistribution/*-receipt.json; run directories unchanged /home/zya/runs/dojo-bec-chi-20261022/<material>. Updates: original seven-material submission IDs.

<a id="20261022-195012-seven-dojo-bec-chi-reruns-on-235-14"></a>
## R01 / 20261022-195012-seven-dojo-bec-chi-reruns-on-235.md #14

处置：new；provisional/open。原文 SHA256 `c604eb119951be38b76e9aa4e2777c28aac907fa564b5b1b1798fa0d7ab5a5e8`。

- [evidence] @run Replacement AlAs 728454 is R on cu18/0-39; node-startup.json verified 40 distinct physical cores and exact published binary; controller wrote execution.json state=starting and verified native capabilities. SCF iterations not yet observed at this checkpoint. MoS2 728455 and LiNbO3 728456 Q. No error beyond known numpy mkl-service warning. Scientific acceptance unassessed.

<a id="20261022-195012-seven-dojo-bec-chi-reruns-on-235-15"></a>
## R01 / 20261022-195012-seven-dojo-bec-chi-reruns-on-235.md #15

处置：new；supported-local-output。原文 SHA256 `c2dd53bd84b177e5d3cb253bffd6063525a01d214cd831fb297a827832a0bc24`。

- [evidence] @run NaCl728445, AlP728446, AlAs728454, MoS2 728455 completed_unassessed, both branches exit0, cleanup complete; controller times incl mother 1237.66/1921.00/3082.46/1657.34 s; mother429/421/620/257 s. All final RT DRHO <=1e-10 and ten force/Berry samples per branch. GaP728448 fine126/146 steps, coarse73/73 complete at inspection; LiNbO3 728456 mother SCF; HfO2 728450 queued. Evidence: data/dojo-bec-chi-235-20261022/collection.json and analysis/linear-response-convergence/bec-materials/dojo-235/REPORT.md.

<a id="20261022-195012-seven-dojo-bec-chi-reruns-on-235-21"></a>
## R01 / 20261022-195012-seven-dojo-bec-chi-reruns-on-235.md #21

处置：new；provisional/open。原文 SHA256 `cd441df9615a7238cc6564f770c2ba9dc6aa17726bdb070a5819a55d4004b98f`。

- [evidence] @run Latest read-only 235 check: GaP728448 completed_unassessed, both branches exit0 and cleanup complete; controller3164.91s incl mother678s, fine146/146 and coarse73/73 at7.3fs. LiNbO3 728456 completed_unassessed, both branches exit0 and cleanup complete; controller6031.28s incl mother1615s, fine66/66 and coarse33/33 at3.3fs. HfO2 728450 still propagating: coarse25/25 exit0, fine47/50 at2.35fs, no controller errors. Thus six of seven materials complete; GaP/LiNbO3 physical postprocessing not performed in this status check. Evidence: 235:/home/zya/runs/dojo-bec-chi-20261022/<material>/run/{execution-result.json,control/execution.json}, completion.json and running_md.log.

<a id="20261022-195012-seven-dojo-bec-chi-reruns-on-235-22"></a>
## R01 / 20261022-195012-seven-dojo-bec-chi-reruns-on-235.md #22

处置：new；supported-local-output。原文 SHA256 `fa1418f078d162dec22b33adeae1070b6864f7fcdac9de78a218537aaf1fb9e5`。

- [evidence] @run All seven Dojo235 materials and fourteen half-trajectory branches completed_unassessed with exit0/errors empty/cleanup complete. Newly processed GaP728448, LiNbO3 728456, HfO2 728450 controller totals3164.908/6031.275/4563.490s include mothers678/1615/1224s; ten force and Berry samples per branch, max final DRHO<=1e-10. Collected196 hash-recorded files, no remote mutations or reruns. Evidence: data/dojo-bec-chi-235-20261022/collection.json; analysis/linear-response-convergence/bec-materials/dojo-235/summary.json. Updates: six-complete/HfO2-running snapshot.

<a id="20261022-213906-mos2-nacl-dojo-tzdp-jp-consistency-4"></a>
## R02 / 20261022-213906-mos2-nacl-dojo-tzdp-jp-consistency.md #4

处置：new；provisional/open。原文 SHA256 `ff83fff94c87b5db4d87acc0c1b05b96b6102a94967a8886c194b01aee4b5728`。

- [repro] @run 235 jobs MoS2=728462.mu01 and NaCl=728463.mu01; purpose=J versus dP/dt and integral-J closure; parameters=PBEsol,Dojo-TZDP,dt.02fs,SCF/TD1e-10,order2,+y/+x 1e5V/m,K24x24x1/K10cubed,14.4/4.8fs,2MPIx8OMP; dirs=/home/zya/runs/jp-consistency-dojo-tzdp-20261022/{MoS2_E1e5_y,NaCl_E1e5_x}. Existing clean published7a74fd91f9dfb03cda0f198fc94a167f89d14ff3 reused, fresh GitHub ref equality verified; binary8e9078175d54c75d7b96380fd0d1705353d57fe97906583295f110b694f61768. Per-case receipt/input hashes preserved.

<a id="20261022-213906-mos2-nacl-dojo-tzdp-jp-consistency-8"></a>
## R02 / 20261022-213906-mos2-nacl-dojo-tzdp-jp-consistency.md #8

处置：new；provisional/open。原文 SHA256 `618139aa0b335805a062839b9104b00fcb4fe79dbb6cca79ee29dca7f6060480`。

- [repro] @run 235 jobs=728464.mu01(MoS2,+y,K24x24x1,2x20),728465.mu01(NaCl,+x,K10cubed,8x5); purpose=PBEsol+Dojo TZDP J-P strict closure; dt.02fs,SCF/TD1e-10,order2,1e5V/m,14.4/4.8fs,legacy Full-k; dirs=/home/zya/runs/jp-consistency-dojo-tzdp-20261022/attempt-02/{MoS2_E1e5_y,NaCl_E1e5_x}. Both Q for gold6248 nodes1:ppn40 at submission; actual startup/40-core worker masks unverified. Two native input checks and remote bash/preflight passed without errors;10 parser/layout tests passed. Native runtime stages node-locally to avoid known cu18 shared-load issue. Retain initial728462/728463 failure artifacts. Evidence: per-case submission-receipt.json and preflight-remote-result.json under attempt-02. Updates: failed initial submission, no automatic resubmission claim.

<a id="20261022-213906-mos2-nacl-dojo-tzdp-jp-consistency-9"></a>
## R02 / 20261022-213906-mos2-nacl-dojo-tzdp-jp-consistency.md #9

处置：new；provisional/open。原文 SHA256 `d57b106d13833ac63a1da006537f3efc3d4f226a92d930e977d4883bfb91ec6c`。

- [evidence] @run Read-only2026-10-23~11:10CST:235NaCl728465.mu01 completion.json exit0,elapsed6126.294s(~1h42m),pbs-exit-code0 and normalABACUSend; current_tot241rows,berry241samples step0..240/time0..4.8fs,matchingdt.02/240electronicsteps. Raw canonical path /home/zya/runs/jp-consistency-dojo-tzdp-20261022/attempt-02/NaCl_E1e5_x/run/OUT.NaCl_TZDP_JP. J-P physical closure not analyzed/accepted. Scheduler agedoutunknownID is separate from application completion evidence.

<a id="20261022-213906-mos2-nacl-dojo-tzdp-jp-consistency-11"></a>
## R02 / 20261022-213906-mos2-nacl-dojo-tzdp-jp-consistency.md #11

处置：new；provisional/open。原文 SHA256 `78eed2391b0e5b755de46173c061c63dad7823f2e391f349bef6564af8f53f2a`。

- [repro] @run job=728467.mu01 on235; purpose=user-authorized MoS2 TZDP retry after prelaunch SSHqstat failure728464; parameters=unchangedINPUT/STRU/KPT/native7a74fd91/binary8e907817,2MPIx20OMP,K24x24x1,legacyFull-k,dt.02fs/14.4fs,SCF/TD1e-10,order2,+y1e5V/m; dir=/home/zya/runs/jp-consistency-dojo-tzdp-20261022/attempt-03/MoS2_E1e5_y. R/cu19 and startup binding0-19/20-39 confirmed. Fresh dispatcher adds3 bounded read-only qstat SSHattempts(30s each),no guessed slots;2unit tests passed/nativecheck/bash/preflightreview manually resolved. Original failed outputs retained. Evidence: submissions/jp-consistency-dojo-tzdp-20261022/attempt-03/submission-receipt.json.

<a id="20261022-213906-mos2-nacl-dojo-tzdp-jp-consistency-12"></a>
## R02 / 20261022-213906-mos2-nacl-dojo-tzdp-jp-consistency.md #12

处置：new；provisional/open。原文 SHA256 `77c15cb4f999800f4ce0580730e0d0f88f947116cee5ad67c6cf9cdfbfe13e30`。

- [repro] @run job=728468.mu01 on235; purpose=user-authorized NaCl K12 J-P consistency comparison versus completedK10job728465; parameters=onlyKPTGamma10^3->12^3,allINPUT/STRU/native/basis/fieldsame,8MPIx5OMP,legacyFull-k,dt.02fs/4.8fs,SCF/TD1e-10,order2; dir=/home/zya/runs/jp-consistency-dojo-tzdp-20261022/attempt-04-k12/NaCl_E1e5_x. R/cu18 confirmed,one nativeINPUT check/bash/preflightreview passed/resolved. Evidence: submissions/jp-consistency-dojo-tzdp-20261022/attempt-04-k12/submission-receipt.json. No duplicate or K10 mutation.

<a id="20261022-213906-mos2-nacl-dojo-tzdp-jp-consistency-18"></a>
## R02 / 20261022-213906-mos2-nacl-dojo-tzdp-jp-consistency.md #18

处置：new；provisional/open。原文 SHA256 `ff4314fab9a74ea8694b6f0adcecef326a570dd4b89fc9de3bc14ee3da4031e5`。

- [evidence] @run Read-only235~13:06CST:MoS2 retry728467 has native current/Berry shared0-13.70fs snapshot,not completion; strictpeak-3.088%,partialwindowintegral-4.755%. Smallrawoutputs canonical data/jp-consistency-dojo-tzdp/MoS2-728467,hashes in collection-v3.json. NaClK12728468 INPUT/STRU/KPT found but no run/OUT/current/Berry; no scientific result or failure cause inferred. No new job action. Updates:11:39pending-output snapshot.

<a id="20261022-213906-mos2-nacl-dojo-tzdp-jp-consistency-23"></a>
## R02 / 20261022-213906-mos2-nacl-dojo-tzdp-jp-consistency.md #23

处置：new；supported-numeric。原文 SHA256 `e3207c289617bdfd10f0307608793cdd8daea6df79416745d175223c88ebd20f`。

- [evidence] @run Live235read-only2026-10-23~18:00CST:MoS2728467 completion.json exit0,pbs-exit-code0,721current/721SI-P_xyz/721nativeclocks,0-14.4fs complete. ExactSI-onlyP_xyz parser (do not mix e/bohr2 records) gives strictmidpointpeakerror-3.0878346%,fullintegralerror-5.1196963%,relativeRMS4.3801%;deltaPy1.947738743e-6C/m2 vsintegral1.848020435e-6. Programcomplete,closureunaccepted; no rescaling. Evidence remains remote attempt-03/MoS2_E1e5_y/{completion.json,run/OUT.MoS2_TZDP_JP/current_tot.txt,berry_pol.log}. Updates:13.70fs partial snapshot; do not report prior-4.76%partialintegral as final.

<a id="20261024-151723-nacl-k12-local-allocation-launcher-retry-1"></a>
## R02 / 20261024-151723-nacl-k12-local-allocation-launcher-retry.md #1

处置：new；provisional/open。原文 SHA256 `4c7c790a07c96ebc0f7155271cdbe885023c742c36989b85a4f3b5042d1b735e`。

- [repro] @run User authorized fixing and resubmitting NaClK12 after728468prelaunchfailure. New235PBSjob728607.mu01,dir=/home/zya/runs/jp-consistency-dojo-tzdp-20261022/attempt-05-k12-local-allocation/NaCl_E1e5_x; unchangedINPUT/STRU/KPTbytehashes,K12/PBEsolDojoTZDP188AO/legacyFull-k/dt.02fs4.8fs/SCF-TD1e-10/order2/gdir0/Ex1e5,8MPIx5OMP40core,walltime48h,noextralimits. Publishednative7a74fd91f9dfb03cda0f198fc94a167f89d14ff3 reverifiedexactGitHubref; binary8e9078175d54c75d7b96380fd0d1705353d57fe97906583295f110b694f61768rehashedunchanged. FreshqstatconfirmsQ,gold6248,1:ppn40;actualnative startupNOTyetverified. Oldoutputs/jobsuntouched. Evidence:submissions/jp-consistency-dojo-tzdp-20261022/attempt-05-k12-local-allocation/{README.md,submission-receipt.json,preparation-receipt.json}.
