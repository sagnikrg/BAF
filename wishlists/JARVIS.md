# J.A.R.V.I.S. (Chapter 7): simulation wishlist

Figure numbers from the full draft of 2026-11-08. Random h, the noisy circuit of the thesis. Code: sff/code/symmetry_breaking (sb.jl exact diagonalisation of U_F, open and periodic chains; tm.jl short time transfer matrix). Costs are scaled from laptop timings, single thread: diagonalisation without vectors 2.7 s (L=10) and 106 s (L=12), with vectors and order parameters about 165 s (L=12), L=14 extrapolated at about 1.3 h. Output is small (K(t) arrays), goes to sff/rawdata/sb, never to E:.

**Priority (Tony 2026-11-09):** Chapter 7 is practically finished; these wait until E.D.I.T.H. and Vision are through the cluster queue. Order when it comes: J8 (t=4,5 transfer matrix), J3a with a robust estimator, J6, J5, J7, then J3b/J4.

**Scripted 2026-11-10:** J3a, J3b, J4, J5, J6, J7 in `BAF/symmetry_breaking/jobs.txt` (2109 jobs), test `jobs_test.txt` (3 jobs, ~2 min), returned files go to `E:/symmetry_breaking` (test in `E:/symmetry_breaking/baf_test`), checked with `sff/code/symmetry_breaking/baf_check.jl`.

Quick ones: J1, J2 (laptop); J3a, J5, J6, J7 (cluster, each at most about 200 core-h).

### J0: laptop night of 2026-11-08/09, four lanes (run.sb.jl laneA-D)
- **Status:** final (sff/rawdata/sb/sb_L*_lane*.hdf5), all four lanes; D finished 2026-11-09 14:29 after a restart (the pause killed it). L=12 with 15 realisations is too noisy for lines (heavy tailed K), shown only as markers in `fig:gc_o2_scan`
- **Where:** laptop (job queue, 4 x 1 core, Tony's exception for that night)
- **Parameters:** A: ergodic references theta 0.5, 0.75 at g=0.5, L=8 (2000) and L=10 (300), full + fields; 10000 more L=8 K at the 3 examples. B: L=10 g scan theta=0 with vectors, 300 each. C: 700 more L=10 field realisations at the 3 examples, 1200 more L=10 K at the PM example. D: L=12 with vectors at the 3 examples, 15 each (L=12 runs at ~575 s per realisation with four lanes).
- **For:** Figs. `fig:gc_o2_profiles`, `fig:gc_o2_scan` (replaces `fig:gc_o2_time`), `fig:gc_kb`; lambda/count stays in the Outlook (`sec:gc_outlook`)

### J1: restart of sb_ch7_night (run.sb.jl), the last L=12 point
- **Status:** dropped 2026-11-08 (40 realisations K only are too few to matter; the point goes into J3b on the cluster)
- **Where:** laptop (job queue, 1 core)
- **Parameters:** L=12, theta=0, g=0.95, open and periodic chain, 40 realisations (K only)
- **Cost:** about 2 core-h, one job
- **For:** the L=12 point of the planned lambda(0,t) and count figure (`fig:gc_lambda_count`, not in the draft yet), see J3
- **Notes:** quick; on its own too few realisations for the figure, J3 replaces it

### J2: transfer matrix at t=3 (tm_run.jl 3 200)
- **Status:** final (sff/data/sb.tm.hdf5, t3), 2026-11-09; in Fig. 7.1 `fig:gc_tm_spectra`
- **Where:** laptop (job queue, 1 core)
- **Parameters:** t=3, theta 0 and 0.35, g 0:0.05:1 (42 points), 200 noise samples; exact averages over J and h
- **Cost:** about 1 core-h, one job
- **For:** Fig. 7.1 `fig:gc_tm_spectra`, the empty right column. Settles the first time where the time crystal and the scrambling phase differ: at odd t the time crystal has no t/2 sector, so a second leading eigenvalue there means scrambling, none means DTC.
- **Notes:** quick

### J3: lambda(0,t) and the count of leading eigenvalues, L = 8, 10, 12
- **Status:** planned, 2026-11-08
- **Where:** cluster (BAF)
- **Parameters:** theta=0 at g=0.05:0.1:0.95, plus theta=0.35, g=0.5 (12 points); open and periodic chain, eigenvalues only; realisations 20000 (L=8), 10000 (L=10), 4000 (L=12)
- **Cost:** J3a (L=8, 10): about 230 core-h, 500 realisations per job, about 45 min each, about 300 jobs. J3b (L=12): about 2800 core-h, 100 realisations per job, about 6 h each, about 480 jobs.
- **For:** a new figure `fig:gc_lambda_count` (the sharpest test of Garratt and Chalker): lambda(0,t) from the L scaling of K_open, and K_periodic/lambda^L counting the leading eigenvalues, which should be 1 (paramagnet), 2 at even t (time crystal) and t (scrambling). With 300 realisations at L=10 it is pure noise today.
- **Notes:** J3a is quick and already shows whether J3b is needed at full size
- **Laptop test 2026-11-09:** 12000 realisations at L=8 and 1500 at L=10 (PM example) are still too noisy for the ratio estimator, since K is heavy tailed per realisation. Before running J3 at full size: switch to an estimator robust to the tails (fit of ln K over L=8,10,12 with bootstrap, or the median), and note that the t=2,3 transfer matrix (J2, J8) already gives lambda(nu,t) exactly at short times.

### J4: the same at L = 14
- **Status:** planned, 2026-11-08
- **Where:** cluster (BAF)
- **Parameters:** L=14, the three examples (theta 0 g 0.05; theta 0.35 g 0.5; theta 0 g 0.95), open and periodic, 200 realisations
- **Cost:** about 1600 core-h, one realisation per job, about 2.6 h each, 600 jobs, about 10 GB RAM per job
- **For:** `fig:gc_lambda_count`, a fourth size for the fit
- **Notes:** long; only if J3 is not convincing with three sizes

### J5: response to fields of period b, L = 10, 12
- **Status:** planned, 2026-11-08
- **Where:** cluster (BAF)
- **Parameters:** the three examples, b = 2, 3, 4, field on one site; 2000 realisations (L=10), 500 (L=12)
- **Cost:** about 200 core-h, about 100 jobs of about 2 h
- **For:** Fig. 7.4 `fig:gc_kb`. L=8 already shows K_b/K = 1/gcd(b,2) in the time crystal; L=10 (150 realisations today) is too noisy for bands. Settles that the parity response holds with size, and whether the scrambling point reaches 1/b.
- **Notes:** quick

### J6: order parameters at L = 12, and an L = 10 g scan
- **Status:** planned, 2026-11-08
- **Where:** cluster (BAF)
- **Parameters:** L=12 at the three examples, 1000 realisations; L=10 at theta=0, g=0.05:0.1:0.95, 1000 realisations; eigenvectors, O2 for nu=1 and nu=t/2
- **Cost:** about 170 core-h, about 100 jobs of 1-2 h
- **For:** Fig. 7.2 `fig:gc_o2_profiles` (third size) and Fig. 7.3 `fig:gc_o2_time` (L=10 next to L=8). Settles the long range order of O2^(t/2) in the time crystal against the decay in the paramagnet with size.
- **Notes:** quick

### J7: a cleaner ergodic reference point
- **Status:** final on the laptop for L=8, 10 (J0 lane A, theta=0.75 g=0.5 is clean: K_b/K = 0.53, 0.34, 0.25); L=12 part still planned, 2026-11-09
- **Where:** cluster (BAF)
- **Parameters:** g=0.5, theta = 0.5 and 0.75, L=10 (1000 realisations) and L=12 (300), order parameters and fields of period b
- **Cost:** about 100 core-h, about 60 jobs
- **For:** the scrambling column of Figs. 7.2, 7.4 (`fig:gc_o2_profiles`, `fig:gc_kb`). At theta=0.35 the approach to the ergodic values is slow (O2^(t/2)/t^2 = 0.22 at L=8, t=64; K_b/K still drifting to 1/b). Settles whether that is the point or the sizes.
- **Notes:** quick. Theta=1 stays on the after-thesis list.

### J8: exact transfer matrix at t = 4, 5 (no finite size)
- **Status:** planned, 2026-11-08; needs new code (matrix free, J and h averages as exact discrete Fourier sums)
- **Where:** laptop for t=4, cluster for t=5
- **Parameters:** theta 0 and 0.35, g grid 0:0.05:1, about 200 noise samples
- **Cost:** not known until the code exists
- **For:** Fig. 7.1 `fig:gc_tm_spectra`, more columns. Leading eigenvalues per sector of the infinite chain at t=4 and the odd t=5: the mod two of the time crystal in its cleanest form.
- **Notes:** the strongest figure of the chapter if it works

2026-11-10 first return: L8 complete (44/44); L10 109/300 files on E: (191 missing, no L10 job left running). Plan (Tony): wait until L12/L14 are in and Vision's queue is through, then `bash symmetry_breaking/missing.sh > symmetry_breaking/jobs_rerun.txt`, find out why they went missing, and rerun them.

2026-11-12 rerun scripted: symmetry_breaking/jobs_rerun.txt (1450 jobs: all missing L10 full/kb/scan; L12 full and kb at the examples; L12 scan only at g=0.75,0.85,0.95 and theta=0.35 - the PM scan points are done, count D=1 from the L=8,10,12 fit). Blocks halved, MaxRuntimeHours x3, L12 memory 6 GB, since the losses grew with the job length (L8 100%, L10 36%, L12 17%, L14 11% returned). Expected ~3000 core h. Optional after it: jobs_rerun_L14.txt (534 jobs, one realisation each, 16 GB, ~1600 core h).

### J9: L <= 12 for finer and cleaner Ch7 figures (Tony 2026-11-14: "open to more realisations")
- **Status:** SUPERSEDED by J11 (2026-11-17), never queued; was scripted 2026-11-14, `symmetry_breaking/jobs_p1.txt` (2313 jobs in 11 batches), to be queued by Tony
- **Parameters:** fine g grid at theta=0, g=0.6,0.7,0.8,0.9: scan L=8 (20000), L=10 (10000), L=12 (4000), full L=8 (2000), L=10 (1300); kb L=12 at the four examples to 2000; full L=12 at the examples to 2000 (ergodic 1300)
- **Cost:** about 5400 core-h (measured s/realisation from the 2026-11-14 return), jobs 1-6 h, MaxRuntimeHours 2-10
- **For:** Figs. 7.7-7.11 (`fig:gc_o2_profiles`, `fig:gc_o2_scan`, `fig:gc_kb`, `fig:gc_lambda_count`, `fig:gc_odd_times`): the crossover of the count and of the odd times on a twice finer grid, L=12 field response and profiles with bands

### J10: L = 14 scan
- **Status:** SUPERSEDED by J11 (2026-11-17), never queued; was scripted 2026-11-14, `symmetry_breaking/jobs_p2_L14.txt` (2706 jobs, one realisation each, 2 batches)
- **Parameters:** g=0.95 and theta=0.35 g=0.5 to 1000; g=0.85 500, g=0.75 300 (new); g=0.05: the 6 lost jobs + 300
- **Cost:** about 13500 core-h (median 5.0 h, p90 7.9 h, max 11.8 h per job; MaxRuntimeHours 14), 16 GB until measured
- **For:** `fig:gc_lambda_count` (count at L=14), `fig:gc_odd_times` (fourth size along g)
- **Memory:** before queuing, the measured peaks of the 2026-11-12 rerun (`condor_history $USER -limit 3000 -af JobBatchName MemoryUsage`) set the requests (x1.3)

### J11: the fine Ch7 run (Tony 2026-11-17: "fine" 7.7, 7.9, 7.10, about two days at 2000 cores, no BAF test, straight in)
- **Status:** DONE 2026-11-24 (27171 of 27175 files; 4 L14 realisations left out, Tony), in the thesis figures (Thesis 585309c); was scripted 2026-11-17, `symmetry_breaking/part.sh <1..4>` with `jobs_fine_p1..p4.txt`, to be queued by Tony one part at a time (download and clear each part's output)
- **p1** L=14 scan to 1000 at theta=0 g=0.05, 0.75, 0.85, 0.9, 0.95 and theta=0.35 g=0.5: 5406 jobs, 1 realisation each, 16 GB, 14 h
- **p2** L=12 scan to 4000 on g=0.05:0.025:0.95 at theta=0 (37 points; fills the holes of the old points): 6492 jobs of 20, 4 GB, 10 h
- **p3** L=12 full to 2000 on g=0.05:0.05:0.95 (examples to 5000), kb L=12 at the four examples to 5000: 8615 jobs of 8, 6 GB, 10 h
- **p4** L=8 scan 20000 / full 2000 on the fine grid; L=10 doubled: scan 20000, full 10000 (grid + examples), kb 4000: 6662 jobs, 2 GB, 2-4 h
- **Cost:** about 69000 core-h (measured s/realisation from the files on E:); output about 10 GB in all (p1 0.06, p2 0.56, p3 0.64, p4 8.9 GB; 4-10 KB per realisation)
- **For:** Figs. 7.7, 7.8 (`fig:gc_o2_profiles`, `fig:gc_o2_scan`), 7.9 (`fig:gc_kb`), 7.10 (`fig:gc_lambda_count`), and the odd times 7.11, 7.12
- **Code changes:** run_sb.jl names g with 3 digits (0.825), batch names carry "(part n)"; checked locally with cat_batch (counts, names), not on BAF (Tony's call)
- **2026-11-23 return:** 25141 of 27175 files on E:/symmetry_breaking; 2034 lost because $BUDDY hit its file-number limit (L10 full 1766, L10 kb 90, L12 kb theta=0.75 120, L14 scan 58). Rerun: `part.sh rerun` (jobs_fine_rerun.txt, ~1815 core-h), queued first by Tony.
