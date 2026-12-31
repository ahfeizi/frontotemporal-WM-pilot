# Stage 1 checks (sim_detect_stage1.m, mode check)
Run 2026-12-30 20:13 on sub-001.
- t test, kappa80 and report self-test: PASS
- fast path versus direct computation (both designs, both references, 3 measures, kappa 0/0.3/0.7): largest relative error 1.21e-15, limit 1e-9: PASS
- frontal injection scale: saved run 71985.3, rebuilt data 72076.8 (ratio 1.00127)
- kappa [0.1 0.2 0.3 0.5] gives mean 4-7 Hz magnitude coherence [0.1002 0.1998 0.2996 0.4993] (limit 0.02 apart): PASS
- one participant x one repetition: 3.49 s
- projected full run: 4.3 h (22 participants x 200 repetitions)
**ALL CHECKS PASSED**
