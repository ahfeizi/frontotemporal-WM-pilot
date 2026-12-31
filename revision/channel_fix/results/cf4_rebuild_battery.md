# Region-level battery, original against repeated preprocessing (cf4_rebuild_battery.py)
- |change in d_z| over 48 cells: median 0.040, max 0.309; above 0.213 (1/sqrt(22)) in 4; sign differs in 7
- smallest Holm p: original 1.000, repeat 1.000; exact p < .05: original 2, repeat 2
- BF01 range: original 0.49 to 4.49, repeat 0.57 to 4.49
- average: |change| median 0.012, max 0.098
- csd: |change| median 0.088, max 0.309
- beta: |change| max 0.258; SD of d_z over 12 pipelines 0.118 -> 0.149 (ratio 0.56 -> 0.70); d_z -0.164 to 0.274 -> -0.167 to 0.308; BF01 2.17 to 4.48 -> 1.81 to 4.49
- beta_high: |change| max 0.147; SD of d_z over 12 pipelines 0.062 -> 0.098 (ratio 0.29 -> 0.46); d_z -0.141 to 0.020 -> -0.207 to 0.095; BF01 3.68 to 4.48 -> 2.95 to 4.49
- beta_low: |change| max 0.309; SD of d_z over 12 pipelines 0.220 -> 0.199 (ratio 1.03 -> 0.93); d_z -0.335 to 0.398 -> -0.181 to 0.480; BF01 1.03 to 4.49 -> 0.57 to 4.46
- theta: |change| max 0.087; SD of d_z over 12 pipelines 0.096 -> 0.079 (ratio 0.45 -> 0.37); d_z 0.200 to 0.499 -> 0.202 to 0.451; BF01 0.49 to 3.03 -> 0.71 to 3.01
