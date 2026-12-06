# N5 transposed k

```
TRIGA_DIR /home/sg44769/TRIGA_proposal_work/ce_mg_triga, TRIGA_LIB_DIR /home/sg44769/dev/triga_lib
N5: transposed library k on the TRIGA model against ce_mg_triga's forward k (kinetics_lib.md section 9)
  CE k 1.00080 +- 0.00050
  vector: transposed 1.00104 +- 0.00015 (20 replicas; spread 57 pcm, mean within-run sigma 67 pcm), forward 1.00137 +- 0.00009: transposed - forward -33 +- 17 pcm (-1.9 sigma) -> consistent; against CE +24 pcm
  matrix: transposed 1.00152 +- 0.00017 (20 replicas; spread 75 pcm, mean within-run sigma 66 pcm), forward 1.00152 +- 0.00009: transposed - forward -0 +- 19 pcm (-0.0 sigma) -> consistent; against CE +72 pcm
  vector_s1001, same settings: transposed 1.00132 +- 0.00008 (20), forward 1.00148 +- 0.00001 (20): transposed - forward -16.1 +- 8.3 pcm (-1.9 sigma)
  vector_s1002_p50000, same settings: transposed 1.00130 +- 0.00015 (20), forward 1.00150 +- 0.00002 (20): transposed - forward -19.6 +- 15.3 pcm (-1.3 sigma)
  n5_kadj_vector_fwd_cm_s1001: forward, constant multiplicity 1.001392 +- 0.000011; minus plain forward (n5_kadj_vector_fwd_s1001) -9.2 +- 1.5 pcm; transposed (pooled 2) minus it +1.3 +- 5.6 pcm
  n5_kadj_vector_s1003_p800000: transposed 1.00147 +- 0.00007 (20) against n5_kadj_vector_fwd_s1001.npz 1.00148: -1.3 +- 7.5 pcm
```
