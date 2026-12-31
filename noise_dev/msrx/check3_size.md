# Check 3: sizing of the noise runs (blind)

k 0.99559; 16 replicas of 2 batches, 16 at a time on 8 threads; host c318-016.ls6.tacc.utexas.edu, openmc-dev 515f4db69. Error: standard error of the mean of K over |K|, both parts together. No response is shown.

| case | rad/s | eta | cancel | particles | error | minutes | node h for 0.5 % | ratio to first - 1 (Re, Im) |
|---|---|---|---|---|---|---|---|---|
| src | 100 | 3 | no | 4123 | 5.29 % | 6.0 | 11.15 | first |
| src | 100 | 10 | no | 4510 | 5.41 % | 6.9 | 13.49 | +11.6 ± 6.8, -14.8 ± 4.4 % |
| nu | 100 | 3 | no | 4123 | 3.40 % | 9.0 | 6.98 | first |
| nu_lower | 100 | 3 | no | 4123 | 8.39 % | 4.4 | 20.86 | first |
