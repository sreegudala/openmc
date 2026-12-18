# Cost model (brief R6)

```
node-hours for 1 % (1 sigma) on |delta d|; +- is the sampling error of a 20-replica sigma

adjoint, windows, cancellation A, eta 1 (3 at 100 Hz)
  arc0   0.1 Hz: sigma  0.88 %, T 11.71 h,     9.1 +-   3.0 node-h, slowest/mean 1.06
  arc0   0.3 Hz: sigma  0.80 %, T  9.76 h,     6.3 +-   2.0 node-h, slowest/mean 1.06
  arc0     1 Hz: sigma  0.89 %, T  8.87 h,     7.0 +-   2.3 node-h, slowest/mean 1.06
  arc0     3 Hz: sigma  0.76 %, T  8.83 h,     5.1 +-   1.7 node-h, slowest/mean 1.09
  arc0    10 Hz: sigma  0.66 %, T  9.21 h,     4.0 +-   1.3 node-h, slowest/mean 1.07
  arc0    30 Hz: sigma  0.88 %, T 10.39 h,     8.1 +-   2.6 node-h, slowest/mean 1.06
  arc0   100 Hz: sigma  0.71 %, T  9.56 h,     4.8 +-   1.6 node-h, slowest/mean 1.03
  arc3   0.1 Hz: sigma  3.75 %, T  4.86 h,    68.3 +-  22.2 node-h, slowest/mean 1.38
  arc3   0.3 Hz: sigma  3.29 %, T  4.03 h,    43.7 +-  14.2 node-h, slowest/mean 1.41
  arc3     1 Hz: sigma  3.33 %, T  3.49 h,    38.6 +-  12.5 node-h, slowest/mean 1.28
  arc3     3 Hz: sigma  2.40 %, T  3.41 h,    19.6 +-   6.3 node-h, slowest/mean 1.18
  arc3    10 Hz: sigma  3.20 %, T  3.78 h,    38.7 +-  12.5 node-h, slowest/mean 1.30
  arc3    30 Hz: sigma  3.22 %, T  5.54 h,    57.3 +-  18.6 node-h, slowest/mean 1.43
  arc3   100 Hz: sigma  3.48 %, T  6.23 h,    75.5 +-  24.5 node-h, slowest/mean 1.21
  arc5   0.1 Hz: sigma  7.69 %, T  5.88 h,   347.7 +- 112.8 node-h, slowest/mean 1.72
  arc5   0.3 Hz: sigma  6.77 %, T  4.21 h,   192.9 +-  62.6 node-h, slowest/mean 1.52
  arc5     1 Hz: sigma  6.53 %, T  3.73 h,   159.0 +-  51.6 node-h, slowest/mean 1.46
  arc5     3 Hz: sigma  7.58 %, T  4.02 h,   231.0 +-  74.9 node-h, slowest/mean 1.79
  arc5    10 Hz: sigma  7.90 %, T  3.97 h,   247.3 +-  80.2 node-h, slowest/mean 1.97
  arc5    30 Hz: sigma  8.70 %, T  5.54 h,   418.9 +- 135.9 node-h, slowest/mean 1.46
  arc5   100 Hz: sigma  7.95 %, T  6.24 h,   394.5 +- 128.0 node-h, slowest/mean 1.55

adjoint, windows, no cancellation, eta 1 (3 at 100 Hz)
  arc0   0.1 Hz: sigma  0.86 %, T 13.64 h,    10.2 +-   3.3 node-h, slowest/mean 1.07
  arc0   0.3 Hz: sigma  0.81 %, T 10.40 h,     6.8 +-   2.2 node-h, slowest/mean 1.06
  arc0     1 Hz: sigma  0.76 %, T  9.15 h,     5.3 +-   1.7 node-h, slowest/mean 1.05
  arc0     3 Hz: sigma  0.65 %, T  9.01 h,     3.8 +-   1.2 node-h, slowest/mean 1.04
  arc0    10 Hz: sigma  0.96 %, T 10.31 h,     9.5 +-   3.1 node-h, slowest/mean 1.09
  arc0    30 Hz: sigma  0.93 %, T 17.83 h,    15.4 +-   5.0 node-h, slowest/mean 1.09
  arc0   100 Hz: sigma  1.50 %, T 27.08 h,    61.0 +-  19.8 node-h, slowest/mean 1.10
  arc3   0.1 Hz: sigma  3.80 %, T  5.23 h,    75.5 +-  24.5 node-h, slowest/mean 1.33
  arc3   0.3 Hz: sigma  2.92 %, T  3.93 h,    33.5 +-  10.9 node-h, slowest/mean 1.28
  arc3     1 Hz: sigma  2.62 %, T  3.50 h,    24.0 +-   7.8 node-h, slowest/mean 1.28
  arc3     3 Hz: sigma  2.83 %, T  3.57 h,    28.6 +-   9.3 node-h, slowest/mean 1.19
  arc3    10 Hz: sigma  2.73 %, T  4.04 h,    30.1 +-   9.7 node-h, slowest/mean 1.40
  arc3    30 Hz: sigma  2.11 %, T  6.26 h,    27.8 +-   9.0 node-h, slowest/mean 1.26
  arc3   100 Hz: sigma  4.14 %, T  9.55 h,   163.4 +-  53.0 node-h, slowest/mean 1.37
  arc5   0.1 Hz: sigma  8.80 %, T  5.12 h,   396.7 +- 128.7 node-h, slowest/mean 1.65
  arc5   0.3 Hz: sigma  7.22 %, T  4.02 h,   210.0 +-  68.1 node-h, slowest/mean 1.65
  arc5     1 Hz: sigma  6.12 %, T  4.09 h,   153.2 +-  49.7 node-h, slowest/mean 1.32
  arc5     3 Hz: sigma  4.31 %, T  4.01 h,    74.4 +-  24.1 node-h, slowest/mean 1.50
  arc5    10 Hz: sigma  5.93 %, T  4.18 h,   147.3 +-  47.8 node-h, slowest/mean 1.33
  arc5    30 Hz: sigma  7.28 %, T  6.36 h,   337.2 +- 109.4 node-h, slowest/mean 2.04
  arc5   100 Hz: sigma 10.33 %, T  9.17 h,   978.8 +- 317.6 node-h, slowest/mean 2.75

adjoint, windows, no cancellation, eta 1 (fresh)
  arc0    30 Hz: sigma  0.92 %, T 17.71 h,    14.8 +-   4.8 node-h, slowest/mean 1.10
  arc3    30 Hz: sigma  3.92 %, T  5.96 h,    91.4 +-  29.7 node-h, slowest/mean 1.29
  arc5    30 Hz: sigma  8.72 %, T  5.46 h,   415.3 +- 134.7 node-h, slowest/mean 1.63

adjoint, windows, no cancellation, eta 3
  arc0    30 Hz: sigma  0.68 %, T 10.50 h,     4.8 +-   1.6 node-h, slowest/mean 1.06
  arc3    30 Hz: sigma  2.68 %, T  4.02 h,    28.8 +-   9.3 node-h, slowest/mean 1.24
  arc5    30 Hz: sigma  5.06 %, T  3.70 h,    94.6 +-  30.7 node-h, slowest/mean 1.57

adjoint, windows, no cancellation, eta 3 (r6)
  arc0     1 Hz: sigma  1.40 %, T  2.26 h,     4.5 +-   1.4 node-h, slowest/mean 1.12
  arc0    10 Hz: sigma  1.52 %, T  2.23 h,     5.1 +-   1.7 node-h, slowest/mean 1.16
  arc3    10 Hz: sigma  5.95 %, T  0.88 h,    31.2 +-  10.1 node-h, slowest/mean 1.38

adjoint, no windows, no cancellation, eta 1 (r6)
  arc0     1 Hz: unusable, mean 5.63e-04 of the windowed result (-132 sigma); T  0.01 h
  arc3     1 Hz: unusable, mean 2.64e-05 of the windowed result (-38 sigma); T  0.01 h

adjoint, no windows, no cancellation, eta 3 (r6)
  arc0    30 Hz: unusable, mean 3.69e-04 of the windowed result (-107 sigma); T  0.01 h

adjoint, no windows, cancellation A, eta 1, 3 at 100 Hz (r6)
  arc0     1 Hz: unusable, mean 2.94e-04 of the windowed result (-132 sigma); T  0.01 h
  arc0   100 Hz: unusable, mean -1.75e-05 of the windowed result (-67 sigma); T  0.01 h

forward, cancellation A, eta 1, 3 at 100 Hz (one run gives all 12 detectors)
    0.1 Hz: T 1.01 h; arc0   0.70+-0.23, arc3   0.87+-0.28, arc5   2.78+-0.90, det0   0.82+-0.27, det3   2.99+-0.97, det5  15.63+-5.07
    0.3 Hz: T 0.83 h; arc0   0.66+-0.21, arc3   1.21+-0.39, arc5   2.35+-0.76, det0   0.80+-0.26, det3   3.21+-1.04, det5  23.54+-7.64
      1 Hz: T 0.77 h; arc0   0.68+-0.22, arc3   1.73+-0.56, arc5   2.73+-0.89, det0   0.57+-0.18, det3   4.83+-1.57, det5  17.04+-5.53
      3 Hz: T 0.77 h; arc0   0.42+-0.13, arc3   0.89+-0.29, arc5   2.23+-0.72, det0   0.37+-0.12, det3   3.35+-1.09, det5  16.48+-5.35
     10 Hz: T 0.76 h; arc0   0.50+-0.16, arc3   0.75+-0.24, arc5   2.28+-0.74, det0   0.56+-0.18, det3   4.86+-1.58, det5  22.81+-7.40
     30 Hz: T 0.77 h; arc0   0.27+-0.09, arc3   1.10+-0.36, arc5   4.13+-1.34, det0   0.39+-0.13, det3   4.18+-1.36, det5  53.56+-17.38
    100 Hz: T 0.64 h; arc0   0.73+-0.24, arc3   4.47+-1.45, arc5  18.19+-5.90, det0   1.92+-0.62, det3  23.92+-7.76, det5  97.13+-31.51
```
