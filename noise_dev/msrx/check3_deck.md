# Check 3: the deck with the fuel cut at z = -10 cm

msrnoise 365de00, openmc-dev 515f4db69, host c318-016.ls6.tacc.utexas.edu.

- 114 fuel cells cut; cells 3880 -> 3994. Local cut planes: 26.19844, 46.70600 cm (the fuel universes are shifted in z).
- 20000 random points in R1, a quarter of them within about 10 microns of the cut: 6146 in fuel (z -38.39 to 19.01 cm), 13854 elsewhere, 0 wrong.
- Static MG run, 200000 x (50 + 400): halves from cells against mesh R1, relative difference +4.4e-16 (lower), -1.1e-16 (upper); lost particles 0.
- Against the uncut deck: k -9 ± 11 pcm; lower half's share 0.2181 against 0.2177.

Split: PASS
