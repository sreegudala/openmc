# Check 3: the deck with the fuel cut at z = -10 cm

msrnoise 365de00, openmc-dev 7ee490a17, host NETL-A94395-KC.

- 114 fuel cells cut; cells 3880 -> 3994. Local cut planes: 26.19844, 46.70600 cm (the fuel universes are shifted in z).
- 20000 random points in R1, a quarter of them within about 10 microns of the cut: 6146 in fuel (z -38.39 to 19.01 cm), 13854 elsewhere, 0 wrong.
- Static MG run, 20000 x (20 + 40): halves from cells against mesh R1, relative difference +4.4e-16 (lower), +0.0e+00 (upper); lost particles 0.
- Against the uncut deck: k -234 ± 158 pcm; lower half's share 0.2168 against 0.2213.

Split: PASS
