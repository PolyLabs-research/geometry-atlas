# Stop 36, amendment 1 (2026-12-11): a better measure for the decay of the diffraction pattern

Registered after the first judged build and before the measure it asks for was computed.

## What I had seen

The whole first build and its judge. For O2 (c), measured as the prediction prescribes (the largest value
of |F|^2 over |k| from 50 to 100 against 100 to 200, turned into an exponent), the exponents were: along a
normal -2.00, -1.94, -2.13, -1.98, -1.96, -1.88 for n = 3 to 8 (all within 0.15 of -2); through a corner
-2.00, -2.13, -1.96 for n = 3, 5, 7 (within 0.15 of -2) and -3.83, -3.67, -4.59 for n = 4, 6, 8, which are
0.17, 0.33 and 0.59 from -4. So O2 (c) fails as written, and O2 with it. I had not computed any other
measure of the decay.

## What was wrong

The rule of measurement, which was mine. |F|^2 oscillates under its envelope, and the largest value in a
window is taken at the first crest inside it; the crest can sit anywhere within one period of the
window's lower end. For a k^-4 envelope at |k| = 50 with a period of a few units, that alone moves the
"exponent" by several tenths. The tolerance of 0.15 had no basis.

## O2b (new)

Multiply the intensity by the power it is said to fall with. For n = 3 to 8: the largest value of
|F|^2 |k|^p over |k| from 50 to 100 and over |k| from 100 to 200 agree within 15%, with p = 2 along the
normal of a side (all n) and through a corner for n = 3, 5, 7, and p = 4 through a corner for n = 4, 6, 8.
(With p wrong by 1 the two values would differ by a factor near 2.) O2 as committed stays FAILED.
