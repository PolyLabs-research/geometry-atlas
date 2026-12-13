# How many times a prime divides: predictions before any code

2026-12-13. Michael chose "a picture for the carries" ("Agree"). Written and committed before scripts/carries_data.py
exists. Follows docs/pascal/predictions.md (the "whether" study, 10 of 10 held).

## The object

The n-cube's corners are strings of n zeros and ones; layer k has C(n, k) corners. The earlier study turned blocks of
coordinates all together and explained WHETHER a prime p divides C(n, k). Kummer says HOW MANY times: the number c of
carries when k and n - k are added in base p.

The group here: lay the coordinates out in chunks as before (level i: the first p^i floor(n / p^i) coordinates in chunks
of p^i). For every chunk at every level, one generator turns that chunk alone by p^(i-1) places. Chunks now turn
independently, where before they all turned together. The group these generators make permutes coordinates, so it is
a group of symmetries of the cube and keeps every layer.

## Checks, with the expected result

G1. The group's size (Legendre's formula, from memory). It has v_p(n!) = sum of floor(n / p^i) generators and exactly
p^v_p(n!) elements, the full power of p dividing n!, so it is a Sylow p-subgroup of the coordinate permutations.
Built by closure (every product of generators) for p = 2, 3, 5, 7 and n from 1 to 20. Holds if every size is right.

G2. The main claim (my reasoning, moderately sure). In every layer k, the smallest orbit (group of corners the group
moves among themselves) has exactly p^c corners, c = carries adding k and n - k in base p. Orbits found by joining every
corner to its images under every generator, over all 2^n corners, p = 2, 3, 5, 7, n from 1 to 20, every k.
Holds only if all layers agree.

G3. The leftover. The number of smallest orbits in layer k is not divisible by p, and C(n, k) / p^c leaves the same
remainder mod p as that number. (Implied by G2 and Kummer; counted directly here.) Same range.

G4. The leftover by digits (Anton, Stickelberger, Hensel; from memory, names unsure).
C(n, k) / p^c = (-1)^c times the product over base-p digits of n_i! / (k_i! r_i!) (mod p), with r = n - k.
Rows 0 to 600, primes 2, 3, 5, 7, 11, 13, every entry. Holds if every entry agrees.

## Not predicted, reported as read

How often the smaller group of the earlier page (chunks turning together) gives a smallest orbit that is NOT p^c.
The page's picture. Any reading beyond the checks.
