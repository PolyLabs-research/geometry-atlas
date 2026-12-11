# Stop 35, amendment 1 (2026-12-11): three numbers of V2 (c)

Registered before any stop-35 code existed and before anything of stop 35 was computed.

## What I had seen

Only the output of the script that wrote the predictions. It printed -1 for the three chances of V2 (c),
and I committed the predictions without reading that line. A chance cannot be -1: the numbers are wrong on
their face.

## What was wrong

The rule of V2 (c) stands as written: the chance of leaving through the middle half of a side is
1 - n q/pi, q being the angle at which the integral of (2 sin(n s/2))^(-2/n) from 0 reaches a quarter of
its value at 2 pi/n. My script evaluated that integral up to 2 pi/n with a rule that samples the end
point, where the integrand is infinite (the next corner), so the "quarter" was never reached. By the
symmetry of a side the quarter of the whole is half of the integral up to pi/n, which has no trouble at
its upper end.

## V2 (c), corrected numbers

0.857845, 0.728113, 0.628945 for n = 3, 4, 6 (within 4 standard errors of a million walks). The tolerance and the
rest of V2 are unchanged. (For a polygon of very many sides the same script gives 0.5120 at n = 50, near the
1/2 of a circle.)
