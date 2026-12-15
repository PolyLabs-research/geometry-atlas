# Type D, stage 21: the swap twist is the exchange of the two tableaux. Predictions

2026-12-15. Michael: "go on 1 2 3". Item 2 of stage 19's next steps: the swap twist as an operation on bitableaux.

**The twist (stage 14, E4; proved for two rows in stage 13).** For every ν with n ≤ 10, the graded pieces satisfy

g(ξ*) = q^{2|ξ| − n} · (α;β) ↦ (β;α) · g(ξ),

where ξ* = ν − ξ is the orbit with B and D columns exchanged. Read through stage 19's rule, it says something about copies. The
copies of (α; β) at level ξ in degree e correspond one for one to the copies of (β; α) at level ν − ξ in degree e + 2|ξ| − n.

## The candidate (found on a look at n ≤ 7)

Exchange the tableaux: T = (T′; T″) ↦ T* = (T″; T′). T* has shape (β; α) and the same content ν.

On the look, every copy with n ≤ 7 (19,286 of 19,286) satisfied both:
- (i) L(T*) = ν − L(T), componentwise;
- (ii) deg(T*) = deg(T) + 2|L(T)| − n.

Since deg(T) = |β| + 2(n(ν) − charge(w(T′)w(T″))), (ii) is the same as

|L(T)| = |α| + charge(w(T′)w(T″)) − charge(w(T″)w(T′)).

So the size of a copy's level, the number of boxes in the D-type columns it survives, is a cyclage statistic: the change in charge
when the outside word is moved behind the sign word. scripts/typeD_stage21_look.py records the look.

## Checks (registered before any n ≥ 8 computation)

| | Check | Prediction |
|---|---|---|
| W1 | L(T*) = ν − L(T) for every bitableau T of content ν, every ν with 8 ≤ n ≤ 11 | holds for every copy |
| W2 | deg(T*) = deg(T) + 2\|L(T)\| − n, same range | holds for every copy |

**What W1 and W2 give.**
- Together with stage 19's rule they give the twist as an explicit bijection on copies, and so E4 for every n where the rule holds.
- Conversely, the rule, W1 and the twist together pin down the levels of both T and T*.

**Reads (not predicted).**
- Do the block counts complement too, N_j(T*) = ν_j − N_j(T) for every head j? For the first block this is automatic: the 1s of T″
  are those not in T′.
- How the charge change charge(w(T′)w(T″)) − charge(w(T″)w(T′)) is spread, compared with |α|.

## Amendments

Allowed only before the first full run, and recorded here with their reason.
