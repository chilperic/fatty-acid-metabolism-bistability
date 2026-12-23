# This model has at most one steady state

Added in December 2026. The thesis (section 4.4) derives conditions for two stable states of this model. A later check shows that those conditions cannot be met with positive parameters: the model has at most one steady state, so it cannot act as a switch.

## Proof

Write `S1` acetyl-CoA, `S2` malonyl-CoA, `S3` fatty acids, `S4` triglycerides, and let all parameters be positive. At a steady state all four balances are zero.

1. **Triglycerides.** `k3 + r3(S3) = r5(S4) + γ S4`. The left side rises with `S3`, the right side rises with `S4`. So `S4` is a rising function of `S3`.
2. **All carbon.** Adding the four balances gives `k1 + k2 + k3 = α S1 + β S3 + γ S4` (the malonyl-CoA balance says `r1 = r2`). So `S1` is a falling function of `S3`.
3. **Malonyl-CoA.** `r2(S2) = r1(S1, S3)`. The rate `r1` rises with `S1` and falls with `S3`. Along steady states it therefore falls as `S3` rises, and so does `S2`.
4. **Fatty acids.** With step 1, `r5 − r3 = k3 − γ S4`. The balance becomes

   `F(S3) = k2 + k3 − γ S4 + r2(S2) − r4(S3, S2) − β S3 = 0`

   As `S3` rises, `−γ S4`, `r2` and `−β S3` fall. The rate `r4` rises with `S3` and is blocked less as `S2` falls, so `−r4` falls too. `F` falls strictly, so it is zero at most once.

There may be no steady state at all: if `r1` is larger than the top speed `V2`, malonyl-CoA keeps rising.

`tests/test_one_steady_state.py` checks each step and counts the zeros of `F` for random parameters.

## What this means

- The equations, the simulations and the steady-state tools in this repository are not affected.
- Two stable states would need a different mechanism, for example a product that speeds up its own making.
- The proof is about these equations. It does not say that the liver has no switch.
- It says nothing about whether the steady state is stable. Check that with `scripts/03_stability_diagnostics.py`.
