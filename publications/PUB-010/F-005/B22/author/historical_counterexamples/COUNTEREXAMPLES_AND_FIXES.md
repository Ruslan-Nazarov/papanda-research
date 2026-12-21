# Historical Audit Counterexamples & Verified Fixes (Transparency Log)

1. **GPT S17/S18 shared-placement counterexample (FIXED in `B18-FJ`..`B22-FJ`)**:
   - Shared `(15,45)`/`(21,63)` placement gave `1193/5880` (`0.202891`), violating the true mixed-free lower bound `127/588` (`0.215986`).
   - `B18-FJ`..`B22-FJ` decouple `cond_mix` completely, yielding `219/980` (`0.223469`) >= `61/280` (`0.217857`) (`0/300` exact `Fraction` violations).
2. **Stage 18 `geo_sq` extra `1/omr` factor (FIXED in `B20-FJ`..`B22-FJ`)**:
   - Stage 18 had an overly conservative extra `1/omr` factor (`4/3` for 5-adic, `6/5` for 7-adic). Fixed to exact `q*(A^2 + 2*A*r/omr + r*(1+r)/omr^2)` in Stage 20–26.
3. **Stage 22 `%.12f` JSON truncation (FIXED in `B22-EXPORT17G` / Stage 23)**:
   - `%.12f` truncation caused apparent `Dec40 > FE_UP` (`+4.672e-13`, `215/530`). Changing only `printf` to `%.17g` yielded `0/530` failures and `max(Dec40 - FE_UP) = -1.879e-14`. Prior speculative attribution to GCC was retracted.
4. **Stage 22 `B-22-FJ-22-17-7DIV` cross-branch failure (FIXED in Stage 22)**:
   - Initial `th[0]=300` passed `(1,3,0,0)` (`0.995175`) but failed `(1,3,0,2)` (`1.00291681`). Adjusted to `th[0]=285`, closing all `100/100` configs (`0.99792588`).
5. **Stage 22 `RS1962` unconstrained 5-simplex failure (OPEN / NOT USED)**:
   - Representative `E[u^k]` gave `0.360904` (`k=2.2`), uniform-simplex worst-case gave `0.427838`, but unconstrained single-class worst-case gave `1.269470 > 1`. Recorded honestly as `BARRIER_FAIL`.
