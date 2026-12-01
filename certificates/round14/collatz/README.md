# Rank-return checks

Run `python collatz/verify.py` from the package root for the buffered conclusions. Add `--sharp` to replay the sharper rows. Both modes use Python's integer and rational arithmetic and read four exact time-block price vectors. Add `--full` to regenerate the vectors and the full transcript (the compiler must provide C++17 and the GMP/GMPXX development headers and libraries). The vectors contain all 15 prices for each exact width and time-block length. They were generated with `five.compute(beta,L=L,return_prices=True)`; their keys encode the block length and exact rational excess width. The full run also checks all 15 prices against the independent pure-Python dynamic program on two small blocks.

The file proof.md gives the new calculations, all finite-range and large-period dependencies, and the signed, rational and positive controls. The interval widths apply to all primitive positive integer cycles. The computation assumes the earlier rounds' explicitly identified finite-range height/return theorems and does not rescan candidate integer orbits. The five-multiplier lower-range result was verified with finite period and height cutoffs. None of the tests depend on five-multiplier convergence.

The minimal source dependencies copied from earlier packages are:
- three_inherited.py is Round 13 payoff/tail_costs.py, supplying outward scalar logarithms and the fixed classical trimming parameters.
- five_inherited.py is Round 12 pay/peel12.py, supplying the integer stencil family, directed dyadic log grid, binomial-product trimming constants and rigorous logarithm enclosures.
- sparse_inherited.py is Round 12 pay/sparse12.py, supplying the 1024-bin Gibbs normalization for five.

All other files in this subdirectory are generated or written for Round 14. The homogeneous cap used for the five-multiplier cycles is 14.518735351. The slightly stronger mesh_four_win.out value 14.518406921 has no effect on the buffered numerical headlines.

The optional `low_period/replay.py` reruns the imported classical and multiplier-five finite certificates, including explicit divergence-safe return tests in the plane of period and slope parameters. Its README maps each included file to its original construction. Adding `--full-cf` regenerates both multipliers' large continued-fraction heights.
