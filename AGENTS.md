For changes to parallel LD construction, build the source and run
`python3 tests/block_ld.py scr/gctb`. Keep generated panels and binaries out of Git.

For changes to the GWFM tempered updates, run
`python3 tests/seeded_gwfm.py scr/gctb`. Launch fresh processes and compare
the chain and marker outputs with a fixed seed. Retain a changed-seed control.
Check the sparse draw header and coordinate order, burn-in, thinning,
replayed credible sets and malformed input rejection in seeded_gwfm.py.

For speed changes retain a matched numerical reference for the same
sampler order. Check SBayesRC output and GWFM saved draws and credible
sets at one thread, then run both integration tests.

For scalar diagnostic changes, keep reporting separate from the legacy
accumulators used in mixture selection. Run the following from the project
root in addition to both integration tests.

```sh
c++ -std=c++11 tests/scalar_moments.cpp -o /tmp/gctb-scalar-moments
/tmp/gctb-scalar-moments
python3 tests/scalar_diagnostics.py scr/gctb --reference /path/to/previous/gctb
```

Use the same toolchain for both binaries. Check large count complements,
degenerate chains and independent reconstruction of count statistics from
retained draws. Compare seeded variant results, binary draws and GWFM
credible sets against the reference.
