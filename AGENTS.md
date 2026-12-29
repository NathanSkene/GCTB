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
