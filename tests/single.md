# Second-round alignment in pannagram_n

The package configure script compiles the vendored msa_codex sources with
a C11 and C++17 compiler. Activate the pannagram environment (Python >= 3.10,
NumPy, R with processx and the usual pipeline dependencies including MAFFT).
Run from the repository root with the supplied handoff zip extracted outside
the package.

```sh
R CMD INSTALL .
python3 tests/single_pipeline.py
python3 tests/single_regression.py /path/to/handoff tmp/run-1 1
python3 tests/single_regression.py /path/to/handoff tmp/run-3 3
diff -qr tmp/run-1/actual tmp/run-3/actual
```

Use new output directories for each timed run. The regression test adds 30
bases at each end before the normal R cleanup, then calls check.py --actual
on the FASTA outputs. The pipeline test covers selection by comb_07,
an invalid input and retry with a different worker count, and comb_09.

Only pannagram_n.sh passes --refiner single. The checkpoint directory is
comb_08_mafft2_single. When upgrading an already completed project, explicitly
restart at the second alignment step with -s and its step number and use
-cleanup to regenerate downstream outputs. For an interrupted single run,
resume normally without cleanup.
