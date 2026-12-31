# Optimal eight-output distillation at p = 1/1000

[QArena #51](https://qarena.ai/b/distill/s/51) · [Ranked instance](https://qarena.ai/b/distill/leaderboard?i=tri96-k8-p1000) · [Witness](witness.json) · [Exact score](score.json)

Read [the main proof](proof.md), [the projected-support exclusions](supports.md) and [the logical-space enumeration](logical.md) together. All three form the proof. The result is a computer-assisted optimum under the published verifier, relying on two earlier classification inputs. These are the shorter-length output-rank bounds and three unital support counts from [Wills, Jain and Singh](https://arxiv.org/pdf/2609.30860v2). The relevant public data are bundled and checked.

## Offline verification

Run from the extracted package directory. Use a 64-bit Linux environment, Python 3.10+ and a C++20 compiler supporting signed 128-bit integers, such as recent GCC or Clang. No Python packages, solver, external libraries beyond the standard compiler runtime, network or QArena account are needed. Keep assertions enabled.

```sh
python3 -I -B check.py
python3 -I -B replay.py
```

The short check reads all 74 published two-objective frontier representatives, computes both shorter-length rank bounds, verifies every row condition, and checks the witness and all recorded ties with exact direct probability propagation. The full replay builds all search programs in a temporary directory, independently reconstructs the 16 score ties from scratch and then repeats the short check on those new records. Allow several minutes for the single-process search. Most time is spent in the 55-input, eight-stabilizer, two-pair projection. This branch covers over two billion sheet choices. Compiler and hardware affect the runtime.

The default compiler command is `c++`. Use the environment variable `CXX` to override it. To keep intermediate files use a fresh dedicated directory with

```sh
python3 -I -B replay.py --work ./replay-work
```

The diagnostic `--stage` option re-runs named parts in such a directory. Run `data` first to generate the shared support table. The remaining stages are `seven` for both lengths at stabilizer rank seven, `nine` for both at rank nine, `cost` for rank-eight competitive acceptance at length 56, `four` and `two` for the two rank-eight exclusions at length 55, and `score` for all output ties returned by `seven`. Running only a diagnostic subset does not verify the full optimum.

The additional [Lean file](Bounds.lean) checks integer bounds and the exact cost and error identities from the two displayed weight enumerators. It is a separate arithmetic check. It does not formalize the classification inputs, geometric arguments or search. It uses Lean 4.36.0 with no external modules.

```sh
lean -j 1 Bounds.lean
```

## Reference results

| Check | Expected result |
|---|---|
| Catalogue | 1,321,442 records, no unresolved equivalence ties |
| Seven-variable cubic tensor census | 12 classes with total labelled mass 34,359,738,368 |
| Rank seven, marked | 4,022 centered inputs, no admissible output |
| Rank eight, marked | 2,059,796,480 and 478,185,472 sheet assignments, 6,122 final marked tests, no admissible output |
| Rank nine, marked | 13,971,200 lift assignments, zero after the bilinear test |
| Rank nine, outside | At most 230 triples, below the 236 threshold |
| Rank eight, outside | Four surviving triple counts, all strictly worse on acceptance |
| Rank seven, outside | 170 supports after the rank tests, 340 output-space runs, 16 hits, one score |

The 16 lines in [ties.txt](ties.txt) each contain physical length, redundant dimension, radical mask, number of stabilizers, then stabilizer and logical row masks. Site zero is the least significant bit. The checker compares the actual subspaces and exact scores. The supplied tie file has SHA-256 `fd0555c6a829b8962ff8cf93dd1e72965de03e0d2d691301c58ed17793fcad31`.

## Official verifier

From the root of the [distill verifier bundle](https://qarena.ai/b/distill/verifier), version `f6301b6244a3`, run

```sh
python3 -I -B verifiers/run_one.py distill tri96-k8-p1000 /path/to/optimal-eight/witness.json
```

| File | SHA-256 |
|---|---|
| witness.json | `8f25ce7610af755cbd21b70b12e35b7149df922e23315445817de3c7b184b87c` |
| verifiers/distill.py | `bb10fbb690a2d4cdcebaf25253cfa0bb64703a92aade2228401dc92676ecb9ee` |
| instances/distill/tri96-k8-p1000.json | `3b72fa7ddcc92de1f0d443755e652092ab9850586689091937b5eafee73e7bbb` |

## Sources and attribution

[Adam Wills's data, version 1](https://doi.org/10.6084/m9.figshare.33717319.v1), copyright 2026 Adam Wills, are included under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The file `data/pareto_frontier.json` is unchanged. It is the two-objective frontier over length and row count, partitioned by output class and exact distance. The three table files are decompressed selections from `space_catalogues.zip`, with all members in each selected sector concatenated in path order and no record changes. [Data provenance](data/README.md) gives paths and checksums. The original authors retain credit for the earlier classification and data.

The witness, new proof and independently written checking code by @dsouvage are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). OpenAI Codex assisted with derivation, implementation, checking and writing.
