# Eight T states at 0.1% input error

[Proof](proof/optimal-eight/proof.md) · [Replay guide](proof/optimal-eight/README.md) · [Data sources](proof/optimal-eight/data/README.md) · [QArena archive](https://qarena.ai/proofs/distill/tri96-k8-p1000/tri96-k8-p1000-dsouvage-20261230.zip)

The winning protocol uses 56 inputs. The proof extends the published classification through length 54 with exact checks at lengths 55 and 56, then compares the scores using rational arithmetic.

| QArena instance | Proved optimum | Construction | Verified (UTC) |
|---|---|---|---|
| [tri96-k8-p1000](https://qarena.ai/b/distill/leaderboard?i=tri96-k8-p1000) | cost ≈ 7.4033894122 | [dsouvage #51](https://qarena.ai/b/distill/s/51) | 2026-12-30 |

The proof uses the classification by Wills, Jain and Singh. Adam Wills’s catalogue retains its original attribution and license in the data directory.

## Verification

The written argument combines computation with supporting Lean 4.36.0 results. The replay guide describes what each check establishes and which mathematical steps the reader must review.

The [proof directory](proof/) preserves all 39 files as QArena published them, including any original wording about pending review. [QArena](https://qarena.ai/u/dsouvage) lists the result under Proved Optimum.

Run `python verify_files.py` to check the file hashes. To compare against an independent download, run `python verify_files.py tri96-k8-p1000-dsouvage-20261230.zip` with the archive in this directory. These commands check file integrity. Follow the replay guide for the mathematical checks.

## Attribution

Dylan Souvage ([@dsouvage](https://github.com/dsouvage)) prepared this proof with AI assistance. The archived materials identify the prior work, contributions and checks. The [license notes](LICENSE.md) cover reuse and third-party material.
