# How Many Straight Loops Fit Around a Solid? Complete proof and programs

Supplement to the paper "How Many Straight Loops Fit Around a Solid?" by Hanyu Yang.

**Result.** The number of simple closed quasigeodesics through at least one vertex, up to symmetry: 11 for the octahedron, 13 for the icosahedron, 25 for the dodecahedron, and 18 + floor(h) + 4 ceil(h) for a box with sides 1, 1 and h > 2.

The paper explains the result and the idea of the proof. This repository has the rest.

## Files

- `proof/loops-proof.pdf`: the complete proof. The LaTeX source is next to it.
- `programs/`: the programs, the data and their description, `programs/README.md`.
- `SHA256SUMS`: checksums of all files. `./check_files.sh` compares them.

## Check the computer part

Run `cd programs && ./verify.sh WORKDIR`. Time: about ten minutes on four cores. What each step needs is in `programs/README.md`.

## How this was made

The arguments, the programs and the text were produced by large language models (Claude, by Anthropic), directed by the author, and reviewed by such models. No person has checked the proof. It has not been peer reviewed.

## Licence

Everything in `programs/`: MIT. Everything else: CC BY 4.0. See `LICENSE`.
