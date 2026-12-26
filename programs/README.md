# How Many Straight Loops Fit Around a Solid? Programs and data

In this folder "the paper" means the complete proof, `../proof/loops-proof.pdf`. Numbers of lemmas and propositions are those of that text.

This folder belongs to the paper of the same name by Hanyu Yang. The definitions and the proofs are there. The formula for long boxes is proved by hand. The numbers for the octahedron, the icosahedron and the dodecahedron and the table for boxes with sides 1, 1, h, where h lies between 1/8 and 2, rest on these programs.

**One command repeats everything:** `./verify.sh WORKDIR`. It needs g++ and Python 3 (standard library only) and takes about ten minutes on four cores. The last line must be `ALL OK`. The output of one run is in `results/verify.txt`.

The programs and this text were produced by large language models (Claude, by Anthropic), directed by the author. At the time of writing no person has checked them.

| folder | what it holds |
|---|---|
| `search/` | The first program. `loops.py` finds all loops on a solid, with whole numbers only. `heights.py` does this for all heights h between two bounds, and `height_table.py` checks that no height is left out and prints the table. `certificate.py` writes what the second program needs |
| `second/` | The second program. `check.py` confirms that the search left out no direction, that every closed range is rightly closed, and that the list of loops is right. `check_heights.py` does this for all end points and for two heights in each interval |
| `count/` | The third program. `count.cpp` counts the loops directly from the definition, among all segments up to a given length. `compare.py` runs it on 62 boxes |
| `icosahedron/` | `compare.py` compares the thirteen loops on the icosahedron with the eleven of Nara and O'Rourke and prints the two that are not in their list |
| `tests/` | `long_boxes.py` builds the loops of the proof for long boxes from their slopes and compares them with the search. `damaged.py` plants errors, and the second program must refuse all of them |
| `results/` | `verify.txt`: the output of one run. `heights.txt`: the number of loops for every h between 1/8 and 8. `cube.txt`, `octa.txt`, `icosa.txt`, `dodeca.txt`: the loops, one of each kind |

In the lists of loops, the corners of a loop come in the order in which it passes them, and the squared lengths of the segments in the same order. The edges of the solids have length 1, and `phi` is (1 + sqrt 5)/2.

License: MIT, see `LICENSE`.
