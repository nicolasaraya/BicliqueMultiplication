# Biclique Multiplication

A lightweight guide to building the biclique extractor and matrix multiplicator,
creating the bundled datasets, and running the provided experiments.

## Setup

| Command | Description |
| --- | --- |
| `make` | Builds `modules/BicliqueExtraction` and `modules/Multiplicator`. |
| `make sync` | Synchronizes external repositories used by the project. |
| `make build_cnr` | Generates `datasets/cnr-2000-hc.txt`. |
| `make run_cnr` | Runs the squared-power experiment with bicliques on `cnr-2000-hc.txt`. |

## Biclique Extractor

```bash
./biclique_extractor --file <path/to/input.(txt|bin)> [options]
```

Useful flags:

- `--saveTxt`: store the output in a human-readable text file.
- `--saveBin`: store the output in binary format (enabled by default).

Running the extractor will produce `<input>_compressed` and `<input>_bicliques`
files that serve as inputs for the `ng` multiplicator.

Refer to `modules/BicliqueExtraction/README.md` for the full list of parameters
and tuning tips.

## Matrix Multiplicator

```bash
./ng <compressed_graph> <bicliques>   # multiply with bicliques
./ng <compressed_graph>               # multiply without bicliques
```

The tool accepts either a compressed graph plus its biclique representation, or
only the compressed graph when bicliques are not required.

## Row-anchored multiplication (no repeated edges)

`modules/Multiplicator/anchored_boolean.cpp` computes X x Y so that every edge
of the result is stored exactly once (in the residual or in one biclique), and
the result keeps the same format (CSR residual + bicliques with marks), so it
can be multiplied again.

1. **Anchors.** Each biclique (S, C) of X, and each residual row i of X as a
   star ({i}, Rx(i)), yields one candidate S x D, where D is the union, over t
   in C, of Ry(t) and of the Cy of the bicliques in marks(Y)[t]. The four parts
   (Rx·Ry, Rx·By, Bx·Ry, Bx·By) are computed together and S never changes.
2. **Subtract what is covered.** Candidates are processed by decreasing
   |S|·|D|. The rows of each one are grouped by signature (the candidates
   already processed that contain them) and each group keeps D minus the
   columns its signature already covers.
3. **Fuse** pieces with exactly the same columns into one biclique.
4. Pieces with |S|·|C| < 100 or a side of size 1 go to the residual CSR; the
   rest are output bicliques.

```bash
make ng_anchored
./ng_anchored <compressed.bin> <bicliques.bin> P [--check K] [--min-area A] [--min-side S] [--save]
```

It computes A^2, A^4, ... up to A^P by squaring, like `pow4`. `--check K`
compares K random rows of every power with a direct computation over the
expanded input and counts repeated cells. `--save` writes
`*_anch<p>_cm.bin` / `*_anch<p>_cb.bin`.

Measured on A^4 = (A^2)^2 (single thread; same extractor output as input; bpe
from the bytes `saveBin` writes, over the distinct edges of A^4):

| | web-Stanford: time | peak heap | bpe | web-Google: time | peak heap | bpe |
|---|---|---|---|---|---|---|
| `powBicl` twice (`pow4`, without writing files or expanding to CSR) | 25.5 s | 2.17 GB | 10.4 | 62.0 s | 4.32 GB | 15.2 |
| `ng_anchored 4` | 4.5 s | 0.93 GB | 4.4 | 13.4 s | 2.09 GB | 8.5 |

`powBicl` stores each edge of A^4 2.3 (Stanford) and 2.5 (Google) times on
average; `ng_anchored` stores it once.
