# A sharp Nordhaus–Gaddum inequality for the normalized Laplacian spectral gap

[Read the manuscript (PDF)](FKK-LAA.pdf) · [LaTeX source](FKK-LAA.tex)

The manuscript proves the conjecture of Faught, Kempton and Knudson on the normalized Laplacian spectral gaps of complementary graphs. For every finite simple graph of order $n \ge 5$, at least one of the two gaps is at least $2/(n-1)$. Equality holds exactly when one graph consists of two equally large cliques sharing a single vertex. Isolated vertices contribute zero eigenvalues.

## Reproduce the two exact calculations

From the repository root, run the following commands with Python 3.10 or later. Both programs use only the standard library.

```sh
python3 supplement/verify_geodesic.py
python3 supplement/verify_p4.py 5 13
```

The first program uses rational arithmetic to check the shortest-path inequalities for all orders $n \ge 14$. Both lines of output should report an empty list of surviving degree pairs. The second program uses integer matrix tests to certify the cases of orders 5 through 13. Its final line should read `13 24310 206240 115275`. The complete expected outputs are in [geodesic-results.txt](supplement/geodesic-results.txt) and [p4-results.txt](supplement/p4-results.txt).

## Compile the manuscript

With a TeX distribution that includes `elsarticle` and `latexmk`, run the following command in the repository root.

```sh
latexmk -pdf FKK-LAA.tex
```
