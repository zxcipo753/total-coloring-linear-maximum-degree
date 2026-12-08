# Total coloring graphs of linear maximum degree

Qian Peng (corresponding author) and Peiwei Wu. Correspondence to `qianpeng@student.unimelb.edu.au`. [Qian Peng's ORCID](https://orcid.org/0009-0009-2486-2485) | [Peiwei Wu's ORCID](https://orcid.org/0009-0008-3096-1669)

For every $\varepsilon>0$, every sufficiently large $n$-vertex simple graph with $\Delta(G)\ge\varepsilon n$ satisfies $\chi''(G)\le\Delta(G)+2$. The result allows isolated vertices, arbitrary cliques, disconnected graphs, and both order parities. The general case $\Delta=o(n)$ remains open. [Manuscript](paper/main.pdf) | [LaTeX source with the figure](paper/main.tex) | [Citation metadata](CITATION.cff)

Part I embeds the graph in a regular supergraph, balances one exterior edge coloring, and chooses vertex colors and spares for every piece. Part II gives a self-contained variant of the prescribed-palette proof of Chen, Folz and Shan, with explicit circuit routing, a rooted fractional correction and a quantitative hypergraph matching. [Prescribed-palette theorem, Theorem 2.3](https://arxiv.org/abs/2611.32763v2) | [Pseudorandom hypergraph matchings, Theorem 1.2](https://doi.org/10.1017/S0963548320000280)

## Reproduce the finite checks

From the repository root, run the following command with Python 3.8 or later. The verifier uses the standard library and one thread.

```sh
python3 -B scripts/verify_general_total_coloring.py
```

A successful run prints `PASS` and writes the deterministic mathematical results to the [verification summary](verification/summary.json). Checks include all 1,098 labeled graphs on two through five vertices for the regular completion, three explicit glued total colorings, simultaneous balancing with unmarked and same-group path ends, and 400 shore allocations. Exact rational calculations check the ordinary triangle transfer and four residual norms on a bipartite rectangle.

The circuit tests check both states of 2,975 physical gadgets and their 61,425 private edges. They use private free vertices. The manuscript proves the embedding in a general host, convergence of the corrections, the matching estimate and the large-order conclusion. [Verification program](scripts/verify_general_total_coloring.py)

## Build the manuscript

```sh
tectonic paper/main.tex
```

The PDF is written beside the source. Figure 1 is drawn in TikZ and the bibliography is included in the source.

## License

The manuscript and figure are licensed under CC BY 4.0. The verification program and its output are licensed under the MIT License. [License terms](LICENSE)
