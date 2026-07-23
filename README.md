# GRACE

GRACE accelerates reconstruction and update processing in PMA-based dynamic
graph systems. This repository contains GRACE integrations for
[PPCSR](https://github.com/domargan/parallel-packed-csr),
[Terrace](https://github.com/PASSIONLab/terrace), and
[VCSR](https://github.com/DIR-LAB/VCSR).

## Project status

The paper "GRACE: Alleviating Reconstruction Cost in Dynamic Graph Processing
Systems" is accepted to ICDE 2026. See the
[official accepted-paper list](https://icde2026.github.io/accepted-papers.html).
The repository is a DataSys dynamic-graph research artifact; the three
integrated systems retain their respective upstream authorship and licenses.

## Implementations

- `PPCSR-GRACE`: PPCSR integration, built by the repository CI.
- `Terrace-GRACE`: Terrace integration and benchmark scripts.
- `VCSR-GRACE`: VCSR integration.

## Authors
* Hongru Gao

## References
<a id="1">[1]</a>
Abdullah Al Raqibul Islam, Dong Dai, and Dazhao Cheng. 2022. VCSR: Mutable CSR Graph Format Using Vertex-Centric Packed Memory Array. In 2022 22nd IEEE International Symposium on Cluster, Cloud and Internet Computing (CCGrid). 71–80. https://doi.org/10.1109/CCGrid54584.2022.00016

<a id="2">[2]</a>
Brian Wheatman and Helen Xu. 2021. A Parallel Packed Memory Array to Store Dynamic Graphs. In 2021 Proceedings of the Symposium on Algorithm Engineering and Experiments (ALENEX). 31–45. https://doi.org/10.1137/1.9781611976472.3.

<a id="3">[3]</a>
Prashant Pandey, Brian Wheatman, Helen Xu, and Aydin Buluc. 2021. Terrace: A Hierarchical Graph Container for Skewed Dynamic Graphs. In Proceedings of the 2021 International Conference on Management of Data. 1372–1385. https://doi.org/10.1145/3448016.3457313
