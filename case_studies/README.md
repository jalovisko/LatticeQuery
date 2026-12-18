# Case studies

Research and experiments built around LatticeQuery that are not part of the
tool itself. Each folder is self-contained, has its own README and lists its
extra dependencies in a `requirements.txt`; nothing here is installed with
LatticeQuery.

| Folder | Topic |
|---|---|
| [`gpu_homogenization`](gpu_homogenization) | Effective elastic properties of lattice unit cells with FFT-based homogenization on the GPU (cuFFT via CuPy). First step towards ML-driven design of graded lattices. |
| [`high_order_meshing`](high_order_meshing) | Periodic curved quadratic tetrahedral meshes of unit cells with solver-aware adaptivity, and finite-element homogenization on the GPU. Includes a check of the FFT dataset. |
