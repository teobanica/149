# Commuting families of Hadamard matrices 1: affine dimension

**T. Banica and S. Pineda Montoya** (2026)

[Paper (PDF, 36 pages)](149.pdf) · [LaTeX source](149.tex) · [Code and reference files](code149/)

[Hexagon 2612.11656](https://hexagonmath.org/2612.11656v1) · [Zenodo 10.5281/zenodo.25772715](https://doi.org/10.5281/zenodo.25772715)

## What can a single column swap change?

In the order 4 family $A_q$, the $(2,2)$ entry of $A_q A_r-A_r A_q$ is $2(r-q)$. No two distinct members commute. Exchange columns 2 and 3 in every matrix and the resulting family commutes pairwise.

[Theorem A](149.pdf#page=2) bounds the number of independent phases in a commuting affine family, including the scalar phase. At order $m^2$ the sharp bound is $m(m+1)/2$. A symmetric $m\times m$ phase table attains it. At nonsquare orders $N$ the upper bound is $\lfloor N/2\rfloor$.

For Fourier factors of orders $m,n$, attaining the product bound depends on whether the two groups have a [common quotient](149.pdf#page=12) of order $\gcd(m,n)$.

## Reproducing the calculations

Use Python 3.10 or later with the standard library. Keep Python assertions enabled. The directory called `code1-5-6` in the paper is [code149/](code149/) here.

Start in the repository root.

```sh
cd code149
python3 -B check.py
```

[check.py](code149/check.py) runs ten CPU calculations. These include the order 4 commutator, all $9!$ column permutations in the order 9 example and the winding number tests. [block_cpu.py](code149/block_cpu.py) independently recovers the histogram of all $48^4$ labelled block placements.

### Optional CUDA runs

The CPU checks above work without a GPU. To repeat the GPU calculations, run the following in `code149/` with the NVIDIA CUDA toolkit. The reference device used `sm_86`. Adjust the architecture flag for your GPU.

```sh
nvcc -O3 -std=c++17 -arch=sm_86 placements.cu -o placements
./placements > placements.cuda.out
```

Compare the numerical results with the archived runs. Device names, timings and build notes may differ.

The reference for [placements.cu](code149/placements.cu) is [cuda_run.txt](code149/cuda_run.txt).

## Building the paper

Run `pdflatex 149.tex` three times from the repository root to resolve the contents and cross-references. The [computational section](149.pdf#page=35) describes how the programs relate to the proofs.
