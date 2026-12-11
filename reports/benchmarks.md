# Izgara motoru benchmark'ı

Makine: arm64 / Python 3.13.5; sabit ε = 0.02 (ε/h = 5 … 82); en iyi 3 tekrar (4096²'de tek). `python benchmarks/run_benchmarks.py` ile yeniden üretilir.

| ızgara | yöntem | toplam [s] | ε-graf [s] | tepe bellek [MB] | Ω₋ε bileşeni | ε-kenarı | sonuç aynı |
|---|---|---|---|---|---|---|---|
| 256² | SciPy KD-Tree | 0.003 | 0.0010 | 2 | 13 | 0 | ✓ |
| 256² | numba uzamsal hash | 0.002 | 0.0007 | 2 | 13 | 0 | ✓ |
| 512² | SciPy KD-Tree | 0.010 | 0.0033 | 9 | 13 | 10 | ✓ |
| 512² | numba uzamsal hash | 0.009 | 0.0019 | 9 | 13 | 10 | ✓ |
| 1024² | SciPy KD-Tree | 0.041 | 0.0106 | 34 | 13 | 10 | ✓ |
| 1024² | numba uzamsal hash | 0.034 | 0.0044 | 34 | 13 | 10 | ✓ |
| 2048² | SciPy KD-Tree | 0.163 | 0.0365 | 136 | 13 | 10 | ✓ |
| 2048² | numba uzamsal hash | 0.138 | 0.0123 | 136 | 13 | 10 | ✓ |
| 4096² | SciPy KD-Tree | 0.866 | 0.1400 | 545 | 13 | 10 | ✓ |
| 4096² | numba uzamsal hash | 0.742 | 0.0336 | 545 | 13 | 10 | ✓ |

![benchmark](figures/benchmark.png)

ε-graf aşamasında hash hızlanması: 1.3×–4.2×. Toplam süreyi EDT'ler (SciPy, C) belirler; iki yöntemin C_∞ ve A_∞ maskeleri her boyutta birebir aynıdır.
