# Mesh convergence

E is along z for the rod and [100] otherwise. The rod's reference is exact; the others use the quadratic mesh with the most unknowns, so its error is 0 by definition. The estimate is the adaptive method's own, summed over the six eigenmodes of the stiffness.

| case | elements | n | unknowns | density | E | error | smallest dihedral | estimate | solve (s) |
|---|---|---|---|---|---|---|---|---|---|
| rod, r = 0.2 | linear (Tet4) | 12 | 1764 | 0.12370 | 0.123699 | -1.56% | 36 |  | 0.3 |
| rod, r = 0.2 | linear (Tet4) | 14 | 3906 | 0.12456 | 0.124564 | -0.87% | 19 |  | 0.0 |
| rod, r = 0.2 | linear (Tet4) | 16 | 6000 | 0.12489 | 0.124890 | -0.62% | 21 |  | 0.0 |
| rod, r = 0.2 | linear (Tet4) | 20 | 9180 | 0.12510 | 0.125102 | -0.45% | 25 |  | 0.1 |
| rod, r = 0.2 | linear (Tet4) | 24 | 16200 | 0.12529 | 0.125291 | -0.30% | 22 |  | 0.1 |
| rod, r = 0.2 | linear (Tet4) | 30 | 29610 | 0.12543 | 0.125433 | -0.18% | 21 |  | 0.1 |
| rod, r = 0.2 | linear (Tet4) | 36 | 40284 | 0.12547 | 0.125470 | -0.15% | 35 |  | 0.2 |
| rod, r = 0.2 | linear (Tet4) | 40 | 57240 | 0.12551 | 0.125508 | -0.12% | 22 |  | 0.2 |
| rod, r = 0.2 | quadratic (Tet10) | 12 | 12024 | 0.12566 | 0.125661 | -0.00% | 36 |  | 0.1 |
| rod, r = 0.2 | quadratic (Tet10) | 14 | 26292 | 0.12566 | 0.125663 | -0.00% | 19 |  | 0.2 |
| rod, r = 0.2 | quadratic (Tet10) | 16 | 39840 | 0.12566 | 0.125663 | -0.00% | 21 |  | 0.2 |
| rod, r = 0.2 | quadratic (Tet10) | 20 | 63960 | 0.12566 | 0.125663 | -0.00% | 25 |  | 0.3 |
| rod, r = 0.2 | quadratic (Tet10) | 24 | 114192 | 0.12566 | 0.125663 | -0.00% | 22 |  | 0.4 |
| rod, r = 0.2 | quadratic (Tet10) | 30 | 211500 | 0.12566 | 0.125664 | -0.00% | 21 |  | 0.8 |
| rod, r = 0.2 | quadratic (Tet10) | 36 | 301752 | 0.12566 | 0.125664 | -0.00% | 35 |  | 1.3 |
| rod, r = 0.2 | quadratic (Tet10) | 40 | 428400 | 0.12566 | 0.125664 | -0.00% | 22 |  | 2.1 |
| gyroid, t = 0.1 | linear (Tet4) | 12 | 5472 | 0.29825 | 0.128620 | +14.44% | 32 |  | 0.1 |
| gyroid, t = 0.1 | linear (Tet4) | 14 | 8496 | 0.29711 | 0.124614 | +10.88% | 25 |  | 0.0 |
| gyroid, t = 0.1 | linear (Tet4) | 16 | 13896 | 0.29611 | 0.121508 | +8.11% | 21 |  | 0.1 |
| gyroid, t = 0.1 | linear (Tet4) | 20 | 23760 | 0.29532 | 0.118084 | +5.07% | 22 |  | 0.1 |
| gyroid, t = 0.1 | linear (Tet4) | 24 | 38088 | 0.29503 | 0.116550 | +3.70% | 20 |  | 0.2 |
| gyroid, t = 0.1 | linear (Tet4) | 30 | 66192 | 0.29479 | 0.115190 | +2.49% | 21 |  | 0.3 |
| gyroid, t = 0.1 | linear (Tet4) | 36 | 109536 | 0.29463 | 0.114334 | +1.73% | 20 |  | 0.4 |
| gyroid, t = 0.1 | linear (Tet4) | 40 | 149496 | 0.29457 | 0.113916 | +1.36% | 22 |  | 0.7 |
| gyroid, t = 0.1 | quadratic (Tet10) | 12 | 35448 | 0.29430 | 0.112743 | +0.32% | 32 |  | 0.2 |
| gyroid, t = 0.1 | quadratic (Tet10) | 14 | 56256 | 0.29431 | 0.112584 | +0.17% | 25 |  | 0.2 |
| gyroid, t = 0.1 | quadratic (Tet10) | 16 | 90888 | 0.29431 | 0.112497 | +0.10% | 21 |  | 0.4 |
| gyroid, t = 0.1 | quadratic (Tet10) | 20 | 161160 | 0.29431 | 0.112431 | +0.04% | 22 |  | 0.6 |
| gyroid, t = 0.1 | quadratic (Tet10) | 24 | 261528 | 0.29431 | 0.112411 | +0.02% | 20 |  | 1.3 |
| gyroid, t = 0.1 | quadratic (Tet10) | 30 | 466704 | 0.29431 | 0.112397 | +0.01% | 21 |  | 2.6 |
| gyroid, t = 0.1 | quadratic (Tet10) | 36 | 784584 | 0.29431 | 0.112391 | +0.00% | 20 |  | 4.8 |
| gyroid, t = 0.1 | quadratic (Tet10) | 40 | 1081224 | 0.29431 | 0.112388 | +0.00% | 22 |  | 9.3 |
| gyroid, t = 0.1 | adaptive Tet10 | 14 | 56256 | 0.29431 | 0.112584 | +0.17% | 25 | 0.013 | 0.2 |
| gyroid, t = 0.1 | adaptive Tet10 | 14 | 100302 | 0.29431 | 0.112512 | +0.11% | 16 | 0.008 | 0.5 |
| gyroid, t = 0.1 | adaptive Tet10 | 14 | 167064 | 0.29431 | 0.112462 | +0.07% | 18 | 0.005 | 0.9 |
| gyroid, t = 0.1 | adaptive Tet10 | 14 | 250044 | 0.29431 | 0.112442 | +0.05% | 7 | 0.003 | 1.5 |
| bcc, sharp joints | linear (Tet4) | 12 | 1818 | 0.10311 | 0.004160 | +55.28% | 19 |  | 0.0 |
| bcc, sharp joints | linear (Tet4) | 14 | 2190 | 0.10192 | 0.004000 | +49.32% | 23 |  | 0.0 |
| bcc, sharp joints | linear (Tet4) | 16 | 7710 | 0.11500 | 0.003542 | +32.22% | 23 |  | 0.1 |
| bcc, sharp joints | linear (Tet4) | 20 | 7734 | 0.11492 | 0.003342 | +24.74% | 14 |  | 0.1 |
| bcc, sharp joints | linear (Tet4) | 24 | 14634 | 0.11775 | 0.003443 | +28.53% | 24 |  | 0.1 |
| bcc, sharp joints | linear (Tet4) | 30 | 22770 | 0.11708 | 0.003130 | +16.85% | 17 |  | 0.1 |
| bcc, sharp joints | linear (Tet4) | 36 | 48150 | 0.11805 | 0.002933 | +9.48% | 25 |  | 0.3 |
| bcc, sharp joints | linear (Tet4) | 40 | 67758 | 0.11852 | 0.002998 | +11.91% | 18 |  | 0.4 |
| bcc, sharp joints | quadratic (Tet10) | 12 | 10494 | 0.12032 | 0.003314 | +23.72% | 19 |  | 0.1 |
| bcc, sharp joints | quadratic (Tet10) | 14 | 12534 | 0.11958 | 0.003135 | +17.01% | 23 |  | 0.1 |
| bcc, sharp joints | quadratic (Tet10) | 16 | 47910 | 0.11946 | 0.002970 | +10.85% | 23 |  | 0.4 |
| bcc, sharp joints | quadratic (Tet10) | 20 | 50910 | 0.11978 | 0.002973 | +10.97% | 14 |  | 0.4 |
| bcc, sharp joints | quadratic (Tet10) | 24 | 99198 | 0.11951 | 0.002959 | +10.45% | 24 |  | 0.4 |
| bcc, sharp joints | quadratic (Tet10) | 30 | 158598 | 0.11947 | 0.002879 | +7.48% | 17 |  | 0.6 |
| bcc, sharp joints | quadratic (Tet10) | 36 | 337302 | 0.11926 | 0.002765 | +3.21% | 25 |  | 1.8 |
| bcc, sharp joints | quadratic (Tet10) | 40 | 466734 | 0.11936 | 0.002822 | +5.34% | 18 |  | 2.2 |
| bcc, sharp joints | adaptive Tet10 | 14 | 12534 | 0.11958 | 0.003135 | +17.01% | 23 | 0.346 | 0.1 |
| bcc, sharp joints | adaptive Tet10 | 14 | 16824 | 0.11950 | 0.003018 | +12.66% | 23 | 0.205 | 0.3 |
| bcc, sharp joints | adaptive Tet10 | 14 | 32886 | 0.11926 | 0.002952 | +10.21% | 23 | 0.110 | 0.4 |
| bcc, sharp joints | adaptive Tet10 | 14 | 37710 | 0.11925 | 0.002875 | +7.31% | 15 | 0.103 | 0.4 |
| bcc, sharp joints | adaptive Tet10 | 14 | 40776 | 0.11913 | 0.002804 | +4.66% | 15 | 0.068 | 0.5 |
| bcc, sharp joints | adaptive Tet10 | 14 | 44208 | 0.11909 | 0.002783 | +3.88% | 24 | 0.057 | 0.4 |
| bcc, sharp joints | adaptive Tet10 | 14 | 57450 | 0.11908 | 0.002723 | +1.63% | 12 | 0.038 | 0.5 |
| bcc, sharp joints | adaptive Tet10 | 14 | 101742 | 0.11920 | 0.002719 | +1.48% | 15 | 0.026 | 0.5 |
| bcc, sharp joints | adaptive Tet10 | 14 | 128697 | 0.11923 | 0.002705 | +0.98% | 14 | 0.021 | 1.3 |
| bcc, sharp joints | adaptive Tet10 | 14 | 155517 | 0.11923 | 0.002711 | +1.18% | 11 | 0.016 | 1.6 |
| bcc, sharp joints | adaptive Tet10 | 14 | 194415 | 0.11924 | 0.002708 | +1.08% | 12 | 0.018 | 2.1 |
| bcc, sharp joints | adaptive Tet10 | 14 | 213345 | 0.11924 | 0.002702 | +0.87% | 12 | 0.014 | 2.4 |
| bcc, sharp joints | adaptive Tet10 | 14 | 247479 | 0.11923 | 0.002699 | +0.74% | 14 | 0.013 | 2.7 |
| bcc, sharp joints | adaptive Tet10 | 14 | 350925 | 0.11924 | 0.002695 | +0.60% | 9 | 0.012 | 4.0 |
| bcc, sharp joints | adaptive Tet10 | 14 | 387747 | 0.11923 | 0.002690 | +0.42% | 11 | 0.010 | 4.5 |
| bcc, sharp joints | adaptive Tet10 | 14 | 474453 | 0.11923 | 0.002683 | +0.13% | 11 | 0.007 | 6.1 |
| bcc, sharp joints | adaptive Tet10 | 14 | 610131 | 0.11923 | 0.002679 | +0.00% | 8 | 0.006 | 8.1 |
| bcc, blend 0.02 | linear (Tet4) | 12 | 2142 | 0.11014 | 0.005202 | +34.24% | 16 |  | 0.1 |
| bcc, blend 0.02 | linear (Tet4) | 14 | 2910 | 0.11139 | 0.004932 | +27.25% | 22 |  | 0.1 |
| bcc, blend 0.02 | linear (Tet4) | 16 | 7224 | 0.12131 | 0.004615 | +19.09% | 25 |  | 0.1 |
| bcc, blend 0.02 | linear (Tet4) | 20 | 8706 | 0.12121 | 0.004477 | +15.52% | 21 |  | 0.1 |
| bcc, blend 0.02 | linear (Tet4) | 24 | 15534 | 0.12356 | 0.004395 | +13.42% | 23 |  | 0.1 |
| bcc, blend 0.02 | linear (Tet4) | 30 | 24822 | 0.12316 | 0.004175 | +7.74% | 23 |  | 0.1 |
| bcc, blend 0.02 | linear (Tet4) | 36 | 48330 | 0.12408 | 0.004087 | +5.45% | 22 |  | 0.2 |
| bcc, blend 0.02 | linear (Tet4) | 40 | 68910 | 0.12439 | 0.004051 | +4.52% | 22 |  | 0.3 |
| bcc, blend 0.02 | quadratic (Tet10) | 12 | 12582 | 0.12537 | 0.004103 | +5.88% | 16 |  | 0.1 |
| bcc, blend 0.02 | quadratic (Tet10) | 14 | 17502 | 0.12482 | 0.003922 | +1.19% | 22 |  | 0.2 |
| bcc, blend 0.02 | quadratic (Tet10) | 16 | 45426 | 0.12512 | 0.003946 | +1.83% | 25 |  | 0.3 |
| bcc, blend 0.02 | quadratic (Tet10) | 20 | 57534 | 0.12512 | 0.003931 | +1.44% | 21 |  | 0.3 |
| bcc, blend 0.02 | quadratic (Tet10) | 24 | 105894 | 0.12512 | 0.003916 | +1.05% | 23 |  | 0.6 |
| bcc, blend 0.02 | quadratic (Tet10) | 30 | 173358 | 0.12503 | 0.003886 | +0.27% | 23 |  | 0.8 |
| bcc, blend 0.02 | quadratic (Tet10) | 36 | 341334 | 0.12502 | 0.003883 | +0.18% | 22 |  | 2.0 |
| bcc, blend 0.02 | quadratic (Tet10) | 40 | 480414 | 0.12501 | 0.003875 | +0.00% | 22 |  | 3.2 |
| bcc, blend 0.02 | adaptive Tet10 | 14 | 17502 | 0.12482 | 0.003922 | +1.19% | 22 | 0.067 | 0.2 |
| bcc, blend 0.02 | adaptive Tet10 | 14 | 26097 | 0.12484 | 0.003900 | +0.64% | 23 | 0.041 | 0.3 |
| bcc, blend 0.02 | adaptive Tet10 | 14 | 51486 | 0.12493 | 0.003895 | +0.51% | 15 | 0.020 | 0.3 |
| bcc, blend 0.02 | adaptive Tet10 | 14 | 86478 | 0.12500 | 0.003887 | +0.29% | 15 | 0.013 | 0.4 |
| bcc, blend 0.02 | adaptive Tet10 | 14 | 91878 | 0.12501 | 0.003886 | +0.28% | 15 | 0.009 | 0.4 |
| bcc, blend 0.02 | adaptive Tet10 | 14 | 104202 | 0.12501 | 0.003883 | +0.19% | 15 | 0.006 | 1.0 |
| bcc, blend 0.02 | adaptive Tet10 | 14 | 137538 | 0.12501 | 0.003879 | +0.10% | 10 | 0.005 | 1.2 |
| bcc, blend 0.02 | adaptive Tet10 | 14 | 173376 | 0.12501 | 0.003877 | +0.04% | 12 | 0.003 | 1.7 |

![Convergence](convergence.png)
