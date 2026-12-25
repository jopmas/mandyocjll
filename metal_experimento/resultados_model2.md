| rodada | tempo total (s) | Uzawa + SetupPC (s) | iterações não lineares | V-ciclos |
|---|---:|---:|---:|---:|
| gamg_np10 | 103.1 | 77.8 | 60 |  |
| gamg_np1 | 460.2 | 370.7 | 59 |  |
| metal_np10 | 58.5 | 35.1 | 58 | 1942 |
| metal_np1 | 125.0 | 37.7 | 58 | 1942 |

Diferença na última saída em relação a gamg_np10 (norma L2 relativa):
vx (passo 20):  gamg_np1 1.5e-03  metal_np10 9.0e-04  metal_np1 9.0e-04
vz (passo 20):  gamg_np1 9.8e-03  metal_np10 9.0e-03  metal_np1 9.0e-03
viscosity (passo 20):  gamg_np1 5.4e-02 (máx. em log10, 10169 nós sem valor)  metal_np10 3.4e-02 (máx. em log10, 10169 nós sem valor)  metal_np1 3.4e-02 (máx. em log10, 10169 nós sem valor)
pressure (passo 20):  gamg_np1 1.5e-05  metal_np10 1.2e-05  metal_np1 1.2e-05
