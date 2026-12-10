# mandyocjll em GPU: rift 3D model2

Dezembro de 2026. PC com RTX 4070 Ti SUPER (16 GB) e i7-14700K (20 núcleos), WSL2, PETSc 3.24.5 com CUDA 13.3.
Caso: `examples/continental_rift_non_dimensional/model2`, malha 201 × 21 × 41 (519 183 incógnitas de velocidade), SI,
`denok = 5.6e-7`, `rtol = 1e-6`, reologia 9, 40 partículas por elemento (2,56 milhões), 20 passos de 10 mil anos.
GPU: 1 rank, opções da seção "On a GPU" de `docs/running.md`, `JULIA_NUM_THREADS=16`. CPU: 20 ranks, GMRES + GAMG.

## Tempo total (20 passos)

| Versão | Tempo | x CPU 20 ranks |
|---|---|---|
| CPU, 20 ranks | 3676 s | 1 |
| GPU, só o solve na GPU (commit 64bbe09) | 765 s | 4,8 |
| + montagem COO e partículas com threads | 655 s | 5,6 |
| + `-veloc_pc_gamg_threshold 0.02` | **590 s** | **6,2** |
| + `rtol = 1e-5` (padrão do Mandyoc) no `param.txt` | 478 s | 7,7 |
| `rtol = 1e-6` + blocos dos elementos num kernel CUDA e partículas revistas | 568 s | 6,5 |
| + produtos do GAMG na GPU (`-mat_cusparse_spgemm_lowmem`, patch do PETSc) | **532 s** | **6,9** |

Por partes, na versão de 590 s: solves de velocidade (Uzawa) 450 s, setup do GAMG 75 s, partículas 27 s, montagem do
Stokes 19 s, temperatura 12 s. Na versão de 765 s eram 521, 74, 97, 52 e 14 s. Na de 532 s: 451, 36, 17, 7 e 12 s,
com pico de 7,4 GB na GPU (3,7 GB com os produtos do GAMG na CPU; 16 GB com o `cusparseSpGEMMreuse` do PETSc sem o
patch).

Com `denok = 5.6e-3` (o mesmo 1e-10 em unidades adimensionais), o Uzawa quase não itera e o resto pesa mais: a CPU
com 20 ranks leva 276 s; a GPU levava 195 s, 166 s depois do kernel e das partículas, e **120 s** com o patch (2,3x).
O erro contra a referência apertada (vx 11%, vz 5%) vem do denok e é o mesmo na CPU.

## Concordância com a CPU no passo 20 (erro relativo L2)

| Campo | GPU 765 s | GPU 590 s | GPU 478 s (`rtol = 1e-5`) |
|---|---|---|---|
| Temperatura | 5,5e-6 | 5,5e-6 | 6,8e-6 |
| Pressão | 5,1e-6 | 3,9e-6 | 7,1e-6 |
| Velocidade (vx, vz) | 2,2e-4, 1,2e-3 | 4,2e-4, 1,4e-3 | 3,6e-3, 1,0e-2 |
| Strain | 9,4e-5 | 9,2e-5 | 5,2e-4 |
| Viscosidade | 1,6e-3 | 1,7e-3 | 2,2e-3 |

A montagem COO e as threads só mudam a ordem das somas: contra a GPU de 765 s, a diferença fica entre 3e-10 e 2e-6. O
threshold do GAMG muda as iterações, mas não a precisão. Com `rtol = 1e-5`, as diferenças de velocidade e de strain
crescem 5 a 10 vezes, porque cada solve de velocidade é menos preciso; é uma escolha do modelo, não da GPU.

## O que não funcionou

- Vários ranks na mesma GPU: com 4 ranks, 2 passos levaram 1719 s, contra 368 s com 1 rank.
- GAMG sem coarsening agressivo, para o setup caber na GPU: o GMRES de velocidade não converge.
- Refazer o precondicionador só a cada 2 ou 4 montagens: o GMRES diverge no passo 0 (rampa de viscosidade).
- Modos de corpo rígido como espaço quase nulo do GAMG: quase as mesmas iterações, com setup mais caro (2 passos em
  331 s contra 261 s).
- Restart 100 do GMRES e grau 1 ou 3 do Chebyshev: mais lentos que o padrão.

## Onde está o tempo

O solve de velocidade é cerca de 75% do tempo e está limitado pela banda de memória da GPU: MatMult é 62% do
Uzawa, a cerca de 93 GFlop/s (`-log_view_gpu_time`). O setup do GAMG (75 s) cai para cerca de 9 s com os produtos de
matrizes na GPU, mas o primeiro setup usa os 16 GB da placa.
