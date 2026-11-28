---
title: "Mandyoc (C++) e mandyocjll (Julia)"
subtitle: "Comparação de desempenho num rift com sedimentação e magmatismo"
author: "João Macedo"
date: "28 de novembro de 2026"
---

# Resumo

O mesmo cenário (rift continental de 1200 × 400 km, malha de 1 km, 20 Myr, com sedimentação e magmatismo) foi rodado no Hypatia com o Mandyoc em C++ e com o mandyocjll, a versão em Julia, com 48 processos MPI cada, em nós iguais. O mandyocjll terminou em 5,7 h e o Mandyoc em 12,4 h.

A maior parte dessa diferença vem do começo da simulação: o Mandyoc fez 4,8 vezes mais soluções de Stokes nos primeiros 500 passos e, em dois passos, chegou ao limite de 700 iterações não lineares sem convergir, o que custou 2,6 h. No resto da simulação, com um número parecido de iterações, o mandyocjll é cerca de 1,3 vez mais rápido por passo. Ele usou, por outro lado, 1,75 vez mais memória.

As duas simulações não são idênticas: o rift se localiza em x ≈ 580 km no Mandyoc e em x ≈ 620 km no mandyocjll. A causa mais provável é a deformação inicial aleatória, que cada código gera com o seu próprio gerador de números aleatórios.

# O cenário e as rodadas

O cenário foi gerado pelo tapIOca a partir de um SVG, com as mesmas entradas para os dois códigos (pastas `rft_sed_melt_cpp` e `rft_sed_melt_jll` em `/scratch/jpmacedo/cenarios/`).

| | |
|---|---|
| Domínio e malha | 1200 × 400 km, 1201 × 401 nós (1 km) |
| Partículas | 40 por elemento no `param.txt` (6 × 6 = 36 na prática, nos dois códigos); 17,3 milhões |
| Tempo | 20 Myr, `dt_max` = 10 kyr, cerca de 2000 passos |
| Física | reologia viscoplástica, `theunissen_sedimentation`, magmatismo com extração, `random_initial_strain` = 0,3 |
| Solver de Stokes | direto (MUMPS), PETSc 3.24.1 com OpenMPI, compilado no Hypatia (o mesmo nos dois códigos) |
| Recursos | 48 processos MPI, 1 nó (192 CPUs e 386 GB, nós n018 e n009, iguais) |
| Mandyoc | `ggciag/mandyoc`, branch `main`, commit `956af67` |
| mandyocjll | versão de 26/11/2026, com a imagem compilada |

# Resultados

| | Mandyoc (C++) | mandyocjll (Julia) | Julia / C++ |
|---|---:|---:|---:|
| Tempo da simulação | 44.798 s (12,4 h) | 20.361 s (5,7 h) | 0,45 |
| Tempo do job, com o pós-processamento | 12:40:25 | 05:42:01 | |
| Soluções de Stokes | 7121 | 3495 | 0,49 |
| Soluções de Stokes, passos 0 a 499 | 4742 | 994 | 0,21 |
| Soluções de Stokes, passos 500 a 2000 | 2376 | 2497 | 1,05 |
| Tempo por passo, passos 500 a 2000 | 13,0 s | 9,9 s | 0,76 |
| Tempo por solução de Stokes, passos 500 a 2000 | 8,2 s | 5,9 s | 0,72 |
| Escrita das saídas (41 vezes) | 366 s | 137 s | 0,37 |
| Memória máxima do job | 24,3 GB | 42,6 GB | 1,75 |
| Disco da pasta | 2,8 GB | 3,4 GB | 1,21 |

Como os tempos foram medidos:

- **mandyocjll**: o tempo total vem da linha `done` do `FD.out`; o tempo por trecho, da hora em que cada saída zarr foi gravada (a cada 50 passos).
- **Mandyoc**: o `FD.out` traz o tempo de cada montagem e solução de Stokes e da equação do calor (37.374 s no total). O resto, 3,7 s por passo (partículas, superfície, magmatismo), foi distribuído igualmente entre os passos, de modo que o total feche com os 44.798 s entre o início do job e a última escrita do `FD.out`. Os tempos por trecho do Mandyoc são, portanto, estimativas.
- O número de soluções de Stokes inclui as iterações não lineares e, no passo 0, a rampa de viscosidade.

![À esquerda, soluções de Stokes por passo (média de 25 passos); à direita, tempo acumulado desde o início do job. O salto do Mandyoc perto do passo 77 são dois passos que chegaram ao limite de 700 iterações não lineares sem convergir (5960 s e 2952 s) e o passo seguinte, com 394 iterações.](figures/iteracoes_tempo.png)

## De onde vem a diferença

1. **Iterações não lineares no começo do rift.** Nos primeiros 500 passos, o Mandyoc fez 4742 soluções de Stokes, contra 994 do mandyocjll. Os passos 77 e 78 chegaram ao limite de 700 iterações sem atingir `Xi_min`, e o passo 79 precisou de 394. Só esses três passos custaram 10.700 s, cerca de 3 h. No mandyocjll o máximo foi de 16 iterações num passo. Sem esses três passos, o Mandyoc levaria cerca de 34.000 s, 1,7 vez o tempo do mandyocjll.
2. **Custo de cada passo.** Do passo 500 em diante, com um número parecido de soluções de Stokes (2376 e 2497), o mandyocjll gasta 9,9 s por passo e o Mandyoc 13,0 s. O solver é o mesmo (MUMPS do mesmo PETSc); a diferença está na montagem das matrizes e no trabalho com as partículas, que no Mandyoc somam cerca de 3,7 s por passo além do Stokes.
3. **Escrita das saídas.** As saídas em zarr do mandyocjll são gravadas em paralelo, uma variável por processo, e levaram 137 s, contra 366 s do Mandyoc.

## Por que as simulações não são iguais

![Litologia do Mandyoc (C++) em 0; 6,48; 13,48 e 19,98 Myr.](figures/litologia_cpp.png)

![Litologia do mandyocjll (Julia) nos mesmos tempos.](figures/litologia_julia.png)

A evolução é parecida (afinamento da litosfera, bacia preenchida por sedimentos), mas o rift se localiza em x ≈ 580 km no Mandyoc e em x ≈ 620 km no mandyocjll, e no Mandyoc a deformação se concentra mais cedo (já aos 6,48 Myr). Há duas diferenças conhecidas nas entradas efetivas:

- **Deformação inicial aleatória** (`random_initial_strain` = 0,3). Cada código usa o seu gerador de números aleatórios, então a fraqueza inicial das partículas é distribuída de modo diferente e o rift pode nascer em outro lugar. É a causa mais provável da diferença de posição. Nas comparações curtas, sem essa deformação aleatória, os dois códigos concordam em 1e-6 a 1e-5 (norma L2 relativa).
- **Estabilização da superfície livre (FSSA).** O peso efetivo do termo FSSA do Mandyoc é cerca de 5 vezes o nominal (bug 7 do documento de bugs). O mandyocjll usa o peso nominal, a não ser com `fssa_legacy = True`. Isso pode mudar a convergência das iterações não lineares quando a superfície se deforma.

Para separar os dois efeitos, o próximo passo é repetir as duas rodadas com `random_initial_strain` = 0 e o mandyocjll com `fssa_legacy = True`.

# Memória

O mandyocjll usou 42,6 GB e o Mandyoc 24,3 GB, ou seja, 0,89 GB e 0,51 GB por processo. Os dados das partículas são do mesmo tamanho nos dois códigos (cerca de 70 bytes por partícula, 1,2 GB no total). A diferença de cerca de 0,4 GB por processo deve vir de duas fontes, que ainda precisam ser medidas uma a uma:

- **O próprio Julia.** Cada processo carrega o runtime e a imagem compilada (cerca de 460 MB, em parte residente). Com 48 processos, isso sozinho pode passar de 10 GB.
- **O coletor de lixo.** O Julia libera a memória dos objetos temporários só quando o coletor roda. Algumas rotinas criam cópias grandes a cada passo, como as coordenadas de todas as partículas no controle de partículas, e a memória ocupada sobe até a próxima coleta.

Propostas que não mudam os resultados:

1. Passar `--heap-size-hint` a cada processo (por exemplo, 1 GB), para que o coletor rode antes de a memória crescer. É uma mudança de uma linha no lançador e não altera os números.
2. Eliminar as cópias grandes nas rotinas de partículas (usar os arrays do PETSc diretamente, sem `copy`), o que também deve deixar o código mais rápido.
3. Medir a memória de um processo sem partículas, para saber quanto é o custo fixo do Julia.

Não proponho guardar campos das partículas em precisão simples: isso economizaria memória, mas mudaria os resultados.

# Conclusões

- Neste cenário, o mandyocjll foi 2,2 vezes mais rápido. A maior parte do ganho vem de o Mandyoc não convergir as iterações não lineares no começo do rift; com um número parecido de iterações, o mandyocjll é cerca de 1,3 vez mais rápido por passo.
- O mandyocjll usa 1,75 vez mais memória, o que não impede rodar este tamanho de modelo num nó do Hypatia (42,6 de 386 GB). Há propostas para reduzir esse consumo sem mudar os resultados.
- Os dois códigos não produzem o mesmo rift neste cenário, por causa da deformação inicial aleatória e, possivelmente, do peso do FSSA. Uma comparação com essas duas diferenças removidas está entre os próximos testes.
