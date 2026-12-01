---
title: "Mandyoc (C++) e mandyocjll (Julia)"
subtitle: "Desempenho e benchmarks: rift 2D, solvers 3D, unidades, malha refinada e FastScape"
author: "João Macedo"
date: "1 de dezembro de 2026"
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

As rodadas sem a deformação aleatória, descritas na seção sobre o peso do FSSA, mostram que o peso do FSSA do C++ é a causa principal das iterações que não convergem.

# Benchmarks de dezembro de 2026

Todas as rodadas desta parte usaram 40 processos MPI num nó do Hypatia (3 dias de limite, sem QOS especial), o mandyocjll da versão `495e168` (com a correção do `denok` em 3D) e o Mandyoc da branch `zarr_outputs` do `mandyoc_jpm` (com o RK4 corrigido). As entradas e os scripts estão em `/scratch/jpmacedo/mandyocjll_tests/v2/`; os scripts das figuras, em `docs/desempenho/scripts/`.

## A tolerância do Uzawa em 3D

Com `nondimensionalization = True`, o mandyocjll resolve as equações em unidades SI e converte o `denok`, que no C++ é dado nas unidades adimensionais. Até o commit `495e168`, a conversão usava o fator $(v_0 h_0)^2$ também em 3D. Em 3D, porém, o divergente integrado nos elementos tem um comprimento a mais, e o fator certo é $(v_0 h_0^2)^2$. A tolerância ficava $h_0^2 = 9 \times 10^{10}$ vezes mais exigente que a do C++ no `model2` (300 km de profundidade): cerca de 89 iterações de Uzawa por iteração não linear, contra 5 a 15 no C++. Com a correção, o resíduo convertido do Julia coincide com o do C++ e o `model2` reduzido (81 × 5 × 17 nós, 4 processos, 3 passos) passou de 308 s para 34 s (C++: 47 s).

As rodadas 3D dimensionais (`nondimensionalization = False`, como nos cenários do tapIOca) não eram afetadas. Mas há um cuidado: o valor 1e-14 do tapIOca foi pensado para o 2D, e em 3D o mesmo rigor corresponde a cerca de $10^{-14} \Delta z^2$ (5,6e-7 com $\Delta z$ = 7,5 km), valor usado em todas as rodadas 3D abaixo.

## Solvers de Stokes em 3D

O `model2` em SI foi rodado por 5 passos em três malhas, com o MUMPS (direto), com GMRES + GAMG (multigrid algébrico) e com GMRES + bjacobi (o iterativo padrão do PETSc).

| Malha | Nós | Julia MUMPS | Julia GAMG | Julia bjacobi | C++ MUMPS | C++ iterativo |
|---|---|---:|---:|---:|---:|---:|
| S | 201 × 9 × 41 | 579 s | 221 s | 1425 s | 757 s | 2074 s |
| M | 201 × 21 × 41 | 5989 s | 1265 s | 8002 s | 6545 s | 10.605 s |
| L | 401 × 41 × 81 | sem memória | 9938 s | não convergiu | | |

![Tempo de 5 passos de cada solver.](figures/solvers_3d.png)

- **GMRES + GAMG** é o mais rápido e o único que terminou a malha L: 2,6 vezes mais rápido que o MUMPS na malha S e 4,7 vezes na M. A primeira tentativa usava CG, que exige matriz simétrica; o termo do FSSA deixa a matriz de Stokes assimétrica e o CG divergia. Com GMRES funciona com as opções `-veloc_ksp_type gmres -veloc_pc_type gamg`, sem mudar o código.
- **MUMPS** precisa de muita memória em 3D: na malha L ele foi morto pelo limite de memória do job (84 GB, o padrão do SLURM para 40 CPUs), mesmo com a ordenação paralela e a compressão BLR. Com `--mem` maior no sbatch ele deve rodar; não foi testado.
- **bjacobi** é 2 a 3 vezes mais lento que o MUMPS e não convergiu (10.000 iterações) no passo 0 da malha L.
- Nos mesmos solvers, o mandyocjll foi um pouco mais rápido que o C++: 0,77 e 0,92 do tempo com o MUMPS, 0,69 e 0,75 com o iterativo.

Recomendação para o 3D: GMRES + GAMG nos modelos grandes, MUMPS nos pequenos.

## RK4 em 3D: Julia e C++

O `model2` em SI com RK4 rodou 30 passos nos dois códigos:

| | Julia | C++ | Julia / C++ |
|---|---:|---:|---:|
| iterativo (GMRES + bjacobi) | 4524 s | 5186 s | 0,87 |
| MUMPS | 1109 s | 1150 s | 0,96 |

Os campos no passo 30 concordam em 4,5e-5 na temperatura e 1e-2 na velocidade (norma L2 relativa). A deformação difere 30% porque a deformação inicial aleatória (`random_initial_strain` = 0,3) é sorteada de forma diferente nos dois códigos. Nos dois códigos, o solver iterativo e o MUMPS dão a mesma solução (diferença de até 7e-4 na velocidade).

## Unidades: com e sem adimensionalização

As mesmas rodadas foram repetidas com `nondimensionalization` = True e = False, com o `denok` equivalente nos dois modos: 1e-14 em SI = 1,26e-6 adimensional no rift 2D (`continental_rift_with_magmatism`, 451 passos, RK4, MUMPS) e 1e-9 adimensional = 7,145e-5 em SI no `model2` 3D (30 passos, RK4, iterativo).

| | True | False | Diferença dos campos (T e velocidade) |
|---|---:|---:|---|
| Julia 2D | 480 s | 384 s | 3e-5, 8e-4: a mesma solução |
| C++ 2D | 481 s | 509 s | 5e-2, 0,88: outra solução |
| Julia 3D | 1430 s | 1352 s | 2e-6, 2e-3: a mesma solução |
| C++ 3D | 2294 s | 2114 s | 2e-3, 5e-3 |

O mandyocjll resolve sempre em SI e só converte as tolerâncias, então os dois modos dão a mesma solução, com custo parecido. No C++ a adimensionalização muda a solução, por causa do peso do FSSA (bug 7) e da mistura de unidades no passo de tempo (bug 27). A diferença de tempo do Julia 2D (25%) não vem do número de iterações, que é o mesmo (967 e 963); é variação entre rodadas no mesmo nó.

## Validação longa em 3D

O `model2` em SI com MUMPS rodou 5000 passos (50 Myr) em 75.510 s (21 h, 15 s por passo, 32,9 GB). A rodada anterior, com o `denok` errado, levava cerca de 10 min por passo.

## Malha refinada

O rift `rifting_sedimentation.svg` do tapIOca (1200 × 400 km, sem processos de superfície, 30 Myr) rodou em três malhas: uniforme de 5 km, refinada (5 km, com 1 km em x entre 400 e 800 km e nos primeiros 150 km abaixo do topo, com transição de 10% por elemento) e uniforme de 1 km, a referência.

![A malha refinada (uma linha a cada quatro) e as zonas de 1 km.](figures/refinamento_malha.png)

| | Nós | Passos | Tempo | Memória | ΔT máximo | Litologia diferente | Δ log ε̇ médio |
|---|---|---:|---:|---:|---:|---:|---:|
| uniforme 5 km | 241 × 81 | 3001 | 2236 s | | 362 °C | 21% | 0,62 |
| refinada | 577 × 209 | 3640 | 14.660 s | 30,4 GB* | 84 °C | 8% | 0,34 |
| uniforme 1 km | 1201 × 401 | 3631 | 30.444 s | 36,0 GB | | | |

As diferenças são em relação à malha de 1 km, aos 30 Myr, na zona refinada (x de 400 a 800 km, até 110 km de profundidade). *Memória do job com a malha grossa e a refinada.

![Litologia e isotermas de 550, 800 e 1300 °C nas três malhas.](figures/refinamento_litologia.png)

![Diferença para a malha de 1 km ao longo do tempo.](figures/refinamento_diferencas.png)

A malha refinada tem 4 vezes menos nós que a de 1 km, roda em 48% do tempo e fica cerca de 4 vezes mais perto dela que a malha grossa na temperatura. A malha refinada reproduz a assimetria do rift e a exumação do manto da malha fina, mas o centro do rift fica cerca de 30 km deslocado (580 km contra 550 km); a malha grossa produz um rift mais simétrico, centrado em 595 km. O ganho de tempo é menor que a razão do número de nós porque o passo de tempo é limitado pelo menor elemento, o mesmo nas duas malhas.

## FastScape

### Em 3D

O `model2` em SI (201 × 9 × 41 nós, MUMPS, 30 Myr) rodou só com o rastreamento da superfície e com a FastScape (`fastscape_kf` = 1e-5, `fastscape_kd` = 1e-2, deposição marinha), com uma camada de sedimentos de espessura zero abaixo do ar para receber o que é depositado.

![Altitude da superfície em 5, 10, 20 e 30 Myr: só tectônica (acima) e com a FastScape (abaixo).](figures/fastscape_3d_mapas.png)

![À esquerda, altitude média em y; à direita, relevo (máximo menos mínimo) ao longo do tempo.](figures/fastscape_3d_perfis.png)

![Litologia no meio do domínio em y, aos 30 Myr. Com a FastScape a bacia do rift é preenchida por sedimentos (amarelo).](figures/fastscape_3d_secao.png)

A FastScape erode os ombros do rift e preenche a bacia: o relevo final cai de 7,2 km para 3,8 km. O custo foi 55% maior (68.481 s contra 44.312 s): cerca de 30% vem das iterações não lineares a mais (4405 contra 3389), já que a superfície muda mais a cada passo, e o resto da própria FastScape.

### Em 2D

O rift `rifting_sedimentation.svg` (2 km, 30 Myr) rodou sem processos de superfície (9648 s), com `theunissen_sedimentation` (9559 s) e com a FastScape.

![Litologia aos 30 Myr sem processos de superfície e com `theunissen_sedimentation`; os sedimentos estão em amarelo e marrom, um tom por Myr.](figures/fastscape_2d_litologia.png)

A rodada com a FastScape explodiu aos 10 Myr, quando a bacia passou abaixo do nível do mar e a deposição marinha começou. A causa foi a estabilidade da difusão marinha da FastScape: no 2D a grade da FastScape era a dos pontos de superfície (50 por elemento, 40 m), e com subpassos de 5000 anos a razão $\kappa \Delta t / \Delta x^2$ chegava a 1500. Numa versão grossa do mesmo cenário a razão 62 também explodiu, enquanto 0,6 e 0,1 ficaram estáveis por 14 Myr. A correção, já testada nessa versão grossa: no 2D a grade da FastScape passa a ter o tamanho do elemento (`fastscape_dx`), com a altura interpolada entre ela e os pontos de superfície, e com a deposição marinha o subpasso fica limitado a $0{,}25\,\Delta x^2 / \max(\kappa_{silte}, \kappa_{areia})$. A rodada de 30 Myr com a correção ainda será feita.

## O peso do FSSA e a convergência

O `rft_sed_melt` (o cenário da primeira parte) foi repetido com `random_initial_strain` = 0, no C++, no Julia e no Julia com `fssa_legacy = True`, que reproduz o peso do FSSA do C++:

| | Tempo | Chegou a | Passos com 700 iterações |
|---|---:|---:|---:|
| Julia (FSSA nominal) | 47,5 h | 20 Myr | 27 de 2002 (1,3%) |
| Julia com `fssa_legacy` | 62 h (limite) | 1,5 Myr | 69 de 148 (47%) |
| C++ | 62 h (limite) | 3,8 Myr | 59 de 381 (15%) |

Sem a deformação aleatória, a convergência fica mais difícil nos três (o Julia levou 47,5 h, contra 5,7 h com ela). Mas o Julia com o peso nominal termina, e com o peso do C++ quase metade dos passos não converge. O peso do FSSA do C++ (bug 7) é, portanto, a causa principal das iterações não lineares que não convergem no C++ e da maior parte da diferença de tempo da primeira parte.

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

- No rift 2D com sedimentação e magmatismo, o mandyocjll foi 2,2 vezes mais rápido. A maior parte do ganho vem do peso do FSSA do C++ (bug 7), que impede a convergência das iterações não lineares; com o mesmo número de iterações, o mandyocjll é cerca de 1,3 vez mais rápido por passo.
- Em 3D, com a tolerância do Uzawa corrigida, o mandyocjll é um pouco mais rápido que o C++ com o mesmo solver (0,7 a 0,96 do tempo). O GMRES + GAMG é o melhor solver nos modelos 3D grandes.
- O mandyocjll dá a mesma solução com e sem `nondimensionalization`, com custo parecido; o C++ não.
- A malha refinada reproduz a malha fina na zona de interesse em metade do tempo.
- A FastScape funciona em 3D (30 Myr). Em 2D, a instabilidade da difusão marinha foi encontrada e corrigida; falta a rodada longa com a correção.
- O mandyocjll usa cerca de 1,75 vez mais memória, o que não impede rodar esses modelos num nó do Hypatia. Há propostas para reduzir esse consumo sem mudar os resultados.
