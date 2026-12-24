---
title: "Mandyoc (C++) e mandyocjll (Julia)"
subtitle: "Desempenho e benchmarks: rift 2D, solvers 3D, unidades, malha refinada, FastScape e anel"
author: "João Macedo"
date: "5 de dezembro de 2026"
---

# Resumo

O mesmo cenário (rift continental de 1200 × 400 km, malha de 1 km, 20 Myr, com sedimentação e magmatismo) foi rodado no Hypatia com o Mandyoc em C++ e com o mandyocjll, a versão em Julia, com 48 processos MPI cada, em nós iguais. O mandyocjll terminou em 5,7 h e o Mandyoc em 12,4 h.

A maior parte dessa diferença vem do começo da simulação: o Mandyoc fez 4,8 vezes mais soluções de Stokes nos primeiros 500 passos e, em dois passos, chegou ao limite de 700 iterações não lineares sem convergir, o que custou 2,6 h. No resto da simulação, com um número parecido de iterações, o mandyocjll é cerca de 1,3 vez mais rápido por passo. Ele usou, por outro lado, 1,75 vez mais memória.

As duas simulações não são idênticas: o rift se localiza em x ≈ 580 km no Mandyoc e em x ≈ 620 km no mandyocjll. A causa mais provável é a deformação inicial aleatória, que cada código gera com o seu próprio gerador de números aleatórios.

# O cenário e as rodadas

O cenário foi gerado pelo tapIOca a partir de um SVG, com as mesmas entradas para os dois códigos (pastas `rft_sed_melt_cpp` e `rft_sed_melt_jll` em `/scratch/jpmacedo/cenarios/`). A Tabela @tab:cenario resume o domínio, a física e os recursos usados, e a Figura @fig:setup-rft mostra o *numerical setup*: as camadas, a temperatura inicial e a resistência da litosfera.

![*Numerical setup* do `rft_sed_melt`: camadas, perfis iniciais de temperatura e de resistência, velocidade nas bordas e propriedades das camadas. As camadas de sedimentos e o basalto extrudido começam com espessura zero e são preenchidos durante a simulação. Os perfis de temperatura e de resistência ($\sigma_{YSE}$, a menor entre a tensão de escoamento plástica e a viscosa a $10^{-15}$ s$^{-1}$) são os da coluna marcada com o triângulo preto; o gráfico menor mostra o enfraquecimento do ângulo de atrito e da coesão com a deformação, e as hachuras nas bordas, a velocidade horizontal imposta.](figures/setup_rft_sed_melt.png){#fig:setup-rft}

Tabela: O cenário `rft_sed_melt` e as duas rodadas. {#tab:cenario}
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

A Tabela @tab:resultados compara as duas rodadas. A última coluna é a razão entre os dois códigos: abaixo de 1, o mandyocjll gastou menos.

Tabela: Tempo, soluções de Stokes, memória e disco das duas rodadas do `rft_sed_melt`. {#tab:resultados}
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

A Figura @fig:iteracoes mostra onde o tempo foi gasto. À esquerda, o número de soluções de Stokes por passo mostra quanto cada passo custou em iterações não lineares; à direita, o tempo acumulado mostra em que trecho da simulação cada código ficou para trás.

![À esquerda, soluções de Stokes por passo (média de 25 passos); à direita, tempo acumulado desde o início do job. O salto do Mandyoc perto do passo 77 são dois passos que chegaram ao limite de 700 iterações não lineares sem convergir (5960 s e 2952 s) e o passo seguinte, com 394 iterações.](figures/iteracoes_tempo.png){#fig:iteracoes}

## De onde vem a diferença

1. **Iterações não lineares no começo do rift.** É o salto do Mandyoc na Figura @fig:iteracoes. Nos primeiros 500 passos, o Mandyoc fez 4742 soluções de Stokes, contra 994 do mandyocjll. Os passos 77 e 78 chegaram ao limite de 700 iterações sem atingir `Xi_min`, e o passo 79 precisou de 394. Só esses três passos custaram 10.700 s, cerca de 3 h. No mandyocjll o máximo foi de 16 iterações num passo. Sem esses três passos, o Mandyoc levaria cerca de 34.000 s, 1,7 vez o tempo do mandyocjll.
2. **Custo de cada passo.** Do passo 500 em diante, com um número parecido de soluções de Stokes (2376 e 2497), o mandyocjll gasta 9,9 s por passo e o Mandyoc 13,0 s. O solver é o mesmo (MUMPS do mesmo PETSc); a diferença está na montagem das matrizes e no trabalho com as partículas, que no Mandyoc somam cerca de 3,7 s por passo além do Stokes.
3. **Escrita das saídas.** As saídas em zarr do mandyocjll são gravadas em paralelo, uma variável por processo, e levaram 137 s, contra 366 s do Mandyoc.

## Por que as simulações não são iguais

As Figuras @fig:lit-cpp e @fig:lit-julia mostram a litologia dos dois códigos nos mesmos tempos, para comparar onde e quando o rift se forma.

![Litologia do Mandyoc (C++) em 0; 6,48; 13,48 e 19,98 Myr, com a deformação acumulada e as isotermas de 550, 800 e 1300 °C. Os sedimentos depositados alternam quatro tons de amarelo e marrom. As figuras de litologia seguem o padrão dos vídeos do `post_processing` (`functions/mandyocIO.py`): cores das camadas, deformação acumulada sombreada em cinza ($\log \varepsilon_{II}$ de −0,5 a 0,7), isotermas de 550, 800 e 1300 °C em vermelho e as propriedades das camadas abaixo.](figures/litologia_cpp.png){#fig:lit-cpp}

![Litologia do mandyocjll (Julia) nos mesmos tempos e no mesmo padrão da Figura @fig:lit-cpp.](figures/litologia_julia.png){#fig:lit-julia}

A evolução é parecida (afinamento da litosfera, bacia preenchida por sedimentos), mas o rift se localiza em x ≈ 580 km no Mandyoc e em x ≈ 620 km no mandyocjll, e no Mandyoc a deformação se concentra mais cedo (já aos 6,48 Myr). Há duas diferenças conhecidas nas entradas efetivas:

- **Deformação inicial aleatória** (`random_initial_strain` = 0,3). Cada código usa o seu gerador de números aleatórios, então a fraqueza inicial das partículas é distribuída de modo diferente e o rift pode nascer em outro lugar. É a causa mais provável da diferença de posição. Nas comparações curtas, sem essa deformação aleatória, os dois códigos concordam em 1e-6 a 1e-5 (norma L2 relativa).
- **Estabilização da superfície livre (FSSA).** O peso efetivo do termo FSSA do Mandyoc é cerca de 5 vezes o nominal (bug 7 do documento de bugs). O mandyocjll usa o peso nominal, a não ser com `fssa_legacy = True`. Isso pode mudar a convergência das iterações não lineares quando a superfície se deforma.

As rodadas sem a deformação aleatória, descritas na seção sobre o peso do FSSA, mostram que o peso do FSSA do C++ é a causa principal das iterações que não convergem.

# Benchmarks de dezembro de 2026

Todas as rodadas desta parte usaram 40 processos MPI num nó do Hypatia (3 dias de limite, sem QOS especial), o mandyocjll da versão `495e168` (com a correção do `denok` em 3D) e o Mandyoc da branch `zarr_outputs` do `mandyoc_jpm` (com o RK4 corrigido). As entradas e os scripts estão em `/scratch/jpmacedo/mandyocjll_tests/v2/`; os scripts das figuras, em `docs/desempenho/scripts/`.

Os testes em 3D (tolerância do Uzawa, solvers, RK4, unidades, validação longa e FastScape 3D) usam o `model2`, um rift 3D dos exemplos do Mandyoc (Figura @fig:setup-model2): 1600 × 60 × 300 km, crosta de 40 km, litosfera de 130 km, uma fraqueza inicial no manto litosférico no meio do domínio e extensão de 1 cm/ano pela borda direita. As camadas não mudam ao longo de y, mas a solução é calculada em 3D.

![*Numerical setup* do `model2` (3D), na seção no meio do domínio em y. A fraqueza inicial (*weak seed*, em preto) tem a viscosidade 10 vezes menor (C = 0,1). Os perfis de temperatura e de resistência ($\sigma_{YSE}$, a menor entre a tensão de escoamento plástica e a viscosa a $10^{-15}$ s$^{-1}$) são os da coluna marcada com o triângulo preto; o gráfico menor mostra o enfraquecimento do ângulo de atrito e da coesão com a deformação, e as hachuras nas bordas, a velocidade horizontal imposta.](figures/setup_model2.png){#fig:setup-model2}

## A tolerância do Uzawa em 3D

Com `nondimensionalization = True`, o mandyocjll resolve as equações em unidades SI e converte o `denok`, que no C++ é dado nas unidades adimensionais. Até o commit `495e168`, a conversão usava o fator $(v_0 h_0)^2$ também em 3D. Em 3D, porém, o divergente integrado nos elementos tem um comprimento a mais, e o fator certo é $(v_0 h_0^2)^2$. A tolerância ficava $h_0^2 = 9 \times 10^{10}$ vezes mais exigente que a do C++ no `model2` (300 km de profundidade): cerca de 89 iterações de Uzawa por iteração não linear, contra 5 a 15 no C++. Com a correção, o resíduo convertido do Julia coincide com o do C++ e o `model2` reduzido (81 × 5 × 17 nós, 4 processos, 3 passos) passou de 308 s para 34 s (C++: 47 s).

As rodadas 3D dimensionais (`nondimensionalization = False`, como nos cenários do tapIOca) não eram afetadas. Mas há um cuidado: o valor 1e-14 do tapIOca foi pensado para o 2D, e em 3D o mesmo rigor corresponde a cerca de $10^{-14} \Delta z^2$ (5,6e-7 com $\Delta z$ = 7,5 km), valor usado em todas as rodadas 3D abaixo.

## Solvers de Stokes em 3D

A cada iteração não linear, o código resolve um sistema linear de Stokes, com as velocidades dos nós como incógnitas. Os solvers testados foram:

- **MUMPS:** solver direto. Fatora a matriz (decomposição LU distribuída entre os processos) e resolve o sistema exatamente. É robusto, mas a memória e o tempo crescem muito com o tamanho da malha.
- **GMRES** (*generalized minimal residual*): método iterativo, que melhora uma solução aproximada até o resíduo ficar abaixo da tolerância. Funciona com matrizes não simétricas. Precisa de um precondicionador, que define quão rápido converge; foram testados dois:
- **GAMG** (precondicionador do GMRES): multigrid algébrico do PETSc. Resolve o problema numa sequência de malhas cada vez mais grossas, montadas a partir da própria matriz, e por isso o número de iterações quase não cresce com a malha.
- **bjacobi** (*block Jacobi*, precondicionador do GMRES): cada processo resolve só a sua parte da matriz (com ILU), ignorando o acoplamento com os vizinhos. É o padrão do PETSc e o "iterativo" do C++.
- **CG** (*conjugate gradient*, gradiente conjugado): o método iterativo mais barato, mas só converge com matriz simétrica e positiva definida.

O `model2` em SI foi rodado por 5 passos em três malhas, S, M e L (Figura @fig:malhas), com cada um desses solvers. A malha M tem a mesma resolução em x e em z que a S e 2,5 vezes mais nós em y; a L tem a metade do tamanho dos elementos nas três direções em relação à M, o que dá 8 vezes mais elementos.

![As malhas S, M e L do teste de solvers num canto do domínio: 160 km em x, toda a largura de 60 km em y e os primeiros 160 km em profundidade, em perspectiva: a face da frente é o plano x–z e a de cima, o plano x–y. O número de incógnitas de velocidade (três por nó) é o tamanho do sistema linear de Stokes.](figures/malhas_3d_obliqua.png){#fig:malhas}

A Tabela @tab:solvers traz os tempos, e a Figura @fig:solvers mostra os mesmos números para comparar como o custo de cada solver cresce com o tamanho da malha.

Tabela: Tempo de 5 passos do `model2` 3D com cada solver de Stokes, em três malhas. {#tab:solvers}
| Malha | Nós | Julia MUMPS | Julia GAMG | Julia bjacobi | C++ MUMPS | C++ iterativo |
|---|---|---:|---:|---:|---:|---:|
| S | 201 × 9 × 41 | 579 s | 221 s | 1425 s | 757 s | 2074 s |
| M | 201 × 21 × 41 | 5989 s | 1265 s | 8002 s | 6545 s | 10.605 s |
| L | 401 × 41 × 81 | sem memória | 9938 s | não convergiu | | |

![Tempo de 5 passos de cada solver de Stokes nas malhas S, M e L (os números da Tabela @tab:solvers). Na malha L faltam o MUMPS, sem memória, e o bjacobi, que não convergiu.](figures/solvers_3d.png){#fig:solvers}

- **GMRES + GAMG** é o mais rápido (Tabela @tab:solvers e Figura @fig:solvers) e o único que terminou a malha L: 2,6 vezes mais rápido que o MUMPS na malha S e 4,7 vezes na M. A primeira tentativa usava GAMG com CG, que exige matriz simétrica; o termo do FSSA deixa a matriz de Stokes não simétrica, e o CG divergia. Com GMRES funciona com as opções `-veloc_ksp_type gmres -veloc_pc_type gamg`, sem mudar o código.
- **MUMPS** precisa de muita memória em 3D: na malha L ele foi morto pelo limite de memória do job (84 GB, o padrão do SLURM para 40 CPUs), mesmo com a ordenação paralela e a compressão BLR. Com `--mem` maior no sbatch ele deve rodar; não foi testado.
- **bjacobi** é 2 a 3 vezes mais lento que o MUMPS e não convergiu (10.000 iterações) no passo 0 da malha L.
- Nos mesmos solvers, o mandyocjll foi um pouco mais rápido que o C++: 0,77 e 0,92 do tempo com o MUMPS, 0,69 e 0,75 com o iterativo.

Recomendação para o 3D: GMRES + GAMG nos modelos grandes, MUMPS nos pequenos.

## RK4 em 3D: Julia e C++

O `model2` em SI com RK4 rodou 30 passos nos dois códigos, com o solver iterativo e com o MUMPS. A Tabela @tab:rk4 compara os tempos.

Tabela: Tempo de 30 passos do `model2` 3D com RK4 nos dois códigos. {#tab:rk4}
| | Julia | C++ | Julia / C++ |
|---|---:|---:|---:|
| iterativo (GMRES + bjacobi) | 4524 s | 5186 s | 0,87 |
| MUMPS | 1109 s | 1150 s | 0,96 |

Os campos no passo 30 concordam em 4,5e-5 na temperatura e 1e-2 na velocidade (norma L2 relativa). A deformação difere 30% porque a deformação inicial aleatória (`random_initial_strain` = 0,3) é sorteada de forma diferente nos dois códigos. Nos dois códigos, o solver iterativo e o MUMPS dão a mesma solução (diferença de até 7e-4 na velocidade).

## Unidades: com e sem adimensionalização

As mesmas rodadas foram repetidas com `nondimensionalization` = True e = False, com o `denok` equivalente nos dois modos: 1e-14 em SI = 1,26e-6 adimensional no rift 2D (`continental_rift_with_magmatism`, 451 passos, RK4, MUMPS) e 1e-9 adimensional = 7,145e-5 em SI no `model2` 3D (30 passos, RK4, iterativo). O rift 2D (Figura @fig:setup-rift2d) é o `continental_rift_with_magmatism` dos exemplos do Mandyoc, com as mesmas camadas do `model2` e extensão de 5 cm/ano pela borda direita.

![*Numerical setup* do `continental_rift_with_magmatism` (2D), usado no teste de unidades. Os perfis de temperatura e de resistência ($\sigma_{YSE}$, a menor entre a tensão de escoamento plástica e a viscosa a $10^{-15}$ s$^{-1}$) são os da coluna marcada com o triângulo preto; o gráfico menor mostra o enfraquecimento do ângulo de atrito e da coesão com a deformação, e as hachuras nas bordas, a velocidade horizontal imposta.](figures/setup_rift2d.png){#fig:setup-rift2d}

Nos dois modelos, a Tabela @tab:unidades compara o tempo nos dois modos e a diferença entre as duas soluções no último passo (norma L2 relativa da temperatura e da velocidade): números pequenos querem dizer que os dois modos dão a mesma solução.

Tabela: Rodadas com e sem `nondimensionalization`: tempo e diferença entre as soluções. {#tab:unidades}
| | True | False | Diferença dos campos (T e velocidade) |
|---|---:|---:|---|
| Julia 2D | 480 s | 384 s | 3e-5, 8e-4: a mesma solução |
| C++ 2D | 481 s | 509 s | 5e-2, 0,88: outra solução |
| Julia 3D | 1430 s | 1352 s | 2e-6, 2e-3: a mesma solução |
| C++ 3D | 2294 s | 2114 s | 2e-3, 5e-3 |

Na Tabela @tab:unidades, o mandyocjll dá a mesma solução nos dois modos: ele resolve sempre em SI e só converte as tolerâncias, então os dois modos dão a mesma solução, com custo parecido. No C++ a adimensionalização muda a solução, por causa do peso do FSSA (bug 7) e da mistura de unidades no passo de tempo (bug 27). A diferença de tempo do Julia 2D (25%) não vem do número de iterações, que é o mesmo (967 e 963); é variação entre rodadas no mesmo nó.

## Validação longa em 3D

O `model2` em SI com MUMPS rodou 5000 passos (50 Myr) em 75.510 s (21 h, 15 s por passo, 32,9 GB). A rodada anterior, com o `denok` errado, levava cerca de 10 min por passo. O objetivo era ver se uma simulação 3D longa fica estável e com custo constante.

A Figura @fig:longa-secoes mostra a taxa de deformação e as isotermas na seção do meio do domínio. A deformação começa na fraqueza inicial, em x ≈ 750 km, forma um par de zonas de cisalhamento conjugadas até 10 Myr e se concentra num único rift, que migra para a direita, na direção da borda que se move, até x ≈ 970 km aos 50 Myr. A astenosfera sobe sob o rift e as isotermas de 550 e 800 °C chegam a menos de 15 km de profundidade.

![Taxa de deformação (cores, escala logarítmica) e isotermas de 550, 800 e 1300 °C (brancas) na seção do meio do domínio em y do `model2`, em 0, 10, 25 e 50 Myr.](figures/longa_3d_secoes.png){#fig:longa-secoes}

A Figura @fig:longa-custo mostra o custo ao longo da rodada. Depois dos primeiros passos (8 iterações no passo 0 e no máximo 4 no passo 2), o número de iterações não lineares ficou entre 1 e 2 por passo durante os 50 Myr, com média de 1,16 (painel a). O tempo por passo subiu de 13 s para 15 a 18 s quando o rift se localizou, entre 10 e 25 Myr, e depois ficou estável (painel b). O tempo por passo foi medido pela hora em que cada saída (a cada 50 passos) foi gravada.

![Custo da rodada longa do `model2`: a) iterações não lineares por passo (cinza) e a média de 50 passos (azul); b) tempo médio por passo entre duas saídas.](figures/longa_3d_custo.png){#fig:longa-custo}

## Validação longa em 2D

O cenário `Ho35S1_Clc10` (rift continental de 1600 × 400 km, malha de 1 km com 1601 × 401 nós, 10 partículas por elemento, magmatismo sem extração, `dt_max` = 5 kyr, 60 Myr, MUMPS) já tinha sido rodado com o Mandyoc em C++ (job 326354, 90 processos, limite de 72 h). O mandyocjll rodou o mesmo `param.txt`, com as mesmas opções de linha de comando (`-seed 0,2 -strain_seed 0.0,1.0`), com 40 processos (job 337332). A Tabela @tab:ho35s1 compara as duas rodadas.

Tabela: `Ho35S1_Clc10` em C++ e em Julia. O tempo por passo do C++ é o tempo do job dividido pelo número de passos; as iterações do C++ são as soluções de Stokes do log. {#tab:ho35s1}
| | Processos | Chegou a | Passos | Tempo | Por passo | Iterações por passo |
|---|---:|---:|---:|---:|---:|---:|
| C++ | 90 | 53,0 Myr (limite de 72 h) | 13.836 | 72 h | 18,7 s | 1,08 |
| Julia | 40 | 60 Myr (concluído) | 14.834 | 37 h | 9,0 s | 1,20 |

O mandyocjll terminou os 60 Myr em 37 h, com menos da metade dos processos, e o C++ parou aos 53 Myr no limite de 3 dias. Por passo, o mandyocjll foi 2,1 vezes mais rápido. Nesse cenário as iterações não lineares não explicam a diferença: os dois convergem em 1 ou 2 iterações por passo, e nenhum passo do mandyocjll passou de 50. A diferença vem do custo de cada passo, e parte dela pode vir dos 90 processos do C++, que dividem a matriz em pedaços menores e aumentam a comunicação do MUMPS. As rodadas foram feitas em datas diferentes. Os campos não foram comparados: a rodada do mandyocjll guardou só o `FD.out`.

## Malha refinada

O rift `rifting_sedimentation.svg` do tapIOca (1200 × 400 km, sem processos de superfície, 30 Myr) rodou em três malhas: uniforme de 5 km, refinada (5 km, com 1 km em x entre 400 e 800 km e nos primeiros 150 km abaixo do topo, com transição de 10% por elemento) e uniforme de 1 km, a referência. A Figura @fig:setup-refinada mostra o *numerical setup* com a malha refinada, e a Figura @fig:malha, a própria malha.

![*Numerical setup* do rift `rifting_sedimentation.svg` com a malha refinada: as zonas de 1 km estão sombreadas e delimitadas pelas linhas tracejadas. Os perfis de temperatura e de resistência ($\sigma_{YSE}$, a menor entre a tensão de escoamento plástica e a viscosa a $10^{-15}$ s$^{-1}$) são os da coluna marcada com o triângulo preto; o gráfico menor mostra o enfraquecimento do ângulo de atrito e da coesão com a deformação, e as hachuras nas bordas, a velocidade horizontal imposta.](figures/setup_refinada.png){#fig:setup-refinada}

![A malha refinada, com uma linha a cada quatro, e as zonas de 1 km sombreadas: em x entre 400 e 800 km e nos primeiros 150 km abaixo do topo.](figures/refinamento_malha.png){#fig:malha}

A Tabela @tab:refinamento resume o custo das três malhas e a diferença das duas primeiras para a de 1 km no fim da simulação. Nela e na Figura @fig:ref-dif, as diferenças são medidas só na zona refinada (x de 400 a 800 km, até 110 km de profundidade), onde a malha refinada tem 1 km.

Tabela: Custo das três malhas e diferença para a malha de 1 km aos 29,7 Myr, na zona refinada (valores absolutos das diferenças, média e máximo entre os nós). *Memória do job com a malha grossa e a refinada. {#tab:refinamento}
| | Nós | Passos | Tempo | Memória | ΔT médio | ΔT máximo | Litologia diferente | Δ log ε̇ médio |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| uniforme 5 km | 241 × 81 | 3001 | 2236 s | | 59 °C | 367 °C | 21% | 0,72 |
| refinada | 577 × 209 | 3640 | 14.660 s | 30,4 GB* | 30 °C | 277 °C | 10% | 0,46 |
| uniforme 1 km | 1201 × 401 | 3631 | 30.444 s | 36,0 GB | | | | |

A Figura @fig:ref-lit compara a litologia das três malhas em 0, 15 e 30 Myr.

![Litologia, deformação acumulada e isotermas de 550, 800 e 1300 °C nas três malhas, em 0, 15 e 30 Myr.](figures/refinamento_litologia.png){#fig:ref-lit}

Na Figura @fig:ref-lit, a malha refinada reproduz a assimetria do rift e a exumação do manto da malha fina, mas o centro do rift fica cerca de 30 km deslocado (580 km contra 550 km); a malha grossa produz um rift mais simétrico, centrado em 595 km.

A Figura @fig:ref-dif mostra como essas diferenças crescem ao longo do tempo. A cada saída da malha de 1 km, os campos das outras duas malhas são interpolados para os nós da malha de 1 km (e, no tempo, entre as duas saídas mais próximas) e comparados na zona refinada, sem os nós que são ar nas duas malhas. Assim, $\Delta T = T_{malha}(x, z, t) - T_{1\,km}(x, z, t)$ é a diferença de temperatura no mesmo ponto e no mesmo instante. Quanto mais baixa a curva, mais perto a malha está da referência. Os três painéis medem:

- **a) temperatura:** a diferença média (tracejada) e a máxima (contínua) entre os nós;
- **b) taxa de deformação:** a média de $|\Delta \log_{10} \dot\varepsilon|$; 0,3 quer dizer um fator de 2 na taxa de deformação;
- **c) litologia:** a fração das células, sem o ar, em que a camada é outra.

![Diferença em relação à malha uniforme de 1 km ao longo do tempo, na zona refinada, para a malha uniforme de 5 km (laranja) e a refinada (azul): a) |ΔT| médio (tracejado) e máximo (contínuo); b) média de |Δ log10 ε̇|; c) porcentagem das células com outra litologia.](figures/refinamento_diferencas.png){#fig:ref-dif}

A malha refinada fica abaixo da grossa nas três medidas e durante toda a simulação. Até cerca de 12 Myr, enquanto a deformação ainda não se localizou, as duas ficam perto da referência. Quando o rift se localiza, entre 12 e 16 Myr, a diferença na taxa de deformação sobe nas duas (painel b), porque as falhas não nascem exatamente no mesmo lugar. A partir daí, a litologia diferente cresce de forma contínua (painel c). O |ΔT| máximo da malha refinada sobe depressa depois de 25 Myr (painel a): é o deslocamento de 30 km do centro do rift, que põe a subida da astenosfera em outro x. O |ΔT| médio continua baixo, 30 °C contra 59 °C da malha grossa aos 29,7 Myr.

Em resumo, a malha refinada tem 4 vezes menos nós que a de 1 km, roda em 48% do tempo e fica cerca de 2 vezes mais perto dela que a malha grossa (Tabela @tab:refinamento). O ganho de tempo é menor que a razão do número de nós porque o passo de tempo é limitado pelo menor elemento, o mesmo nas duas malhas.

## FastScape

### Em 3D

O `model2` em SI (201 × 9 × 41 nós, MUMPS, 30 Myr) rodou só com o rastreamento da superfície e com a FastScape (`fastscape_kf` = 1e-5, `fastscape_kd` = 1e-2, deposição marinha), com uma camada de sedimentos de espessura zero abaixo do ar para receber o que é depositado. A Figura @fig:fs3d-mapas mostra a superfície vista de cima; a Figura @fig:fs3d-perfis, a altitude média ao longo de x e o relevo ao longo do tempo; e a Figura @fig:fs3d-secao, a seção da litologia no meio do domínio.

![Altitude da superfície em 5, 10, 20 e 30 Myr: só tectônica (acima) e com a FastScape (abaixo).](figures/fastscape_3d_mapas.png){#fig:fs3d-mapas}

![À esquerda, altitude média em y; à direita, relevo (máximo menos mínimo) ao longo do tempo.](figures/fastscape_3d_perfis.png){#fig:fs3d-perfis}

![Litologia no meio do domínio em y, aos 30 Myr, com a deformação acumulada e as isotermas de 550, 800 e 1300 °C. Com a FastScape a bacia do rift é preenchida por sedimentos (amarelo).](figures/fastscape_3d_secao.png){#fig:fs3d-secao}

A FastScape erode os ombros do rift e preenche a bacia (Figura @fig:fs3d-mapas): o relevo final cai de 7,2 km para 3,8 km (Figura @fig:fs3d-perfis), e a bacia acumula até 11 km de sedimentos (Figura @fig:fs3d-secao). O custo foi 55% maior (68.481 s contra 44.312 s): cerca de 30% vem das iterações não lineares a mais (4405 contra 3389), já que a superfície muda mais a cada passo, e o resto da própria FastScape.

### Em 2D

O rift `rifting_sedimentation.svg` (2 km, 30 Myr) rodou sem processos de superfície (9648 s), com `theunissen_sedimentation` (9559 s) e com a FastScape (8493 s, `fastscape_kf` = 1e-5, `fastscape_kd` = 1e-2, deposição marinha, nível do mar em 0). A Figura @fig:setup-fs2d mostra o *numerical setup* (o mesmo da malha refinada, com malha uniforme de 2 km e as camadas de sedimentos, de espessura zero no início). A Figura @fig:fs2d-lit compara a litologia aos 30 Myr, e a Figura @fig:fs2d-sup, a superfície.

![*Numerical setup* do rift com processos de superfície (malha de 2 km). Os sedimentos começam com espessura zero e recebem o que é depositado. Os perfis de temperatura e de resistência ($\sigma_{YSE}$, a menor entre a tensão de escoamento plástica e a viscosa a $10^{-15}$ s$^{-1}$) são os da coluna marcada com o triângulo preto; o gráfico menor mostra o enfraquecimento do ângulo de atrito e da coesão com a deformação, e as hachuras nas bordas, a velocidade horizontal imposta.](figures/setup_fastscape_2d.png){#fig:setup-fs2d}

![Litologia aos 30 Myr sem processos de superfície, com `theunissen_sedimentation` e com a FastScape, com a deformação acumulada e as isotermas de 550, 800 e 1300 °C. Os sedimentos depositados a cada Myr alternam quatro tons de amarelo e marrom, como nos vídeos.](figures/fastscape_2d_litologia.png){#fig:fs2d-lit}

![Altitude da superfície aos 30 Myr nas três rodadas.](figures/fastscape_2d_superficie.png){#fig:fs2d-sup}

Sem processos de superfície a bacia chega a 5,9 km abaixo do nível do mar, e o relevo entre os ombros do rift e o fundo da bacia é de 8,8 km. A `theunissen_sedimentation` preenche parte da bacia (até 9,6 km de sedimentos, 790 km² na seção) e mantém os ombros: o relevo cai para 7,1 km. A FastScape erode os ombros e o planalto até perto do nível de base (a superfície fora do rift fica entre −0,3 e 0 km) e deposita o material na bacia: até 13,2 km de sedimentos, 1000 km² na seção, e o relevo cai para 2,8 km (Figuras @fig:fs2d-lit e @fig:fs2d-sup). As três rodadas tiveram o mesmo número de passos (cerca de 3030); com a FastScape foram 4631 iterações não lineares, contra 5091 sem processos de superfície e 5475 com a `theunissen_sedimentation`, e por isso ela foi a mais rápida.

A primeira rodada com a FastScape explodiu aos 10 Myr, quando a bacia passou abaixo do nível do mar e a deposição marinha começou. A causa foi a estabilidade da difusão marinha da FastScape: no 2D a grade da FastScape era a dos pontos de superfície (50 por elemento, 40 m), e com subpassos de 5000 anos a razão $\kappa \Delta t / \Delta x^2$ chegava a 1500. Numa versão grossa do mesmo cenário a razão 62 também explodiu, enquanto 0,6 e 0,1 ficaram estáveis por 14 Myr. A correção: no 2D a grade da FastScape passa a ter o tamanho do elemento (`fastscape_dx`), com a altura interpolada entre ela e os pontos de superfície, e com a deposição marinha o subpasso fica limitado a $0{,}25\,\Delta x^2 / \max(\kappa_{silte}, \kappa_{areia})$. Com ela a rodada das figuras acima chegou aos 30 Myr sem nenhuma partícula acima do topo do domínio.

## O peso do FSSA e a convergência

O `rft_sed_melt` (o cenário da primeira parte, Figura @fig:setup-rft) foi repetido com `random_initial_strain` = 0, no C++, no Julia e no Julia com `fssa_legacy = True`, que reproduz o peso do FSSA do C++. A Tabela @tab:fssa mostra até onde cada rodada chegou e quantos passos chegaram ao limite de 700 iterações não lineares sem convergir.

Tabela: `rft_sed_melt` sem a deformação inicial aleatória: tempo, tempo simulado e passos que não convergiram. {#tab:fssa}
| | Tempo | Chegou a | Passos com 700 iterações |
|---|---:|---:|---:|
| Julia (FSSA nominal) | 47,5 h | 20 Myr | 27 de 2002 (1,3%) |
| Julia com `fssa_legacy` | 62 h (limite) | 1,5 Myr | 69 de 148 (47%) |
| C++ | 62 h (limite) | 3,8 Myr | 59 de 381 (15%) |

Sem a deformação aleatória, a convergência fica mais difícil nos três (o Julia levou 47,5 h, contra 5,7 h com ela). Mas, na Tabela @tab:fssa, o Julia com o peso nominal termina, e com o peso do C++ quase metade dos passos não converge. O peso do FSSA do C++ (bug 7) é, portanto, a causa principal das iterações não lineares que não convergem no C++ e da maior parte da diferença de tempo da primeira parte.

## Crameri et al. (2012), caso 2, com o FSSA corrigido no C++

O FSSA foi corrigido também no C++, seguindo os itens 7 e 8 do relatório de bugs: sem o $g$ a mais no termo, com o `dRho` da montagem atual e com o peso por nó consistente com as matrizes do Mandyoc (peso efetivo de 0,496 com `theta_FSSA = 0.5`, contra 2,48 antes). A correção está no branch `winkler` do `mandyoc_jpm` (commit `76780fc`), e está descrita, com o teste abaixo, no documento `winkler_doc/winkler_mandyoc.pdf` desse branch.

O teste é o caso 2 de Crameri et al. (2012), um benchmark da superfície livre. Uma pluma sobe sob a litosfera e levanta a superfície, com um passo de tempo grande (10 mil anos) e uma camada de ar fraca, que são as condições em que o FSSA importa. O caso é o do exemplo `examples/Crameri2012_case2`:

- caixa de 2800 × 850 km, com 281 × 169 nós e 600 partículas por elemento (cerca de 28 milhões);
- ar de 150 km ($10^{19}$ Pa s, densidade zero), litosfera de 100 km ($10^{23}$ Pa s, 3300 kg/m³), manto ($10^{21}$ Pa s, 3300 kg/m³) e uma pluma circular de 50 km de raio, com o centro a 300 km da base ($10^{20}$ Pa s, 3200 kg/m³), sem temperatura;
- topo e laterais com deslizamento livre e base sem deslizamento (a fundação de Winkler fica desligada);
- `free_surface_stab = True`, `theta_FSSA = 0.5`, $\Delta t$ fixo de 10 mil anos até 21 Myr (2100 passos), solver direto e `denok` = $10^{-15}$.

Rodou só o C++ (binário do commit `548dcf6`), com 8 processos num Mac, em 3 h 51 min; o Uzawa convergiu em 4,8 iterações por passo, em média. A métrica é a do notebook do exemplo: o ponto mais alto da superfície rastreada menos a sua altura inicial, em cada uma das 251 saídas. As curvas de referência (I2VES, StagYY e Underworld) foram digitalizadas do artigo.

![Crameri et al. (2012), caso 2, no C++ com o FSSA corrigido. (a) Soerguimento central máximo ao longo do tempo, com os três códigos de referência (as curvas do I2VES e do StagYY terminam em 20 Myr e a do Underworld em 14,5 Myr). (b) Diferença entre o C++ e cada referência.](figures/crameri_soerguimento.png){#fig:crameri}

Tabela: Diferença entre o soerguimento do C++ e o de cada referência, nas saídas dentro do intervalo de tempo da referência, em metros. A última coluna é a diferença média entre os próprios códigos de referência. {#tab:crameri}
| Referência | Média de $\vert\Delta\vert$ | RMS | Maior $\vert\Delta\vert$ | Entre as referências |
|---|---:|---:|---:|---|
| I2VES | 17 | 19 | 73 (em 0,02 Myr) | I2VES e StagYY: 21 |
| StagYY | 26 | 29 | 45 (em 4,8 Myr) | I2VES e Underworld: 55 |
| Underworld | 72 | 73 | 91 (em 8,8 Myr) | StagYY e Underworld: 58 |

O soerguimento sobe cerca de 240 m nos primeiros 0,5 Myr (a resposta do fluxo viscoso ao empuxo da pluma), cresce quase linearmente até 750 m em 11 Myr e forma um platô, com pico de 844 m em 17,5 Myr, quando a pluma se achata sob a litosfera (Figura @fig:crameri-visc). O C++ fica 20 a 25 m abaixo do I2VES até 10 Myr e coincide com ele a partir de 14 Myr (Figura @fig:crameri). A diferença média para o I2VES (17 m) é menor que a diferença entre o I2VES e o StagYY (21 m), e a maior diferença (73 m) aparece só no primeiro passo, onde as curvas digitalizadas sobem quase na vertical. Nenhuma curva oscila, como se espera do FSSA com $\theta = 0,5$ e $\Delta t$ grande.

![Viscosidade em 0, 5, 10 e 21 Myr, com a superfície rastreada em vermelho: a pluma sobe, encontra a litosfera e se espalha sob ela. Figura do documento da fundação de Winkler.](figures/crameri_viscosidade.png){#fig:crameri-visc}

Há duas ressalvas:

- **A altura média da superfície sobe.** Num domínio fechado e incompressível, ela deveria ficar constante, mas sobe cerca de 1,4 m por milhão de anos (29,5 m em 21 Myr, $4 \times 10^{-5}$ da espessura abaixo do ar). Deve vir do rastreamento da superfície ou da conservação de massa aproximada dos elementos Q1-P0, mas não foi investigado. Medido em relação à altura média, o soerguimento final seria 804 m em vez de 834 m, ainda entre o I2VES e o StagYY.
- **Falta a comparação.** O caso não foi rodado com o FSSA antigo (peso efetivo 2,48), que deveria deixar a superfície mais rígida, nem no Julia. A rodada do Julia, com o mesmo `param.txt`, daria também a comparação C++ × Julia, que ainda não existe para esse exemplo.

# Anel: manto inteiro em 2D

O anel (branch `spherical_shell` dos dois códigos) resolve o mesmo problema numa coroa circular, com a malha lógica do caso cartesiano (x é o arco no raio externo e z é r − R). As rodadas desta parte foram feitas em Macs, com o mandyocjll usando a imagem compilada atualizada (`bin/mandyocjll.dylib`) e `OMP_NUM_THREADS=1`. O tempo de um passo é a diferença entre uma rodada de N passos e uma de 1 passo, dividida por N − 1: assim, a partida e a compilação do Julia ficam fora da conta. C++ e Julia rodaram alternados, 3 vezes, e os números são medianas. Os scripts e os tempos estão em `annulus_benchmarks/performance/` no `mandyoc_jpm` (cópia dos tempos em `data/anel/`).

Os casos são três (Tabela @tab:anel):

- **Viscosidade constante:** anel completo de 385 × 65 nós, convecção com $Ra = 10^5$ (`rheology_model = 0`), `denok` = $10^{-12}$, 4 processos, 1 e 51 passos, num MacBook Pro de 12 núcleos.
- **Setor com magmatismo e superfície:** setor de 30° (R = 6371 km) de 335 × 71 nós, manto superior com ar, crosta e litosfera afinada para 40 km, reologia 19, magmatismo com extração, superfície com difusão, 1 processo, 1 e 20 passos, no Mac mini (M4 Pro). O Julia usa `fssa_legacy = True`, o peso do FSSA do C++.
- **Anel completo com magmatismo:** o mesmo modelo em 360° (1001 × 71 nós), sem a superfície, 4 processos, 1 e 10 passos, no Mac mini.

Tabela: Tempo de parede no anel, em segundos (medianas de 3 rodadas). {#tab:anel}
| Caso | Código | 1 passo | N passos | Por passo | Julia / C++ |
|---|---|---:|---:|---:|---:|
| Viscosidade constante (N = 51) | C++ | 2,65 | 16,1 | 0,27 | |
| | Julia | 3,2 | 14,1 | 0,22 | 0,81 |
| Setor, reologia 19 (N = 20) | C++ | 37,2 | 208,4 | 9,0 | |
| | Julia | 35,0 | 187,6 | 8,0 | 0,89 |
| Anel completo, reologia 19 (N = 10) | C++ | 129,1 | 306,4 | 19,7 | |
| | Julia | 125,5 | 295,5 | 18,9 | 0,96 |

Nos dois casos com reologia 19, os códigos fazem o mesmo trabalho nos passos medidos: entre a rodada de 1 passo e a de N passos, são 209 iterações não lineares nos dois no setor e 76 nos dois no anel completo. Por iteração não linear, o Julia leva 0,73 s contra 0,82 s do C++ no setor, e 2,24 s contra 2,33 s no anel completo. A diferença entre os códigos diminui quando o problema cresce e passa a ser dominado pelo solver do PETSc, que é o mesmo nos dois. A partida (o passo 0, com a rampa da viscosidade) leva o mesmo tempo nos dois. Os tempos das 3 rodadas ficaram a menos de 1% da mediana, exceto na primeira rodada do anel completo: o C++ com 1 passo e o Julia com 10 passos foram cerca de 20% mais rápidos que nas outras duas. A causa não foi identificada, e as medianas descartam essas duas medidas. A Figura @fig:anel-tempo mostra os tempos e as iterações de cada passo.

![Tempo no anel. (a) Tempo por passo do C++ e do Julia (barras: medianas; pontos: cada rodada) e a razão Julia / C++. (b, c) Iterações não lineares em cada passo, nos casos com reologia 19: os dois códigos fazem as mesmas iterações em todos os passos.](figures/anel_tempo.png){#fig:anel-tempo}

Os tempos das outras rodadas do anel (o benchmark de Hernlund e Tackley e as comparações da superfície) não servem para comparar o desempenho, porque elas rodaram ao mesmo tempo que outros jobs. Elas servem para comparar as soluções, que é o assunto da seção seguinte.

## As soluções do anel: C++ × Julia

Uma comparação de tempo só faz sentido se os dois códigos resolvem o mesmo problema. Os testes do anel estão descritos no relatório `spherical_shell_doc/anel_mandyoc.pdf` do `mandyoc_jpm`, e os dados, em `annulus_benchmarks/`. As figuras desta seção resumem os resultados (script `scripts/fig_anel.py`). A diferença entre os códigos é medida por $\max|f_\mathrm{C++} - f_\mathrm{Julia}| / \max|f_\mathrm{Julia}|$. O C++ escreve as saídas com 6 algarismos significativos, então $10^{-6}$ é o menor valor que se pode medir.

**Viscosidade constante.** No anel completo de 385 × 65 nós ($Ra = 10^5$, 10 passos), os campos coincidem a $10^{-6}$, o limite da saída, sem estrutura espacial (Figura @fig:anel-ra1e5).

![Anel completo com viscosidade constante, passo 10: velocidade do C++ (esquerda) e diferenças C++ − Julia, normalizadas (centro e direita). Figura do relatório do anel.](figures/anel_cpp_vs_julia_ra1e5.png){#fig:anel-ra1e5}

**Reologias não lineares e o FSSA.** No setor de 30° com as reologias 9 e 19 (Figura @fig:anel-reologia19), o passo 0, com todo o laço não linear, coincide a $10^{-6}$. A partir do passo 1 entra o FSSA. Com o peso do FSSA corrigido no Julia (bug 7 do C++), as soluções se afastam até 10% na velocidade e 64% na viscosidade. Com `fssa_legacy = True`, o Julia usa o peso do C++, e a diferença cai para menos de $10^{-5}$ na reologia 19 e para $4 \times 10^{-4}$ na velocidade na reologia 9 (Figura @fig:anel-fssa). É o mesmo efeito do rift 2D: o peso do FSSA muda a solução, e as comparações de tempo usam `fssa_legacy` para que os dois códigos façam as mesmas iterações.

![Reologia 19 no setor de 30°, passo 10 (Julia, `fssa_legacy`): viscosidade, temperatura e velocidade. Figura do relatório do anel.](figures/anel_reologia19.png){#fig:anel-reologia19}

![C++ × Julia com o FSSA do Julia (contínuo) e com `fssa_legacy` (tracejado): reologia 9 (a) e 19 (b) no setor de 30°, e magmatismo sem extração no setor e na caixa (c).](figures/anel_fssa.png){#fig:anel-fssa}

**Magmatismo, superfície e extração.** No cenário das medidas de tempo, com `fssa_legacy`, a velocidade difere em $5 \times 10^{-5}$, a viscosidade em $5 \times 10^{-4}$ e a fração de fusão $\Phi$ em $2 \times 10^{-3}$ (Figura @fig:anel-campos). As diferenças de $\Phi$ ficam na borda da região fundida e são as mesmas na caixa (Figura @fig:anel-diferencas a): vêm do cálculo do magmatismo nos dois códigos (bug 22 do C++), e não do anel. O setor com raio de $10^6$ km, quase plano, dá as mesmas diferenças. No anel completo, as diferenças entre os códigos são maiores ($3 \times 10^{-3}$ em $v_x$, Figura @fig:anel-diferencas b), mas não crescem ao longo dos passos. A superfície dos dois códigos se sobrepõe (Figura @fig:anel-superficie).

![Setor de 30°, passo 20, em coordenadas físicas (até 700 km do centro): o Julia (esquerda) e a diferença C++ − Julia (direita). Na temperatura, a diferença é o arredondamento da saída do C++. A velocidade inclui o ar.](figures/anel_campos.png){#fig:anel-campos}

![(a, b) C++ × Julia ao longo dos passos, na caixa, no setor de 30° e no anel de raio $10^6$ km (a) e no anel completo (b). (c, d) O anel completo com o afinamento no centro e sobre a emenda, girado de meio anel, em $v_x$ (relativo ao máximo) e na superfície (metros).](figures/anel_diferencas.png){#fig:anel-diferencas}

![Superfície em torno do centro do setor nos passos 5, 10 e 20: C++ e Julia com difusão, e o Julia com a FastScape no setor e na caixa. Figura do relatório do anel.](figures/anel_superficie.png){#fig:anel-superficie}

**A emenda do anel completo.** O mesmo modelo com o afinamento no centro e sobre a emenda (x = 0), girado de meio anel, deve dar a mesma solução. Antes da correção do bug 35, o nó que fixa a rotação rígida mudava a solução em volta dele, e $v_x$ diferia em 2% (Figura @fig:anel-diferencas c, cinza). Com a correção, a diferença sem superfície é de $5 \times 10^{-8}$. Com a superfície e a extração, ela é de $5 \times 10^{-5}$ e 2 cm, desde que o afinamento não esteja exatamente sobre um nó. Se estiver, as duas partículas mais rasas que fundiram são espelhadas, e a escolha entre elas desloca a extrusão de 4 km (linha pontilhada; até 1,6 km de diferença na superfície no passo 5).

**Hernlund e Tackley (2008).** O benchmark de convecção no anel completo, com 10 casos (aquecimento basal e interno, viscosidade constante e dependente da temperatura, $Ra$ de $10^4$ a $10^6$), dá o mesmo resultado nos dois códigos (Figura @fig:anel-ht). Nos casos estacionários, as médias coincidem em três algarismos. Nos casos caóticos com $\eta(T)$, as séries se separam com o tempo, como se espera, mas as médias ficam próximas (Nu de 13,3 e 13,2 no B6). As diferenças em relação ao artigo (A5, B6, D6) são as mesmas nos dois códigos: vêm da discretização comum e da condição inicial, que o artigo não informa, e não da implementação.

![Hernlund e Tackley (2008): médias de Nu ou $\langle T \rangle$ (a) e de $v_\mathrm{rms}$ (b) dos dois códigos divididas pelas do cilindro reescalado do artigo (barras: metade da variação pico a pico), e Nu no topo ao longo do tempo no caso B6 (c).](figures/anel_ht.png){#fig:anel-ht}

# Memória

O mandyocjll usou 42,6 GB e o Mandyoc 24,3 GB (Tabela @tab:resultados), ou seja, 0,89 GB e 0,51 GB por processo. Esses números são o MaxRSS do Slurm: a soma da memória residente (RSS) dos 48 processos. O RSS conta as páginas compartilhadas entre os processos (a imagem compilada do Julia e as bibliotecas do PETSc e do MPI) uma vez por processo, então parte da diferença pode não ser memória ocupada de fato. Os dados das partículas são do mesmo tamanho nos dois códigos (cerca de 70 bytes por partícula, 1,2 GB no total). A diferença de cerca de 0,4 GB por processo pode vir de duas fontes:

- **O próprio Julia.** Cada processo carrega o runtime e a imagem compilada (cerca de 460 MB). As páginas da imagem são as mesmas nos 48 processos, mas o RSS as conta 48 vezes.
- **O coletor de lixo.** O Julia libera a memória dos objetos temporários só quando o coletor roda, e a memória ocupada sobe até a próxima coleta.

Propostas que não mudam os resultados:

1. Passar `--heap-size-hint` a cada processo, para que o coletor rode antes de a memória crescer. É uma mudança de uma linha no lançador. O teste da seção seguinte mostrou que não muda a memória: a proposta foi descartada.
2. Evitar cópias nas rotinas de partículas. A maior delas, a das coordenadas no controle de partículas (`add_remove_particles!`), tem só 6 a 9 MB por processo (cerca de 360 mil partículas por processo, com 16 bytes cada em 2D e 24 em 3D). O ganho de memória é pequeno, e esta proposta fica como um ajuste menor. Usar o array do PETSc sem cópia é seguro só se toda a leitura terminar dentro do `with_field`, antes de o campo voltar ao PETSc e antes de partículas serem removidas ou adicionadas, o que pode mudar o lugar dos dados na memória. Ler depois disso leria memória que já não vale e corromperia a simulação sem aviso. Feita do jeito certo, a mudança dá resultados idênticos bit a bit, o que se confere comparando as saídas de uma rodada curta antes e depois.
3. Medir o custo fixo do Julia, separando a memória própria de cada processo da compartilhada. Foi feito no teste da seção seguinte.

Não proponho guardar campos das partículas em precisão simples: isso economizaria memória, mas mudaria os resultados.

## Teste do `--heap-size-hint`

O `rft_sed_melt` rodou 400 passos (4 Myr) com 48 processos em quatro casos: o Julia sem opção, o Julia com `--heap-size-hint=1G` e com `--heap-size-hint=300M`, e o C++. A cada 30 s, um script (`scripts/sample_memory.sh`) leu o `/proc/PID/smaps_rollup` de cada processo e somou três medidas:

- **RSS**, a memória residente, que conta as páginas compartilhadas uma vez por processo, como o MaxRSS do Slurm;
- **PSS**, que divide cada página compartilhada entre os processos que a usam: a soma é a memória ocupada de fato;
- **anônima**, a memória própria de cada processo (o heap do Julia, o PETSc, o MUMPS), sem a imagem compilada e as bibliotecas.

Dois dos jobs dividiram um nó, e o script também contou os processos do outro job com o mesmo nome; só as amostras com os 48 processos do próprio job foram usadas (dados em `data/memoria`, figura de `scripts/fig_memoria.py`). A Tabela @tab:memoria e a Figura @fig:memoria mostram o resultado.

Tabela: Memória do `rft_sed_melt` com 48 processos, média depois do passo 50 (no C++, das amostras da última hora), em GB, e tempo dos 400 passos. {#tab:memoria}
| Caso | RSS | PSS | Anônima | Anônima, maior processo | Tempo |
|---|---:|---:|---:|---:|---:|
| Julia | 41,8 | 24,3 | 23,9 | 0,62 | 4333 s |
| Julia, `--heap-size-hint=1G` | 41,6 | 24,3 | 23,9 | 0,63 | 5121 s |
| Julia, `--heap-size-hint=300M` | 41,7 | 24,2 | 23,7 | 0,63 | 4527 s |
| C++ | 18,1 | 11,7 | 11,6 | 0,37 | 21.596 s |

![Memória anônima (própria) dos 48 processos ao longo dos passos, com e sem `--heap-size-hint`, e a média do C++ (a); RSS, PSS e memória anônima de cada caso, depois do passo 50 (b).](figures/memoria_heap_hint.png){#fig:memoria}

O que o teste mostra:

- **O `--heap-size-hint` não muda nada.** Com 1G ou 300M, a memória anônima fica igual à do Julia sem opção (23,7 a 23,9 GB) e não cresce ao longo dos passos (Figura @fig:memoria a). Então a memória do Julia não é lixo esperando o coletor: é memória em uso. O tempo das rodadas com a opção foi maior (5121 e 4527 s contra 4333 s), mas elas rodaram ao mesmo tempo no mesmo nó, disputando a memória; não há ganho que compense.
- **O RSS exagera a diferença.** As páginas compartilhadas contadas 48 vezes (RSS menos PSS) somam 17,5 GB no Julia, cerca de 0,36 GB por processo (a imagem compilada e o runtime), e 6,4 GB no C++.
- **A diferença real é de cerca de 2 vezes.** A memória ocupada de fato (PSS) é de 24,3 GB no Julia e 11,7 GB no C++, ou 0,51 e 0,24 GB por processo. Quase toda ela é memória anônima, própria de cada processo: estruturas do código e do runtime do Julia que ficam vivas durante a rodada. Para saber quais pesam mais seria preciso medir a memória de cada estrutura; com 0,5 GB por processo, isso não impede rodar os modelos num nó do Hypatia (386 GB).

# O gargalo do Stokes nos rifts 3D do tapIOca

Esta parte é para discutir com o Victor: os rifts 3D do tapIOca, na malha D, não cabem no tempo de máquina do Hypatia, nem no Julia nem no C++. O motivo é o custo do Stokes, e não um erro do mandyocjll.

## O que foi observado

Os quatro testes `rft3d_*_test50` (malha D: 201 × 31 × 61 nós, 1600 × 600 × 300 km, $\Delta x$ = 8 km, $\Delta y$ = 20 km, $\Delta z$ = 5 km; 48 processos, GMRES + GAMG, reologia 19, `initial_dynamic_range = True`, `Xi_min = 1e-5`, `dt_max` = 10 kyr) não terminaram o passo 0 em 12 h com o `denok = 1e-14` do tapIOca, nem em 2 h com `denok = 2.5e-7`. O `rft3d_SA_D`, com a mesma malha e `denok = 1e-14`, levou 27,9 h no passo 0 (13 iterações não lineares) e de 3 a 4 h em cada passo seguinte (4 a 7 iterações não lineares). Uma rodada de 40 Myr tem cerca de 4000 passos.

Para separar o custo, o `rft3d_D_test50` foi rodado por 1 h no mandyocjll (com a opção `-uzawa_monitor`, que imprime o resíduo de cada iteração de Uzawa) e no Mandyoc C++ (`main`, `956af67`), com as mesmas entradas, `denok = 2.5e-7` e o mesmo solver de velocidade (`-veloc_ksp_type gmres -veloc_pc_type gamg`). As entradas e as saídas estão em `/scratch/jpmacedo/cenarios/rft3d_D_test50/FD_uzawa.out` e `rft3d_D_cpp_diag/FD_cpp.out`.

Tabela: Passo 0 do `rft3d_D_test50` na primeira hora. Cada linha é uma etapa, e os números separados por vírgula são as suas iterações não lineares. O `initial_dynamic_range` começa com a viscosidade constante e abre o intervalo uma ordem de grandeza para cada lado a cada etapa, até $10^{18}$–$10^{25}$ Pa s; a cada etapa as iterações não lineares recomeçam. {#tab:gargalo-3d}
| Etapa (contraste de viscosidade) | Iterações de Uzawa, Julia | Iterações de Uzawa, C++ | GMRES por solução (Julia) | Tempo do Uzawa, Julia | Tempo do Uzawa, C++ |
|---|---:|---:|---:|---:|---:|
| 1 (1) | 55, 0 | 55, 0 | 32, 2 | 133 s | 138 s |
| 2 (1) | 0 | 0 | 0 | 0 s | 0 s |
| 3 ($10^2$) | 73, 12, 7 | 73, 12, 7 | 66, 60, 56 | 328, 51, 29 s | 355, 55, 30 s |
| 4 ($10^4$) | 76, 32, 27, 24, 18, 14 | 76, 32, 28, 25, 19, 14 | 141 a 126 | 720, 295, 241, 212, 162, 123 s | 696, 290, 245, 209, … s |
| 5 ($10^6$) e 6 ($10^7$) | não chegou em 1 h | não chegou em 1 h | | | |

O que a tabela mostra:

- **O Julia e o C++ fazem exatamente as mesmas iterações de Uzawa**, com tempos iguais a menos de 10%. O custo é do algoritmo, que é o mesmo nos dois códigos.
- **O número de iterações de Uzawa é razoável**: de 7 a 76 por iteração não linear com `denok = 2.5e-7`. (Uma leitura anterior, sem o monitor, sugeria cerca de 400 por iteração não linear; estava errada: as cerca de 400 soluções de velocidade dos primeiros 45 min eram de várias chamadas do Uzawa.)
- **O que cresce é o custo de cada solução de velocidade**: o GMRES + GAMG precisa de 32 iterações com viscosidade constante, cerca de 60 com contraste de $10^2$ e cerca de 135 com $10^4$; o tempo por solução vai de 2,4 s para 8,5 s. Nas etapas de $10^6$ e $10^7$, que são as dos passos seguintes, deve crescer mais. Cada iteração de Uzawa é uma solução de velocidade completa, com tolerância relativa `rtol = 1e-7`.
- **O número de iterações não lineares** é de 4 a 7 por passo com `Xi_min = 1e-5` (3 a 6 por etapa no passo 0).

Uma conta grosseira para os passos depois do passo 0: 5 iterações não lineares × 20 iterações de Uzawa × 10 a 20 s por solução de velocidade dá de 15 a 30 min por passo, ou seja, de 40 a 80 dias para os 4000 passos de 40 Myr. Nenhum ajuste de tolerância resolve isso sozinho.

## Os quatro fatores do custo

O tempo de uma rodada é o produto de quatro números, e cada um tem um remédio diferente:

1. **Passos de tempo** (cerca de 4000): `dt_max` = 10 kyr. Com extensão de alguns cm/ano e $\Delta x$ = 8 km, o passo de Courant seria da ordem de centenas de kyr; o limite de 10 kyr é uma escolha do cenário (e da FastScape, nos `_magfs`). Dobrar o `dt_max` corta o custo pela metade. **Para discutir:** que `dt_max` é aceitável nesses rifts?
2. **Iterações não lineares por passo** (4 a 7): dependem do `Xi_min` e da reologia. `Xi_min = 1e-5` já é o valor usual.
3. **Iterações de Uzawa por iteração não linear** (7 a 76): dependem do `denok` e do precondicionador da pressão. Em 3D, o `denok` do tapIOca (1e-14) precisa ser escalado por $\Delta z^2$ (seção "A tolerância do Uzawa em 3D"); com 2.5e-7 ficam as contagens da Tabela @tab:gargalo-3d.
4. **Custo de cada solução de velocidade** (2 a 20 s): é o fator que mais cresce com o contraste de viscosidade. O GAMG está com as opções padrão do PETSc, sem o espaço quase nulo (*near-nullspace*) dos modos de corpo rígido, que é o que o multigrid algébrico precisa para um problema vetorial como a elasticidade ou o Stokes.

## Melhorias sem mudar o algoritmo

Em ordem de custo de implementação:

- **`denok` escalado em 3D no tapIOca**: 1e-14 × $\Delta z^2$. Mudança de uma linha no gerador de cenários; sem ela os rifts 3D ficam cerca de 2 a 3 vezes mais lentos.
- **Opções do GAMG**, só pela linha de comando: `-veloc_pc_gamg_threshold` (0,01 a 0,05, que descarta acoplamentos fracos na agregação), suavizador Chebyshev com Jacobi nos níveis (`-veloc_mg_levels_ksp_type chebyshev -veloc_mg_levels_pc_type jacobi`) e o número de níveis. A testar no `rft3d_D` em 1 h, como acima.
- **Modos de corpo rígido no GAMG** (`MatNullSpaceCreateRigidBody` com as coordenadas dos nós e `MatSetNearNullSpace` na matriz de velocidade): cerca de 30 linhas no mandyocjll, já que as coordenadas dos nós estão no modelo (também com a malha refinada). É a recomendação padrão do PETSc para elasticidade e Stokes e costuma reduzir bastante as iterações do GMRES quando o contraste de viscosidade é grande.
- **Tolerância interna adaptativa**: o Uzawa resolve cada sistema de velocidade com `rtol = 1e-7`, mesmo quando o resíduo da pressão ainda é grande. Uma tolerância que acompanha o resíduo do Uzawa (folgada no começo, apertada no fim) reduz as iterações do GMRES sem mudar a solução final. Exige cuidado, porque o gradiente conjugado do Uzawa supõe soluções internas exatas.

## A alternativa: um solver de Stokes acoplado

### O que é

Hoje o Stokes é resolvido como no C++: o Uzawa faz gradientes conjugados na pressão, e cada iteração resolve por completo o sistema da velocidade ($K u = f - G p$). A alternativa é resolver o sistema acoplado

$$\begin{pmatrix} K & G \\ G^T & 0 \end{pmatrix} \begin{pmatrix} u \\ p \end{pmatrix} = \begin{pmatrix} f \\ 0 \end{pmatrix}$$

de uma vez, com um método de Krylov externo (FGMRES) e um precondicionador em blocos (`PCFIELDSPLIT` do PETSc, tipo Schur, fatoração triangular superior): o bloco $K$ é aproximado por um ou poucos ciclos do GAMG, e o complemento de Schur $S = G^T K^{-1} G$, pela matriz de massa da pressão escalada pelo inverso da viscosidade. Com elementos Q1-P0 essa matriz é diagonal, e o mandyocjll já a monta: é o `uzawa_preconditioner` (a soma de $G_a^2/K_{aa}$ em cada elemento). É a estratégia de códigos como o ASPECT, o LaMEM, o Underworld e o pTatin3D, e a dos exemplos de Stokes do PETSc.

A vantagem é que o bloco da velocidade deixa de ser resolvido com precisão a cada iteração: um ciclo de multigrid por iteração externa, em vez de um GMRES completo (130 iterações de GAMG no exemplo acima). Na literatura, o ganho sobre o Uzawa com soluções internas exatas costuma ser de várias vezes; o tamanho do ganho nesses rifts só se sabe medindo.

### Implicações

- **Critério de convergência**: o `denok` (resíduo absoluto de $G^T u$) é substituído pela tolerância do Krylov externo, relativa ao resíduo inicial do sistema todo. As soluções vão diferir das do Uzawa no nível da tolerância; é preciso escolher um valor equivalente e comparar.
- **Comparação com o C++**: as rodadas deixam de reproduzir o C++ iteração por iteração (como na Tabela @tab:gargalo-3d). O Uzawa deve continuar disponível, e o padrão, para as comparações e para os cenários antigos; o solver acoplado entra como opção.
- **Elemento Q1-P0**: não satisfaz a condição inf-sup, e a constante dela cai com o refinamento. O Uzawa convive com isso; o precondicionador de Schur também, mas o número de iterações externas tende a crescer com a malha. Não muda a solução, só o custo, e vale para os dois métodos.
- **Condições de contorno**: as linhas de velocidade prescrita de $K$ já são linhas da identidade; as mesmas linhas de $G$ precisam ser zeradas (hoje o Uzawa aplica a máscara depois de cada produto).
- **Pressão constante**: com velocidade normal prescrita em todas as bordas a pressão é definida a menos de uma constante. É preciso informar ao solver esse espaço nulo; o ajuste da pressão que já existe (pressão média nula no topo) continua depois da solução.
- **FSSA**: deixa $K$ não simétrica, o que o FGMRES aceita; o precondicionador de Schur não depende disso.
- **Memória**: com `MatNest` os blocos existentes são usados sem cópia; o custo extra é o de uns poucos vetores do Krylov externo.
- **Iterações não lineares**: o método de Picard e o critério `Xi_min` não mudam; só o solver linear dentro de cada iteração.

### Estratégia de implementação

1. **Sem código, 1 dia**: testar as opções do GAMG e a tolerância interna (`rtol` de 1e-5 a 1e-7) no `rft3d_D_test50` por 1 h, comparando com a Tabela @tab:gargalo-3d. Já indica quanto se ganha no fator 4.
2. **Modos de corpo rígido no GAMG**: implementar em 2D e 3D, testar no `model2` (malhas S, M e L da Tabela @tab:solvers) e no `rft3d_D`. Não muda a solução, só o número de iterações; pode ir para a `main` logo.
3. **Solver acoplado em 2D**, atrás de uma opção (por exemplo `-stokes_solver coupled`): definir os índices da pressão (um por elemento, hoje guardados na componente 0 do vetor da velocidade), montar o operador em blocos com `MatNest` a partir de $K$ e $G$, configurar o `PCFIELDSPLIT` com o precondicionador de Schur dado pelo `uzawa_preconditioner` e o espaço nulo da pressão. Validar contra o Uzawa nos testes existentes (`test/compare_cpp_stokes.jl`, anel, benchmark de Hernlund e Tackley): velocidade e pressão iguais dentro da tolerância.
4. **Solver acoplado em 3D**: o mesmo, com o `stokes3d.jl`; validar no `model2` e medir no `rft3d_D` (passo 0 e 10 passos), com a mesma tabela de tempos.
5. **Decidir**: se o ganho for grande, documentar e usar a opção nos rifts 3D; o Uzawa continua o padrão.

Os passos 1 e 2 cabem em poucos dias e podem bastar para alguns cenários; os passos 3 e 4 são algumas semanas de desenvolvimento e validação. Mesmo com um ganho de 10 vezes, os 4000 passos de 40 Myr na malha D ficam entre 4 e 8 dias, ou seja, o `dt_max` (fator 1) também precisa entrar na discussão.

## Para discutir com o Victor

- O `dt_max` de 10 kyr nos rifts 3D: dá para usar 20 a 50 kyr (com e sem FastScape)?
- Vale o trabalho do solver acoplado (passos 3 e 4), ou basta o GAMG ajustado com os modos de corpo rígido (passos 1 e 2) e uma malha ou um tempo menores?
- O `initial_dynamic_range` gasta horas no passo 0 em 3D (seis etapas de contraste). É necessário nesses cenários, ou a solução inicial pode partir de um contraste menor?
- O `denok` dos cenários 3D do tapIOca passa a ser escalado por $\Delta z^2$.

# Conclusões

- Os rifts 3D do tapIOca na malha D não cabem no tempo do Hypatia, no Julia nem no C++, que fazem as mesmas iterações de Uzawa com o mesmo custo. O que pesa é cada solução de velocidade, que fica de 4 a 8 vezes mais cara com o contraste de viscosidade, e os cerca de 4000 passos de 10 kyr. As saídas são o GAMG com os modos de corpo rígido, um solver de Stokes acoplado (`PCFIELDSPLIT` com Schur) e um `dt_max` maior; a estratégia está na seção sobre o gargalo do Stokes.
- No rift 2D com sedimentação e magmatismo, o mandyocjll foi 2,2 vezes mais rápido. A maior parte do ganho vem do peso do FSSA do C++ (bug 7), que impede a convergência das iterações não lineares; com o mesmo número de iterações, o mandyocjll é cerca de 1,3 vez mais rápido por passo.
- No rift 2D longo `Ho35S1_Clc10` (60 Myr), o mandyocjll terminou em 37 h com 40 processos; o C++, com 90, chegou a 53 Myr no limite de 72 h. Por passo, o mandyocjll foi 2,1 vezes mais rápido, com o mesmo número de iterações.
- Em 3D, com a tolerância do Uzawa corrigida, o mandyocjll é um pouco mais rápido que o C++ com o mesmo solver (0,7 a 0,96 do tempo). O GMRES + GAMG é o melhor solver nos modelos 3D grandes.
- O mandyocjll dá a mesma solução com e sem `nondimensionalization`, com custo parecido; o C++ não.
- A malha refinada fica cerca de 2 vezes mais perto da malha fina que a malha grossa, em metade do tempo da malha fina.
- A FastScape funciona em 3D e em 2D (30 Myr). Em 2D, a instabilidade da difusão marinha foi corrigida: a grade da FastScape tem o tamanho do elemento e o subpasso da difusão marinha é limitado. Com a FastScape a bacia recebe mais sedimentos (até 13 km) que com a `theunissen_sedimentation` (até 10 km), e os ombros do rift são erodidos.
- Com o FSSA corrigido também no C++ (branch `winkler` do `mandyoc_jpm`), o caso 2 de Crameri et al. (2012) fica a 17 m do I2VES, em média, num soerguimento de 840 m: mais perto dele que o StagYY (21 m). Falta rodar o mesmo caso no Julia e com o FSSA antigo.
- No anel (manto inteiro em 2D), o mandyocjll é de 4% a 19% mais rápido por passo que o C++. A vantagem é maior com viscosidade constante e menor no anel completo com reologia 19, em que os dois fazem as mesmas iterações e o solver do PETSc domina. As soluções coincidem a $10^{-6}$ com viscosidade constante e a $10^{-5}$–$10^{-3}$ com reologia 19 e magmatismo (com `fssa_legacy`), e os dois códigos dão o mesmo resultado no benchmark de Hernlund e Tackley.
- O mandyocjll ocupa cerca de 2 vezes a memória do C++ (PSS de 0,51 contra 0,24 GB por processo); o MaxRSS do Slurm exagera um pouco a diferença porque conta a imagem compilada uma vez por processo. A memória a mais é memória em uso, não lixo do coletor: o `--heap-size-hint` não a reduz. Isso não impede rodar esses modelos num nó do Hypatia.
