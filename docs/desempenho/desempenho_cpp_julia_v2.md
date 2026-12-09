---
title: "Mandyoc (C++) e mandyocjll (Julia)"
subtitle: "Desempenho e benchmarks, versão 2: os dois códigos com a mesma física"
author: "João Macedo"
date: "6 de dezembro de 2026; resultados de 8 de dezembro de 2026"
---

# Resumo

A versão 1 desta apostila (`desempenho_cpp_julia.md`, de 5/12/2026) juntava, sem separar, três tipos de teste: comparações de desempenho entre o Mandyoc (C++) e o mandyocjll (Julia), validações da solução e demonstrações de recursos que só o mandyocjll tem. Ao montar a tabela dos cenários (Tabela @tab:cenarios), ficou claro que quase nenhuma das comparações de desempenho comparava os dois códigos fazendo a mesma conta:

- **FSSA em 2D:** o C++ usava o peso com o bug 7 (cerca de 5 vezes o nominal), e o Julia, o peso nominal. Isso muda as iterações não lineares; é a principal causa do "2,2 vezes mais rápido" da versão 1.
- **FSSA em 3D:** o FSSA do C++ não tem efeito em 3D (bug 29), mas o Julia rodou o 3D com o FSSA nominal. As comparações 3D (solvers, RK4, unidades) também tinham físicas diferentes.
- **Compilação:** o Makefile do Mandyoc compila os `.cpp` sem nenhuma opção de otimização (`-O0`), tanto no Hypatia quanto nos Macs. O Julia gera código otimizado para a CPU. Todos os tempos do C++ da versão 1, inclusive os do anel, foram medidos com o C++ sem otimização.
- **Condição inicial aleatória:** o strain inicial e a posição das partículas eram sorteados de forma diferente nos dois códigos, e as soluções divergiam (rift em x ≈ 580 km num código e 620 km no outro).
- **Versões, máquinas e repetições:** três versões do C++ (ggciag `main`, `zarr_outputs` e `winkler`), 40 ou 48 processos no Hypatia, de 1 a 8 nos Macs, nós compartilhados com outros jobs e, no Hypatia, uma rodada por caso.

Esta versão separa os testes em três partes e refaz as comparações de desempenho num protocolo único (campanha v3, de 6/12/2026):

- **Parte I, desempenho com a mesma física:** uma só versão do C++, compilada com `-O2` (e também com `-O0`, para medir o efeito); FSSA igual nos dois códigos; o mesmo strain inicial e as mesmas posições iniciais das partículas; um nó exclusivo; C++ e Julia alternados no mesmo nó; 3 repetições. Inclui uma escada de física em duas resoluções e um teste de escalabilidade.
- **Parte II, validação das soluções:** Crameri et al. (2012) nos dois códigos e com os dois pesos do FSSA, o anel, o benchmark de Hernlund e Tackley (2008) e a fundação de Winkler (a mesma condição de base nos dois códigos).
- **Parte III, recursos só do mandyocjll:** malha refinada, FastScape, a validação longa em 3D e o solve em GPU (resultados parciais). Não são comparações.

O protocolo foi validado antes das rodadas (seção "Validação do protocolo"): com a mesma física e as mesmas partículas, os dois códigos dão a mesma solução a $10^{-7}$ na velocidade, em 2D (com FSSA, magmatismo e sedimentação) e em 3D. Os resultados da campanha v3 estão nas seções seguintes. Em resumo:

- **Com a mesma conta, o Julia leva de 1,15 a 1,18 vez o tempo do C++ em `-O2` por passo no rift 2D de 2 km**; na malha de 1 km e em 3D, onde o tempo está quase todo no MUMPS, os dois empatam (0,93 a 1,17, dentro do ruído). O `-O0` custava de 9% a 14% ao C++.
- **No `rft_sed_melt` completo sem a *weak seed*, o Julia levou 1,91 vez o tempo do C++**, quase tudo por um episódio de não convergência (até 700 iterações num passo) que o C++ não teve em três trajetórias; por solução de Stokes, 1,17 vez. **Com a *seed*, os dois fizeram as mesmas soluções (3325 e 3333) e o Julia levou 1,03 vez o tempo do C++.** O episódio é de uma trajetória, não um custo fixo do Julia; a causa está em aberto.
- **Nos benchmarks dominados pelas partículas** (Crameri e van Keken 2D, com uma iteração por passo), o Julia é de 1,1 a 2,1 vezes mais lento e escala pior; no van Keken 3D (41³), onde o Stokes domina, os dois empatam (1,03).
- **Um PETSc compilado com `-O3` e OpenBLAS** deixa os dois códigos de 1,8 a 2,8 vezes mais rápidos com o MUMPS. As instalações de produção no Hypatia já usam esse PETSc.
- **As soluções dos dois códigos coincidem** no Crameri (8 m de soerguimento em 21 Myr), no anel e no van Keken, e o Julia dá a mesma solução com e sem adimensionalização; o C++ adimensional, não (bug 27).
- **Com a *weak seed*, o rift abre no mesmo lugar** nos dois códigos (602 km aos 10 Myr, 588 e 589 km aos 20 Myr) e nas três malhas (600 a 608 km), e o custo por solução não muda.

# Os cenários

A Tabela @tab:cenarios lista todos os cenários desta apostila, com a parte a que pertencem e se a comparação entre os códigos é feita com a mesma física. "Mesma física" quer dizer: o mesmo termo de FSSA, o mesmo strain inicial e as mesmas posições iniciais das partículas, e o C++ compilado com otimização.

Tabela: Os cenários. "v1" são as rodadas da versão 1, "v3" as desta versão. Todos em unidades SI (`nondimensionalization = False`), exceto onde indicado. {#tab:cenarios}
| # | Cenário | Parte | Dim., malha | Duração | Física | Códigos | Mesma física |
|--|-----------------|-------|-------------|----------|-------------------|-------------|------------|
| 1 | `rft_sed_melt`, escada (v3) | I | 2D, 1200 × 400 km; 2 e 1 km | 100 e 50 passos | L1 viscoplástico; L2 + magmatismo; L3 + sedimentação | C++, Julia | sim |
| 2 | `rft_sed_melt`, escalabilidade (v3) | I | 2D, 1 km | 30 passos | L3 | C++, Julia | sim |
| 3 | `rft_sed_melt` completo (v3) | I | 2D, 1 km | 20 Myr | L3 | C++, Julia | sim |
| 4 | `model2`, solvers (v3) | I | 3D, 1600 × 60 × 300 km; malhas S, M e L | 5 passos | viscoplástico, sem FSSA | C++, Julia | sim |
| 5 | `model2`, RK4 (v3) | I | 3D, malha S | 30 passos | idem, RK4 | C++, Julia | sim |
| 6 | Unidades, `continental_rift_with_magmatism` (v3) | I | 2D, 351 × 76 | 451 passos | magmatismo, RK4; SI e adimensional | C++, Julia | sim |
| 7 | Unidades, `model2` (v3) | I | 3D, malha S | 30 passos | RK4; SI e adimensional | C++, Julia | sim |
| 8 | Crameri et al. (2012), caso 2 (v3) | II | 2D, 2800 × 850 km; 281 × 169 | 21 Myr | viscoso, superfície livre | C++ e Julia, com os dois pesos do FSSA | sim, nos pares com o mesmo peso |
| 9 | Anel: viscosidade constante, setor e anel completo (v1) | II | 2D, anel | 10 a 51 passos | Ra = 1e5; reologia 19 com magmatismo e difusão | C++, Julia | na solução sim (`fssa_legacy`); tempos com o C++ em `-O0` |
| 10 | Hernlund e Tackley (2008) (v1) | II | 2D, anel | estacionário | convecção, adimensional | C++, Julia | sim |
| 11 | `model2` longo (v1) | III | 3D, malha S | 50 Myr | viscoplástico | Julia | – |
| 12 | Malha refinada (v1) | III | 2D, 5 km, refinada e 1 km | 30 Myr | viscoplástico | Julia | – |
| 13 | FastScape 3D e 2D (v1) | III | 3D malha S; 2D 2 km | 30 Myr | FastScape, sedimentação | Julia | – |
| 14 | `rft3d_D_test50`, passo 0 (v1) | IV | 3D, 201 × 31 × 61 | 1 h | reologia 19, GAMG | C++, Julia | sim (passo 0, sem FSSA) |
| 15 | `rft_sed_melt`, primeira rodada e FSSA (v1) | histórico | 2D, 1 km | 20 Myr | L3 | C++, Julia | não |
| 16 | `rft_sed_melt` com *weak seed*: escada, escalabilidade e completo (v3) | I | idem 1 a 3 | idem 1 a 3 | L1 a L3, com *weak seed* | C++, Julia | sim |
| 17 | Crameri caso 2, desempenho (v3) | I | 2D, 281 × 169 | 200 passos e 21 Myr | viscoso, superfície livre | C++, Julia | sim |
| 18 | Crameri caso 2 no anel (v3) | I e II | anel, setor de 25,2°, 281 × 169 | 21 Myr | idem, gravidade radial | C++, Julia | sim |
| 19 | van Keken et al. (1997), caso 1a (v3) | I e II | 2D 81 × 81; 3D 81 × 2 × 81 e 41 × 41 × 41 | 4000 e 1000 passos | Rayleigh-Taylor isoviscoso | C++, Julia | sim (com `dt_legacy`) |
| 20 | Crameri caso 2, malhas fina e refinada (v3) | III | 2D, 1121 × 341 e 541 × 241 | 21 Myr | viscoso, superfície livre | Julia | – |
| 21 | Malha refinada e FastScape 2D com *weak seed* (v3) | III | idem 12 e 13 (2D) | 30 Myr | idem, com *weak seed* | Julia | – |
| 22 | Fundação de Winkler: raiz crustal e Airy (parcial) | II | 2D, 101 × 61; 3D, 51 × 3 × 31 | 0,1 a 1 Myr | viscoso, base aberta com tração | C++, Julia | sim (picos a 0,003 km) |
| 23 | `model2` 3D em GPU e referência em CPU (parcial) | III | 3D, 201 × 21 × 41; sintético de 0,2 a 4 M incógnitas | 20 passos; 1 Stokes | reologia 9, GMRES + GAMG | Julia | – |

Os rifts 2D (cenários 1 a 3, 12, 13 e 15) rodaram **sem *weak seed***. O rift nasce no centro porque a crosta engrossa suavemente para o centro do modelo (o Moho desce de 72,5 para 77,5 km em x = 600 km) e por causa do strain inicial aleatório. Nos rifts do tapIOca, o costume é uma *weak seed*: um bloco de 6 × 6 km no centro, logo acima do Moho, com a reologia da crosta inferior, C = 0,1 e `weakening_seed` = 1 (as partículas começam com strain 1). Os cenários 16 e 21 repetem os rifts com essa *weak seed* (`scripts/v3/add_weak_seed.py`), e a seção "Com e sem *weak seed*" compara as duas versões. O `model2` 3D (cenários 4, 5, 7 e 11) tem a sua *seed* (camada 2 com C = 0,1 e strain 1, pelas opções `-seed 0,2 -strain_seed 0.0,1.0`).

# O que mudou em relação à versão 1

Tabela: Problemas da versão 1 e o que foi feito na versão 2. {#tab:mudancas}
| Problema na versão 1 | Efeito | Na versão 2 |
|---|---|---|
| Peso do FSSA do C++ 5 vezes o nominal em 2D (bug 7) | iterações não lineares diferentes; C++ chega a 700 iterações sem convergir | C++ com o FSSA corrigido (commit `76780fc`), que é o mesmo termo do Julia nominal |
| FSSA sem efeito no C++ em 3D (bug 29), com FSSA no Julia | física diferente em todos os testes 3D | Julia com `fssa_legacy = True` em 3D: sem o termo, como no C++ |
| C++ compilado sem otimização (`-O0`) | tempo do C++ inflado em tudo o que não é PETSc (montagem, partículas, superfície) | C++ com `-O2 -mavx2 -mfma`; o `-O0` roda uma vez, para medir a diferença |
| Strain inicial aleatório e posição das partículas sorteados de forma diferente | soluções diferentes (rift em outro lugar) | `random_strain_legacy = True` no Julia (a regra do C++) e `particles_perturb_factor = 0` nos dois |
| Três versões do C++ | resultados de seções diferentes não se comparam | uma só: branch `benchmark_dez2026` do `mandyoc_jpm` |
| Nós compartilhados, uma rodada por caso | variação de tempo desconhecida (e nós disputando memória) | nó exclusivo, C++ e Julia alternados no mesmo nó, 3 repetições |
| Física subindo sem controle entre os testes | não se sabe que parte do código custa mais | escada L1, L2 e L3 no mesmo cenário, em duas resoluções |
| Sem escalabilidade | – | 12 a 192 processos no mesmo cenário |
| Crameri só no C++ | sem comparação C++ × Julia nem com o FSSA antigo | os dois códigos, com os dois pesos do FSSA |
| Testes só do Julia misturados com as comparações | leitura confusa | Parte III separada |

# Protocolo de comparação

## Versões e compilação

- **Mandyoc (C++):** `mandyoc_jpm`, branch `benchmark_dez2026`, criado a partir do `zarr_outputs` (RK4 corrigido em 2D e 3D e saídas em zarr, como as do mandyocjll) com o commit `76780fc` do branch `winkler_fssa` (FSSA corrigido em 2D, bugs 7 e 8) e o `return` que faltava em `calc_magmatic_extraction` (bug 26). Ele não tem a fundação de Winkler. Os binários no Hypatia estão em `~/opt/mandyoc_bench/bin`: `mandyoc`, compilado com `-O2 -mavx2 -mfma`, e `mandyoc_O0`, compilado como o Makefile do Mandyoc compila (`${PCC} -c`, sem opção de otimização).
- **mandyocjll (Julia):** `main` (`fed5c6b`) com uma opção nova, `random_strain_legacy` (seção seguinte), no branch `benchmark_dez2026`; instalado em `~/opt/mandyocjll_bench`, com a imagem compilada.
- Os dois usam o mesmo PETSc (3.24.1, `optimized-v3.24.1-openmpi`) e o mesmo OpenMPI 5.0.3 do Hypatia. Esse PETSc foi configurado com `--with-debugging=0`, mas compilado com `-g -O` e com o BLAS de referência (`--download-fblaslapack`). Depois da campanha, um PETSc compilado com `-O3 -mavx2 -mfma` e OpenBLAS deixou os dois códigos de 1,8 a 2,8 vezes mais rápidos com o MUMPS (seção "O PETSc com `-O3` e OpenBLAS"); os tempos das outras seções são todos do PETSc antigo.

O Makefile do Mandyoc compila cada `.cpp` com `${PCC} -DGIT_VERSION=... -Wall -c`, sem as variáveis de opções do PETSc (`PCC_FLAGS`, `CXX_FLAGS`). O resultado é código sem otimização. O PETSc, o MUMPS e o BLAS, onde está boa parte do tempo, são compilados à parte com otimização, então o efeito aparece na montagem das matrizes, nas partículas, na superfície e no magmatismo, isto é, no tempo "fora do Stokes".

## A mesma física nos dois códigos

- **FSSA em 2D.** O C++ do `benchmark_dez2026` usa o termo corrigido, $\theta\,\Delta t\,\bar\rho\,\Delta x$ por nó com o fator das matrizes do Mandyoc, que é o mesmo do Julia sem `fssa_legacy`.
- **FSSA em 3D.** O C++ não tem o termo (bug 29), e o Julia roda com `fssa_legacy = True`, que também não o tem.
- **Strain inicial.** O C++ sorteia o `random_initial_strain` uma vez por elemento: o gerador `rand_r` começa com a semente $(k N_x + i)^2$ em cada partícula, e todas as partículas do elemento recebem o mesmo valor. O sorteio não depende do número de processos. O Julia sorteava um valor por partícula, com um hash da posição. Com `random_strain_legacy = True`, o Julia usa a regra do C++ (a mesma semente, truncada em 32 bits, e o mesmo `rand_r` da biblioteca C do sistema), e o strain inicial fica idêntico nos dois.
- **Posição das partículas.** O C++ perturba a posição inicial de cada partícula com `rand_r` e uma semente que depende do processo; o Julia, com um hash do índice da partícula. Não há como reproduzir a sequência do C++ sem fixar a divisão entre os processos, então as comparações usam `particles_perturb_factor = 0`: as partículas começam numa grade regular dentro de cada elemento, nos dois códigos.
- **O que continua diferente.** A adição e a remoção de partículas sorteiam posições de forma diferente nos dois códigos (o C++ usa uma sequência por processo). A diferença aparece quando as primeiras partículas são adicionadas e cresce com o tempo, de forma lenta.

## Validação do protocolo

Antes das rodadas longas, os dois códigos rodaram os mesmos casos curtos, e os campos foram comparados (norma L2 relativa da diferença; `scripts/v3/compare_runs.py`):

Tabela: C++ × Julia com o protocolo, em casos curtos. 2D: `rft_sed_melt` reamostrado (FSSA, magmatismo com extração, `theunissen_sedimentation`, strain aleatório 0,3), 4 processos. 3D: `model2` na malha S, MUMPS. {#tab:validacao}
| Caso | Passos | Velocidade | Temperatura | Strain | log da viscosidade | Superfície |
|---|---|---:|---:|---:|---:|---:|
| 2D, 241 × 81, Mac, perturbação 0,7 (sem o protocolo) | 5 | 1e-2 a 4e-2 | 2e-5 | 5e-3 | 2e-3 | 6 m |
| 2D, 241 × 81, Mac, com o protocolo | 5 | 4e-8 a 9e-8 | 8e-10 | 5e-10 (passo 0) e 3e-4 (passo 5) | 1e-9 | 0,7 m |
| 2D, 601 × 201, Hypatia (binários finais), com o protocolo | 2 | 3e-8 a 1e-7 | 2e-10 | 5e-10 e 8e-5 | 3e-9 | 0,16 m |
| 3D, 201 × 9 × 41, Mac, com o protocolo | 2 | 4e-8 a 7e-7 | 1e-8 | 5e-10 a 1e-9 | – | – |

Com o protocolo, os códigos fazem a mesma conta: as diferenças de velocidade e temperatura ficam na tolerância dos solvers, e o número de soluções de Stokes em cada passo é o mesmo (3, 6, 6, 6 e 6 nos passos 1 a 5 do caso 2D). O strain passa a diferir a partir do passo em que as primeiras partículas são adicionadas (passo 3 no Mac). Sem o protocolo, só com a perturbação das partículas, a velocidade difere de 4% já no passo 0: num modelo viscoplástico, a posição das partículas muda a localização da deformação desde o início.

## Como o tempo é medido

Cada caso roda N passos com saídas nos passos 0, N/2 e N. Os dois códigos escrevem as saídas em zarr, um chunk por saída, e a hora de gravação de cada chunk da temperatura dá:

- o **passo 0**: da partida do `mpirun` até a primeira saída (leitura das entradas, partículas e solução inicial com a rampa da viscosidade);
- o **tempo por passo**: da primeira à última saída, dividido por N. Inclui uma escrita das saídas nos dois códigos.

O número de soluções de Stokes vem dos logs: as linhas `Xi =` do C++ entre as linhas `step = k`, e as `k nonlinear iterations` do Julia. No passo 0 as contagens não se comparam, porque o C++ imprime também as soluções da rampa.

## O nó e as repetições

Os jobs da Parte I pedem um nó inteiro (`--exclusive`, 192 núcleos e 386 GB), com os processos presos aos núcleos (`--bind-to core`). C++ e Julia rodam alternados no mesmo nó: no mesmo job, um depois do outro. A escada roda 3 vezes, e as tabelas trazem as medianas. Os scripts estão em `scripts/v3/jobs/` e no Hypatia em `/scratch/jpmacedo/mandyocjll_tests/v3/`.

Tabela: Jobs da campanha v3 no Hypatia. {#tab:jobs}
| Job | Conteúdo | Nó |
|---|---|---|
| 342285 `v3-escada` | escada L1–L3 (2 e 1 km, 3 repetições), C++ `-O0`, escalabilidade (12 a 192 processos) | exclusivo |
| 342286 `v3-completa` | `rft_sed_melt` completo (20 Myr), C++ e depois Julia, com a memória | exclusivo |
| 342287 `v3-3d` | solvers 3D (S, M, L), RK4 3D, unidades 2D e 3D | exclusivo |
| 342288 `v3-crameri` | Crameri caso 2: C++ corrigido, C++ antigo, Julia nominal e Julia `fssa_legacy` | compartilhado (40 processos) |
| 342290 `v3-escada-L12`, 342291 `v3-crameri` | os níveis L1 e L2 da escada e o Crameri, de novo (os primeiros falharam na configuração) | exclusivo; compartilhado |
| 342292 `v3s-valid` | validação da *weak seed*: C++ × Julia, 20 passos, 2 km | compartilhado (24 processos) |
| 342296 `v3s-escada`, 342297 `v3s-completa` | escada, escalabilidade e `rft_sed_melt` completo com a *weak seed* | exclusivo |
| 342293 a 342295 `v3s-ref`, `v3s-fine`, `v3s-fs2d` | malha refinada e FastScape 2D com a *weak seed*, só Julia | compartilhado (40 processos) |
| 342298 `v3b-codigos` | Crameri (200 passos × 3, escalabilidade, 21 Myr), Crameri no anel, van Keken 2D e 3D, nos dois códigos | exclusivo |
| 342299 `v3b-malhas` | Crameri nas malhas de 10 × 5 km, refinada e de 2,5 km, só Julia | exclusivo |
| 342315 `v3d-diag` | diagnóstico do episódio de não convergência: `-log_view` em 30 passos; C++ com 40 e 32 processos por 400 passos | compartilhado (40 processos) |
| 342319 `v3p-petsc` | o PETSc da campanha contra o PETSc compilado com `-O3` e OpenBLAS, nos dois códigos | compartilhado (40 processos) |

# Parte I: desempenho com a mesma física

## A escada de física em 2D

O cenário é o `rft_sed_melt` da versão 1 (Figura @fig:setup-rft): rift continental de 1200 × 400 km, reologia 19, superfície livre com FSSA, `random_initial_strain` = 0,3, 48 processos e MUMPS. Ele roda em três níveis, cada um acrescentando uma parte do código:

- **L1:** viscoplástico, com o rastreamento da superfície e o FSSA, sem magmatismo e sem processos de superfície;
- **L2:** L1 com magmatismo e extração;
- **L3:** L2 com `theunissen_sedimentation`, o `rft_sed_melt` completo.

Cada nível roda em duas malhas: 601 × 201 nós (2 km, 100 passos, entradas reamostradas com `scripts/v3/resample_rft.py`) e 1201 × 401 nós (1 km, 50 passos).

![*Numerical setup* do `rft_sed_melt`: camadas, perfis iniciais de temperatura e de resistência, velocidade nas bordas e propriedades das camadas. As camadas de sedimentos e o basalto extrudido começam com espessura zero e são preenchidos durante a simulação. Os perfis de temperatura e de resistência ($\sigma_{YSE}$, a menor entre a tensão de escoamento plástica e a viscosa a $10^{-15}$ s$^{-1}$) são os da coluna marcada com o triângulo preto.](figures/setup_rft_sed_melt.png){#fig:setup-rft}

Os níveis L1 e L2 rodaram no job 342290 (a primeira rodada, no 342285, falhou na configuração) e o L3 no 342285, todos num nó exclusivo, com 48 processos. A Tabela @tab:escada e a Figura @fig:escada mostram o resultado (`scripts/v3/analyze_v3.py`). O tempo por passo é o da primeira metade da rodada (passos 1 a N/2), em que os dois códigos ainda fazem as mesmas soluções de Stokes; a última coluna divide o tempo da rodada inteira pelo número de soluções, para descontar a diferença de iterações na segunda metade.

Tabela: Escada de física, sem *weak seed*, 48 processos, nó exclusivo (medianas de 3 repetições; C++ `-O0`, uma rodada). {#tab:escada}
| Caso | Passo 0, C++ / Julia (s) | Soluções de Stokes, 1ª metade, C++ / Julia | Por passo, C++ (s) | Por passo, Julia (s) | Julia / C++, por passo | Julia / C++, por solução (rodada inteira) | C++ `-O0` / `-O2` |
|------------|--------:|------------:|--------:|--------:|--------:|------------:|--------:|
| 2 km, L1 | 16 / 19 | 240 / 234 | 2,77 | 3,24 | 1,17 | 1,25 | – |
| 2 km, L2 | 17 / 19 | 240 / 234 | 2,83 | 3,25 | 1,15 | 1,24 | – |
| 2 km, L3 | 16 / 19 | 233 / 235 | 2,71 | 3,18 | 1,18 | 1,21 | 1,14 |
| 1 km, L1 | 57 / 63 | 131 / 140 | 11,72 | 13,66 | 1,17 | 0,86 | – |
| 1 km, L2 | 57 / 61 | 131 / 140 | 11,83 | 13,15 | 1,11 | 0,81 | – |
| 1 km, L3 | 63 / 58 | 134 / 137 | 13,42 | 12,51 | 0,93 | 0,95 | 1,09 |

![Tempo por passo na primeira metade da escada, sem *weak seed*: barras com as medianas e pontos com as 3 repetições.](figures/v3/escada.png){#fig:escada}

O que a escada mostra:

- **Na malha de 2 km, o Julia leva de 1,15 a 1,18 vez o tempo do C++ por passo**, com o mesmo número de soluções de Stokes. As 3 repetições ficam a menos de 3% umas das outras (exceto uma rodada do C++ no L2). É o número que a versão 1 não tinha: o C++ em `-O2` contra o Julia, com a mesma conta.
- **Na malha de 1 km, a razão fica entre 0,93 e 1,17**, e a variação entre as repetições chega a 24%. Nessa malha o tempo está quase todo na fatoração do MUMPS, que é a mesma nos dois códigos, e o ruído do nó pesa mais que a diferença entre eles.
- **O magmatismo e a sedimentação quase não custam**: L1, L2 e L3 têm o mesmo tempo por passo, nos dois códigos, dentro da variação entre as repetições. O tempo está no Stokes.
- **O `-O0` custa de 9% a 14% ao C++.** É o que a versão 1 cobrava a mais do C++ em tudo o que não é PETSc.
- **Os dois códigos fazem as mesmas iterações até o passo 19** (as listas de iterações por passo são idênticas). Depois, a adição e a remoção de partículas separam as trajetórias. No L1 e no L2 de 1 km, o Julia entra num episódio de não convergência (32, 700 e 438 iterações nos passos 42 a 44, iguais nas três repetições, porque o Julia é determinístico); o C++ não. No L3 de 1 km acontece o contrário, em escala menor: o C++ faz 17, 9, 13 e 11 iterações nos passos 38 a 41, e o Julia fica em 1 ou 2. Por isso a razão por solução da rodada inteira cai para 0,81 a 0,95 na malha de 1 km: o tempo do passo com 700 iterações se divide por muitas soluções baratas.

## Escalabilidade forte

O L3 em 1 km rodou 30 passos com 12, 24, 48, 96 e 192 processos, nos dois códigos.

A rodada com 192 processos não rodou: o OpenMPI não achou 192 *slots* no nó (o job pediu 192 tarefas, mas o `mpirun` não as viu). A Tabela @tab:escala e a Figura @fig:escala mostram as outras.

Tabela: Escalabilidade forte, L3 em 1 km, sem *weak seed*, 30 passos, tempos da primeira metade (passos 1 a 15), uma rodada por caso. {#tab:escala}
| Processos | Passo 0, C++ (s) | Passo 0, Julia (s) | Soluções, passos 1 a 15, C++ / Julia | Por passo, C++ (s) | Por passo, Julia (s) | Julia / C++ | Eficiência, C++ | Eficiência, Julia |
|-----------|--------:|--------:|------------:|--------:|--------:|--------:|--------:|--------:|
| 12 | 132 | 154 | 83 / 83 | 31,66 | 36,01 | 1,14 | 100% | 100% |
| 24 | 77 | 74 | 83 / 83 | 18,04 | 17,31 | 0,96 | 88% | 104% |
| 48 | 60 | 65 | 83 / 83 | 13,43 | 14,71 | 1,10 | 59% | 61% |
| 96 | 62 | 73 | 83 / 83 | 13,24 | 15,66 | 1,18 | 30% | 29% |

![Escalabilidade forte do L3 em 1 km, sem *weak seed*: tempo por passo e do passo 0 (dividido por 10), e eficiência paralela em relação a 12 processos.](figures/v3/escala.png){#fig:escala}

Os dois códigos escalam da mesma forma, porque o tempo está no MUMPS: a eficiência cai para cerca de 60% com 48 processos, e de 48 para 96 o tempo por passo não diminui. Com o MUMPS, 48 processos é o limite útil para esta malha (481 mil nós). A razão Julia / C++ fica entre 0,96 e 1,18, a mesma faixa da escada.

## O `rft_sed_melt` completo

O L3 em 1 km por 20 Myr, com 48 processos: o C++ e depois o Julia, no mesmo nó exclusivo, com a memória dos processos medida a cada 30 s (`scripts/sample_memory.sh`).

Tabela: `rft_sed_melt` completo (L3, 1 km, 20 Myr, 2002 passos), sem *weak seed*, 48 processos, nó exclusivo. Memória: o máximo da soma dos 48 processos, em GB. {#tab:completa}
| | Tempo | Soluções de Stokes (passos ≥ 1) | Por solução | Maior número de iterações num passo | Passos com 700 iterações | RSS | PSS | Anônima |
|------------|----------------:|------------:|--------:|------------:|------------:|--------:|--------:|--------:|
| C++ (`-O2`) | 10.017 s (2,8 h) | 4125 | 2,43 s | 19 | 0 | 27,8 | 19,2 | 19,0 |
| Julia | 19.091 s (5,3 h) | 6717 | 2,84 s | 700 | 1 | 40,2 | 24,2 | 23,8 |

![`rft_sed_melt` completo, sem *weak seed*: soluções de Stokes por passo (média móvel de 25 passos) e tempo acumulado.](figures/v3/completa.png){#fig:completa}

O Julia levou 1,91 vez o tempo do C++. A maior parte vem das iterações não lineares: o Julia fez 1,63 vez mais soluções de Stokes, quase todas num episódio entre os passos 100 e 400, com 700 iterações (o limite) no passo 174 (Figura @fig:completa). Por solução, o Julia levou 1,17 vez o tempo do C++, a mesma razão da escada em 2 km. O C++ teve um episódio menor, entre os passos 500 e 600 (até 10 soluções por passo na média de 25 passos); fora dos episódios, as curvas dos dois códigos ficam juntas. O C++ não chegou ao limite em nenhum passo (na versão 1, com o bug 7, chegou nos passos 77 e 78).

A memória ocupada de fato (PSS) foi de 24,2 GB no Julia e 19,2 GB no C++, ou 0,50 e 0,40 GB por processo. O Julia ficou igual à versão 1 (24,3 GB). O C++ ocupou mais que no teste do `--heap-size-hint` da versão 1 (11,7 GB), que mediu a média de 400 passos, com outra versão do código; aqui é o máximo de 20 Myr. A diferença entre os códigos caiu de 2 vezes para 1,26 vez.

### Por que o Julia entrou no episódio

Dois diagnósticos (job 342315, `scripts/v3/jobs/job_e9_diag.sh`, num nó compartilhado, 40 processos):

- **Onde vai o tempo de uma iteração.** Os dois códigos rodaram 30 passos com `-log_view`. A fatoração do MUMPS (`MatLUFactorNum`) foi de 62% a 70% do tempo nos dois, com as mesmas opções. O C++ levou 1158 s e o Julia 895 s: 3,8 s contra 2,8 s por fatoração. Num nó compartilhado, a mesma fatoração varia mais que a diferença entre os códigos; não há um custo do Julia por iteração além dos 15% a 18% da escada.
- **Se o C++ também entra no episódio.** No C++, os sorteios da adição e da remoção de partículas dependem do número de processos (uma sequência por processo); com 40 e com 32 processos, ele percorre outras duas trajetórias do mesmo modelo. Nos 400 primeiros passos, que cobrem o episódio do Julia, o C++ fez 793 e 782 soluções (no máximo 11 e 8 num passo); na rodada completa, 847. O Julia fez 3609 nos mesmos 400 passos.

Nas três trajetórias do C++ o episódio não aparece, e na escada de 1 km o Julia entrou num episódio parecido no L1 e no L2 (700 iterações no passo 43), enquanto o C++ teve um episódio menor no L3 (até 17 iterações). Os dois códigos podem entrar em episódios de não convergência, e as trajetórias se separam pelos sorteios das partículas; mas os episódios longos, até o limite de 700 iterações, até agora apareceram só no Julia. A rodada completa com a *weak seed* (job 342297, seção seguinte) é uma quarta trajetória dos dois códigos: nela o Julia não entrou em episódio nenhum (no máximo 9 iterações num passo) e fez as mesmas soluções que o C++. O episódio, portanto, não é um custo fixo do Julia, mas pode ser mais provável nele. A causa continua em aberto: uma diferença no critério de convergência ou na atualização da viscosidade entre as iterações, que só pesa quando o problema está mal condicionado, é a hipótese a testar (seção "O que falta").

## Memória

A análise da versão 1 continua valendo, porque a memória não depende do FSSA nem da otimização do C++: a memória a mais do mandyocjll está em uso, não esperando o coletor de lixo. Na versão 1, o mandyocjll ocupava cerca de 2 vezes a memória do C++ (PSS de 0,51 contra 0,24 GB por processo, média de 400 passos). Na rodada completa da v3, com os dois códigos sozinhos no nó, o máximo dos 20 Myr foi de 0,50 GB por processo no Julia e 0,40 GB no C++ (Tabela @tab:completa): 1,26 vez. Os números da versão 1 estão abaixo.

O mandyocjll usou 42,6 GB e o Mandyoc 24,3 GB (Tabela @tab:resultados), ou seja, 0,89 GB e 0,51 GB por processo. Esses números são o MaxRSS do Slurm: a soma da memória residente (RSS) dos 48 processos. O RSS conta as páginas compartilhadas entre os processos (a imagem compilada do Julia e as bibliotecas do PETSc e do MPI) uma vez por processo, então parte da diferença pode não ser memória ocupada de fato. Os dados das partículas são do mesmo tamanho nos dois códigos (cerca de 70 bytes por partícula, 1,2 GB no total). A diferença de cerca de 0,4 GB por processo pode vir de duas fontes:

- **O próprio Julia.** Cada processo carrega o runtime e a imagem compilada (cerca de 460 MB). As páginas da imagem são as mesmas nos 48 processos, mas o RSS as conta 48 vezes.
- **O coletor de lixo.** O Julia libera a memória dos objetos temporários só quando o coletor roda, e a memória ocupada sobe até a próxima coleta.

Propostas que não mudam os resultados:

1. Passar `--heap-size-hint` a cada processo, para que o coletor rode antes de a memória crescer. É uma mudança de uma linha no lançador. O teste da seção seguinte mostrou que não muda a memória: a proposta foi descartada.
2. Evitar cópias nas rotinas de partículas. A maior delas, a das coordenadas no controle de partículas (`add_remove_particles!`), tem só 6 a 9 MB por processo (cerca de 360 mil partículas por processo, com 16 bytes cada em 2D e 24 em 3D). O ganho de memória é pequeno, e esta proposta fica como um ajuste menor. Usar o array do PETSc sem cópia é seguro só se toda a leitura terminar dentro do `with_field`, antes de o campo voltar ao PETSc e antes de partículas serem removidas ou adicionadas, o que pode mudar o lugar dos dados na memória. Ler depois disso leria memória que já não vale e corromperia a simulação sem aviso. Feita do jeito certo, a mudança dá resultados idênticos bit a bit, o que se confere comparando as saídas de uma rodada curta antes e depois.
3. Medir o custo fixo do Julia, separando a memória própria de cada processo da compartilhada. Foi feito no teste da seção seguinte.

Não proponho guardar campos das partículas em precisão simples: isso economizaria memória, mas mudaria os resultados.

### Teste do `--heap-size-hint`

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

## Solvers de Stokes em 3D

### A tolerância do Uzawa em 3D

Com `nondimensionalization = True`, o mandyocjll resolve as equações em unidades SI e converte o `denok`, que no C++ é dado nas unidades adimensionais. Até o commit `495e168`, a conversão usava o fator $(v_0 h_0)^2$ também em 3D. Em 3D, porém, o divergente integrado nos elementos tem um comprimento a mais, e o fator certo é $(v_0 h_0^2)^2$. A tolerância ficava $h_0^2 = 9 \times 10^{10}$ vezes mais exigente que a do C++ no `model2` (300 km de profundidade): cerca de 89 iterações de Uzawa por iteração não linear, contra 5 a 15 no C++. Com a correção, o resíduo convertido do Julia coincide com o do C++ e o `model2` reduzido (81 × 5 × 17 nós, 4 processos, 3 passos) passou de 308 s para 34 s (C++: 47 s).

As rodadas 3D dimensionais (`nondimensionalization = False`, como nos cenários do tapIOca) não eram afetadas. Mas há um cuidado: o valor 1e-14 do tapIOca foi pensado para o 2D, e em 3D o mesmo rigor corresponde a cerca de $10^{-14} \Delta z^2$ (5,6e-7 com $\Delta z$ = 7,5 km), valor usado em todas as rodadas 3D abaixo.

### Os solvers e as malhas

A cada iteração não linear, o código resolve um sistema linear de Stokes, com as velocidades dos nós como incógnitas. Os solvers testados foram:

- **MUMPS:** solver direto. Fatora a matriz (decomposição LU distribuída entre os processos) e resolve o sistema exatamente. É robusto, mas a memória e o tempo crescem muito com o tamanho da malha.
- **GMRES** (*generalized minimal residual*): método iterativo, que melhora uma solução aproximada até o resíduo ficar abaixo da tolerância. Funciona com matrizes não simétricas. Precisa de um precondicionador, que define quão rápido converge; foram testados dois:
- **GAMG** (precondicionador do GMRES): multigrid algébrico do PETSc. Resolve o problema numa sequência de malhas cada vez mais grossas, montadas a partir da própria matriz, e por isso o número de iterações quase não cresce com a malha.
- **bjacobi** (*block Jacobi*, precondicionador do GMRES): cada processo resolve só a sua parte da matriz (com ILU), ignorando o acoplamento com os vizinhos. É o padrão do PETSc e o "iterativo" do C++.
- **CG** (*conjugate gradient*, gradiente conjugado): o método iterativo mais barato, mas só converge com matriz simétrica e positiva definida.

O `model2` em SI foi rodado por 5 passos em três malhas, S, M e L (Figura @fig:malhas), com cada um desses solvers. A malha M tem a mesma resolução em x e em z que a S e 2,5 vezes mais nós em y; a L tem a metade do tamanho dos elementos nas três direções em relação à M, o que dá 8 vezes mais elementos.

![As malhas S, M e L do teste de solvers num canto do domínio: 160 km em x, toda a largura de 60 km em y e os primeiros 160 km em profundidade, em perspectiva: a face da frente é o plano x–z e a de cima, o plano x–y. O número de incógnitas de velocidade (três por nó) é o tamanho do sistema linear de Stokes.](figures/malhas_3d_obliqua.png){#fig:malhas}

Os mesmos 5 passos do `model2` (SI, `denok` = $10^{-14} \Delta z^2$) rodaram nas malhas S (3 repetições), M e L, com MUMPS, GMRES + GAMG e GMRES + bjacobi, nos dois códigos e sem FSSA nos dois (job 342287, nó exclusivo, 48 processos). A malha L rodou só com GAMG, agora também no C++. A Tabela @tab:solvers-v3 mostra o resultado.

Tabela: Solvers 3D na v3: tempo total de 5 passos (medianas de 3 repetições na malha S; uma rodada nas malhas M e L) e soluções de Stokes. {#tab:solvers-v3}
| Malha | Solver | C++ (s) | Julia (s) | Julia / C++ | Soluções, C++ / Julia |
|----|----------------|--------:|--------:|--------:|------------:|
| S | MUMPS | 236 | 231 | 0,98 | 18 / 17 |
| S | GMRES + GAMG | 94 | 114 | 1,22 | 18 / 18 |
| S | GMRES + bjacobi | 980 | 1010 | 1,03 | 18 / 18 |
| M | MUMPS | 2650 | 2464 | 0,93 | 18 / 17 |
| M | GMRES + GAMG | 676 | 688 | 1,02 | 18 / 18 |
| L | GMRES + GAMG | 6533 | 6543 | 1,00 | 23 / 23 |

Com a mesma física, os dois códigos empatam em 3D: a razão fica entre 0,93 e 1,03, exceto na malha S com GAMG, a rodada mais curta (94 s), em que os 20 s a mais do Julia são o custo fixo da partida (carregar a imagem e compilar o que falta), o mesmo nas três repetições. Em 3D o tempo está quase todo no PETSc. A conclusão da versão 1 sobre os solvers não muda: GMRES + GAMG é o mais rápido nas malhas grandes, de 3,6 a 3,9 vezes mais rápido que o MUMPS na malha M. Os números da versão 1, com físicas diferentes e o C++ em `-O0`, ficam abaixo como referência.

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

## RK4 em 3D

O `model2` com RK4 rodou 30 passos, com MUMPS e com GMRES + bjacobi (job 342287, uma rodada por caso).

Tabela: RK4 em 3D, `model2` na malha S, 30 passos, 48 processos. {#tab:rk4}
| Solver | C++ (s) | Julia (s) | Julia / C++ | Soluções, C++ / Julia | Por solução, Julia / C++ |
|----------------|--------:|--------:|--------:|------------:|------------:|
| MUMPS | 461 | 554 | 1,20 | 62 / 70 | 1,06 |
| GMRES + bjacobi | 2388 | 2582 | 1,08 | 63 / 69 | 0,99 |

O Julia fez de 10% a 13% mais soluções de Stokes; por solução, os dois empatam. Na versão 1 (Julia com FSSA, C++ sem FSSA e em `-O0`), o Julia tinha levado 0,87 e 0,96 do tempo do C++.

## Unidades: com e sem adimensionalização

As rodadas da versão 1 foram repetidas com o C++ corrigido (FSSA em 2D, `-O2`) e com o Julia sem FSSA em 3D (job 342287): o `continental_rift_with_magmatism` em 2D (351 × 76, MUMPS, 451 passos) e o `model2` em 3D (malha S, GMRES + bjacobi com `rtol` = $10^{-6}$, 30 passos), com RK4, em SI e adimensional. Na versão 1, o C++ dava outra solução no rift 2D com e sem adimensionalização (diferença de 0,88 na velocidade), por causa do peso do FSSA (bug 7) e da mistura de unidades no passo de tempo (bug 27). Com o FSSA corrigido, sobra só o bug 27.

Tabela: Unidades: diferença (norma L2 relativa) entre pares de rodadas, na última saída (passo 450 em 2D e 30 em 3D), e tempos. {#tab:unidades}
| Par | Velocidade ($v_z$) | Temperatura | Strain | Tempos (s) |
|------------------------|----------------:|--------:|--------:|------------|
| 2D, C++ × Julia, SI | 6e-2 (3e-3 a 1e-2 até o passo 20) | 2e-3 | 3e-2 | 162 e 199 |
| 2D, Julia adimensional × SI | 2e-6 | 6e-8 | 2e-6 | 202 e 199 |
| 2D, C++ adimensional × SI | – | 6e-2 | 0,50 | 151 e 162 |
| 3D, C++ × Julia, SI | 3e-2 | 1e-5 | 4e-3 | 821 e 912 |
| 3D, Julia adimensional × SI | 2e-3 | 3e-6 | 1e-3 | 899 e 912 |
| 3D, C++ adimensional × SI | – | 2e-3 | 7e-2 | 875 e 821 |

- **O Julia dá a mesma solução com e sem adimensionalização**: $10^{-6}$ em 2D, com o MUMPS, e $10^{-3}$ a $10^{-2}$ em 3D, com o GMRES e `rtol` = $10^{-6}$ (a tolerância do solver iterativo; a diferença não cresce com os passos).
- **O C++ adimensional continua dando outra solução**, também com o FSSA corrigido: o strain difere 50% em 2D aos 451 passos e 7% em 3D aos 30 passos, e a temperatura 6% e 0,2%. É o bug 27 sozinho. A velocidade, a pressão e a viscosidade não se comparam: o C++ adimensional escreve esses campos nas unidades adimensionais (diferença relativa de $3 \times 10^9$ na velocidade).
- **C++ e Julia em SI** ficam iguais no passo 0 ($4 \times 10^{-10}$ em 2D) e se separam aos poucos, pela adição e remoção de partículas: $3 \times 10^{-3}$ na velocidade no passo 10 e 6% no fim. Na versão 1, sem o protocolo, a diferença era de 6%.

## A tolerância do Uzawa em 2D

O `rft_jll_Clc100_Uc20Lc15` (rift de 1600 × 300 km, malha de 1 km por 0,5 km com 1601 × 601 nós, 38 milhões de partículas, magmatismo sem extração, MUMPS, 60 Myr, 48 processos, só Julia) rodou duas vezes com o `denok` do tapIOca (1e-14, job 339521) e com um valor 10 vezes menor (1e-15, job 342183). A Tabela @tab:denok-2d compara as duas.

Tabela: `rft_jll_Clc100_Uc20Lc15` com `denok` = 1e-14 e 1e-15. As duas rodadas também diferem em `surface_particles_per_element` (40 na primeira, 6 na segunda). {#tab:denok-2d}
| `denok` | Passos | Tempo | Iterações não lineares por passo | Passo 0 | Memória |
|---|---:|---:|---:|---:|---:|
| 1e-14 | 9703 | 47,4 h (170.497 s) | 1,13 | 303 s | 58,8 GB |
| 1e-15 | 9686 | 63,1 h (227.017 s) | 1,20 | 441 s | |

Nenhuma das duas teve o aviso de que o Uzawa parou antes da tolerância. Com o MUMPS, uma tolerância 10 vezes menor custou 33% a mais de tempo na rodada completa. A comparação não isola o `denok`: o número de partículas de superfície também mudou, e as duas rodaram em datas diferentes. Os campos das duas rodadas não foram comparados, então esta tabela não diz se o `denok` muda a solução. Em 2D, o `denok` de 1e-14 é suficiente para o Uzawa convergir; o problema do 3D (seção "A tolerância do Uzawa em 3D") vem de a tolerância ser $\Delta z^2$ vezes mais rígida nessa geometria.

## Com e sem *weak seed*

**Validação (job 342292).** C++ e Julia rodaram 20 passos do L3 em 2 km com a *weak seed* (24 processos). No passo 0, as soluções coincidem a $10^{-8}$ na velocidade e $5 \times 10^{-10}$ no strain: os dois leem a *seed* da mesma forma. No passo 10 a velocidade difere $2 \times 10^{-3}$, e no passo 20, $10^{-1}$ (a adição e a remoção de partículas, como sem a *seed*).

**Escada e escalabilidade (job 342296).** As Tabelas @tab:escada-seed e @tab:escala-seed repetem as Tabelas @tab:escada e @tab:escala com a *weak seed*.

Tabela: Escada de física com a *weak seed*, 48 processos, nó exclusivo (medianas de 3 repetições). {#tab:escada-seed}
| Caso | Passo 0, C++ / Julia (s) | Soluções de Stokes, 1ª metade, C++ / Julia | Por passo, C++ (s) | Por passo, Julia (s) | Julia / C++, por passo | Julia / C++, por solução (rodada inteira) |
|------------|--------:|------------:|--------:|--------:|--------:|------------:|
| 2 km, L1 | 15 / 18 | 206 / 201 | 2,42 | 2,78 | 1,15 | 1,23 |
| 2 km, L2 | 15 / 18 | 206 / 201 | 2,44 | 2,82 | 1,16 | 1,22 |
| 2 km, L3 | 15 / 18 | 177 / 203 | 2,16 | 2,83 | 1,31 | 1,21 |
| 1 km, L1 | 54 / 59 | 136 / 130 | 12,04 | 12,58 | 1,04 | 1,09 |
| 1 km, L2 | 59 / 57 | 136 / 130 | 13,24 | 12,17 | 0,92 | 0,96 |
| 1 km, L3 | 52 / 60 | 136 / 130 | 11,62 | 12,66 | 1,09 | 1,13 |

Tabela: Escalabilidade forte com a *weak seed*, L3 em 1 km, 30 passos, tempos da primeira metade. {#tab:escala-seed}
| Processos | Passo 0, C++ (s) | Passo 0, Julia (s) | Soluções, passos 1 a 15, C++ / Julia | Por passo, C++ (s) | Por passo, Julia (s) | Julia / C++ | Eficiência, C++ | Eficiência, Julia |
|-----------|--------:|--------:|------------:|--------:|--------:|--------:|--------:|--------:|
| 12 | 130 | 149 | 85 / 85 | 33,31 | 36,86 | 1,11 | 100% | 100% |
| 24 | 82 | 83 | 85 / 85 | 20,45 | 20,53 | 1,00 | 81% | 90% |
| 48 | 53 | 59 | 85 / 85 | 12,72 | 13,81 | 1,09 | 65% | 67% |
| 96 | 62 | 79 | 91 / 85 | 15,15 | 18,21 | 1,20 | 27% | 25% |

![Tempo por passo na primeira metade da escada, com a *weak seed*.](figures/v3/escada_seed.png){#fig:escada-seed}

A *seed* não muda o custo de uma solução de Stokes: a razão Julia / C++ por solução fica em 1,21 a 1,23 em 2 km e 0,96 a 1,13 em 1 km, como sem a *seed*, e a escalabilidade é a mesma. Ela muda o número de soluções: em 2 km, a primeira metade da escada faz cerca de 15% menos soluções (206 contra 240), porque a deformação se concentra na *seed* desde o início em vez de se espalhar pelo strain aleatório. Nenhuma rodada da escada com a *seed* entrou num episódio de não convergência (no máximo 9 iterações num passo); no L3 de 2 km, os dois códigos já se separam na primeira metade (177 e 203 soluções), por isso a razão por passo (1,31) é maior que a por solução.

**O `rft_sed_melt` completo (job 342297).** A mesma rodada da Tabela @tab:completa, com a *seed* (Tabela @tab:completa-seed e Figura @fig:completa-seed).

Tabela: `rft_sed_melt` completo (L3, 1 km, 20 Myr, 2002 passos), com a *weak seed*, 48 processos, nó exclusivo. Memória: o máximo da soma dos 48 processos, em GB. {#tab:completa-seed}
| | Tempo | Soluções de Stokes (passos ≥ 1) | Por solução | Maior número de iterações num passo | Passos com 700 iterações | RSS | PSS | Anônima |
|------------|----------------:|------------:|--------:|------------:|------------:|--------:|--------:|--------:|
| C++ (`-O2`) | 8377 s (2,3 h) | 3325 | 2,52 s | 8 | 0 | 27,6 | 18,9 | 18,6 |
| Julia | 8598 s (2,4 h) | 3333 | 2,58 s | 9 | 0 | 40,0 | 23,9 | 23,5 |

![`rft_sed_melt` completo, com *weak seed*: soluções de Stokes por passo (média móvel de 25 passos) e tempo acumulado.](figures/v3/completa_seed.png){#fig:completa-seed}

Com a *seed*, os dois códigos fizeram as mesmas iterações até o passo 18 e depois quase o mesmo número de soluções (850 e 863 nos 400 primeiros passos, contra 847 e 3609 sem a *seed*). Nenhum dos dois entrou num episódio de não convergência, e o Julia levou 1,03 vez o tempo do C++ (1,02 por solução). A razão por solução é menor que os 1,17 da rodada sem a *seed* e os 1,15 a 1,18 da escada em 2 km; na malha de 1 km o tempo está quase todo na fatoração do MUMPS, e a escada já dava 0,93 a 1,17 nessa malha. A memória é a mesma da rodada sem a *seed* (PSS de 23,9 contra 18,9 GB, 1,27 vez).

As soluções dos dois códigos ficam mais próximas que sem a *seed*: no fim, a diferença relativa é de 1,5% na velocidade horizontal, 0,9% na vertical e 6% no strain, contra 18%, 35% e 35% sem a *seed*, em que o rift abriu em lugares diferentes. A *seed* fixa onde a deformação se concentra, e os sorteios das partículas mudam menos a trajetória.

![Superfície (variação da altitude em relação ao início) com e sem a *weak seed*. Acima: o `rft_sed_melt` completo em 10 e 20 Myr. Abaixo: com a *seed*, a malha refinada da versão 1 nas três malhas e o FastScape 2D, aos 30 Myr (só Julia).](figures/v3/seed_v3.png){#fig:seed}

**Onde o rift localiza.** Sem a *seed*, o rift nasce do engrossamento suave da crosta no centro e do strain aleatório, e o lugar depende da trajetória: o centro da bacia (o centroide da parte que afundou mais que a metade da maior profundidade) fica em 617 km no C++ e 567 km no Julia aos 20 Myr, a mesma física com sorteios de partículas diferentes (Figura @fig:seed). Com a *seed*, os dois códigos abrem a bacia em x = 600 km desde o começo: aos 10 Myr ela já tem 5,6 km de profundidade no C++ e 5,7 km no Julia (2,7 e 2,8 km sem a *seed*), com o centro em 602 km nos dois; aos 20 Myr o centro está em 588 km no C++ e 589 km no Julia, os dois com 4,8 km de profundidade.

**A malha refinada e o FastScape 2D com a *seed* (jobs 342293 a 342295, só Julia).** Os cenários 12 e 13 da versão 1 rodaram de novo com a *seed* (Tabela @tab:seed-rs).

Tabela: Malha refinada e FastScape 2D com e sem a *weak seed*: tempo e centro da bacia aos 30 Myr. Sem a *seed*, os números da versão 1. {#tab:seed-rs}
| Rodada | Tempo sem *seed* (v1) | Tempo com *seed* | Centro sem *seed* (v1) | Centro com *seed* | Maior profundidade com *seed* |
|------------------------|------------:|------------:|------------:|------------:|------------:|
| uniforme 5 km | 2236 s | 1892 s | 595 km | 600 km | 4,4 km |
| refinada | 14.660 s | 10.607 s | 580 km | 608 km | 5,7 km |
| uniforme 1 km | 30.444 s | 31.675 s | 550 km | 602 km | 6,7 km |
| 2 km, sem processos de superfície | 9648 s | 9023 s | – | 596 km | 5,6 km |
| 2 km, `theunissen_sedimentation` | 9559 s | 9360 s | – | 605 km | 4,0 km |
| 2 km, FastScape | 8493 s | 8162 s | – | 602 km | 2,9 km |

Com a *seed*, as três malhas abrem o rift no mesmo lugar: os centros ficam entre 600 e 608 km, contra 550 a 595 km sem ela. A diferença entre a malha refinada e a de 1 km, que na versão 1 era sobretudo o deslocamento de 30 km do centro do rift, cai para 6 km. A malha refinada levou 33% do tempo da de 1 km (48% sem a *seed*). Os processos de superfície fazem o que faziam na versão 1: a `theunissen_sedimentation` preenche parte da bacia e a FastScape erode os ombros e o planalto até perto do nível de base.

## Crameri e van Keken: desempenho em problemas com solução de referência

O rift tem física demais para isolar o custo do Stokes e das partículas. Dois benchmarks clássicos, com solução de referência, completam a comparação (job 342298, nó exclusivo):

- **Crameri et al. (2012), caso 2**, o mesmo da Parte II: 3 repetições de 200 passos (24 processos), escalabilidade forte de 6 a 96 processos (100 passos) e a rodada inteira de 21 Myr nos dois códigos, no mesmo nó.
- **van Keken et al. (1997), caso 1a** (instabilidade de Rayleigh-Taylor isoviscosa, sem superfície livre e, por isso, sem FSSA): em 2D (81 × 81), em 3D com um elemento em y (81 × 2 × 81, que deve repetir o 2D) e em 3D com a perturbação em x e em y (41 × 41 × 41, 1000 passos). Como não tem superfície livre, é o caso que permite comparar os dois códigos em 3D sem o bug 29.

Tabela: Crameri e van Keken: tempo das rodadas, 24 processos (48 no van Keken 3D). {#tab:bench-tempo}
| Caso | Passos | C++ (s) | Julia (s) | Julia / C++ |
|--------------------------------|--------:|--------:|--------:|--------:|
| Crameri, 200 passos (medianas de 3 repetições) | 200 | 247 | 288 | 1,17 |
| Crameri, 21 Myr | 2100 | 2509 | 3014 | 1,20 |
| Crameri no anel, 21 Myr | 2100 | 2736 | 3026 | 1,11 |
| van Keken 2D, 81 × 81 | 4000 | 1006 | 1454 | 1,44 |
| van Keken 3D quase 2D, 81 × 2 × 81 | 4000 | 2271 | 4713 | 2,08 |
| van Keken 3D, 41 × 41 × 41 | 1000 | 21.569 | 22.323 | 1,03 |

Tabela: Crameri, escalabilidade forte: 100 passos, uma rodada por caso. {#tab:crameri-escala}
| Processos | Passo 0, C++ (s) | Passo 0, Julia (s) | Por passo, C++ (s) | Por passo, Julia (s) | Julia / C++ | Eficiência, C++ | Eficiência, Julia |
|-----------|--------:|--------:|--------:|--------:|--------:|--------:|--------:|
| 6 | 2,1 | 5,1 | 4,19 | 4,11 | 0,98 | 100% | 100% |
| 12 | 1,4 | 4,3 | 2,20 | 2,39 | 1,09 | 95% | 86% |
| 24 | 1,1 | 4,1 | 1,23 | 1,43 | 1,17 | 85% | 72% |
| 48 | 1,0 | 4,2 | 0,77 | 0,98 | 1,28 | 68% | 52% |
| 96 | 1,2 | 5,5 | 0,65 | 0,93 | 1,43 | 40% | 28% |

Nestes benchmarks a viscosidade não depende da deformação, e o Stokes converge em uma iteração por passo. O custo está nas partículas: o Crameri tem 28 milhões (600 por elemento) e o van Keken, 1100 por elemento. Nesse regime o Julia é mais lento: 1,17 a 1,20 vez no Crameri, 1,44 vez no van Keken 2D e 2,08 vezes no van Keken 3D quase 2D. No van Keken 3D com 41 × 41 × 41 elementos, os dois empatam (1,03): com 140 partículas por elemento e cerca de 22 s por passo, o tempo deve estar no Stokes 3D (MUMPS), não nas partículas (não foi medido com `-log_view`). E escala pior: com 6 processos os dois empatam, mas com 96 o Julia leva 1,43 vez o tempo do C++ por passo (Tabela @tab:crameri-escala). Com poucas partículas por processo, sobra no Julia um custo por passo que não diminui com o número de processos; onde ele está (a troca das partículas entre os processos, a busca do elemento de cada partícula ou outra parte do passo) ainda não foi medido. No anel, o Julia leva quase o mesmo tempo que na caixa, e o C++ leva 9% mais (ele escreve as saídas em ASCII nesse branch). Medir onde está o tempo das partículas no Julia é um dos itens da seção "O que falta".

Os testes locais acharam um bug novo no C++ (bug 36 do relatório de bugs): `Calc_dt_calor` troca os índices de `VecMax` e `VecMin` e divide pelo tamanho do elemento da componente errada. Quando o CFL limita o passo (o van Keken, mas não o Crameri, que fica em `dt_max` = 10 mil anos), o passo do C++ fica `dz/dx` = 1,094 vez o do Julia, e as soluções se separam (2e-2 na velocidade em 3 passos). O Julia ganhou a opção `dt_legacy = True`, que reproduz a regra do C++. Com ela, as soluções coincidem a $10^{-13}$ em 2D e no 3D quase 2D. No 3D completo, a diferença de $10^{-4}$ vem dos sorteios da adição e da remoção de partículas, a única diferença que sobra no protocolo.

Nas rodadas longas do van Keken (com `dt_legacy` no Julia), os campos dos dois códigos coincidem, em 2D, a $10^{-13}$ até o passo 40 e a $2 \times 10^{-6}$ no passo 1000; depois, os sorteios das partículas os separam ($10^{-2}$ na velocidade no passo 2000). A Figura @fig:vankeken mostra o $v_{rms}$ nas unidades do artigo (velocidade em $\Delta\rho\, g\, h^2 / \eta$ = $10^{-7}$ m/s, tempo em $\eta / (\Delta\rho\, g\, h)$ = $10^{12}$ s). O primeiro pico é de 0,003135 em t = 210,5 nos dois códigos em 2D (van Keken et al. dão 0,003091 em t = 208,99; com as saídas a cada 13 unidades de tempo, o pico da rodada é aproximado) e 0,003105 no 3D quase 2D. O segundo pico (o diapiro secundário) vem mais tarde no 3D quase 2D que no 2D (t ≈ 1000 contra 870), igualmente nos dois códigos; a causa dessa diferença entre o 2D e o 3D quase 2D não foi investigada. No 3D com a perturbação em x e em y, os 1000 passos chegam a t = 306; o primeiro pico é de 0,003227 em t = 192 nos dois códigos (saídas a cada 15 unidades de tempo), mais alto e mais cedo que no 2D, e os campos dos dois códigos diferem no máximo $6 \times 10^{-4}$ na velocidade no passo 1000.

![van Keken et al. (1997), caso 1a: $v_{rms}$ adimensional em 2D (81 × 81) e em 3D quase 2D (81 × 2 × 81), nos dois códigos, e o primeiro pico do artigo.](figures/v3/vankeken_v3.png){#fig:vankeken}

## O PETSc com `-O3` e OpenBLAS

A fatoração do MUMPS é a maior parte do tempo no rift (de 62% a 70% no diagnóstico do job 342315), e ela chama o BLAS. O PETSc da campanha usa o BLAS de referência, sem vetorização. Um PETSc 3.24.1 novo foi compilado no Hypatia com `-O3 -mavx2 -mfma` e `--download-openblas` (arch `opt-O3-openblas-v3.24.1-openmpi`), e os dois códigos foram compilados de novo contra ele, com as mesmas fontes (`~/opt/mandyoc_bench_O3` e `~/opt/mandyocjll_bench_O3`). O job 342319 (`scripts/v3/jobs/job_e10_petsc_O3.sh`, nó compartilhado, 40 processos, `-log_view`, `OPENBLAS_NUM_THREADS=1`) rodou os quatro binários alternados.

Tabela: PETSc antigo × PETSc com `-O3` e OpenBLAS: tempo total (rift: medianas de 2 repetições), tempo da fatoração LU e do `MatSolve` do `-log_view`, e soluções de Stokes. {#tab:petsc}
| Caso | Código | Antigo (s) | Novo (s) | Ganho | Fatoração LU, antigo / novo (s) | `MatSolve`, antigo / novo (s) | Soluções, antigo / novo |
|------------------------|--------|--------:|--------:|--------:|------------:|------------:|------------:|
| rift 1 km, 30 passos, MUMPS | C++ | 1076 | 589 | 1,83 | 724 / 242 | 215 / 207 | 161 / 161 |
| rift 1 km, 30 passos, MUMPS | Julia | 1016 | 570 | 1,78 | 656 / 214 | 210 / 200 | 147 / 147 |
| `model2` S, 5 passos, MUMPS | C++ | 516 | 182 | 2,84 | 422 / 87 | 81 / 82 | 18 / 18 |
| `model2` S, 5 passos, MUMPS | Julia | 508 | 198 | 2,56 | 400 / 84 | 82 / 89 | 18 / 17 |
| `model2` S, 5 passos, GMRES + GAMG | C++ | 375 | 362 | 1,04 | – | – | 18 / 18 |
| `model2` S, 5 passos, GMRES + GAMG | Julia | 391 | 376 | 1,04 | – | – | 18 / 18 |

O ganho está todo na fatoração do MUMPS, que usa o `dgemm` do BLAS: ela ficou 3 vezes mais rápida no rift 2D e 4,8 vezes no `model2` 3D. O `MatSolve` (as substituições, limitadas pela memória) e o GAMG quase não mudam. Os dois códigos fazem as mesmas soluções de Stokes com os dois PETSc. Com o PETSc novo, os dois empatam no rift (589 e 570 s): o tempo fora do PETSc fica pequeno nos dois.

Em 8/12/2026 as instalações de produção no Hypatia passaram para o PETSc novo: o Mandyoc em `~/opt/mandyoc` (o binário antigo ficou em `bin/mandyoc_petsc_old`), o mandyocjll em `~/opt/mandyocjll` (a instalação antiga em `~/opt/mandyocjll_petsc_old`) e a arch do Hypatia no tapIOca. Os jobs precisam de `OPENBLAS_NUM_THREADS=1` (ou `OMP_NUM_THREADS=1`), para que o OpenBLAS não abra várias *threads* em cada processo MPI.

# Parte II: validação das soluções

## Crameri et al. (2012), caso 2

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

### A correção do FSSA no C++ (commit `76780fc`)

A correção do FSSA foi feita no branch `sedimentation_parameters` do `mandyoc` (commit `bbaace4`), seguindo os itens 7 e 8 do relatório de bugs do C++ (`docs/bugs_mandyoc_cpp`), e foi trazida para o branch `winkler` do `mandyoc_jpm` com uma diferença no peso (Tabela @tab:fssa-corr).

Tabela: O termo do FSSA no C++ antes e depois da correção. {#tab:fssa-corr}
| Ponto | Antes | `bbaace4` | `winkler` (`76780fc`) |
|---|---|---|---|
| Gravidade | `dRho*gravity` ($g^2$) | sem o $g$ extra | sem o $g$ extra |
| Peso por nó | $\Delta x / 2$ | $\Delta x / 4$ | $\Delta x$ |
| Peso efetivo ($\theta$ = 0,5) | 2,48 | cerca de 0,125 | 0,496 (medido no relatório de bugs) |
| `dRho` na matriz | o da montagem anterior | o da montagem atual | o da montagem atual |

O valor $\Delta x / 4$ é o físico, mas as matrizes de elemento do Mandyoc (`Ke_veloc`, `VCe` e `VfMe`) multiplicam a quadratura de Gauss por $\Delta x\, \Delta z$, e não por $\Delta x\, \Delta z / 4$ (o jacobiano): como os pesos de Gauss somam 2 em cada direção, as três ficam 4 vezes maiores. A solução não muda, porque o fator é o mesmo em $K$, $G$ e $f$, mas um termo novo precisa da mesma escala, senão pesa um quarto do que deveria. O peso consistente com as matrizes do Mandyoc é, portanto, $\Delta x$ (4 vezes o físico), e dá o peso efetivo de 0,496.

Os testes da correção, no C++:

- **Sem FSSA** (`free_surface_stab = False`), os resultados são iguais aos de antes: o `continental_rift` difere em $1{,}3 \times 10^{-9}$, o mesmo que duas rodadas do código antigo.
- **Com FSSA**, o passo 0 não muda, e o passo 1 muda: 7% na velocidade máxima do `vanKeken` e 11% no `continental_rift`. O peso mudou de propósito, então as referências desses exemplos precisam ser refeitas.
- **Suíte de regressão** (PETSc 3.24.5, 2 processos): a linha de base antes do Winkler tem 36 falhas e 77 aprovações, que vêm do ambiente (resultados esperados antigos e outro PETSc). Com a correção, são 44 falhas e 69 aprovações: as 8 a mais são o `vanKeken` e o `continental_rift`, pelo peso novo.
- **O FSSA em 3D continua sem efeito nenhum** no C++ (bug 29) e não foi mexido.

### Crameri caso 2: o soerguimento em instantes e a forma da superfície

A Tabela @tab:crameri-inst dá o soerguimento do C++ (FSSA corrigido, a rodada da versão 1 do branch `winkler`) em alguns instantes, ao lado das três referências, interpoladas linearmente nas curvas digitalizadas. A Figura @fig:crameri-perfis mostra a forma da superfície: o ponto mais alto fica sempre no centro do modelo, entre $x$ = 1386 e 1400 km.

Tabela: Soerguimento máximo do C++ e das referências do Crameri caso 2 em alguns instantes, em metros. {#tab:crameri-inst}
| Tempo (Myr) | C++ | I2VES | StagYY | Underworld |
|---|---:|---:|---:|---:|
| 0,5 | 243 | 262 | 265 | 303 |
| 1 | 272 | 292 | 308 | 336 |
| 2 | 323 | 342 | 363 | 389 |
| 5 | 477 | 501 | 520 | 543 |
| 10 | 712 | 735 | 715 | 801 |
| 14,5 | 823 | 830 | 798 | 898 |
| 17,5 | 844 | 843 | 809 | – |
| 20 | 839 | 834 | 804 | – |
| 21 | 834 | – | – | – |

![Perfis da superfície do Crameri caso 2 em relação à altura inicial, em 1, 3, 6, 10, 15 e 21 Myr, no C++ com o FSSA corrigido. O domo central tem cerca de 230 km de largura a meia altura no fim; longe dele, a superfície afunda de 47 a 62 m.](figures/crameri_perfis.png){#fig:crameri-perfis}

A rodada levou 3 h 51 min com 8 processos MPI e `OMP_NUM_THREADS` = 1, num Mac. O log mostra a versão `v0.1.5.1-97-g402db9f-dirty`, mas a árvore estava limpa: o arquivo com a versão não foi recompilado. As entradas (`param.txt`, `interfaces.txt`, o binário `mandyoc_548dcf6`, para macOS arm64 com o PETSc 3.24.5 do ambiente `tapioca`), o log (`run.log`) e os scripts (`uplift.py`, que calcula a série e as diferenças; `plot_uplift.py` e `figs_report.py`, que desenham as figuras) estão em `examples/Crameri2012_case2/run_new_fssa/` do branch `winkler` do `mandyoc_jpm`; as saídas brutas, de cerca de 1 GB, não vão para o git. Para refazer as figuras, de dentro dessa pasta:

```bash
python uplift.py .. uplift.json .
python plot_uplift.py uplift.json uplift.png
python figs_report.py . figs
```

### Os dois códigos e os dois pesos do FSSA (v3)

O caso rodou de novo no Hypatia (job 342291, 40 processos, nó compartilhado), nos dois códigos e com os dois pesos do FSSA: o C++ corrigido (`benchmark_dez2026`) e o Julia nominal, que têm o mesmo termo, e o C++ antigo (ggciag `main`, com o bug 7) e o Julia com `fssa_legacy`, que têm o peso antigo. As partículas estão sem perturbação (`particles_perturb_factor = 0`) nas quatro rodadas. Isso responde às duas ressalvas acima.

Tabela: Crameri caso 2 na v3: soerguimento máximo e diferença RMS para cada referência, em metros. {#tab:crameri-v3}
| Rodada | 5 Myr | 10 Myr | 15 Myr | 21 Myr | RMS, I2VES | RMS, StagYY | RMS, Underworld | Tempo |
|------------------------|--------:|--------:|--------:|--------:|--------:|--------:|------------:|--------:|
| C++, FSSA corrigido | 476 | 707 | 821 | 815 | 21 | 25 | 75 | 3665 s |
| Julia, FSSA nominal | 476 | 703 | 814 | 807 | 24 | 24 | 77 | 4707 s |
| C++ antigo (bug 7) | 490 | 729 | 843 | 845 | 12 | 30 | 62 | 5903 s |
| Julia, `fssa_legacy` | 489 | 726 | 842 | 844 | 12 | 29 | 63 | 4731 s |

![Crameri caso 2 na v3. (a) Soerguimento nas quatro rodadas e nas referências. (b) Julia menos C++, com o mesmo peso do FSSA.](figures/v3/crameri_v3.png){#fig:crameri-v3}

- **Os dois códigos concordam.** Com o mesmo peso, o soerguimento do Julia difere do C++ em no máximo 8 m (peso nominal) e 4 m (peso antigo), ao longo dos 21 Myr (Figura @fig:crameri-v3 b). Os campos coincidem a $10^{-11}$ nos primeiros passos e a 3% na velocidade no fim; a superfície difere no máximo 73 m em algum ponto aos 21 Myr. A separação vem, de novo, da adição e da remoção de partículas.
- **O peso antigo levanta mais a superfície**, de 20 a 30 m (3% a 4%) a partir de 10 Myr, e fica mais perto do I2VES e mais longe do StagYY. As quatro rodadas ficam dentro da faixa das referências (o Underworld fica acima de todas). Nenhuma das curvas oscila: com $\Delta t$ = 10 mil anos, os dois pesos estabilizam a superfície, e o benchmark não diz qual deles é o certo (o nominal é o da formulação de Kaus et al., 2010).
- **A rodada da versão 1** (branch `winkler`, partículas perturbadas, 8 processos num Mac) chegou a 844 m em 17,5 Myr; o C++ corrigido da v3 chega a 821 m em 15 Myr. A diferença de 25 m é do tamanho da diferença entre o I2VES e o StagYY e vem da versão do código e da posição inicial das partículas.
- Os tempos são de um nó compartilhado e não se comparam; os tempos do Crameri num nó exclusivo estão na Tabela @tab:bench-tempo.

## Crameri et al. (2012), caso 2, no anel

O mesmo caso num setor de anel: raio externo de 6371 km, 850 km de espessura e o mesmo arco de 2800 km no topo (25,2°), gravidade radial e a pluma como um círculo de 50 km de raio em coordenadas físicas (`scripts/v3/make_bench_cases.py`). Os dois códigos têm o anel: o C++ no branch `benchmark_annulus` do `mandyoc_jpm` (o `spherical_shell` com a correção do FSSA; a largura do elemento no termo é a do arco da linha de elementos) e o Julia no branch `benchmark_annulus` do mandyocjll (`benchmark_dez2026` com o anel e o `dt_legacy`). Num teste local de 3 passos (8 processos), as velocidades diferem $10^{-6}$ desde o passo 0, sem crescer: é a precisão das saídas ASCII do C++, que não tem as saídas zarr nesse branch. A curvatura deve mudar pouco o soerguimento (a pluma sobe para um topo menor que a base); a comparação com a caixa e com as referências mostra quanto.

As rodadas de 21 Myr (job 342298, 24 processos, nó exclusivo) confirmam o teste local: no anel, os dois códigos ficam a $10^{-6}$ nos primeiros passos (a precisão das saídas ASCII do C++, convertidas para zarr com o `tools/txt2zarr.py` do `mandyoc_jpm`) e a 2% na velocidade no fim, e o soerguimento difere no máximo 6 m entre eles (Figura @fig:crameri-anel).

Tabela: Crameri caso 2: soerguimento máximo na caixa e no anel, em metros (job 342298). {#tab:crameri-anel}
| Rodada | 5 Myr | 10 Myr | 15 Myr | 21 Myr | RMS, I2VES | RMS, StagYY |
|----------------|--------:|--------:|--------:|--------:|--------:|--------:|
| C++, caixa | 475 | 706 | 817 | 812 | 22 | 25 |
| Julia, caixa | 476 | 703 | 816 | 810 | 24 | 24 |
| C++, anel | 488 | 724 | 832 | 818 | 10 | 23 |
| Julia, anel | 488 | 727 | 829 | 813 | 11 | 22 |

![Crameri caso 2 na caixa e no anel, nos dois códigos. (a) Soerguimento. (b) Anel menos caixa em cada código, e Julia menos C++ no anel.](figures/v3/crameri_anel_v3.png){#fig:crameri-anel}

No anel, a superfície sobe de 13 a 24 m a mais que na caixa até 15 Myr, e a diferença diminui no fim (3 a 6 m aos 21 Myr), provavelmente porque a pluma sobe para um topo de raio menor e empurra uma coluna mais estreita. O efeito é pequeno, do tamanho da diferença entre as referências, e é o mesmo nos dois códigos. O vídeo `crameri_annulus_cpp_jll.mp4` (`scripts/v3/annulus_video.py`) mostra a viscosidade e as partículas dos dois códigos lado a lado, em coordenadas físicas.

## O anel

O anel foi rodado na versão 1 com `fssa_legacy = True` no Julia, o mesmo peso do FSSA do C++, e as soluções coincidem. Os **tempos** do anel, porém, foram medidos com o C++ compilado pelo Makefile do Mandyoc, isto é, sem otimização: a vantagem de 4% a 19% do Julia por passo é, por isso, um limite superior. Refazer os tempos do anel com o C++ em `-O2` é um dos itens que ficam para depois (seção "O que falta").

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

### As soluções do anel: C++ × Julia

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

## A fundação de Winkler

Os dois códigos têm a fundação de Winkler na base do domínio, e as duas implementações foram comparadas. Com `winkler_foundation = True`, a base fica aberta na direção normal e sente a pressão de um fluido invíscido abaixo dela (Popov e Sobolev, 2008; Gerya, 2019): em cada nó da base, a tração vertical é $p_0 - \Delta\rho\, g\,(h + \theta\, \Delta t\, w)$. Aqui $h$ é o deslocamento vertical acumulado pela base, $w$ é a velocidade vertical dela, $p_0$ é o peso total dividido pela área da base (calculado uma vez) e o termo implícito vai na matriz do Stokes. O material entra e sai pela base como o Stokes pede, de modo que a base compensa as cargas (isostasia) em vez de segurá-las. Isso substitui a correção cinemática que o `winkler_kin` do `geojobueno/mandyoc` somava à velocidade da base, que dependia de $1/\Delta t$.

A mola usa o contraste `winkler_delta_rho` ($\Delta\rho$ = `rho_externo - rho_base`, 10 kg/m³ por padrão), e não a densidade cheia do fluido externo: a malha é euleriana, então o material que cruza a base já leva o seu peso dentro da caixa, e a densidade cheia o contaria duas vezes. As chaves são `winkler_foundation`, `winkler_delta_rho` e `winkler_theta` (1 por padrão, a linearização de Popov e Sobolev). As implementações estão em branches que ainda não entraram no `main` nem no `spherical_shell`: o branch `winkler` do `mandyoc_jpm` (C++, commit `c90f164`, com o documento `winkler_doc/winkler_mandyoc.pdf`) e o branch `winkler` do mandyocjll (commits `ae99a03` em 2D e `966a332` em 3D e com `periodic_boundary`). Os dois têm a fundação em 2D e em 3D; o Julia também com a condição periódica em 3D, que o C++ não tem, e com a adimensionalização (o C++ ignora o `dt_max` nas rodadas adimensionais, bug 27).

**O teste.** Uma caixa de 1000 × 150 km, com 30 km de ar, crosta de 35 km (2800 kg/m³, $10^{22}$ Pa s) com uma raiz de 30 km de profundidade a mais e 400 km de largura, sobre o manto (3300 kg/m³, $10^{20}$ Pa s), com malha de 101 × 61 nós e 1 Myr. Sob a raiz há só 55 km de manto, então a base pesa. O relevo é a altura média da superfície sobre a raiz menos a altura longe dela, e a previsão de Airy é de 4,545 km. Os testes do C++ (Tabela @tab:winkler-testes) mostram o comportamento esperado: com a base aberta a raiz chega ao relevo de Airy em cerca de 40 mil anos, e com o fundo fixo só chega a 85% dele, em 350 mil anos (Figura @fig:winkler-relevo).

Tabela: Testes da fundação de Winkler no C++ (branch `winkler` do `mandyoc_jpm`, 2 processos). {#tab:winkler-testes}
| Teste | Montagem e critério | Resultado |
|---|---|---|
| Repouso | camadas horizontais, fundo livre, $\Delta\rho$ = 10, 0,5 Myr; relevo e pressão do topo quase nulos | passou: $\vert h\vert$ < 10 nm; na base, 8,4 GPa = $p_0$ |
| Airy | raiz crustal, $\Delta\rho$ = 10; deve chegar a Airy sem oscilar | passou: pico de 4,86 km (107%) em 38 mil anos; com o fundo fixo, 3,86 km (85%) em 350 mil anos |
| $\Delta t$ | o teste de Airy com `dt_max` 4 vezes maior | passou: 3,861 km contra 3,855 km em 1 Myr (0,15%) |
| $\Delta\rho$ = 0 | base aberta, pressão constante; quase igual a $\Delta\rho$ = 10 | passou: 3,878 km contra 3,855 km em 1 Myr |
| Contagem dupla | `winkler_delta_rho` = 3300; compensa menos que a base aberta | confirmado: pico de 81% e a base quase rígida |

![Relevo sobre a raiz crustal ao longo do tempo, no C++ (branch `winkler`): a fundação de Winkler com $\Delta\rho$ = 10, com `dt_max` 4 vezes maior, o fundo fixo e a mola com a densidade cheia (3300). A linha pontilhada é a previsão de Airy. A queda depois do pico vem do espalhamento lateral da raiz e aparece em todos os casos.](figures/winkler_relevo.png){#fig:winkler-relevo}

O pico de 107% fica acima de Airy. É uma ultrapassagem passageira, que também aparece com $\Delta\rho$ = 0 e com $\Delta t$ 4 vezes maior, e portanto não vem da mola. Com o teto fixo, a área de ar se conserva, e a região longe da raiz afunda enquanto a raiz sobe, o que também pesa na métrica. A suíte de regressão do C++ com a fundação desligada dá 44 falhas e 69 aprovações, a mesma lista do commit `76780fc` (correção do FSSA): as falhas vêm das referências antigas e do PETSc do ambiente, e não da fundação.

**C++ × Julia.** O mesmo `param.txt` rodou nos dois códigos (2 processos, 1 Myr). A Tabela @tab:winkler-cj mostra o pico e o valor em 1 Myr do relevo. Os dois códigos concordam em 0,003 km ou menos nos picos e em até 0,022 km em 1 Myr, e $p_0$ é o mesmo (3,7238 GPa).

Tabela: Relevo sobre a raiz no teste da fundação de Winkler: pico e valor em 1 Myr, em km. {#tab:winkler-cj}
| Caso | mandyocjll | C++ |
|---|---|---|
| fundo fixo | 3,858 e 3,578 | 3,855 e 3,599 |
| Winkler, $\Delta\rho$ = 10 | 4,858 e 3,850 | 4,857 e 3,855 |
| o mesmo com `dt_max` 4 vezes maior | 4,921 e 3,839 | 4,920 e 3,861 |
| base aberta, $\Delta\rho$ = 0 | 4,873 e 3,874 | 4,871 e 3,878 |
| densidade cheia na mola (3300) | 3,699 e 3,545 | 3,699 e 3,553 |

Outros testes do Julia, contra o C++ ou contra si mesmo:

- **Condição periódica.** Com `periodic_boundary = True` (0,3 Myr), o relevo do Julia fica a 0,9 m da caixa fechada (no C++, 6,7 m), com pico de 4,858 km (C++: 4,855 km).
- **Adimensionalização.** Com `nondimensionalization = True`, o Julia dá as mesmas saídas, porque resolve sempre em SI. O C++ dá o mesmo $h$ que o modo dimensional (6e-6) até o `dt_max` agir, que ele ignora nas rodadas adimensionais (bug 27).
- **3D** (51 × 3 × 31, a seção 2D extrudada em y, 0,1 Myr). O deslocamento $h$ da base do Julia em 3D difere da sua rodada 2D em 3,5e-3 (idêntico no primeiro passo), e o do C++ em 1,3e-2 com o FSSA, porque o FSSA do C++ em 3D não tem efeito (bug 29); sem o FSSA, o C++ é idêntico nos primeiros passos e difere 6e-4 depois. A pressão $p_0$ é de 3,7223 GPa nas quatro rodadas.
- **Reinício.** Um checkpoint em 100 mil anos reproduz o relevo em todas as saídas seguintes (o $h$ e o $p_0$ estão no checkpoint).

O que ainda não foi feito com a fundação: os tempos (as rodadas foram pequenas, num Mac, fora do protocolo desta apostila, então não há conclusão de desempenho), a comparação num rift completo e o artigo com o "Crameri da base" (fundo fixo, fundo livre, Winkler cinemático e Winkler na matriz). A pergunta de qual $\Delta\rho$ usar, entre 0 e cerca de 50 kg/m³, e o $\Delta t$ máximo que cada valor tolera ficam em aberto.

# Parte III: recursos só do mandyocjll

Os testes desta parte rodaram só no mandyocjll (versão 1). Eles mostram que os recursos funcionam e quanto custam, mas não comparam os dois códigos.

## Validação longa em 3D

O `model2` em SI com MUMPS rodou 5000 passos (50 Myr) em 75.510 s (21 h, 15 s por passo, 32,9 GB). A rodada anterior, com o `denok` errado, levava cerca de 10 min por passo. O objetivo era ver se uma simulação 3D longa fica estável e com custo constante.

A Figura @fig:longa-secoes mostra a taxa de deformação e as isotermas na seção do meio do domínio. A deformação começa na fraqueza inicial, em x ≈ 750 km, forma um par de zonas de cisalhamento conjugadas até 10 Myr e se concentra num único rift, que migra para a direita, na direção da borda que se move, até x ≈ 970 km aos 50 Myr. A astenosfera sobe sob o rift e as isotermas de 550 e 800 °C chegam a menos de 15 km de profundidade.

![Taxa de deformação (cores, escala logarítmica) e isotermas de 550, 800 e 1300 °C (brancas) na seção do meio do domínio em y do `model2`, em 0, 10, 25 e 50 Myr.](figures/longa_3d_secoes.png){#fig:longa-secoes}

A Figura @fig:longa-custo mostra o custo ao longo da rodada. Depois dos primeiros passos (8 iterações no passo 0 e no máximo 4 no passo 2), o número de iterações não lineares ficou entre 1 e 2 por passo durante os 50 Myr, com média de 1,16 (painel a). O tempo por passo subiu de 13 s para 15 a 18 s quando o rift se localizou, entre 10 e 25 Myr, e depois ficou estável (painel b). O tempo por passo foi medido pela hora em que cada saída (a cada 50 passos) foi gravada.

![Custo da rodada longa do `model2`: a) iterações não lineares por passo (cinza) e a média de 50 passos (azul); b) tempo médio por passo entre duas saídas.](figures/longa_3d_custo.png){#fig:longa-custo}

## Crameri em malha refinada

O caso 2 de Crameri em três malhas, só no Julia (job 342299, 48 processos, nó exclusivo): a do exemplo (281 × 169, 10 × 5,06 km), uma refinada para 2,5 km onde a pluma sobe e a superfície se levanta (x de 1000 a 1800 km e os 350 km de cima; 10 km em x e 5 km em z fora disso; 541 × 241 nós) e uma uniforme de 2,5 km (1121 × 341). A malha refinada deve chegar perto da fina com um quarto dos nós. Com os elementos menores, o CFL limita o passo a cerca de 5,5 mil anos, metade do `dt_max` do caso, quando a pluma sobe mais depressa.

Tabela: Crameri caso 2 em três malhas (Julia): custo e soerguimento, em metros. Diferença para a malha de 2,5 km ao longo dos 21 Myr. {#tab:crameri-malhas}
| Malha | Nós | Passos | Tempo | 5 Myr | 10 Myr | 15 Myr | 20 Myr | RMS para 2,5 km | Maior diferença para 2,5 km |
|------------|--------:|--------:|--------:|--------:|--------:|--------:|--------:|------------:|------------:|
| 10 × 5 km | 47.489 | 2100 | 2136 s | 476 | 703 | 815 | 813 | 19 | 39 |
| refinada | 130.381 | 2343 | 4211 s | 506 | 708 | 804 | 823 | 6 | 14 |
| 2,5 km | 382.261 | 2339 | 6882 s | 505 | 723 | 809 | 824 | – | – |

![Crameri caso 2 em três malhas (Julia). (a) Soerguimento. (b) Diferença para a malha de 2,5 km.](figures/v3/crameri_malhas_v3.png){#fig:crameri-malhas}

O CFL limitou o passo em menos tempo que o previsto: as rodadas refinada e fina fizeram só 11% mais passos que a do exemplo. A malha refinada, com 34% dos nós da fina, levou 61% do tempo e ficou a 6 m (RMS) dela; a malha do exemplo fica a 19 m. A malha fina é a mais perto das referências (RMS de 14 m para o I2VES e 12 m para o StagYY). O ganho de tempo da malha refinada é menor que a razão do número de nós pelo mesmo motivo da malha refinada do rift: o passo é o mesmo nas duas, e o custo das partículas por elemento não muda.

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

## O mandyocjll em GPU (resultados parciais)

O solve de velocidade do Stokes 3D é o gargalo dos rifts do tapIOca (Parte IV), e o PETSc roda em GPU. O mandyocjll passou a rodar o solve de velocidade numa GPU só com opções do PETSc (`-mat_type aijcusparse`, `-dm_vec_type cuda` e as de GMRES + GAMG, descritas em `docs/running.md`, seção "On a GPU"), sem mudar o código dos solvers; o PR 2 (branch `gpu/fora-do-solver`) já está no `main`. Os resultados abaixo são parciais: a GPU rodou num PC, e o Hypatia entrou só com a referência em CPU.

**Num PC com GPU.** O caso é o `model2` 3D (`continental_rift_non_dimensional`) em SI, com malha de 201 × 21 × 41 (519.183 incógnitas de velocidade), `denok` = 5,6e-7, `rtol` = 1e-6, reologia 9, 40 partículas por elemento (2,56 milhões) e 20 passos de 10 mil anos. O PC tem uma RTX 4070 Ti SUPER (16 GB) e um i7-14700K (20 núcleos), com WSL2, e o PETSc 3.24.5 com CUDA 13.3. A GPU roda com 1 processo e `JULIA_NUM_THREADS` = 16; a CPU, com 20 processos e GMRES + GAMG. A Tabela @tab:gpu-versoes mostra o tempo em cada versão, e a Figura @fig:gpu (b), o mesmo em barras.

Tabela: `model2` 3D, 20 passos, num PC com GPU: tempo e ganho sobre a CPU com 20 processos. {#tab:gpu-versoes}
| Versão | Tempo (s) | Ganho sobre a CPU |
|---|---:|---:|
| CPU, 20 processos | 3676 | 1 |
| GPU, só o solve na GPU (commit `64bbe09`) | 765 | 4,8 |
| + montagem COO e partículas com *threads* (commit `823da37`) | 655 | 5,6 |
| + `-veloc_pc_gamg_threshold 0.02` | 590 | 6,2 |
| + `rtol` = 1e-5 (padrão do Mandyoc) | 478 | 7,7 |

Na versão de 590 s, os solves de velocidade (Uzawa) levam 450 s, o *setup* do GAMG 75 s, as partículas 27 s, a montagem do Stokes 19 s e a temperatura 12 s. Na versão de 765 s eram 521, 74, 97, 52 e 14 s: a montagem COO e as *threads* cortam as partículas e a montagem, e o solve fica como o grosso do tempo (cerca de 75%).

![Resultados parciais em GPU. a) Tempo de um Stokes do problema 3D sintético (o modelo de 1600 × 60 × 300 km, contraste de viscosidade 1e4) em CPU, no Hypatia, com GMRES + GAMG e 10, 20 e 40 processos; os números ao lado dos pontos são o ganho de 10 para 40 processos. b) Tempo dos 20 passos do `model2` num PC com GPU, em cada versão.](figures/gpu_parcial.png){#fig:gpu}

A concordância com a CPU no passo 20 é boa nas versões com `rtol` = 1e-6 (Tabela @tab:gpu-campos). A montagem COO e as *threads* só mudam a ordem das somas: contra a GPU de 765 s, a diferença fica entre 3e-10 e 2e-6. O limiar do GAMG muda as iterações, mas não a precisão. Com `rtol` = 1e-5, as diferenças de velocidade e de *strain* crescem de 5 a 10 vezes, porque cada solve de velocidade fica menos preciso; é uma escolha do modelo, e não da GPU.

Tabela: Erro relativo L2 da GPU contra a CPU no passo 20 do `model2`. {#tab:gpu-campos}
| Campo | GPU, 765 s | GPU, 590 s | GPU, 478 s (`rtol` = 1e-5) |
|---|---:|---:|---:|
| Temperatura | 5,5e-6 | 5,5e-6 | 6,8e-6 |
| Pressão | 5,1e-6 | 3,9e-6 | 7,1e-6 |
| Velocidade ($v_x$, $v_z$) | 2,2e-4, 1,2e-3 | 4,2e-4, 1,4e-3 | 3,6e-3, 1,0e-2 |
| *Strain* | 9,4e-5 | 9,2e-5 | 5,2e-4 |
| Viscosidade | 1,6e-3 | 1,7e-3 | 2,2e-3 |

**O que não funcionou:**

- vários processos na mesma GPU: com 4 processos, 2 passos levaram 1719 s, contra 368 s com 1;
- o GAMG sem *coarsening* agressivo, para o *setup* caber na GPU: o GMRES de velocidade não converge;
- refazer o precondicionador só a cada 2 ou 4 montagens: o GMRES diverge no passo 0 (a rampa de viscosidade);
- os modos de corpo rígido como espaço quase nulo do GAMG: quase as mesmas iterações, com o *setup* mais caro (2 passos em 331 s contra 261 s);
- reinício 100 do GMRES e grau 1 ou 3 do Chebyshev: mais lentos que o padrão.

**Onde está o tempo.** O solve de velocidade é cerca de 75% do tempo e está limitado pela banda de memória da GPU: o `MatMult` é 62% do Uzawa, a cerca de 93 GFlop/s. O *setup* do GAMG (75 s) cai para cerca de 9 s com os produtos de matrizes na GPU, mas o primeiro *setup* usa os 16 GB da placa.

**Quando a GPU compensa.** O ganho vem do solve de velocidade. Com um `denok` folgado, o Uzawa quase não itera, e a GPU fica só cerca de 1,4 vez mais rápida que 20 processos de CPU no `model2`. Em 2D, `-dm_vec_type cuda` também funciona, mas a malha de 1601 × 301 do rift é pequena para a GPU: cerca de 1,25 vez mais rápida por iteração não linear.

**A referência em CPU, no Hypatia.** Para ter o mesmo problema em CPU, o problema sintético do teste de GPU (o Stokes 3D de 1600 × 60 × 300 km, litosfera de 100 km com contraste de viscosidade $10^4$, `denok` = $10^{-14}\,\Delta z^2$) rodou no Hypatia em quatro malhas, com 40 processos num nó compartilhado (jobs 342318 e 342320, PETSc otimizado 3.24.1; scripts em `gpu_bench` da pasta `mandyocjll_tests`). A Tabela @tab:gpu-cpu mostra o tempo de um Stokes completo (Uzawa).

Tabela: O Stokes 3D sintético em CPU no Hypatia, 40 processos: tempo de um Stokes completo e iterações de Uzawa. {#tab:gpu-cpu}
| Malha | Incógnitas de velocidade | GMRES + GAMG (s) | Iterações de Uzawa | MUMPS (s) |
|---|---:|---:|---:|---:|
| 201 × 9 × 41 | 222.507 | 3,0 | 16 | 11,7 |
| 201 × 21 × 41 | 519.183 | 28,0 | 12 | 131,3 |
| 301 × 31 × 61 | 1.707.573 | 69,8 | 11 | 1499,6 |
| 401 × 41 × 81 | 3.995.163 | 141,8 | 10 | sem memória com 90 GB; com 350 GB (MaxRSS de 348 GB), sem terminar em 6 h |

O GMRES + GAMG fica de 4 a 21 vezes mais rápido que o MUMPS e é o único que cabe na malha maior. Com 10, 20 e 40 processos (Figura @fig:gpu a), o tempo cai 3,6 vezes na malha maior (de 515 para 142 s) e só de 1,6 a 3,1 vezes nas outras: as malhas pequenas não escalam bem em CPU. Os nós eram compartilhados, então os tempos não são os de um nó exclusivo.

**O que falta nos resultados de GPU:**

- a GPU rodou num PC e a CPU no Hypatia: o tempo dos mesmos casos nas duas máquinas ainda não existe (as quatro malhas sintéticas na GPU, com o `bench_stokes3d_gpu.jl`, não estão registradas);
- o `model2` em CPU com 20 processos foi medido no PC, e não no Hypatia;
- os rifts 3D do tapIOca na malha D (Parte IV) não rodaram em GPU: seria o teste que diz se a GPU resolve o gargalo deles;
- a GPU roda com 1 processo, e a escalabilidade em várias GPUs não foi estudada.

# Parte IV: o gargalo do Stokes nos rifts 3D do tapIOca

Esta parte não muda: ela compara as iterações de Uzawa e de GMRES no passo 0, em que o FSSA ainda não entra, e o tempo está quase todo no PETSc, que é o mesmo nos dois códigos. A otimização do C++ não muda as iterações.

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

# Histórico: a primeira comparação do `rft_sed_melt`

Os números desta seção são os da versão 1. Eles **não** medem o desempenho dos códigos: o C++ usava o FSSA com o bug 7 e estava compilado sem otimização, e o strain inicial e as partículas eram sorteados de forma diferente. Ficam aqui como registro e porque mostram o efeito do bug 7.

## O cenário e as rodadas

O cenário foi gerado pelo tapIOca a partir de um SVG, com as mesmas entradas para os dois códigos (pastas `rft_sed_melt_cpp` e `rft_sed_melt_jll` em `/scratch/jpmacedo/cenarios/`). A Tabela @tab:cenario resume o domínio, a física e os recursos usados, e a Figura @fig:setup-rft mostra o *numerical setup*: as camadas, a temperatura inicial e a resistência da litosfera.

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

## Resultados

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

### De onde vem a diferença

1. **Iterações não lineares no começo do rift.** É o salto do Mandyoc na Figura @fig:iteracoes. Nos primeiros 500 passos, o Mandyoc fez 4742 soluções de Stokes, contra 994 do mandyocjll. Os passos 77 e 78 chegaram ao limite de 700 iterações sem atingir `Xi_min`, e o passo 79 precisou de 394. Só esses três passos custaram 10.700 s, cerca de 3 h. No mandyocjll o máximo foi de 16 iterações num passo. Sem esses três passos, o Mandyoc levaria cerca de 34.000 s, 1,7 vez o tempo do mandyocjll.
2. **Custo de cada passo.** Do passo 500 em diante, com um número parecido de soluções de Stokes (2376 e 2497), o mandyocjll gasta 9,9 s por passo e o Mandyoc 13,0 s. O solver é o mesmo (MUMPS do mesmo PETSc); a diferença está na montagem das matrizes e no trabalho com as partículas, que no Mandyoc somam cerca de 3,7 s por passo além do Stokes.
3. **Escrita das saídas.** As saídas em zarr do mandyocjll são gravadas em paralelo, uma variável por processo, e levaram 137 s, contra 366 s do Mandyoc.

### Por que as simulações não são iguais

As Figuras @fig:lit-cpp e @fig:lit-julia mostram a litologia dos dois códigos nos mesmos tempos, para comparar onde e quando o rift se forma.

![Litologia do Mandyoc (C++) em 0; 6,48; 13,48 e 19,98 Myr, com a deformação acumulada e as isotermas de 550, 800 e 1300 °C. Os sedimentos depositados alternam quatro tons de amarelo e marrom. As figuras de litologia seguem o padrão dos vídeos do `post_processing` (`functions/mandyocIO.py`): cores das camadas, deformação acumulada sombreada em cinza ($\log \varepsilon_{II}$ de −0,5 a 0,7), isotermas de 550, 800 e 1300 °C em vermelho e as propriedades das camadas abaixo.](figures/litologia_cpp.png){#fig:lit-cpp}

![Litologia do mandyocjll (Julia) nos mesmos tempos e no mesmo padrão da Figura @fig:lit-cpp.](figures/litologia_julia.png){#fig:lit-julia}

A evolução é parecida (afinamento da litosfera, bacia preenchida por sedimentos), mas o rift se localiza em x ≈ 580 km no Mandyoc e em x ≈ 620 km no mandyocjll, e no Mandyoc a deformação se concentra mais cedo (já aos 6,48 Myr). Há duas diferenças conhecidas nas entradas efetivas:

- **Deformação inicial aleatória** (`random_initial_strain` = 0,3). Cada código usa o seu gerador de números aleatórios, então a fraqueza inicial das partículas é distribuída de modo diferente e o rift pode nascer em outro lugar. É a causa mais provável da diferença de posição. Nas comparações curtas, sem essa deformação aleatória, os dois códigos concordam em 1e-6 a 1e-5 (norma L2 relativa).
- **Estabilização da superfície livre (FSSA).** O peso efetivo do termo FSSA do Mandyoc é cerca de 5 vezes o nominal (bug 7 do documento de bugs). O mandyocjll usa o peso nominal, a não ser com `fssa_legacy = True`. Isso pode mudar a convergência das iterações não lineares quando a superfície se deforma.

As rodadas sem a deformação aleatória, descritas na seção sobre o peso do FSSA, mostram que o peso do FSSA do C++ é a causa principal das iterações que não convergem.

## O peso do FSSA e a convergência

O `rft_sed_melt` (o cenário da primeira parte, Figura @fig:setup-rft) foi repetido com `random_initial_strain` = 0, no C++, no Julia e no Julia com `fssa_legacy = True`, que reproduz o peso do FSSA do C++. A Tabela @tab:fssa mostra até onde cada rodada chegou e quantos passos chegaram ao limite de 700 iterações não lineares sem convergir.

Tabela: `rft_sed_melt` sem a deformação inicial aleatória: tempo, tempo simulado e passos que não convergiram. {#tab:fssa}
| | Tempo | Chegou a | Passos com 700 iterações |
|---|---:|---:|---:|
| Julia (FSSA nominal) | 47,5 h | 20 Myr | 27 de 2002 (1,3%) |
| Julia com `fssa_legacy` | 62 h (limite) | 1,5 Myr | 69 de 148 (47%) |
| C++ | 62 h (limite) | 3,8 Myr | 59 de 381 (15%) |

Sem a deformação aleatória, a convergência fica mais difícil nos três (o Julia levou 47,5 h, contra 5,7 h com ela). Mas, na Tabela @tab:fssa, o Julia com o peso nominal termina, e com o peso do C++ quase metade dos passos não converge. O peso do FSSA do C++ (bug 7) é, portanto, a causa principal das iterações não lineares que não convergem no C++ e da maior parte da diferença de tempo da primeira parte.

# O que falta

- **A causa do episódio de não convergência do Julia.** Nos rifts de 1 km sem a *seed*, os episódios longos (até 700 iterações) apareceram só no Julia, embora o C++ também tenha episódios menores; com a *seed*, nenhum dos dois entrou em episódio. Comparar, no passo em que as trajetórias ainda estão próximas, o critério de convergência e a atualização da viscosidade entre as iterações dos dois códigos; ou reiniciar os dois códigos a partir do mesmo estado, antes do episódio.
- **O custo das partículas no Julia.** No Crameri e no van Keken 2D, o Julia é de 1,1 a 2,1 vezes mais lento e escala pior. Medir onde vai o tempo de um passo (avecção, troca entre processos, busca do elemento, adição e remoção) com poucos e com muitos processos.
- **O bug 36 nos outros testes** não muda nada: nos rifts 2D os elementos são quadrados, e nos testes 3D do `model2` (solvers, RK4 e unidades) o passo ficou em `dt_max` = 10 mil anos em todos os passos, nos dois códigos.
- **Os tempos do anel com o C++ em `-O2`**, no Mac mini, com o mesmo método da versão 1 (medianas de 3 rodadas alternadas).
- **O FSSA do C++ em 3D** (bug 29). Hoje a comparação 3D é feita sem FSSA nos dois códigos. Com o termo corrigido também em 3D no C++, seria possível comparar os dois códigos com o FSSA em 3D.
- **A adição e a remoção de partículas.** É a única fonte de diferença que sobra entre os códigos com o protocolo. Uma regra de sorteio comum, que não dependa do processo, deixaria as soluções iguais por mais tempo.
- **O Makefile do Mandyoc.** Compilar com as opções do PETSc (`${PCC_FLAGS}` ou `${CXX_FLAGS}`) ou com `-O2` beneficia todos os usuários do Mandyoc, não só esta comparação.
- **A fundação de Winkler, as medidas que faltam.** Os tempos nos dois códigos no protocolo desta apostila, um rift completo com a base livre, a escolha de $\Delta\rho$ (entre 0 e cerca de 50 kg/m³) e o $\Delta t$ máximo que cada valor tolera, e a comparação com o fundo fixo e o Winkler cinemático (o "Crameri da base").
- **O solve em GPU, as medidas que faltam.** Os casos sintéticos do Hypatia na mesma GPU (para comparar com a Tabela @tab:gpu-cpu), o `model2` em CPU com 20 processos no Hypatia, os rifts 3D do tapIOca da malha D (Parte IV) em GPU e a escalabilidade em várias GPUs.
- **A escalabilidade com 192 processos**, que não rodou (o `mpirun` não achou os 192 *slots*), e os tempos da campanha com o PETSc novo, que agora é o de produção.

# Conclusões

- **A versão 1 superestimava a vantagem do mandyocjll.** A maior parte do "2,2 vezes mais rápido" vinha do peso do FSSA do C++ (bug 7), e a vantagem por passo (1,3 vez) foi medida contra o C++ sem otimização. Com a mesma conta, o Julia leva de 1,15 a 1,18 vez o tempo do C++ em `-O2` por passo no rift 2D de 2 km (Tabela @tab:escada), e os dois empatam quando o tempo está no MUMPS (rift de 1 km, 3D).
- **O tempo total depende mais das iterações não lineares que do código.** No `rft_sed_melt` completo sem a *seed*, o Julia levou 1,91 vez o tempo do C++ por causa de um episódio de não convergência (por solução, 1,17 vez); com a *seed*, sem episódio, 1,03 vez. Os dois códigos fazem as mesmas iterações até a primeira adição de partículas e depois seguem trajetórias diferentes do mesmo modelo.
- **Onde o Julia perde é nas partículas**: 1,1 a 2,1 vezes mais lento no Crameri e no van Keken 2D, e com eficiência paralela menor. Quando o Stokes domina (van Keken 3D), empata.
- **O PETSc pesa mais que o código.** Compilar o PETSc com `-O3` e OpenBLAS ganha de 1,8 a 2,8 vezes com o MUMPS, nos dois códigos; a diferença entre eles fica em 15% a 20%.
- **As soluções coincidem** com a mesma física: a $10^{-7}$ a $10^{-13}$ nos primeiros passos, e depois dentro do que a adição e a remoção de partículas separam (8 m em 815 m no Crameri). O Crameri, o anel e o van Keken concordam com as referências, e o peso antigo do FSSA levanta a superfície 3% a 4% a mais que o nominal.
- **O Julia adimensional dá a mesma solução que em SI; o C++ adimensional não** (bug 27, 50% no strain do rift 2D).
- **A *weak seed* fixa o lugar do rift** nos dois códigos e nas três malhas e não muda o custo por solução.
- **A fundação de Winkler dá o mesmo relevo nos dois códigos** (picos a 0,003 km, $p_0$ igual) e compensa a raiz crustal como Airy prevê (107% em 38 mil anos, contra 85% em 350 mil anos com o fundo fixo). Os tempos e um rift completo ainda não foram medidos.
- **Em GPU, o `model2` 3D ficou de 4,8 a 7,7 vezes mais rápido** que a CPU com 20 processos, num PC; o ganho depende do `denok` (1,4 vez com o `denok` folgado) e em 2D é pequeno. Os resultados são parciais: faltam os mesmos casos nas duas máquinas e o rift 3D do tapIOca.
- Em 3D, as conclusões sobre os solvers (GMRES + GAMG é o melhor nos modelos grandes) não mudam. As conclusões das Partes III e IV (malha refinada, FastScape, gargalo do Stokes em 3D) também não; a memória do Julia, medida de novo, é 1,26 vez a do C++ no máximo da rodada completa.

# Arquivos

- Versão 1: `desempenho_cpp_julia.md` (não foi alterada).
- Scripts da v3: `scripts/v3/` (`resample_rft.py`, `compare_runs.py`, `analyze_v3.py`, `fields_v3.py`, que roda no Hypatia, `fig_v3.py`, `annulus_video.py`, `build_v2.py`) e os jobs em `scripts/v3/jobs/`. Dados em `data/v3/` e figuras em `figures/v3/`.
- PETSc novo no Hypatia: arch `opt-O3-openblas-v3.24.1-openmpi`; binários da comparação em `~/opt/mandyoc_bench_O3` e `~/opt/mandyocjll_bench_O3`.
- C++: `~/opt/mandyoc_jpm_bench` (worktree do branch `benchmark_dez2026`, no Mac mini) e `~/opt/mandyoc_bench` no Hypatia.
- Julia: `~/opt/mandyocjll_bench` (worktree do branch `benchmark_dez2026`) nos dois computadores.
- Rodadas: `/scratch/jpmacedo/mandyocjll_tests/v3/` no Hypatia.
- Winkler: `scripts/fig_winkler.py` e `data/winkler/relevo_cpp.csv` (as curvas do C++, copiadas do `winkler_doc/winkler_mandyoc.tex`); código nos branches `winkler` do `mandyoc_jpm` (C++) e do mandyocjll (Julia).
- Crameri com o FSSA corrigido: `figures/crameri_perfis.png` (rasterizada de `winkler_doc/figs/perfis.pdf` do branch `winkler` do `mandyoc_jpm`); os demais gráficos e scripts estão em `examples/Crameri2012_case2/run_new_fssa/` desse branch.
- GPU: `scripts/fig_gpu.py`, `data/gpu/` (referência em CPU do Hypatia, jobs 342318 e 342320, de `/scratch/jpmacedo/mandyocjll_tests/gpu_bench/`) e `gpu_model2.md` (os tempos do PC, no `main`).
