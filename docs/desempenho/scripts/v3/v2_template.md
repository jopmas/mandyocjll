---
title: "Mandyoc (C++) e mandyocjll (Julia)"
subtitle: "Desempenho e benchmarks, versão 2: os dois códigos com a mesma física"
author: "João Macedo"
date: "6 de dezembro de 2026"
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
- **Parte II, validação das soluções:** Crameri et al. (2012) nos dois códigos e com os dois pesos do FSSA, o anel e o benchmark de Hernlund e Tackley (2008).
- **Parte III, recursos só do mandyocjll:** malha refinada, FastScape e a validação longa em 3D. Não são comparações.

O protocolo foi validado antes das rodadas (seção "Validação do protocolo"): com a mesma física e as mesmas partículas, os dois códigos dão a mesma solução a $10^{-7}$ na velocidade, em 2D (com FSSA, magmatismo e sedimentação) e em 3D. Os resultados da campanha v3 ainda estão rodando no Hypatia; as seções que dependem deles estão marcadas como **pendentes**.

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
- Os dois usam o mesmo PETSc (3.24.1, `optimized-v3.24.1-openmpi`) e o mesmo OpenMPI 5.0.3 do Hypatia.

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

# Parte I: desempenho com a mesma física

## A escada de física em 2D

O cenário é o `rft_sed_melt` da versão 1 (Figura @fig:setup-rft): rift continental de 1200 × 400 km, reologia 19, superfície livre com FSSA, `random_initial_strain` = 0,3, 48 processos e MUMPS. Ele roda em três níveis, cada um acrescentando uma parte do código:

- **L1:** viscoplástico, com o rastreamento da superfície e o FSSA, sem magmatismo e sem processos de superfície;
- **L2:** L1 com magmatismo e extração;
- **L3:** L2 com `theunissen_sedimentation`, o `rft_sed_melt` completo.

Cada nível roda em duas malhas: 601 × 201 nós (2 km, 100 passos, entradas reamostradas com `scripts/v3/resample_rft.py`) e 1201 × 401 nós (1 km, 50 passos).

![*Numerical setup* do `rft_sed_melt`: camadas, perfis iniciais de temperatura e de resistência, velocidade nas bordas e propriedades das camadas. As camadas de sedimentos e o basalto extrudido começam com espessura zero e são preenchidos durante a simulação. Os perfis de temperatura e de resistência ($\sigma_{YSE}$, a menor entre a tensão de escoamento plástica e a viscosa a $10^{-15}$ s$^{-1}$) são os da coluna marcada com o triângulo preto.](figures/setup_rft_sed_melt.png){#fig:setup-rft}

**Pendente** (job 342285). Tabela e figura (`figures/v3/escada.png`) geradas por `scripts/v3/analyze_v3.py`: tempo do passo 0, tempo por passo, número de soluções de Stokes e a razão Julia / C++ em cada nível e malha, com o C++ em `-O2` e, no L3, em `-O0`. A diferença entre L1, L2 e L3 mostra quanto custam o magmatismo e a sedimentação em cada código.

## Escalabilidade forte

O L3 em 1 km rodou 30 passos com 12, 24, 48, 96 e 192 processos, nos dois códigos.

**Pendente** (job 342285). Tempo por passo, tempo do passo 0 e eficiência paralela em relação a 12 processos (`figures/v3/escala.png`).

## O `rft_sed_melt` completo

O L3 em 1 km por 20 Myr, com 48 processos: o C++ e depois o Julia, no mesmo nó exclusivo, com a memória dos processos medida a cada 30 s (`scripts/sample_memory.sh`).

**Pendente** (job 342286). Tempo total, soluções de Stokes por passo, passos que não convergem, memória (RSS, PSS e anônima) e a diferença entre as soluções ao longo dos 20 Myr (`figures/v3/completa.png`). Com o FSSA igual, espera-se que nenhum dos dois chegue ao limite de 700 iterações (na versão 1, o C++ chegou nos passos 77 e 78). Com o mesmo strain inicial e as mesmas partículas, o rift deve nascer no mesmo lugar nos dois códigos; a adição e a remoção de partículas devem separar as soluções aos poucos.

## Memória

A análise da versão 1 continua valendo, porque a memória não depende do FSSA nem da otimização do C++: o mandyocjll ocupa cerca de 2 vezes a memória do C++ (PSS de 0,51 contra 0,24 GB por processo), e a memória a mais está em uso, não esperando o coletor de lixo. Os números da versão 1 estão abaixo. A rodada completa da v3 mede a memória de novo, com os dois códigos sozinhos no nó.

{{V1:334:371:1}}

## Solvers de Stokes em 3D

{{V1:91:95:1}}

### Os solvers e as malhas

{{V1:99:109:0}}

**Pendente** (job 342287). Os mesmos 5 passos do `model2` (SI, `denok` = $10^{-14} \Delta z^2$) nas malhas S (3 repetições), M e L, com MUMPS, GMRES + GAMG e GMRES + bjacobi, nos dois códigos e sem FSSA nos dois. A malha L roda só com GAMG, agora também no C++. Na versão 1 o Julia tinha o FSSA e o C++ não (bug 29), e o C++ estava em `-O0`: os números abaixo, da versão 1, ficam como referência.

{{V1:113:127:0}}

## RK4 em 3D

**Pendente** (job 342287). O `model2` com RK4 por 30 passos, com MUMPS e com GMRES + bjacobi. Na versão 1 (Julia com FSSA, C++ sem FSSA e em `-O0`), o Julia levou 0,87 e 0,96 do tempo do C++.

## Unidades: com e sem adimensionalização

**Pendente** (job 342287). As rodadas da versão 1 foram repetidas com o C++ corrigido (FSSA em 2D, `-O2`) e com o Julia sem FSSA em 3D. Na versão 1, o C++ dava outra solução no rift 2D com e sem adimensionalização (diferença de 0,88 na velocidade), por causa do peso do FSSA (bug 7) e da mistura de unidades no passo de tempo (bug 27). Com o FSSA corrigido, sobra só o bug 27: o teste mostra quanto ele pesa sozinho. O `data/unidades.json` da versão 1 mostra também que Julia e C++ em SI diferiam 6% na velocidade do rift 2D; com o protocolo, essa diferença deve cair para o nível dos solvers.

## Com e sem *weak seed*

**Pendente** (jobs 342292, 342296 e 342297). A validação curta (2 km, 20 passos) confere que os dois códigos leem a *weak seed* da mesma forma. A escada e a escalabilidade com a *seed* mostram se ela muda o custo por passo; o `rft_sed_melt` completo, com e sem *seed*, compara onde e quando o rift localiza, o número de soluções de Stokes por passo, o tempo total, a litologia e a superfície aos 20 Myr.

## Crameri e van Keken: desempenho em problemas com solução de referência

**Pendente** (job 342298). O rift tem física demais para isolar o custo do Stokes e das partículas. Dois benchmarks clássicos, com solução de referência, completam a comparação:

- **Crameri et al. (2012), caso 2**, o mesmo da Parte II: 3 repetições de 200 passos (24 processos), escalabilidade forte de 6 a 96 processos (100 passos) e a rodada inteira de 21 Myr nos dois códigos, no mesmo nó.
- **van Keken et al. (1997), caso 1a** (instabilidade de Rayleigh-Taylor isoviscosa, sem superfície livre e, por isso, sem FSSA): em 2D (81 × 81), em 3D com um elemento em y (81 × 2 × 81, que deve repetir o 2D) e em 3D com a perturbação em x e em y (41 × 41 × 41, 1000 passos). Como não tem superfície livre, é o caso que permite comparar os dois códigos em 3D sem o bug 29.

Os testes locais acharam um bug novo no C++ (bug 36 do relatório de bugs): `Calc_dt_calor` troca os índices de `VecMax` e `VecMin` e divide pelo tamanho do elemento da componente errada. Quando o CFL limita o passo (o van Keken, mas não o Crameri, que fica em `dt_max` = 10 mil anos), o passo do C++ fica `dz/dx` = 1,094 vez o do Julia, e as soluções se separam (2e-2 na velocidade em 3 passos). O Julia ganhou a opção `dt_legacy = True`, que reproduz a regra do C++. Com ela, as soluções coincidem a $10^{-13}$ em 2D e no 3D quase 2D. No 3D completo, a diferença de $10^{-4}$ vem dos sorteios da adição e da remoção de partículas, a única diferença que sobra no protocolo.

# Parte II: validação das soluções

## Crameri et al. (2012), caso 2

{{V1:249:276:0}}

**Pendente** (job 342288). O caso rodou de novo no Hypatia, nos dois códigos e com os dois pesos do FSSA: o C++ corrigido e o Julia nominal (o mesmo termo), o C++ antigo (ggciag `main`) e o Julia com `fssa_legacy` (o peso antigo). Responde às duas ressalvas da versão 1: falta da comparação com o FSSA antigo e com o Julia. As partículas estão sem perturbação (`particles_perturb_factor = 0`) nas quatro rodadas.

## Crameri et al. (2012), caso 2, no anel

**Pendente** (job 342298). O mesmo caso num setor de anel: raio externo de 6371 km, 850 km de espessura e o mesmo arco de 2800 km no topo (25,2°), gravidade radial e a pluma como um círculo de 50 km de raio em coordenadas físicas (`scripts/v3/make_bench_cases.py`). Os dois códigos têm o anel: o C++ no branch `benchmark_annulus` do `mandyoc_jpm` (o `spherical_shell` com a correção do FSSA; a largura do elemento no termo é a do arco da linha de elementos) e o Julia no branch `benchmark_annulus` do mandyocjll (`benchmark_dez2026` com o anel e o `dt_legacy`). Num teste local de 3 passos (8 processos), as velocidades diferem $10^{-6}$ desde o passo 0, sem crescer: é a precisão das saídas ASCII do C++, que não tem as saídas zarr nesse branch. A curvatura deve mudar pouco o soerguimento (a pluma sobe para um topo menor que a base); a comparação com a caixa e com as referências mostra quanto.

## O anel

O anel foi rodado na versão 1 com `fssa_legacy = True` no Julia, o mesmo peso do FSSA do C++, e as soluções coincidem. Os **tempos** do anel, porém, foram medidos com o C++ compilado pelo Makefile do Mandyoc, isto é, sem otimização: a vantagem de 4% a 19% do Julia por passo é, por isso, um limite superior. Refazer os tempos do anel com o C++ em `-O2` é um dos itens que ficam para depois (seção "O que falta").

{{V1:280:330:1}}

# Parte III: recursos só do mandyocjll

Os testes desta parte rodaram só no mandyocjll (versão 1). Eles mostram que os recursos funcionam e quanto custam, mas não comparam os dois códigos.

## Validação longa em 3D

{{V1:161:169:1}}

## Crameri em malha refinada

**Pendente** (job 342299). O caso 2 de Crameri em três malhas, só no Julia: a do exemplo (281 × 169, 10 × 5,06 km), uma refinada para 2,5 km onde a pluma sobe e a superfície se levanta (x de 1000 a 1800 km e os 350 km de cima; 10 km em x e 5 km em z fora disso; 541 × 241 nós) e uma uniforme de 2,5 km (1121 × 341). A malha refinada deve chegar perto da fina com um quarto dos nós. Com os elementos menores, o CFL limita o passo a cerca de 5,5 mil anos, metade do `dt_max` do caso: as rodadas refinada e fina têm quase o dobro dos passos.

## Malha refinada

{{V1:173:204:1}}

## FastScape

{{V1:208:232:0}}

# Parte IV: o gargalo do Stokes nos rifts 3D do tapIOca

Esta parte não muda: ela compara as iterações de Uzawa e de GMRES no passo 0, em que o FSSA ainda não entra, e o tempo está quase todo no PETSc, que é o mesmo nos dois códigos. A otimização do C++ não muda as iterações.

{{V1:375:457:0}}

# Histórico: a primeira comparação do `rft_sed_melt`

Os números desta seção são os da versão 1. Eles **não** medem o desempenho dos códigos: o C++ usava o FSSA com o bug 7 e estava compilado sem otimização, e o strain inicial e as partículas eram sorteados de forma diferente. Ficam aqui como registro e porque mostram o efeito do bug 7.

{{V1:16:19:1}}

{{V1:21:81:1}}

## O peso do FSSA e a convergência

{{V1:236:245:0}}

# O que falta

- **Os resultados da campanha v3** (Tabela @tab:jobs), que substituem as seções marcadas como pendentes.
- **O bug 36 nos outros testes.** Nos rifts 2D os elementos são quadrados (1 × 1 e 2 × 2 km), e o bug não muda nada. No `model2` 3D (8 × 7,5 × 7,5 km), ele muda o passo quando o CFL o limita antes de `dt_max`: conferir nos `FD.out` dos testes 3D se isso aconteceu.
- **Os tempos do anel com o C++ em `-O2`**, no Mac mini, com o mesmo método da versão 1 (medianas de 3 rodadas alternadas).
- **O FSSA do C++ em 3D** (bug 29). Hoje a comparação 3D é feita sem FSSA nos dois códigos. Com o termo corrigido também em 3D no C++, seria possível comparar os dois códigos com o FSSA em 3D.
- **A adição e a remoção de partículas.** É a única fonte de diferença que sobra entre os códigos com o protocolo. Uma regra de sorteio comum, que não dependa do processo, deixaria as soluções iguais por mais tempo.
- **O Makefile do Mandyoc.** Compilar com as opções do PETSc (`${PCC_FLAGS}` ou `${CXX_FLAGS}`) ou com `-O2` beneficia todos os usuários do Mandyoc, não só esta comparação.

# Conclusões provisórias

- A versão 1 superestimava a vantagem do mandyocjll. A maior parte do "2,2 vezes mais rápido" vinha do peso do FSSA do C++ (bug 7), e a vantagem por passo (1,3 vez) foi medida contra o C++ sem otimização. Num teste curto no nó de login do Hypatia (rift de 2 km, L3, 4 processos, 2 passos), com o mesmo número de soluções de Stokes, o Julia levou 1,13 vez o tempo do C++ em `-O2` por passo. É uma única medida, num nó compartilhado; a campanha v3 dará o número certo.
- Com a mesma física (FSSA, strain inicial e partículas iguais), os dois códigos dão a mesma solução a $10^{-7}$ na velocidade, em 2D e em 3D, nos primeiros passos.
- Em 3D, os tempos da versão 1 comparavam o Julia com FSSA ao C++ sem FSSA (bug 29) e em `-O0`. As conclusões sobre os solvers (GMRES + GAMG é o melhor nos modelos grandes) não dependem disso, porque comparam solvers dentro do mesmo código.
- As conclusões das Partes III e IV (malha refinada, FastScape, gargalo do Stokes em 3D) e a análise da memória não mudam.

# Arquivos

- Versão 1: `desempenho_cpp_julia.md` (não foi alterada).
- Scripts da v3: `scripts/v3/` (`resample_rft.py`, `compare_runs.py`, `analyze_v3.py`, `build_v2.py`) e os jobs em `scripts/v3/jobs/`.
- C++: `~/opt/mandyoc_jpm_bench` (worktree do branch `benchmark_dez2026`, no Mac mini) e `~/opt/mandyoc_bench` no Hypatia.
- Julia: `~/opt/mandyocjll_bench` (worktree do branch `benchmark_dez2026`) nos dois computadores.
- Rodadas: `/scratch/jpmacedo/mandyocjll_tests/v3/` no Hypatia.
