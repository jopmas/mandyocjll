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

**Pendente** (job 342287). Os mesmos 5 passos do `model2` (SI, `denok` = $10^{-14} \Delta z^2$) nas malhas S (3 repetições), M e L, com MUMPS, GMRES + GAMG e GMRES + bjacobi, nos dois códigos e sem FSSA nos dois. A malha L roda só com GAMG, agora também no C++. Na versão 1 o Julia tinha o FSSA e o C++ não (bug 29), e o C++ estava em `-O0`: os números abaixo, da versão 1, ficam como referência.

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

**Pendente** (job 342287). O `model2` com RK4 por 30 passos, com MUMPS e com GMRES + bjacobi. Na versão 1 (Julia com FSSA, C++ sem FSSA e em `-O0`), o Julia levou 0,87 e 0,96 do tempo do C++.

## Unidades: com e sem adimensionalização

**Pendente** (job 342287). As rodadas da versão 1 foram repetidas com o C++ corrigido (FSSA em 2D, `-O2`) e com o Julia sem FSSA em 3D. Na versão 1, o C++ dava outra solução no rift 2D com e sem adimensionalização (diferença de 0,88 na velocidade), por causa do peso do FSSA (bug 7) e da mistura de unidades no passo de tempo (bug 27). Com o FSSA corrigido, sobra só o bug 27: o teste mostra quanto ele pesa sozinho. O `data/unidades.json` da versão 1 mostra também que Julia e C++ em SI diferiam 6% na velocidade do rift 2D; com o protocolo, essa diferença deve cair para o nível dos solvers.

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

**Pendente** (job 342288). O caso rodou de novo no Hypatia, nos dois códigos e com os dois pesos do FSSA: o C++ corrigido e o Julia nominal (o mesmo termo), o C++ antigo (ggciag `main`) e o Julia com `fssa_legacy` (o peso antigo). Responde às duas ressalvas da versão 1: falta da comparação com o FSSA antigo e com o Julia. As partículas estão sem perturbação (`particles_perturb_factor = 0`) nas quatro rodadas.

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

# Parte III: recursos só do mandyocjll

Os testes desta parte rodaram só no mandyocjll (versão 1). Eles mostram que os recursos funcionam e quanto custam, mas não comparam os dois códigos.

## Validação longa em 3D

O `model2` em SI com MUMPS rodou 5000 passos (50 Myr) em 75.510 s (21 h, 15 s por passo, 32,9 GB). A rodada anterior, com o `denok` errado, levava cerca de 10 min por passo. O objetivo era ver se uma simulação 3D longa fica estável e com custo constante.

A Figura @fig:longa-secoes mostra a taxa de deformação e as isotermas na seção do meio do domínio. A deformação começa na fraqueza inicial, em x ≈ 750 km, forma um par de zonas de cisalhamento conjugadas até 10 Myr e se concentra num único rift, que migra para a direita, na direção da borda que se move, até x ≈ 970 km aos 50 Myr. A astenosfera sobe sob o rift e as isotermas de 550 e 800 °C chegam a menos de 15 km de profundidade.

![Taxa de deformação (cores, escala logarítmica) e isotermas de 550, 800 e 1300 °C (brancas) na seção do meio do domínio em y do `model2`, em 0, 10, 25 e 50 Myr.](figures/longa_3d_secoes.png){#fig:longa-secoes}

A Figura @fig:longa-custo mostra o custo ao longo da rodada. Depois dos primeiros passos (8 iterações no passo 0 e no máximo 4 no passo 2), o número de iterações não lineares ficou entre 1 e 2 por passo durante os 50 Myr, com média de 1,16 (painel a). O tempo por passo subiu de 13 s para 15 a 18 s quando o rift se localizou, entre 10 e 25 Myr, e depois ficou estável (painel b). O tempo por passo foi medido pela hora em que cada saída (a cada 50 passos) foi gravada.

![Custo da rodada longa do `model2`: a) iterações não lineares por passo (cinza) e a média de 50 passos (azul); b) tempo médio por passo entre duas saídas.](figures/longa_3d_custo.png){#fig:longa-custo}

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

- **Os resultados da campanha v3** (Tabela @tab:jobs), que substituem as seções marcadas como pendentes.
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
