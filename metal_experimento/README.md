# Solver de velocidade 3D numa GPU Apple (Metal): experimento de viabilidade

**Resumo.** Um pré-condicionador multigrid geométrico sem matriz (matrix-free), em Float32 na GPU do M4 Pro (Metal.jl),
dentro de um FGMRES em Float64 na CPU, resolve o passo de velocidade do Stokes 3D do mandyocjll **de 1,2 a 2,9 vezes
mais rápido que o PETSc (GMRES + GAMG) nos 10 núcleos de desempenho do mesmo Mac**, com contraste de viscosidade 1e4. A
falta de FP64 na GPU não atrapalhou: o laço externo em Float64 chega ao resíduo real de 1e-7 em 5 a 19 iterações, e a
convergência não piorou com contraste 1e6. O ganho cresce com a malha. Os limites estão na seção 4: o problema é
sintético, o método é sensível à média da viscosidade nos níveis grossos, e nada disso está ligado ao `bin/mandyocjll`
ainda.

**Recomendação:** vale seguir. A segunda etapa (seção 7) já ligou o pré-condicionador ao mandyocjll como
`PCSHELL`: no `model2` real, com plasticidade, o Stokes ficou 2,2 vezes mais rápido que o GAMG em 10 processos, com os
mesmos campos, e os benchmarks de van Keken e de Crameri dão as mesmas soluções que o solver direto.

Máquina: Mac mini M4 Pro (10 núcleos de desempenho + 4 de eficiência, GPU de 20 núcleos, 24 GB), macOS 27.3,
Julia 1.12.6, Metal.jl 1.13.0, PETSc 3.24.5 (conda `tapioca`). Dezembro de 2026.

## 1. O que foi feito

- **Problema:** o mesmo do `gpu_bench/bench_stokes3d_gpu.jl` (1600 × 60 × 300 km, Q1, viscosidade por elemento,
  free slip em todas as faces, litosfera de 100 km com viscosidade `contraste × 10²¹`, zona fraca no centro, bloco
  denso de 100 a 200 km). Resolve-se só `K u = f`, o passo interno do Uzawa, com chute zero.
- **Matriz:** `validar_matriz.jl` confere que a matriz e o lado direito montados aqui são os do `assemble_velocity3!`
  do mandyocjll (malha T, erro relativo de `K*x` = 2,5e-16, de `f` = 0).
- **Laço externo (CPU, Float64):** FGMRES(30) do Krylov.jl, `rtol = 1e-7` no **resíduo real**, produto `K*x` em CSR
  com 10 threads.
- **Pré-condicionador (GPU, Float32):** um V-ciclo por iteração. Em cada nível: Chebyshev/Jacobi de grau 3 (intervalo
  [0,1; 1,1] × λmax, como o padrão do PETSc no GAMG), operador sem matriz (cada nó soma as contribuições dos 8
  elementos vizinhos, com a matriz 24 × 24 de referência na memória local), interpolação trilinear e restrição
  transposta. Os níveis grossos são rediscretizados com a **média aritmética** da viscosidade dos elementos filhos. O
  nível mais grosso (≈ 10 mil graus de liberdade) é resolvido por Cholesky em Float64 na CPU. A memória unificada evita
  cópias: a CPU escreve o resíduo direto no buffer da GPU e lê a correção do mesmo jeito.
- **Referência da CPU:** o `bench_stokes3d_gpu.jl` do mandyocjll (`main`), com `-veloc_ksp_type gmres
  -veloc_pc_type gamg`, 1 e 10 processos MPI.

## 2. Resultados

Tempo de **uma solução de velocidade** (mediana de 3, sem compilação), iterações entre parênteses.

| Malha | Graus de liberdade | Contraste | PETSc GAMG, 1 proc | PETSc GAMG, 10 procs | Metal (GPU) | Ganho sobre 10 procs |
|---|---:|---:|---:|---:|---:|---:|
| S 201×9×41 | 222 mil | 1 | 0,297 s (11) | 0,100 s (10) | 0,049 s (5) | 2,0× |
| S | | 1e4 | 0,364 s (14) | 0,128 s (13) | 0,108 s (11) | 1,2× |
| M 201×21×41 | 519 mil | 1 | 1,77 s (27) | 0,654 s (27) | 0,167 s (8) | 3,9× |
| M | | 1e4 | 2,67 s (41) | 0,817 s (42) | 0,403 s (19) | 2,0× |
| 301×31×61 | 1,7 milhão | 1 | | 1,24 s (27) | 0,576 s (8) | 2,2× |
| 301×31×61 | | 1e4 | | 1,80 s (38) | 1,21 s (16) | 1,5× |
| L 401×41×81 | 4,0 milhões | 1 | | 3,26 s (28) | 0,780 s (8) | 4,2× |
| L | | 1e4 | | 5,55 s (49) | 1,93 s (19) | **2,9×** |

O setup do pré-condicionador também é menor na GPU: na malha L, 0,21 s contra 1,5 s do GAMG em 10 processos.

**De onde vem o ganho.** Rodando o **mesmo algoritmo** na CPU (KernelAbstractions no backend de CPU, Float64,
10 threads): malha M com contraste 1e4 em 0,634 s, malha S em 0,180 s. Então, na malha M, cerca de 1,3× vem do
algoritmo (multigrid geométrico converge em menos iterações que o GAMG nesta malha estruturada) e 1,6× vem da GPU. O
código de CPU não foi otimizado, então a parte da GPU é um limite superior.

**Variações (malha M, contraste 1e4, salvo indicação):**

| Variação | Iterações | Tempo |
|---|---:|---:|
| média aritmética, Chebyshev grau 3 (padrão) | 19 | 0,403 s |
| média geométrica nos níveis grossos | 92 | 1,98 s |
| média harmônica | não converge em 2000 | |
| Chebyshev grau 2 | 25 | 0,470 s |
| Chebyshev grau 4 | 16 | 0,379 s |
| contraste 1e6 | 19 | 0,400 s |
| contraste 1e6, média geométrica | não converge em 2000 | |
| malha L, contraste 1e6 | 19 | 1,93 s |

Tabelas completas em `resultados_cpu_petsc.csv` e `resultados_metal.csv`.

## 3. O que se aprendeu sobre o Metal

- **Float32 basta no pré-condicionador.** Com o laço externo em Float64 o resíduo real chega a 1e-7 sem nenhum
  cuidado extra; o erro de arredondamento do V-ciclo some no FGMRES.
- **A memória não é problema.** Sem matriz montada, a GPU guarda só vetores e viscosidades (≈ 100 MB na malha L). O
  limite de 16 GB que se viu na RTX vinha da matriz e da hierarquia do GAMG.
- **Broadcasts do Metal.jl são lentos para este tamanho:** ≈ 120–180 µs cada, contra 5,5 µs de um kernel próprio. A
  primeira versão gastava 28 ms por V-ciclo; com os passos do Chebyshev fundidos em kernels próprios caiu para ≈ 2–6 ms
  (malha S). Quem continuar deve evitar `x .= a .* y .+ ...` em `MtlArray` dentro do ciclo.
- **A GPU baixa o clock quando fica ociosa** entre as partes de CPU do FGMRES; o mesmo V-ciclo leva de 1,9 a 4 ms
  conforme o intervalo. Na malha L o produto `K*x` em Float64 na CPU (17 ms) já pesa tanto quanto o V-ciclo (27 ms):
  é o próximo gargalo.

## 4. Limites e riscos

1. **Problema sintético.** A viscosidade aqui tem poucas interfaces, quase alinhadas à malha. No `model2` real ela
   vem das partículas, com zonas de cisalhamento plásticas finas e contrastes em qualquer posição. O multigrid com
   rediscretização é conhecidamente mais frágil nesses casos do que o GAMG (que usa o operador de Galerkin). O fato de
   a média geométrica já degradar muito (92 iterações) e a harmônica falhar mostra essa sensibilidade. Saída, se
   precisar: operadores grossos de Galerkin (P^T A P) montados uma vez por iteração não linear.
2. **A malha precisa engrossar bem.** Cada direção é dividida por 2 enquanto o número de elementos é par. Na malha
   301×31×61 (300, 30 e 60 elementos) só há 3 níveis e o nível grosso fica com 58 mil graus de liberdade, por isso ela
   rende menos que a L. Malhas com 2^k elementos (ou múltiplos de 2^k) são as melhores.
3. **Critério de parada diferente.** O PETSc usa o resíduo pré-condicionado (GMRES à esquerda, o padrão); aqui é o
   resíduo real. As iterações não são estritamente comparáveis; os dois chegam a 1e-7.
4. **Só o passo de velocidade.** O Uzawa chama esse passo de 12 a 16 vezes por Stokes; o ganho no Stokes completo
   deve ser parecido, mas não foi medido. A montagem, as partículas e a temperatura continuam na CPU.
5. **Nada disso está no `bin/mandyocjll`.** É um script à parte (`metal_mg.jl`), sem MPI. O Mac tem uma GPU só, então
   o caso de uso é um processo com a GPU, contra N processos na CPU.

## 5. Próximo passo sugerido

Ligar o pré-condicionador ao KSP `veloc_` do mandyocjll com `PCSHELL` (o PETSc chama uma função Julia em
`PCApply`), mantendo o GMRES do PETSc em Float64 e trocando para `-veloc_ksp_type fgmres`. Com 1 processo, os vetores
do PETSc estão na memória do processo e a cópia para o buffer da GPU é a mesma de hoje. A viscosidade por elemento
já existe no `assemble_velocity3!`. Com isso dá para rodar o `model2` real (malha S ou M) e responder ao risco 1. O
código usa KernelAbstractions, então o mesmo pré-condicionador deveria rodar no CUDA da RTX trocando o backend (não
testado).

## 6. Como reproduzir

```bash
cd ~/opt/mandyocjll_metal/metal_experimento
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=.. validar_matriz.jl          # confere a matriz contra o mandyocjll
./run_cpu_petsc.sh                            # referência PETSc (precisa do LocalPreferences.toml do Mac)
./run_metal.sh                                # GPU Metal e variações
julia -t 10 --project=. metal_mg.jl L 1e4     # um caso: MALHA CONTRASTE [backend=metal|cpu] [media=arit|geo|harm] [cheb=3]
```

`bench_stokes3d_gpu.jl` é uma cópia do `gpu_bench` com duas mudanças: os estágios do `-log_view` ganharam o prefixo
`Bench` (a `main` já registra um estágio `Uzawa`, e o nome repetido dava erro) e `BENCH_SKIP_UZAWA=1` pula o Stokes
completo nas malhas grandes.

## 7. Dentro do mandyocjll: model2 real e benchmarks clássicos (16/12/2026, segunda etapa)

O multigrid virou um módulo (`MetalMG.jl`, 2D e 3D) e foi ligado ao KSP `veloc_` do mandyocjll como `PCSHELL`
(`metal_pc.jl`). A única mudança em `src/` é um gancho de 4 linhas no `uzawa!` (`VELOCITY_PC_HOOK`, chamado antes do
`KSPSetUp`; sem ele nada muda). Rodar: `mandyocjll_metal.jl -metal_mg` na pasta do cenário (seção 8).

- **O que o PCSHELL faz:** em cada montagem, junta no processo 0 a viscosidade por elemento, a máscara das condições
  de contorno e a diagonal de K; a diferença entre essa diagonal e a do operador sem matriz é o termo do FSSA, que
  entra como diagonal extra (e vai aos níveis grossos pela restrição). O KSP vira FGMRES. Com vários processos MPI, o
  resíduo vai para a ordem natural e para o processo 0, que roda o V-ciclo na GPU, e a correção volta; as partículas e
  a montagem continuam paralelas.
- **Operador conferido** (`-metal_mg_check`): |K x − A_mg x| / |K x| = 1,2e-16 no van Keken 2D e 2,2e-16 no model2 3D.

### model2 real (continental_rift_non_dimensional/model2, 201 × 9 × 41, plasticidade), 20 passos

| Rodada | Tempo total | Uzawa + SetupPC | Iterações não lineares |
|---|---:|---:|---:|
| GAMG, 10 processos | 103,1 s | 77,8 s | 60 |
| GAMG, 1 processo | 460,2 s | 370,7 s | 59 |
| **Metal, 10 processos** (V-ciclo no processo 0) | **58,5 s** | **35,1 s** | 58 |
| Metal, 1 processo | 125,0 s | 37,7 s | 58 |

O Stokes ficou 2,2 vezes mais rápido que o GAMG em 10 processos, e a rodada inteira 1,8 vez. A diferença dos campos no
passo 20 para o GAMG em 10 processos (vx 9e-4, vz 9e-3, pressão 1e-5) é do mesmo tamanho que a do GAMG em 1 processo
para o GAMG em 10 (1,5e-3, 1e-2, 1,5e-5): é o ruído das iterações não lineares, não do pré-condicionador. Com a
plasticidade de verdade o multigrid não perdeu a convergência (risco 1 da seção 4). Detalhes em `resultados_model2.md`.

### van Keken et al. (1997), caso 1a (81 × 81, 4000 passos, 6 processos)

| Rodada | 1º pico do v_rms | t do pico |
|---|---:|---:|
| solver direto (MUMPS) | 0,003126 | 208,9 |
| multigrid Metal | 0,003126 | 208,9 |
| van Keken et al. (1997) | 0,003091 | 208,99 |

As duas rodadas diferem 9e-10 (relativo) no v_rms até t = 500 e 2e-6 até o fim (t = 3187), onde os sorteios das
partículas já separam as soluções. O pico está 1,1% acima do artigo nas duas, como no docs/desempenho (0,003135 com
saídas mais espaçadas). Tempo: 3499 s com o Metal e 3621 s com o direto (rodando ao mesmo tempo; o custo é das
partículas, não do Stokes).

### Crameri et al. (2012), caso 2 (281 × 169, 21 Myr, 2100 passos, 12 processos)

| Rodada | Soerguimento em 21 Myr | Dif. média p/ I2VES | p/ StagYY | p/ Underworld |
|---|---:|---:|---:|---:|
| multigrid Metal (Mac) | 833 m | 14,5 m | 24,3 m | 69,3 m |
| solver direto, Hypatia (campanha v3 do docs/desempenho) | 807 m | 23,1 m | 20,4 m | 74,8 m |

- **Metal × direto no mesmo código:** nos 28 primeiros passos (a rodada direta local foi interrompida aí), a superfície
  é idêntica na precisão da saída e a velocidade difere 7e-10. A GPU não muda a solução.
- **Metal × Hypatia:** diferença média de 10 m e máxima de 28 m ao longo dos 21 Myr. Essa rodada do Hypatia é de uma
  versão anterior do mandyocjll, e os primeiros passos mostram que o pré-condicionador não é a causa; não verifiquei
  qual mudança do código explica a diferença. As duas ficam dentro da dispersão entre os códigos de referência
  (I2VES × StagYY ≈ 21 m), e a do Metal fica mais perto do I2VES.
- Tempo: 4438 s; o V-ciclo gastou 360 s (75 mil aplicações, 4,8 ms cada) e o setup 167 s. Em 2D o Stokes é pequeno e
  o custo é das partículas (28 milhões), então aqui a GPU não acelera a rodada.

Figura: `benchmarks_metal.png` (`compara_benchmarks.py`).

**Conclusão desta etapa:** o pré-condicionador Metal dá as mesmas soluções que o solver direto nos benchmarks 2D e
que o GAMG no model2 3D real, e no 3D acelera o Stokes cerca de 2 vezes contra 10 núcleos do Mac. O ganho aparece
onde o Stokes 3D domina; em 2D ele empata.

## 8. Como rodar o mandyocjll com o pré-condicionador

```bash
cd PASTA_DO_CENARIO        # param.txt, interfaces.txt, ...
EXP=~/opt/mandyocjll_metal/metal_experimento
mpiexec -n 10 julia -t 1 --project=$EXP $EXP/mandyocjll_metal.jl -seed 0,2 -strain_seed 0.0,1.0 -metal_mg
```

`-metal_mg_check` confere o operador, `-metal_mg_rtol R` troca o rtol do FGMRES, `-metal_mg_backend cpu` roda o
mesmo algoritmo na CPU. Limites: só malhas uniformes, sem `periodic_boundary`. O ambiente deste diretório precisa
do `LocalPreferences.toml` do mandyocjll (MPI e PETSc do conda `tapioca`). `run_model2.sh` e `run_benchmarks.sh`
refazem as rodadas desta seção.

## 9. Etapas 2 e 3: partículas na GPU e V-ciclo alimentado por todos os processos (18 e 24/12/2026)

**Resumo.** No model2 3D (20 passos), o melhor resultado é o **Metal com as partículas na GPU em 4 processos: 48,3 s,
contra 101,3 s do GAMG em 10 processos (2,1×)** e 57,1 s do Metal da etapa 1. Em 1 processo, as partículas na GPU
baixam a rodada de 126 s para 71 s. Contra o solver direto (MUMPS), o multigrid Metal difere 1e-5 na velocidade e, com
as partículas na GPU, 1e-4; o GAMG difere 4e-3. Medidas de 24/12 com o Mac mini livre.

### O que mudou

- **Etapa 3, `metal_pc.jl`:** um perfil por processo (`-log_view :detail.py:ascii_info_detail`) mostrou que, em 10
  processos, os outros 9 esperavam o processo 0 nas dispersões para a ordem natural e na montagem do multigrid. Agora os
  processos escrevem o resíduo e leem a correção direto em memória compartilhada do MPI-3 (`MPI_Win_allocate_shared`,
  todos no mesmo Mac), com uma barreira entre a escrita, o V-ciclo e a leitura; o mesmo vale para a viscosidade, a máscara
  e a diagonal de K no setup. Custo: 0,08 ms por aplicação, contra ~0,9 ms das dispersões. O resultado é **idêntico bit
  a bit** ao caminho antigo. `-metal_mg_gather` volta ao caminho antigo. Como a GPU é uma só, o V-ciclo continua sendo
  calculado uma vez (no processo 0): repartir a malha entre processos que dividem a mesma GPU não reduz o trabalho dela.
  Um V-ciclo distribuído com troca de bordas só faz sentido com uma GPU por processo (cluster), e não foi feito.
- **Setup do pré-condicionador:** fora o primeiro (4 a 9 s de compilação, com os outros processos parados), cada setup
  custa ~60 ms (λmax 27 ms, Cholesky do nível grosso 14 ms, engrossar η 8 ms). `WARM=1` no `run_case.sh` roda o processo
  0 com 2 threads e compila o multigrid numa tarefa à parte: o primeiro setup cai para 1,4 s, mas a rodada inteira não
  ganhou (55,2 s contra 50,3 s), porque a compilação passa a disputar o processo 0 com a montagem do modelo. Fica
  desligado por padrão.
- **Etapa 2, `metal_particles.jl` (`-metal_particles`):** a atualização das partículas 3D (T, P, taxa de deformação,
  viscosidade em logaritmo, movimento de Euler) e a soma das partículas na malha (atômicos em Float32) rodam na GPU, cada
  processo com as suas partículas. O elemento e a posição dentro dele são calculados em Float64 na CPU; posição e
  deformação acumulam em Float64 na CPU. Ganchos `PARTICLE_UPDATE_HOOK` e `PARTICLE_MESH_HOOK` no `src/` (sem eles nada
  muda; a posição do magma, `shallowest`, passa pelo gancho e volta igual). Fora do caso coberto (malha uniforme, sem
  periodic_boundary, magmatismo, strain_healing ou RK4, rheology_model 0, 9 ou 19) volta à CPU.
  `-metal_particles_check` compara com a CPU: viscosidade 3e-5 (|Δ ln η| ≤ 1,5e-4, e 3e-5 onde ε̇ > 1e-3 ε̇máx), somas
  na malha ~1e-6. Com atômicos a ordem das somas muda entre rodadas.
- **Montagem da matriz de Stokes:** fica na CPU. A GPU do M4 não tem Float64 e K precisa dele no FGMRES externo; calcular
  as entradas em Float32 e convertê-las custa o mesmo que calculá-las na CPU. É ~4% do tempo no model2.

### Validação contra o solver direto (model2, 5 passos, 10 processos)

Diferença relativa (norma L2) no passo 5 para `-veloc_ksp_type gmres -veloc_pc_type lu -veloc_pc_factor_mat_solver_type
mumps` (1491 s):

| rodada | tempo | vx | vz | pressão | viscosidade (log) | deformação |
|---|---:|---:|---:|---:|---:|---:|
| Metal (multigrid na GPU) | 44,5 s | 2,0e-6 | 9,4e-6 | 3,3e-8 | 1,0e-7 | 2,2e-8 |
| Metal + partículas na GPU | 40,3 s | 2,2e-5 | 9,2e-5 | 7,6e-8 | 7,9e-7 | 3,4e-7 |
| GAMG (CPU) | 65,2 s | 1,4e-3 | 4,4e-3 | 1,5e-5 | 6,6e-5 | 2,7e-5 |

O multigrid Metal chega mais perto do direto que o GAMG porque o FGMRES dele para no resíduo real; o Float32 das
partículas acrescenta ~1e-4 na velocidade, ainda 40 vezes menos que a diferença do GAMG.

### Tempos (model2, 201 × 9 × 41, 20 passos; `run_etapas23.sh`, `analisa_etapas23.py`)

| rodada | total (s) | passos 1–20 (s) | Uzawa | PartAtualiza | PartMalha | PartMove |
|---|---:|---:|---:|---:|---:|---:|
| GAMG, 10 proc. | 101,3 | 61,2 | 73,7 | 2,9 | 2,2 | 4,7 |
| Metal, dispersões para o processo 0 (etapa 1), 10 proc. | 57,1 | 25,1 | 30,6 | 2,7 | 2,0 | 4,7 |
| Metal, memória compartilhada (etapa 3), 10 proc. | 56,7 | 24,7 | 29,5 | 2,7 | 2,0 | 4,5 |
| + partículas na GPU (etapa 2), 10 proc. | 50,3 | 19,0 | 23,0 | 5,9* | 2,8 | 1,1 |
| Metal, memória compartilhada, 4 proc. | 65,3 | 34,9 | 26,1 | 6,1 | 3,4 | 10,0 |
| **+ partículas na GPU, 4 proc.** | **48,3** | 20,5 | 20,4 | 5,6* | 2,7 | 2,0 |
| Metal, memória compartilhada, 1 proc. | 126,1 | 85,8 | 21,0 | 22,5 | 9,1 | 35,4 |
| + partículas na GPU, 1 proc. | 71,2 | 38,5 | 20,1 | 6,8* | 3,8 | 5,7 |

\* inclui ~4 s de compilação dos núcleos na primeira chamada. Campos no passo 20 contra o GAMG em 10 processos:
vx ~9e-4, vz ~9e-3, pressão 1,2e-5 em todas as rodadas, a mesma ordem da diferença entre GAMG em 1 e em 10 processos.

**Leitura.** A memória compartilhada ganha pouco em 10 processos (0,4 s): as dispersões custavam ~0,9 ms por aplicação,
e o tempo perdido que o perfil mostrou era a compilação do primeiro setup, não o caminho dos dados. As partículas na
GPU ganham 6 s em 10 processos e 55 s em 1 processo. Com elas, 4 processos bastam: a CPU só cuida da montagem, do
FGMRES e da migração das partículas. O que sobra é quase todo fixo: ~30 s de compilação e inicialização, que pesam numa
rodada de 20 passos e somem numa longa.

**Ainda não feito:** rodadas longas e malhas maiores com as partículas na GPU; RK4 e magmatismo no caminho da GPU;
V-ciclo distribuído para várias GPUs.
