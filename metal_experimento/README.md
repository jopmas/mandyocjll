# Solver de velocidade 3D numa GPU Apple (Metal): experimento de viabilidade

**Resumo.** Um pré-condicionador multigrid geométrico sem matriz (matrix-free), em Float32 na GPU do M4 Pro (Metal.jl),
dentro de um FGMRES em Float64 na CPU, resolve o passo de velocidade do Stokes 3D do mandyocjll **de 1,2 a 2,9 vezes
mais rápido que o PETSc (GMRES + GAMG) nos 10 núcleos de desempenho do mesmo Mac**, com contraste de viscosidade 1e4. A
falta de FP64 na GPU não atrapalhou: o laço externo em Float64 chega ao resíduo real de 1e-7 em 5 a 19 iterações, e a
convergência não piorou com contraste 1e6. O ganho cresce com a malha. Os limites estão na seção 4: o problema é
sintético, o método é sensível à média da viscosidade nos níveis grossos, e nada disso está ligado ao `bin/mandyocjll`
ainda.

**Recomendação:** vale seguir, com um passo pequeno antes de qualquer investimento grande: ligar este
pré-condicionador ao mandyocjll como um `PCSHELL` (seção 5) e rodar o `model2` real, para ver se a convergência se
mantém com a viscosidade de verdade (partículas, plasticidade). Se mantiver, o mesmo código serve para o CUDA.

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
