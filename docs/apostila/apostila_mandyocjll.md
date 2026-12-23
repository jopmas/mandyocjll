---
title: "mandyocjll"
subtitle: "O Mandyoc em Julia: modelo, código, uso e validação"
author: "Apostila de implementação"
date: "26 de novembro de 2026"
---

# Introdução

## O que é o mandyocjll

O mandyocjll é uma reimplementação em Julia do [Mandyoc](https://github.com/ggciag/mandyoc), o código de elementos finitos em C++ e PETSc para modelos termomecânicos da litosfera e do manto. Ele lê os mesmos arquivos de entrada (`param.txt`, `interfaces.txt`, `input_temperature_0.txt`, `input_velocity_0.txt` e os arquivos auxiliares), resolve as mesmas equações com os mesmos métodos numéricos e escreve as saídas em zarr, com os nomes, as dimensões e as unidades dos arquivos NetCDF que o [tapIOca](https://github.com/jopmas/tapioca) já usa no pós-processamento.

O objetivo do porte foi ter um código:

- **comparável com o C++**: cada parte foi validada contra o Mandyoc com as mesmas entradas, em geral até a precisão de máquina ou do solver;
- **mais fácil de ler e modificar**: o código tem cerca de 3.400 linhas de Julia (o C++ tem mais de 10.000), com nomes descritivos e comentários que apontam a função equivalente do C++;
- **independente da partição**: os resultados não dependem do número de processos MPI, o que no C++ não acontece em vários pontos;
- **com os bugs do C++ corrigidos e documentados**: 31 itens estão no documento `docs/bugs_mandyoc_cpp/bugs_mandyoc_cpp.pdf`, com uma sugestão de correção para o C++ e o tratamento dado no Julia.

Esta apostila explica o modelo físico, os métodos numéricos, a organização do código, como montar, rodar e processar um cenário, e como o código foi validado. Ela foi escrita para quem vai trabalhar no código depois: a ideia é que, ao terminar, o leitor saiba onde está cada parte do modelo e como testar uma mudança.

## O que foi portado

| Parte | 2D | 3D |
|---|---|---|
| Partículas (DMSwarm): criação, advecção, migração entre processos, adição e remoção | sim | sim |
| Equação do calor (elementos bilineares/trilineares, Crank-Nicolson, upwind) | sim | sim |
| Stokes Q1-P0 com iterações de Uzawa, FSSA, iterações não lineares e rampa de viscosidade | sim | sim |
| 13 reologias, plasticidade de Drucker-Prager com amolecimento, cicatrização da deformação | sim | sim |
| Calor radiogênico, adiabático e por cisalhamento; difusividade por camada; fluxo de calor na base | sim | sim |
| Superfície livre rastreada e processos superficiais (difusão e três modos de sedimentação) | sim | sim (novo; o C++ não tem) |
| Erosão e sedimentação com a FastScape (`sp_mode = fastscape`, novo) | sim | sim |
| Magmatismo: fusão parcial, calor latente, extração e extrusão | sim | sim (novo; o C++ não tem) |
| Fronteira periódica | sim | sim (novo; o C++ não tem) |
| `T_initial` analítico, saídas de litologia e de trajetórias | sim | sim (novo; o C++ não tem) |
| Velocidades variáveis no tempo (`scale_bcv.txt`, `multi_velocity`) | sim | sim |
| `nondimensionalization` | sim (em unidades SI) | sim |
| Saídas zarr, conversão para NetCDF | sim | sim |
| Runge-Kutta 4 (`RK4`), com a velocidade variando no tempo | sim | sim |
| Checkpoints e restart (`snapshot_interval`, `-restart`; no C++ só num branch em desenvolvimento) | sim (novo) | sim (novo) |
| Malha refinada (`mesh_from_ascii`; o C++ só tem malha uniforme) | sim (novo) | sim (novo) |

## Como ler esta apostila

O capítulo 2 resume o modelo físico, e o capítulo 3 os métodos numéricos. Quem só quer rodar cenários pode ir direto para os capítulos 5 e 6. O capítulo 4 descreve a arquitetura do código e é o ponto de partida para quem vai modificá-lo; o capítulo 9 traz o roteiro de desenvolvimento. O capítulo 7 mostra as comparações com o C++, com figuras.

Os nomes de variáveis seguem a tabela `docs/rename_table.csv`: cada nome do Mandyoc ganhou um nome descritivo, e o nome antigo aparece num comentário ao lado (por exemplo, `particle_swarm # dms`). Assim, quem conhece o C++ encontra o equivalente com uma busca pelo nome antigo.

# O modelo físico

## Equações de conservação

O Mandyoc resolve o escoamento de um fluido muito viscoso e incompressível (aproximação de Boussinesq), acoplado à equação do calor. Em 2D as coordenadas são $(x, z)$, com $z$ para cima e $z = 0$ no topo do domínio; em 3D, $(x, y, z)$.

Conservação da massa (incompressibilidade):

$$
\nabla \cdot \mathbf{v} = 0
$$

Conservação do momento (Stokes, sem inércia):

$$
-\nabla p + \nabla \cdot \left( 2 \eta \, \dot{\boldsymbol{\varepsilon}} \right) + \rho(T) \, \mathbf{g} = 0,
\qquad
\dot{\boldsymbol{\varepsilon}} = \tfrac{1}{2} \left( \nabla \mathbf{v} + \nabla \mathbf{v}^T \right)
$$

com a densidade dependente da temperatura,

$$
\rho(T) = \rho_0 \left( 1 - \alpha T \right),
$$

em que $\rho_0$ é a densidade da camada (linha `rho` de `interfaces.txt`) e $\alpha$ o coeficiente de expansão térmica. No código, a força de volume aparece como `density_variation` (`dRho` no C++), igual a $\alpha g \rho_m T - g \rho_0$, com $\rho_m$ a densidade do manto (`density_mantle`).

Conservação da energia:

$$
\frac{\partial T}{\partial t} + \mathbf{v} \cdot \nabla T = \nabla \cdot \left( \kappa \nabla T \right) + \frac{H}{c_p} - \frac{\alpha g T v_z}{c_p} + \frac{\Xi \, 4 \eta \dot{\varepsilon}_{II}^2}{\rho c_p} - \frac{T \, \Delta S}{c_p} \frac{\Delta \phi}{\Delta t}
$$

Os termos do lado direito são, na ordem: difusão (com a difusividade $\kappa$ de cada camada, linha `k`), calor radiogênico (`radiogenic_component`), aquecimento adiabático (`adiabatic_component`), aquecimento por cisalhamento (`shear_heating`, com o fator $\Xi$ = `Xi_shear`) e o calor latente da fusão (`magmatism`). Cada um é ligado por uma chave de `param.txt`.

## Reologia

A viscosidade é calculada em cada partícula, a partir da temperatura, da pressão, da taxa de deformação e da deformação acumulada. A reologia mais usada nos cenários do tapIOca é a lei de potência com ativação térmica (reologias 9 e 19):

$$
\eta = C \, A^{-1/n} \, \dot{\varepsilon}_{II}^{(1-n)/n} \exp\left( \frac{Q + V p}{n R T} \right)
$$

com $A$, $n$, $Q$ e $V$ da camada (linhas `A`, `n`, `Q`, `V` de `interfaces.txt`) e $C$ o fator de escala da camada (linha `C`). O segundo invariante da taxa de deformação é

$$
\dot{\varepsilon}_{II} = \sqrt{\tfrac{1}{2} \, \dot{\varepsilon}'_{ij} \dot{\varepsilon}'_{ij}}
$$

com $\dot{\varepsilon}'$ a parte deviatórica. Ao todo há 13 reologias (de 0 a 10, 19 e 70), na função `particle_viscosity` de `src/rheology.jl`, equivalente a `calc_visco_ponto` do C++.

**Plasticidade.** Com `plasticity = on` e as iterações não lineares ligadas, a viscosidade é limitada pelo critério de Drucker-Prager:

$$
\tau_y = c \cos\varphi + p \sin\varphi, \qquad \eta \le \frac{\tau_y}{2 \dot{\varepsilon}_{II}}
$$

A coesão $c$ e o ângulo de atrito $\varphi$ diminuem linearmente com a deformação acumulada entre `weakening_min` e `weakening_max` (fragilização por deformação). A deformação acumulada de cada partícula cresce com $\dot{\varepsilon}_{II} \, \Delta t$ e, com `strain_healing`, diminui com uma taxa que depende da temperatura.

**Limites.** A viscosidade final fica entre `viscosity_min` e `viscosity_max`. Com `initial_dynamic_range`, esses limites são abertos aos poucos no início (rampa de Gerya), uma década por vez a partir da média geométrica, o que estabiliza as primeiras iterações.

## O ar e a superfície livre

O topo do modelo é uma camada de "ar grudento" (*sticky air*): uma camada de densidade baixa e viscosidade pequena, que deixa a superfície da rocha se mover livremente. Onde a densidade nodal é menor que `air_threshold_density`, a temperatura é zerada. Com `sticky_blanket_air`, os elementos na interface ar-rocha recebem uma viscosidade mínima de 50 vezes `viscosity_min`.

A estabilização FSSA (*free surface stabilization algorithm*, Kaus et al., 2010) evita a oscilação da superfície livre com passos de tempo grandes. Ela acrescenta à matriz um termo que antecipa a mudança da força de volume quando a interface se move:

$$
\Delta \mathbf{f} \approx \theta \, \Delta t \, (\mathbf{v} \cdot \nabla) \left( \rho \mathbf{g} \right)
$$

com $\theta$ = `theta_FSSA`. No C++ o peso efetivo do termo é diferente do nominal (bug 7) e em 3D o termo não tem efeito (bug 29); o mandyocjll usa a forma consistente e, com `fssa_legacy = True`, reproduz o termo do C++ para comparação.

## Processos superficiais

Com `sp_surface_tracking`, uma linha de pontos acompanha a superfície da rocha. Ela é transportada com a velocidade e reamostrada em pontos igualmente espaçados a cada passo. Com `sp_surface_processes`, a superfície também muda por difusão ($\partial h / \partial t = \kappa_s \nabla^2 h$, modo `diffusion`) ou por sedimentação (`sedimentation_only`, `sedimentation_rate_limited` e `theunissen_sedimentation`, este com progradação a partir das margens). Depois da mudança, as partículas de ar abaixo da superfície viram sedimento (a camada ativa de `sediment_layers.txt`), e as de rocha acima dela viram ar.

O modo `fastscape` (novo, não existe no C++) entrega a superfície à FastScape (Braun & Willett, 2013; Yuan et al., 2019), que resolve a erosão fluvial pela lei de potência do canal (*stream power law*), a difusão das encostas e, opcionalmente, o transporte e a deposição marinhos:

$$
\frac{\partial h}{\partial t} = U - K_f A^m S^n + K_d \nabla^2 h + \frac{G}{A} \int_A \left( U - \frac{\partial h}{\partial t} \right) dA
$$

onde $U$ é o soerguimento (aqui, a mudança tectônica da superfície calculada pelo mandyocjll), $A$ a área de drenagem, $S$ a declividade, $K_f$ = `fastscape_kf`, $K_d$ = `fastscape_kd` e $G$ = `fastscape_g` o coeficiente de deposição. Em 2D a superfície é um perfil: a FastScape o vê como uma faixa de rios paralelos de largura `fastscape_strip_width`, de modo que a área de drenagem de um ponto é o comprimento do perfil a montante vezes essa largura.

## Magmatismo

Com `magmatism = on`, cada partícula acompanha a fração de fusão $\phi$, a depleção $X = 1/(1-\phi)$ e o último incremento de fusão $\Delta\phi$. O solidus sobe com a pressão e com a depleção:

$$
T_s = T_{s0} + \frac{dT_s}{dP} \, p + \frac{dT_s}{dX} \, (X - 1)
$$

e o incremento é o que leva a temperatura ao solidus, $\Delta \phi = (T - T_s)/(L + f_X)$, com $L = T \Delta S / c_p$. A fusão reduz a viscosidade (Lu e Huismans, 2021) e consome calor latente. Com `magmatism_extraction = on` e a superfície rastreada, o magma novo é extraído nos passos de saída e colocado sobre a superfície como uma gaussiana de 10 km de largura, acima da partícula mais rasa que fundiu, na camada `magmatic_layer`. O capítulo 8 lista os problemas desse esquema no C++ (bugs 22 a 26), que o mandyocjll repete para manter a comparação.

# Métodos numéricos

## Malha e decomposição em processos

O domínio é uma malha regular com `nx` × `nz` nós (`nx` × `ny` × `nz` em 3D), criada como uma DMDA do PETSc. Há duas DMDAs com a mesma partição: `da_Veloc`, com 2 (ou 3) graus de liberdade por nó para a velocidade, e `da_Thermal`, com 1 grau de liberdade para a temperatura e os campos nodais (densidade, calor, deformação). Cada processo MPI fica com um bloco de nós e enxerga uma camada de nós vizinhos (*ghosts*).

**Regra de posse dos elementos.** Um elemento pertence ao processo dono do seu nó inferior esquerdo (inferior esquerdo frontal, em 3D). Essa regra, a mesma do C++, decide quem monta cada elemento e quem guarda as partículas de cada elemento.

**Campos por elemento.** A viscosidade, a difusividade e a pressão são constantes no elemento e ficam guardadas no nó inferior esquerdo (a pressão, no primeiro componente da velocidade desse nó em `da_Veloc`).

## Stokes: elementos Q1-P0 e iterações de Uzawa

A velocidade é bilinear (trilinear em 3D) e a pressão é constante em cada elemento (Q1-P0). As integrais usam quadratura de Gauss com 3 pontos por direção (9 pontos em 2D, 27 em 3D). O sistema discreto tem a forma de ponto de sela:

$$
\begin{pmatrix} K & G \\ G^T & 0 \end{pmatrix}
\begin{pmatrix} \mathbf{u} \\ \mathbf{p} \end{pmatrix}
=
\begin{pmatrix} \mathbf{f} \\ 0 \end{pmatrix}
$$

com $K$ sendo a matriz de rigidez viscosa, $G$ o gradiente da pressão e $G^T$ o divergente. Em vez de montar o sistema inteiro, o Mandyoc usa o método de Uzawa com gradientes conjugados na pressão:

1. resolver $K \mathbf{u} = \mathbf{f} - G \mathbf{p}$ (MUMPS, `solver = direct`, ou um método iterativo do PETSc);
2. calcular o resíduo da incompressibilidade, $\mathbf{r} = G^T \mathbf{u}$;
3. atualizar a pressão por gradientes conjugados, com o pré-condicionador diagonal $\left( \sum G_{ie}^2 / K_{ii} \right)^{-1}$, e repetir até $\|\mathbf{r}\|^2 <$ `denok`.

A fatoração de $K$ é feita uma vez por montagem e reaproveitada em todas as iterações de Uzawa, o que torna o método barato. O critério `denok` é absoluto e depende das unidades (bug 28): em SI, use valores da ordem de 1e-14, como o tapIOca.

**Iterações não lineares.** Como a viscosidade depende da taxa de deformação, a velocidade é recalculada (iterações de Picard) até a mudança relativa da velocidade ficar abaixo de `Xi_min`, com no máximo 700 iterações. A cada iteração, as viscosidades das partículas são recalculadas com a velocidade nova.

## Equação do calor

A temperatura usa elementos bilineares (trilineares em 3D) e o método $\theta$ no tempo, com $\theta = 0{,}5$ (Crank-Nicolson):

$$
\left( M + \theta \Delta t \, C^{n+1} \right) \mathbf{T}^{n+1} = \left( M - (1-\theta) \Delta t \, C^{n} \right) \mathbf{T}^{n} + \Delta t \, \mathbf{F}
$$

com $M$ a matriz de massa, $C$ a soma da advecção e da difusão e $\mathbf{F}$ as fontes de calor. A advecção recebe a difusão artificial de linha de corrente do Mandyoc (um *upwind* com peso que depende do número de Péclet do elemento), que evita oscilações quando a advecção domina. As temperaturas fixas (topo, base e, conforme `param.txt`, os lados) entram por uma máscara.

## Partículas

As propriedades do material (camada, deformação acumulada, fração de fusão) são carregadas por partículas (método *particle-in-cell*), guardadas num DMSwarm do PETSc. Cada elemento recebe `particles_per_element` partículas, distribuídas numa grade regular e perturbadas aleatoriamente por `particles_perturb_factor`.

**Das partículas para a malha.** A densidade, o calor e a deformação nodais são médias ponderadas pelos pesos bilineares das partículas vizinhas. A viscosidade e a difusividade de cada elemento são a média (aritmética ou harmônica, `viscosity_mean_method`) das partículas do elemento.

**Advecção.** As partículas são movidas pelo método de Euler em 4 subpassos por passo de tempo, com a velocidade interpolada entre a solução do passo anterior e a do passo atual. Depois do movimento, o DMSwarm migra as partículas que mudaram de processo. A localização da partícula na malha usa a regra de posse dos elementos; em 2D, sem fronteira periódica, é a do PETSc (`native`), e nos outros casos é uma função em Julia ligada ao PETSc por uma pequena biblioteca em C (`csrc/cell_dm_shim.c`).

**Adição e remoção.** Elementos com partículas demais (mais de 10% acima do nominal) perdem a partícula mais próxima de outra; elementos com partículas de menos ganham uma partícula, escolhida entre 10 candidatas como a mais distante das existentes, que herda as propriedades da partícula mais próxima. No mandyocjll, os desempates e os sorteios dependem só da posição e do passo, e não do processo: por isso o resultado não muda com o número de processos.

## Passo de tempo e laço principal

O passo de tempo é 10% do tempo que a maior velocidade leva para atravessar um elemento, dividido por `sub_division_time_step` e limitado por `dt_max`. Cada passo faz:

```latex
\begin{center}
\begin{tikzpicture}[node distance=5mm, every node/.style={font=\small},
  box/.style={draw, rounded corners, fill=blue!6, minimum width=8.6cm, minimum height=7mm, align=center},
  opt/.style={draw, rounded corners, dashed, fill=orange!8, minimum width=8.6cm, minimum height=7mm, align=center}]
\node[opt] (a) {mudanças programadas: \texttt{scale\_bcv.txt}, \texttt{multi\_veloc.txt}, sedimentação, nível de base};
\node[box, below=of a] (b) {equação do calor (\texttt{thermal\_step!})};
\node[box, below=of b] (c) {Stokes não linear: partículas $\to$ malha, Stokes/Uzawa, até \texttt{Xi\_min} (\texttt{solve\_velocity\_total!})};
\node[box, below=of c] (d) {4 subpassos de Euler: partículas (deformação, viscosidade, fusão, posição) e superfície};
\node[box, below=of d] (e) {adição e remoção de partículas (\texttt{add\_remove\_particles!})};
\node[opt, below=of e] (f) {superfície: reamostragem, processos superficiais, extração de magma};
\node[box, below=of f] (g) {saída zarr a cada \texttt{step\_print} passos; novo $\Delta t$};
\foreach \u/\v in {a/b,b/c,c/d,d/e,e/f,f/g} \draw[-{Stealth}] (\u) -- (\v);
\end{tikzpicture}
\end{center}
```

As caixas tracejadas só existem quando a opção correspondente está ligada.

## Superfície e magmatismo

A superfície rastreada é um vetor de pontos $(x, z)$ replicado em todos os processos. A advecção de cada ponto é feita pelo processo dono do elemento onde ele está, e o resultado é somado entre os processos. Isso evita os problemas da superfície dividida entre processos do C++ (bugs 18 a 21) e mantém os resultados independentes da partição.

Em 3D (novo) a superfície é a altura de uma grade regular de pontos em $(x, y)$, também replicada. Ela é transportada por um passo semi-Lagrangiano: a altura nova de um ponto da grade é a altura no ponto de partida $(x, y) - \Delta t\, \mathbf{v}$ (achado com duas iterações de ponto fixo), mais $\Delta t$ vezes a velocidade vertical ali. Em primeira ordem em $\Delta t$ é o mesmo esquema do 2D (mover os pontos e reamostrar).

O acoplamento com a FastScape (`src/fastscape.jl`) chama a biblioteca em Fortran (`Fastscapelib_jll`) só no processo 0, porque ela guarda uma única grade em variáveis globais; a superfície nova é enviada aos outros processos. A grade da FastScape é a própria grade dos pontos da superfície (em 2D, a faixa de 4 linhas idênticas e periódica em y). A cada passo: (1) a mudança da superfície desde a última chamada é passada como taxa de soerguimento; (2) a FastScape roda durante $\Delta t$ em subpassos de no máximo `fastscape_dt_max` anos, aplicando o soerguimento e a erosão em cada um; (3) a altura nova substitui a superfície e as partículas cruzadas por ela mudam de camada. A FastScape guarda o seu próprio embasamento, e por isso sabe onde há sedimento.

A fusão é calculada em cada atualização das partículas (`melt_particle!`), em precisão simples, como no C++. O calor latente entra na equação do calor com o $\Delta\phi$ projetado na malha, e a extração (`extract_melt!`, em `src/magmatism.jl`) soma o aumento de $\phi$ nos nós desde a última extração.

## Três dimensões

O 3D usa os mesmos métodos com hexaedros trilineares: 27 pontos de Gauss, $K$ de 24 × 24 por elemento, o mesmo Uzawa (a função `uzawa!` é compartilhada) e a advecção de Euler. As partículas são localizadas pela mesma regra, com a biblioteca em C. As saídas têm as dimensões `(time, z, y, x)`. Diferente do C++, o mandyocjll tem em 3D a difusividade por camada, o aquecimento por cisalhamento, o fluxo de calor na base e o FSSA, e também o que o 3D do C++ não tem:

- **Magmatismo**: a fusão das partículas, o calor latente e os campos de fusão são os do 2D. A extração soma o volume novo à superfície como uma gaussiana 2D ($\sigma$ = 10 km) centrada na partícula mais rasa que fundiu. O volume é a integral de $\phi$ na malha (regra do trapézio); o 2D mantém a regra do C++ (soma nos nós vezes a área do elemento).
- **Fronteira periódica** em x: como no 2D, os nós 0 e Nx-1 são o mesmo ponto. O último elemento em x escreve as suas equações no nó Nx (a imagem do nó 0, `equation_nodes3`), a equação do nó Nx-1 o iguala ao nó 0, os campos nodais das partículas são somados nos dois nós (`sum_periodic3!`), e as partículas e a superfície que cruzam x = 0 ou Lx dão a volta.
- **Superfície e processos superficiais**: a superfície é uma grade regular em (x, y), transportada por um passo semi-Lagrangiano; os modos de sedimentação do 2D são aplicados a cada linha em x, com um nível do mar único.
- **`T_initial`** 0 e 1 sem arquivo, e as **saídas** de litologia (malha 2 vezes mais fina em cada direção) e de trajetórias.

## Malha refinada

Com `mesh_from_ascii = True`, os nós da malha estruturada (a mesma DMDA) não são igualmente espaçados: as coordenadas vêm de `x_nodes.txt`, `z_nodes.txt` (e `y_nodes.txt`). O que depende do tamanho dos elementos passa a usar o de cada um: as matrizes de elemento do calor e do Stokes são calculadas para cada tamanho de elemento e guardadas (`ElementSizes`; numa malha com zonas refinadas, são poucos tamanhos), a localização de um ponto é uma busca binária nos nós de cada direção (`locate_x`, `locate_z`), as partículas de cada elemento se espalham nele como na malha uniforme (por isso ficam mais densas nas zonas refinadas), o passo de tempo usa o menor elemento e a superfície guarda pontos regulares com o espaçamento do menor elemento, para a FastScape e os processos superficiais continuarem numa grade regular. Na malha uniforme, as contas são exatamente as de antes. A localização das partículas é sempre a do mandyocjll (o *shim*), porque a localização nativa do PETSc supõe malha uniforme.

## Checkpoints e restart

Um checkpoint (`src/checkpoint.jl`) é uma pasta `checkpoint_<passo>` em zarr, gravada a cada `snapshot_interval` anos: os vetores das malhas em ordem natural (independente da partição), as partículas de cada processo, a superfície e o estado da FastScape, os tempos das saídas já escritas e o estado do laço de tempo. A pasta é escrita como `.tmp` e renomeada só quando completa. No restart, o modelo é montado a partir das entradas como numa rodada nova e depois recebe o estado do checkpoint; com outro número de processos, cada processo lê todos os arquivos de partículas e fica com as dos seus elementos, porque a migração do DMSwarm só alcança os processos vizinhos.

## Adimensionalização

No C++, `nondimensionalization = True` resolve as equações em unidades da profundidade, da viscosidade máxima, da gravidade, da densidade do manto e da difusividade. Essas unidades se misturam com anos no passo de tempo, em `time_max` e nos tempos dos arquivos (bug 27). Uma mudança de unidades não muda a solução, então o mandyocjll resolve em SI também com a opção ligada, converte `denok` (que depende das unidades) e escreve as escalas em `dimensional_convertion.txt`.

# Arquitetura do código

## Arquivos

| Arquivo | Conteúdo |
|---|---|
| `src/Mandyocjll.jl` | o módulo: inclui os arquivos abaixo, na ordem |
| `src/parameters.jl` | `ModelParameters`: todas as opções de uma rodada, com os padrões do C++ |
| `src/particle_swarm.jl` | DMDAs 2D, DMSwarm, localização das partículas (shim ou nativa), advecção |
| `src/thermal.jl`, `src/thermal3d.jl` | matrizes de elemento e montagem da equação do calor em 2D e 3D |
| `src/stokes.jl`, `src/stokes3d.jl` | Stokes Q1-P0, FSSA, iterações de Uzawa (`uzawa!`) |
| `src/rheology.jl` | `LayerProperties`, viscosidade das partículas, partículas $\to$ malha, ar, pressão, o `Model` e o passo de tempo |
| `src/rheology3d.jl` | as mesmas funções em 3D e o construtor `Model3D` |
| `src/surface.jl` | superfície rastreada e processos superficiais, em 2D e 3D |
| `src/fastscape.jl` | acoplamento com a FastScape: chamadas da API em Fortran, no processo 0 |
| `src/magmatism.jl` | extração e extrusão do magma |
| `src/reader.jl` | leitura de `param.txt`, `interfaces.txt`, campos ASCII e arquivos com tempos |
| `src/particle_control.jl` | adição e remoção de partículas em 2D |
| `src/output.jl` | escritor de zarr (formato v2, sem dependências externas) |
| `src/checkpoint.jl` | checkpoints (`snapshot_interval`) e restart (`-restart`) |
| `src/fastscape.jl` | acoplamento com a FastScape |
| `src/main.jl` | `run_scenario`: lê o cenário, monta o modelo e roda o laço de tempo |
| `bin/mandyocjll` | linha de comando, lançamento do MPI e uso da imagem compilada |
| `csrc/cell_dm_shim.c` | 12 linhas de C que ligam a localização das partículas em Julia ao PETSc |
| `tools/use_petsc.jl` | escolhe o PETSc e o MPI (`LocalPreferences.toml`) |
| `tools/zarr2nc.py` | converte as saídas zarr em NetCDF |
| `tools/refined_mesh.py` | nós de uma malha refinada a partir de zonas, e um cenário uniforme interpolado neles |
| `test/` | testes e comparações com o C++ |
| `examples/` | exemplos do Mandyoc, também como cenários SVG do tapIOca |
| `docs/` | documentação, a tabela de nomes, o documento de bugs e esta apostila |

## Estruturas de dados

**`ModelParameters`** (`src/parameters.jl`) guarda todas as opções numéricas e físicas, com nomes descritivos e o nome do C++ no comentário. É imutável: o construtor `ModelParameters(d)` (em `src/reader.jl`) lê o dicionário de `param.txt` e aplica os padrões do Mandyoc.

**`LayerProperties`** guarda as propriedades de cada camada (`interfaces.txt`): densidade, fator de viscosidade, calor radiogênico, parâmetros de fluência, coesão e atrito, difusividade, a deformação inicial de cada camada e a profundidade das interfaces.

**`Model`** (`src/rheology.jl`) é o estado de uma rodada: as DMDAs, o swarm de partículas, os campos da malha (`MeshFields`: densidade, calor, deformação, viscosidade, difusividade, força de volume, campos da fusão), a temperatura, as velocidades (`velocity`, a do passo anterior, e `velocity_next`, a atual), a pressão, os resolvedores térmico e de Stokes, o tempo e o passo. O mesmo tipo serve para 2D e 3D; os campos guardam os objetos de cada dimensão.

**`ThermalSolver` / `ThermalSolver3D`** e **`StokesSolver` / `StokesSolver3D`** guardam as matrizes de elemento, a matriz global, os vetores auxiliares e o KSP do PETSc. A montagem é feita por funções separadas (`assemble_lhs!`, `assemble_rhs!`, `assemble_velocity!`).

**`Surface`** (`src/surface.jl`) guarda os pontos da superfície e as opções dos processos superficiais, e **`MeltExtraction`** o volume já extraído.

## Como o código acessa os dados do PETSc

O mandyocjll usa o PETSc.jl só como uma camada fina sobre a biblioteca C (`LibPETSc`): as chamadas têm os mesmos nomes e argumentos do C. Três ferramentas aparecem em todo o código:

- `PETSc.with_local_array!(f, vec)` dá acesso ao vetor como um `Array` de Julia, sem cópia, e o devolve ao PETSc no fim;
- `local_view(da, a, dof)` (e `local_view3`) transforma esse array num `OffsetArray` indexado pelos índices globais da malha, com os *ghosts*: `T[i, k]` é a temperatura do nó $(i, k)$, como `tt[k][i]` no C++;
- `with_field(f, swarm, nome, T)` dá acesso a um campo das partículas (`"layer"`, `"strain_fac"`, as coordenadas).

O padrão de uma montagem é: copiar o vetor global para o local (`global_to_local`), percorrer os elementos do processo (`element_ranges`), somar as contribuições no vetor local e devolver ao global com `DMLocalToGlobal` em modo `ADD_VALUES`.

## Paralelismo

Tudo roda em MPI, com uma DMDA dividida entre os processos. As matrizes e vetores globais são distribuídos pelo PETSc; os laços sobre elementos e partículas são locais. Algumas reduções explícitas usam o MPI.jl (`MPI.Allreduce`), por exemplo no passo de tempo e no volume de magma. As saídas são reunidas por variável: cada variável é escrita por um processo diferente, em paralelo.

Com mais de um processo, o `bin/mandyocjll` fixa `OMP_NUM_THREADS = 1`: o BLAS do conda abre várias threads por processo, que disputam os núcleos e deixam a rodada até 9 vezes mais lenta.

## Imagem compilada

Julia compila o código na primeira execução, o que levaria 10 a 15 s por rodada. O `make` gera uma imagem compilada com o PackageCompiler (`bin/mandyocjll.dylib` ou `.so`), e o `bin/mandyocjll` a usa quando ela está em dia com o código. Um checksum em `bin/mandyocjll.stamp` detecta mudanças: depois de mudar `src/`, rode `make image`, ou o programa avisa e roda sem a imagem.

## Saídas

Cada variável é um *store* zarr (`density.zarr`, `temperature.zarr`, ...), com um *chunk* por saída, nos nomes e unidades do tapIOca. O escritor (`src/output.jl`) implementa o formato zarr v2 com compressão zlib, sem bibliotecas externas, e grava cada arquivo de forma atômica, de modo que é possível ler as saídas enquanto a rodada continua.

# Instalação e execução

## Instalação

```bash
git clone git@github.com:jopmas/mandyocjll.git ~/opt/mandyocjll
cd ~/opt/mandyocjll
make
```

O `make` escolhe o PETSc e o MPI (no Linux, um PETSc compilado em `~/opt/petsc`, se compatível; no MacOS, o do ambiente conda `tapioca`), instala os pacotes de Julia, compila a biblioteca em C e gera a imagem. Os detalhes estão em `docs/installation.md`. No Hypatia, o mandyocjll está em `~/opt/mandyocjll`, ligado ao PETSc `optimized-v3.24.1-openmpi`.

## Execução

O mandyocjll roda na pasta do cenário, como o Mandyoc:

```bash
cd pasta/do/cenario
~/opt/mandyocjll/bin/mandyocjll -n 4 -seed 0,2 -strain_seed 0.0,1.0
```

| Opção | |
|---|---|
| `-n N` | número de processos MPI |
| `-i PASTA`, `-o PASTA` | pasta do cenário e pasta das saídas |
| `-seed L1,L2,...` | camadas com deformação inicial |
| `-strain_seed S1,S2,...` | deformação inicial dessas camadas |
| `-h_air H` | espessura do ar (m), para reologias que dependem da profundidade |
| `-Px N`, `-Py N`, `-Pz N` | processos em cada direção |
| outras | vão para o PETSc (por exemplo, `-log_view`) |

No Hypatia, dentro de um job do SLURM, o lançamento é feito pelo `mpirun` do módulo, e não pela opção `-n`; o script `run_hypatia.sh` gerado pelo tapIOca já faz isso:

```bash
mpirun -n $NUMBER_OF_CORES --map-by :OVERSUBSCRIBE ~/opt/mandyocjll/bin/mandyocjll
```

# Tutorial: do cenário às figuras

Este capítulo mostra o caminho completo de um cenário, com comandos que foram executados para esta apostila.

## Montar o cenário com o tapIOca

O jeito mais simples de montar um cenário é desenhá-lo num SVG e usar o `tapioca-svg`, que cria todas as entradas e o script de execução. Os exemplos do Mandyoc já desenhados estão em `examples/examples_svg`. Para o rift continental, em malha de 10 km e 20 Myr:

```bash
conda activate tapioca
cd ~/opt/mandyocjll/examples/examples_svg/continental_rift
tapioca-svg continental_rift.svg -o inputs --dx 10 --dz 10 --time-max 20 \
    --code mandyocjll --system mac --ncores 4
```

O `--code mandyocjll` faz o script de execução chamar o mandyocjll (também pode estar na forma `setup` do SVG). A pasta `inputs` recebe `param.txt`, `interfaces.txt`, `input_temperature_0.txt`, `input_velocity_0.txt`, as figuras do cenário e o script `run_mac.sh` (`run_linux.sh` ou `run_hypatia.sh`, conforme `--system`).

![Configuração numérica do rift continental gerada pelo tapIOca (`numerical_setup.png`).](figures/fig_tutorial_setup.png)

## Montar um cenário sem o tapIOca

As entradas são arquivos de texto simples. Cada exemplo em `examples/` tem um `make_inputs.py`, testado, que as escreve em Python (são as células dos notebooks do Mandyoc). O formato é:

- `interfaces.txt`: uma linha por propriedade das camadas (`C`, `rho`, `H`, `A`, `n`, `Q`, `V` e, opcionais, `k`, `cohesion_min`, ...), com um valor por camada, da mais funda para a mais rasa; depois, uma linha por nó do topo com a profundidade de cada interface (em 3D, x varia mais rápido);
- `input_temperature_0.txt` e `input_velocity_0.txt`: 4 linhas de cabeçalho e um valor (ou um por componente) por nó, com x variando mais rápido e z de baixo para cima;
- `param.txt`: as chaves do Mandyoc (`docs/parameters.md` lista as que o mandyocjll lê).

Veja `examples/continental_rift/make_inputs.py` como modelo.

## Rodar

```bash
cd inputs
bash run_mac.sh
```

O script roda o mandyocjll (o log vai para `FD.out`) e, se a rodada terminar sem erro, faz o pós-processamento: cria os `.nc` com `tools/zarr2nc.py`, gera os *snapshots* e o vídeo com os scripts de `post_processing` e compacta o cenário num zip. O rift deste tutorial (161 × 31 nós, 2.000 passos de 10 mil anos) levou 211 s com 4 processos num Mac mini.

## Processar as saídas

As saídas zarr são lidas diretamente com o xarray, inclusive durante a rodada:

```python
import xarray as xr
import matplotlib.pyplot as plt

T = xr.open_zarr("temperature.zarr").temperature        # dimensões (time, z, x)
v = xr.open_zarr("velocity.zarr")                       # vx, vz
lith = xr.open_zarr("lithology.zarr").lithology         # malha 5 vezes mais fina

print(T.time.values)                                    # tempos das saídas (Myr)
T.sel(time=10, method="nearest").plot(cmap="inferno")   # temperatura perto de 10 Myr
plt.savefig("temperatura_10Myr.png")

perfil = T.isel(time=-1).sel(x=800e3, method="nearest") # perfil vertical no centro, última saída
vz_topo = v.vz.isel(z=-1)                               # velocidade vertical no topo, todas as saídas
```

Para usar as ferramentas do tapIOca, que leem NetCDF, converta:

```bash
python ~/opt/mandyocjll/tools/zarr2nc.py .               # todas as variáveis
python ~/opt/mandyocjll/tools/zarr2nc.py . temperature   # só a temperatura
```

![Litologia do rift continental do tutorial em 0, 10 e 20 Myr (malha de 10 km, 4 processos). Com essa malha grossa, o afinamento da litosfera ainda é discreto em 20 Myr; malhas mais finas localizam a deformação mais cedo.](figures/fig_tutorial_lithology.png)

![Snapshots da litologia gerados pelo pós-processamento do script de execução (`plot_snapshots.py`).](figures/fig_tutorial_snapshots.png)

## Um cenário 3D

Um cenário 3D tem `dimensions = 3` e as chaves `ny` e `ly` em `param.txt`. Em `interfaces.txt`, cada linha de profundidades corresponde a um nó $(i, j)$ do topo, com $x$ variando mais rápido; os campos ASCII têm um valor por nó, com $x$ mais rápido, depois $y$, depois $z$. O exemplo `examples/continental_rift_non_dimensional/model2` é um rift 3D:

```bash
cd ~/opt/mandyocjll/examples/continental_rift_non_dimensional/model2
python make_inputs.py
~/opt/mandyocjll/bin/mandyocjll -n 4 -seed 0,2 -strain_seed 0.0,1.0
```

e as saídas são lidas da mesma forma, com a dimensão `y` a mais (`T.sel(y=30e3, method="nearest")` dá uma seção).

# Tutoriais das novidades

Os tutoriais deste capítulo cobrem o que o mandyocjll tem a mais que o Mandyoc em C++: a FastScape, a malha refinada, os checkpoints e o restart, e o 3D completo. Cada um foi executado para esta apostila; os tutoriais equivalentes no tapIOca (desenhar o cenário no Inkscape e pôr estas opções no `setup`) estão na apostila do tapIOca.

## Erosão e sedimentação com a FastScape

1. **Escolha um cenário com uma camada de sedimentos.** Com o tapIOca, parta de `examples/svg_scenarios/rifting_sedimentation`; sem ele, acrescente às entradas uma camada de espessura nula com as propriedades dos sedimentos.
2. **Ligue o modo `fastscape`** no `param.txt` (unidades da FastScape: m e anos):

```
sp_surface_tracking   = True
sp_surface_processes  = True
sp_mode               = fastscape
fastscape_kf          = 1.0e-5     # erodibilidade dos rios (m^(1-2m)/ano)
fastscape_kd          = 1.0e-2     # difusividade das encostas (m2/ano)
fastscape_strip_width = 20000      # 2D: largura do rio que o perfil representa (m)
fastscape_marine      = True       # deposição marinha abaixo do nível do mar
surface_particles_per_element = 6
```

3. **Diga qual camada recebe os sedimentos** em `sediment_layers.txt`: o número de mudanças no tempo, a camada (contada de 0, a mais funda) e um par `tempo (Myr) camada` por mudança. O tapIOca escreve esse arquivo. Sem mudanças:

```
0
6
```

4. **Rode** como no capítulo anterior. A cada passo, a mudança tectônica da superfície vira soerguimento para a FastScape, que erode e deposita; as partículas de rocha acima da superfície nova viram ar, e as de ar abaixo dela, sedimento.
5. **Veja a superfície** em `surface.zarr` (uma linha por saída):

```python
import xarray as xr
s = xr.open_zarr("surface.zarr").surface
(s.isel(time=-1) - s.isel(time=0)).plot()                # mudança da superfície
```

## Malha refinada

A malha refinada diminui os elementos numa faixa em $x$ e numa faixa de profundidade; a malha continua estruturada, então a faixa em $x$ refina a coluna inteira de elementos e a faixa de profundidade, a linha inteira.

1. **Com o tapIOca**, ponha as zonas no `setup` (`refine_x = 550 km, 850 km, 2.5 km` e `refine_z = 0 km, 120 km, 2.5 km`, este em profundidade abaixo do topo do domínio) ou na linha de comando:

```bash
tapioca-svg rifting.svg -o rifting_refinado --dx 10 --dz 10 --code mandyocjll \
    --refine-x "550, 850, 2.5" --refine-z "0, 120, 2.5"
```

2. **Sem o tapIOca**, parta de um cenário uniforme e use `tools/refined_mesh.py`, que gera os nós e interpola as entradas neles (aqui $z$ é a coordenada do mandyocjll, de $-l_z$ a 0):

```bash
python ~/opt/mandyocjll/tools/refined_mesh.py uniforme refinado \
    --x 600e3 1000e3 5000 --z -100e3 0 5000
```

3. **Confira** a pasta nova: `x_nodes.txt` e `z_nodes.txt` (uma coordenada por linha), `mesh_from_ascii = True` e os novos `nx` e `nz` no `param.txt`. No início da rodada, o mandyocjll escreve o menor elemento: `mesh 205 x 43 (refined: smallest element 4997 x 4992 m)`.
4. **Rode** normalmente. O passo de tempo é limitado pelo menor elemento.
5. **Leia as saídas** com as coordenadas dos nós, que não são igualmente espaçadas: use `pcolormesh` (o `imshow` supõe espaçamento constante):

```python
import xarray as xr, matplotlib.pyplot as plt
T = xr.open_zarr("temperature.zarr").temperature.isel(time=-1)
plt.pcolormesh(T.x / 1e3, T.z / 1e3, T, shading="auto")
```

   No rift de validação, uma malha refinada (5 km numa faixa central e nos 100 km de cima, 10 km fora) ficou 30 vezes mais perto da malha uniforme de 5 km na temperatura do que a malha uniforme de 10 km, e levou 16 s contra 39 s da malha fina.

## Checkpoints e restart

1. **Peça checkpoints** no `param.txt`: o intervalo em anos e quantos guardar.

```
snapshot_interval = 1000000
snapshot_files    = 2
```

   A cada 1 Myr, o mandyocjll grava a pasta `checkpoint_<passo>` na pasta de saída, com os campos, todas as partículas (cada processo grava as suas), a superfície, o estado da FastScape e o estado do laço de tempo (`checkpoint.txt`, legível). São cerca de 40 bytes por partícula: 0,7 GB para os 17 milhões de partículas do `rft_sed_melt`.
2. **Recomece** com as mesmas opções da rodada e `-restart last` (ou o nome de uma pasta `checkpoint_<passo>`):

```bash
~/opt/mandyocjll/bin/mandyocjll -n 40 -restart last
```

   A rodada continua no passo seguinte ao checkpoint e acrescenta as saídas aos `.zarr` que já existem. O número de processos pode mudar. Antes de recomeçar, pode-se mudar `time_max`, `step_max`, `step_print` e `snapshot_interval` no `param.txt`; a malha tem de ser a mesma.
3. **No Hypatia**, edite a linha `MANDYOC_OPTIONS=` do `run_hypatia.sh` (acrescentando `-restart last`), guarde o `FD.out` anterior e submeta de novo com `sbatch run_hypatia.sh`.
4. **O que esperar:** com o mesmo número de processos, a rodada recomeçada é igual à rodada sem restart, dentro da diferença entre duas rodadas iguais; com outro número de processos, dentro da diferença que a troca de processos já causa.

## Um cenário 3D completo

O 3D do mandyocjll tem o que o 3D do C++ não tem: magmatismo, superfície e processos superficiais, fronteira periódica, RK4, `T_initial` sem arquivo, litologia e trajetórias.

1. **Gere o rift 3D** do exemplo `model2`:

```bash
cd ~/opt/mandyocjll/examples/continental_rift_non_dimensional/model2
python make_inputs.py
```

2. **Ligue as opções** no `param.txt`:

```
RK4                  = Runge-Kutta
magmatism            = on
magmatism_extraction = on
sp_surface_tracking  = True
sp_surface_processes = True
sp_mode              = theunissen_sedimentation
export_lithology     = True
```

   e crie `sediment_layers.txt` (`0` e a camada dos sedimentos) e `sedimentation_rate.txt` (`1` e `0 25`: a partir de 0 Myr, 25 m²/ano). Os modos de sedimentação são os do 2D aplicados a cada linha em $x$, e `sedimentation_rate` é o volume por unidade de comprimento em $y$. `periodic_boundary = True` torna o domínio periódico em $x$; com deslizamento livre no topo e na base, fixe a velocidade tangencial numa das faces, porque uma translação em $x$ fica livre.
3. **Rode:** `~/opt/mandyocjll/bin/mandyocjll -n 4 -seed 0,2 -strain_seed 0.0,1.0`.
4. **Leia as saídas,** que têm a dimensão $y$: `T.sel(y=30e3, method="nearest")` dá uma seção; `surface.zarr` tem as dimensões `(time, y, x)`; a litologia está numa malha 2 vezes mais fina que os elementos em cada direção.

## RK4

`RK4 = Runge-Kutta` troca os 4 subpassos de Euler da advecção por um passo de Runge-Kutta de quarta ordem, com a velocidade variando linearmente no tempo ao longo do passo, em 2D e em 3D (também com a fronteira periódica). O teste `test/test_runge_kutta_4.jl` mostra a ordem 5 do erro de um passo, contra a ordem 2 do Euler.

# Validação

Cada parte do código foi validada de duas formas: por testes com solução conhecida (`test/`) e por comparação com o C++ nas mesmas entradas. As comparações usam o erro relativo na norma L2, $\|a - b\|/\|b\|$. Os detalhes de cada caso estão em `docs/validation.md`; esta seção mostra os principais.

## Testes

```bash
cd ~/opt/mandyocjll
julia --project=. test/mpirun.jl 4 test_thermal.jl       # 4 processos
julia --project=. test/mpirun.jl 4 test_stokes.jl
julia --project=. test/mpirun.jl 4 test_thermal3d.jl
julia --project=. test/mpirun.jl 4 test_stokes3d.jl
julia --project=. test/mpirun.jl 4 test_surface.jl
julia --project=. test/mpirun.jl 4 test_refined_mesh.jl
julia --project=. test/mpirun.jl 4 test_runge_kutta_4.jl
julia --project=. test/mpirun.jl 4 test_particle_control.jl native
```

Cada teste imprime `RESULT OK` ou `RESULT FAIL`. Eles verificam, entre outros: a ordem de convergência 2 da difusão e do Stokes, soluções estacionárias exatas nos nós (duas camadas de difusividade diferente, calor radiogênico, escoamento de Couette em duas camadas), o peso efetivo do FSSA, a migração de 243.000 partículas entre processos e o controle de partículas, sempre com 1 e 4 processos. `test_surface.jl` move a superfície 2D e 3D com uma velocidade prescrita e compara com a altura exata (erro de 30 m para um soerguimento de 3 km, vindo da interpolação no espaço, igual em 2D e 3D), e compara o perfil estacionário de um rio da FastScape, com soerguimento uniforme, com a solução discreta exata (erro relativo de 5e-15, na faixa 2D e na grade 3D). Em 3D, `test_thermal3d.jl` e `test_stokes3d.jl` também testam a fronteira periódica: uma onda transportada uma volta inteira no domínio (ordem 2, com os mesmos erros do teste 2D), o escoamento de Couette em duas camadas (erro de 1e-14) e um modo de deslizamento livre periódico em x (ordem 2), com 1, 3 e 4 processos. O magmatismo e a fronteira periódica do 3D foram comparados com o 2D em cenários extrudados em y: no rift com fusão desde o início, a fração de fusão e a depleção ficam a 1% do 2D e o volume extraído por unidade de comprimento em y é o mesmo (5,71e9 contra 5,72e9 m²); no caso de van Keken periódico, a velocidade fica a 2-3% do 2D (as partículas estão em posições diferentes), com a velocidade em x = 0 e x = Lx igual até 1e-16. `test_refined_mesh.jl` resolve o calor e o Stokes em malhas esticadas (espaçamento variando por um fator 3, ordem 2) e em malhas com zonas refinadas (duas camadas de difusividade e Couette exatos nos nós) e confere que todas as partículas ficam no elemento e no processo certos. O restart foi conferido recomeçando rodadas 2D (com magmatismo, com FastScape e numa malha refinada) e 3D no meio: com o mesmo número de processos, o resultado é igual ao da rodada sem restart dentro da diferença entre duas rodadas iguais; com 2, 3 e 4 processos a partir de um checkpoint de 4, o número de partículas ao fim é o mesmo.

![Duas camadas de difusividade diferente (exemplo `two_layers_with_variable_conductivity`): temperatura após 50 Myr contra a solução analítica estacionária; erro máximo de 0,87 °C.](figures/fig_two_layers.png)

## Comparações com o C++

| Caso | Comparação | Resultado |
|---|---|---|
| Rift viscoplástico (201 × 51) | 3 passos | velocidade 2,8e-8, temperatura 8e-12 |
| Slab com lei de potência (101 × 61) | 4 passos | velocidade 4,3e-7 |
| Rift com controle de partículas | 30 passos | velocidade 8e-7, deformação 1,4e-6 |
| Punch | passo 0 | velocidade 6,3e-4 (as iterações não convergem em nenhum dos dois códigos) |
| Campo de velocidade variável | 3 passos, inversão de `scale_bcv.txt` | velocidade 1,4e-6 |
| Cicatrização da deformação | 4 passos | velocidade 4e-6, deformação 2e-6 |
| Aquecimento por cisalhamento (`Xi_shear = 5`) | 4 passos | calor 1,6e-5 |
| Processos superficiais (4 modos) | 3 passos | superfície dentro de 0,12 m |
| Magmatismo, com e sem extração | 5 passos | fração de fusão 1,2e-5, mesmo volume extraído |
| `multi_velocity` e `basal_heat` | 4 passos | velocidade 9e-6, temperatura 2e-6 |
| `nondimensionalization` | 4 passos | velocidade 7e-5 (com as escalas) |
| 3D (41 × 5 × 11) | 3 passos | velocidade 1,2e-6, temperatura 2,2e-6 |

![Punch: módulo da velocidade do mandyocjll e diferença para o C++. A diferença fica nas faixas de cisalhamento, onde as iterações não lineares não convergem em nenhum dos códigos.](figures/fig_punch.png)

![Campo de velocidade variável: velocidade horizontal no topo em 4 passos, atravessando uma inversão de `scale_bcv.txt`. As curvas dos dois códigos se sobrepõem.](figures/fig_variable_velocity.png)

![Cicatrização da deformação e aquecimento por cisalhamento: campos do mandyocjll e diferença relativa para o C++ após 4 passos.](figures/fig_healing_shear.png)

![Processos superficiais: mudança da superfície após 3 passos nos quatro modos. Nos modos `diffusion` e `sedimentation_only` a mudança é pequena e o C++ só a escreve com resolução de 0,1 m (6 algarismos em 40 km), daí os degraus; nos modos de sedimentação as curvas se sobrepõem.](figures/fig_surface_processes.png)

A FastScape não existe no C++, então sua validação é feita contra soluções exatas. Com soerguimento uniforme e um único nível de base, o perfil estacionário de um rio com $n = 1$ é exato na forma discreta: $h_i - h_0 = \sum_{j \le i} (U/K_f)\, \Delta x\, A_j^{-m}$, com $A_j$ a área a montante. A FastScape acoplada reproduz esse perfil com erro relativo de $10^{-15}$, tanto na faixa 2D quanto na grade 3D. No rift do exemplo `continental_rift_with_surface_processes` (malha de 10 km, 20 Myr, 4 processos), a FastScape erode os ombros e preenche a bacia, e o relevo fica muito menor que sem processos. A difusão com o `sp_d_c = 1 m²/s` do exemplo aplaina tudo. Com os 6.401 pontos de superfície que o tapIOca escreve (`surface_particles_per_element = 40`), a rodada com FastScape levou 663 s, contra 402 s sem processos. A difusão explícita do Mandyoc precisou de 2 pontos por elemento: com 40, ela exige cerca de $2 \times 10^7$ subpassos por passo de tempo.

![Acima: perfil estacionário de um rio da FastScape (soerguimento de 1 mm/ano, $K_f = 2 \times 10^{-5}$, $m = 0{,}4$, largura de 20 km) contra a solução discreta exata (`test/test_surface.jl`). Abaixo: superfície do rift de `continental_rift_with_surface_processes` (malha de 10 km) de 0 a 20 Myr sem processos superficiais, com difusão (`sp_d_c = 1 m²/s`) e com a FastScape (com transporte marinho).](figures/fig_fastscape.png)

![Magmatismo: fração de fusão, extrusão (nos dois códigos em x = 0, bug 25) e a queda do incremento de fusão com o número de iterações não lineares (bug 22).](figures/fig_magmatism.png)

![O critério de Uzawa e a adimensionalização: divergente relativo da velocidade e velocidade vertical a 100 km de profundidade. Com `denok = 1e-5` em SI, o C++ para o Uzawa sem impor a incompressibilidade (bug 28); com o `denok` equivalente, o C++ dimensional, o C++ adimensional e o mandyocjll coincidem.](figures/fig_denok_nondimensional.png)

![3D: temperatura e velocidade vertical numa seção do modelo 3D e a diferença para o C++, após 3 passos.](figures/fig_3d.png)

## Independência da partição

Em todas as comparações, o mandyocjll foi rodado também com 4 processos. Os resultados coincidem com os de 1 processo até a precisão do solver (diferenças de 1e-7 a 1e-9), inclusive com adição e remoção de partículas, processos superficiais e extração de magma. No C++, a criação das partículas, os sorteios da adição de partículas, a remoção e a superfície dependem do número de processos.

# Diferenças em relação ao C++

O documento `docs/bugs_mandyoc_cpp/bugs_mandyoc_cpp.pdf` lista 31 problemas do C++, cada um com o local no código, a evidência, uma sugestão de correção e o que o mandyocjll faz. Os mais relevantes para quem usa o código são:

| Item | Problema no C++ | No mandyocjll |
|---|---|---|
| 7, 29 | o peso do FSSA não é o nominal; em 3D, o termo não tem efeito | forma consistente; `fssa_legacy = True` reproduz o C++ |
| 15 | a remoção de partículas depende da ordem no processo | desempate pela posição |
| 18 a 21 | a superfície dividida entre processos perde e duplica pontos | superfície replicada |
| 22 | o calor latente usa só o último incremento das iterações | repete o C++ (documentado) |
| 23 | o calor latente ignora `magmatism_dS` | usa o parâmetro |
| 25 | sem fusão na última chamada, o magma vai para x = 0 | repete o C++, com desempate determinístico |
| 26 | `calc_magmatic_extraction` não retorna valor (para no macOS) | não se aplica |
| 27 | o modo adimensional mistura unidades no tempo | resolve em SI |
| 28 | `denok` é absoluto e depende das unidades | converte no modo adimensional e avisa |
| 31 | a pressão do topo é somada em precisão simples | precisão dupla |

Além disso, algumas opções foram mantidas exatamente como no C++ para que as comparações fossem possíveis (`cpp_order`, `fssa_legacy`, a fusão em precisão simples). Quando o C++ for corrigido, elas podem ser revistas.

# Guia para desenvolvedores

## Convenções

- Nomes descritivos, com o nome do Mandyoc no comentário (`docs/rename_table.csv`, que também registra cada nome novo).
- Comentários e mensagens em inglês.
- Uma opção de `param.txt` que muda o resultado e não foi portada deve interromper a rodada (`check_unsupported` em `src/main.jl`), nunca ser ignorada em silêncio.
- Um bug do C++ é corrigido no Julia, documentado em `docs/bugs_mandyoc_cpp/bugs_mandyoc_cpp.md` (refaça o PDF com `python3 docs/bugs_mandyoc_cpp/build_pdf.py`) e, quando útil, reproduzível com uma opção.
- O resultado não pode depender do número de processos.

## Roteiro para uma mudança

1. Leia a parte equivalente do C++ e procure os problemas dela (o documento de bugs é o lugar para anotá-los).
2. Implemente no Julia, no arquivo da seção 4.1. Um parâmetro novo entra em `ModelParameters` (`src/parameters.jl`), em `ModelParameters(d)` (`src/reader.jl`), em `docs/parameters.md` e em `docs/rename_table.csv`.
3. Escreva ou estenda um teste em `test/` com solução conhecida, se houver.
4. Compare com o C++ nas mesmas entradas, com 1 processo, `particles_perturb_factor = 0`, `random_initial_strain = 0` e `fssa_legacy = True`. Diferenças acima de 1e-5 merecem investigação.
5. Rode com 4 processos: o resultado deve ser o mesmo.
6. Rode os testes (seção 7.1), `make image` e atualize `docs/validation.md`.

## Comparar com o C++

O C++ escreve um arquivo de texto por variável e passo (`temperature_3.txt`), com 2 linhas de cabeçalho e um valor por linha, na mesma ordem dos nós do zarr (x mais rápido). Uma comparação típica em Python:

```python
import numpy as np, pandas as pd, xarray as xr
asc = lambda f: pd.read_csv(f, header=None, skiprows=2, comment="P")[0].to_numpy(float)
a = xr.open_zarr("jl/temperature.zarr").temperature[3].to_numpy().ravel()
b = asc("cpp/temperature_3.txt")
print(np.linalg.norm(a - b) / np.linalg.norm(b))
```

O C++ deve ser compilado numa cópia temporária, sem alterar os repositórios do Mandyoc, e rodado com `OMP_NUM_THREADS=1`.

## Armadilhas conhecidas

- **Imagem desatualizada**: depois de mudar `src/`, o `bin/mandyocjll` roda sem a imagem e avisa; rode `make image`.
- **Threads do BLAS**: sem `OMP_NUM_THREADS=1`, uma rodada com vários processos fica muito mais lenta.
- **Docstrings**: em Julia, duas docstrings seguidas antes de uma função fazem o carregamento falhar (`cannot document the following expression`).
- **`denok`**: em SI, valores acima de 1e-10 deixam a velocidade compressível (bug 28); o mandyocjll avisa.
- **Arquivos CRLF**: `docs/rename_table.csv` usa fim de linha CRLF; edite preservando-o.
- **Hypatia**: o código é editado no Mac e chega ao Hypatia só por `git pull`, seguido de `make`.

# O gargalo do Stokes em 3D

Este capítulo repete a seção sobre o gargalo do relatório de desempenho (`docs/desempenho/desempenho_cpp_julia.md`), que traz também os outros benchmarks. Esta parte é para discutir com o Victor: os rifts 3D do tapIOca, na malha D, não cabem no tempo de máquina do Hypatia, nem no Julia nem no C++. O motivo é o custo do Stokes, e não um erro do mandyocjll.

## O que foi observado

Os quatro testes `rft3d_*_test50` (malha D: 201 × 31 × 61 nós, 1600 × 600 × 300 km, $\Delta x$ = 8 km, $\Delta y$ = 20 km, $\Delta z$ = 5 km; 48 processos, GMRES + GAMG, reologia 19, `initial_dynamic_range = True`, `Xi_min = 1e-5`, `dt_max` = 10 kyr) não terminaram o passo 0 em 12 h com o `denok = 1e-14` do tapIOca, nem em 2 h com `denok = 2.5e-7`. O `rft3d_SA_D`, com a mesma malha e `denok = 1e-14`, levou 27,9 h no passo 0 (13 iterações não lineares) e de 3 a 4 h em cada passo seguinte (4 a 7 iterações não lineares). Uma rodada de 40 Myr tem cerca de 4000 passos.

Para separar o custo, o `rft3d_D_test50` foi rodado por 1 h no mandyocjll (com a opção `-uzawa_monitor`, que imprime o resíduo de cada iteração de Uzawa) e no Mandyoc C++ (`main`, `956af67`), com as mesmas entradas, `denok = 2.5e-7` e o mesmo solver de velocidade (`-veloc_ksp_type gmres -veloc_pc_type gamg`). As entradas e as saídas estão em `/scratch/jpmacedo/cenarios/rft3d_D_test50/FD_uzawa.out` e `rft3d_D_cpp_diag/FD_cpp.out`.

Tabela: Passo 0 do `rft3d_D_test50` na primeira hora. Cada linha é uma etapa, e os números separados por vírgula são as suas iterações não lineares. O `initial_dynamic_range` começa com a viscosidade constante e abre o intervalo uma ordem de grandeza para cada lado a cada etapa, até $10^{18}$–$10^{25}$ Pa s; a cada etapa as iterações não lineares recomeçam.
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
3. **Iterações de Uzawa por iteração não linear** (7 a 76): dependem do `denok` e do precondicionador da pressão. Em 3D, o `denok` do tapIOca (1e-14) precisa ser escalado por $\Delta z^2$ (seção "A tolerância do Uzawa em 3D" do relatório de desempenho, `docs/desempenho/desempenho_cpp_julia.md`); com 2.5e-7 ficam as contagens da tabela acima.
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
- **Comparação com o C++**: as rodadas deixam de reproduzir o C++ iteração por iteração (como na tabela acima). O Uzawa deve continuar disponível, e o padrão, para as comparações e para os cenários antigos; o solver acoplado entra como opção.
- **Elemento Q1-P0**: não satisfaz a condição inf-sup, e a constante dela cai com o refinamento. O Uzawa convive com isso; o precondicionador de Schur também, mas o número de iterações externas tende a crescer com a malha. Não muda a solução, só o custo, e vale para os dois métodos.
- **Condições de contorno**: as linhas de velocidade prescrita de $K$ já são linhas da identidade; as mesmas linhas de $G$ precisam ser zeradas (hoje o Uzawa aplica a máscara depois de cada produto).
- **Pressão constante**: com velocidade normal prescrita em todas as bordas a pressão é definida a menos de uma constante. É preciso informar ao solver esse espaço nulo; o ajuste da pressão que já existe (pressão média nula no topo) continua depois da solução.
- **FSSA**: deixa $K$ não simétrica, o que o FGMRES aceita; o precondicionador de Schur não depende disso.
- **Memória**: com `MatNest` os blocos existentes são usados sem cópia; o custo extra é o de uns poucos vetores do Krylov externo.
- **Iterações não lineares**: o método de Picard e o critério `Xi_min` não mudam; só o solver linear dentro de cada iteração.

### Estratégia de implementação

1. **Sem código, 1 dia**: testar as opções do GAMG e a tolerância interna (`rtol` de 1e-5 a 1e-7) no `rft3d_D_test50` por 1 h, comparando com a tabela acima. Já indica quanto se ganha no fator 4.
2. **Modos de corpo rígido no GAMG**: implementar em 2D e 3D, testar no `model2` (malhas S, M e L do teste de solvers do relatório de desempenho) e no `rft3d_D`. Não muda a solução, só o número de iterações; pode ir para a `main` logo.
3. **Solver acoplado em 2D**, atrás de uma opção (por exemplo `-stokes_solver coupled`): definir os índices da pressão (um por elemento, hoje guardados na componente 0 do vetor da velocidade), montar o operador em blocos com `MatNest` a partir de $K$ e $G$, configurar o `PCFIELDSPLIT` com o precondicionador de Schur dado pelo `uzawa_preconditioner` e o espaço nulo da pressão. Validar contra o Uzawa nos testes existentes (`test/compare_cpp_stokes.jl`, anel, benchmark de Hernlund e Tackley): velocidade e pressão iguais dentro da tolerância.
4. **Solver acoplado em 3D**: o mesmo, com o `stokes3d.jl`; validar no `model2` e medir no `rft3d_D` (passo 0 e 10 passos), com a mesma tabela de tempos.
5. **Decidir**: se o ganho for grande, documentar e usar a opção nos rifts 3D; o Uzawa continua o padrão.

Os passos 1 e 2 cabem em poucos dias e podem bastar para alguns cenários; os passos 3 e 4 são algumas semanas de desenvolvimento e validação. Mesmo com um ganho de 10 vezes, os 4000 passos de 40 Myr na malha D ficam entre 4 e 8 dias, ou seja, o `dt_max` (fator 1) também precisa entrar na discussão.

## Para discutir com o Victor

- O `dt_max` de 10 kyr nos rifts 3D: dá para usar 20 a 50 kyr (com e sem FastScape)?
- Vale o trabalho do solver acoplado (passos 3 e 4), ou basta o GAMG ajustado com os modos de corpo rígido (passos 1 e 2) e uma malha ou um tempo menores?
- O `initial_dynamic_range` gasta horas no passo 0 em 3D (seis etapas de contraste). É necessário nesses cenários, ou a solução inicial pode partir de um contraste menor?
- O `denok` dos cenários 3D do tapIOca passa a ser escalado por $\Delta z^2$.

# Pendências

- **Stokes em 3D**: os rifts 3D do tapIOca na malha D são lentos demais (capítulo "O gargalo do Stokes em 3D"): modos de corpo rígido no GAMG e um solver de Stokes acoplado.
- **RK4**: comparar com o Runge-Kutta corrigido do C++ (teste em andamento no Hypatia).
- `T_initial` diferente de 0 e 1 (use `temperature_from_ascii`).
- **Malha refinada**: os *snapshots* e o vídeo do `post_processing` usam `imshow` e saem distorcidos; o passo de tempo usa o menor elemento em todo o domínio.
- **3D**: duas rodadas 3D iguais não se repetem bit a bit (ordem das partículas depois da migração).
- **3D**: uma validação longa de um cenário 3D completo.
- **FastScape**: $K_f$ e $K_d$ por litologia da superfície (hoje são uniformes) e a estratigrafia da FastScape (`FastScape_Strati`).
- **Validação longa**: comparar um cenário completo com fusão natural (por exemplo, os casos `Ho35S1` de `tests_rft`) ao longo de dezenas de Myr, e o caso de referência `continental_rift_with_magmatism` dos testes do Mandyoc.
