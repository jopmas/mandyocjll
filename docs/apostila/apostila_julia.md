---
title: "Julia para quem vem do Python"
subtitle: "O básico da linguagem para ler e escrever o mandyocjll e os scripts do grupo"
author: "Apostila do laboratório"
date: "26 de novembro de 2026"
---

<!-- Versão em Markdown de apostila_julia.tex, a fonte do PDF: mantenha as duas em dia. -->

# Introdução

## Por que Julia

Julia é uma linguagem dinâmica, como o Python, mas compilada na hora (*just-in-time*): um laço escrito em Julia roda tão rápido quanto em C ou Fortran, sem precisar vetorizar o código nem escrever partes em outra linguagem. Por isso o mandyocjll, o porte do Mandyoc, é escrito em Julia, assim como os scripts que convertem as saídas em NetCDF (`meshes2netcdf.jl`).

Quem sabe Python lê Julia sem muito esforço. As diferenças que mais confundem no começo são:

- os índices começam em **1**, e não em 0;
- os blocos terminam com `end`, e a indentação não tem significado;
- as operações elemento a elemento levam um ponto: `a .* b`, `sin.(x)`;
- não há classes: há `struct`s (só dados) e funções, escolhidas pelo tipo dos argumentos (*multiple dispatch*);
- a primeira chamada de uma função é lenta, porque é quando ela é compilada.

Esta apostila cobre o básico, sempre comparando com o Python. Os exemplos foram testados com Julia 1.12. A documentação oficial ([docs.julialang.org](https://docs.julialang.org)) tem uma página só com as diferenças para o Python, *Noteworthy differences from other languages*, que vale a leitura.

## Instalação

A forma recomendada é o `juliaup`, que instala e atualiza as versões de Julia:

```bash
curl -fsSL https://install.julialang.org | sh    # macOS e Linux
juliaup add release                              # instala a versão estável
julia --version
```

No Hypatia, Julia já está instalado para o mandyocjll (veja a apostila do mandyocjll, capítulo 5).

## O REPL

O comando `julia` abre o REPL, o equivalente ao `ipython`. Ele tem modos, escolhidos pela primeira tecla da linha:

| **Tecla** | **Modo** |
|---|---|
| `]` | gerenciador de pacotes: `add CSV`, `status`, `update`, `activate .` |
| `?` | ajuda: `?sum` mostra a documentação de `sum` |
| `;` | shell: `;ls` roda `ls` |
| Backspace | volta ao modo Julia |

No REPL, `ans` é o último resultado, a seta para cima busca no histórico e Tab completa nomes. Um ponto e vírgula no fim da linha esconde o resultado, como no IPython.

Para rodar um script: `julia script.jl`, ou, dentro do REPL, `include("script.jl")`. Os argumentos da linha de comando ficam em `ARGS` (o `sys.argv[1:]` do Python).

## Pacotes e ambientes

Cada projeto tem um ambiente, descrito por dois arquivos: `Project.toml` (os pacotes que o projeto usa, como um `requirements.txt`) e `Manifest.toml` (as versões exatas de tudo, como um *lock file*). O mandyocjll tem os dois na raiz.

```bash
julia --project=.          # abre o REPL no ambiente da pasta atual
```

```julia
using Pkg
Pkg.activate(".")          # o mesmo que ] activate .
Pkg.instantiate()          # instala as versões do Manifest.toml
Pkg.add("NCDatasets")      # o mesmo que ] add NCDatasets
```

Um pacote é carregado com `using`, que traz para o escopo os nomes que o pacote exporta, ou com `import`, que só traz o nome do pacote:

```julia
using Statistics           # como "from statistics import *": mean, std, median...
import LinearAlgebra       # como "import numpy.linalg": LinearAlgebra.norm
using LinearAlgebra: norm  # como "from numpy.linalg import norm"
```

Fora de um ambiente de projeto, os pacotes vão para o ambiente global (`~/.julia/environments/v1.12`). Os pacotes do mandyocjll não precisam ser instalados à mão: o `make` faz isso.

**Dica:** o pacote `Revise` recarrega o código alterado sem reiniciar o REPL, o que evita pagar de novo o tempo de compilação. Coloque `using Revise` antes de carregar o seu código.

# O básico

## Variáveis e tipos

```julia
n = 10                     # Int64
x = 2.5                    # Float64
z = 1 + 2im                # Complex{Int64}
s = "texto"                # String
c = 'a'                    # Char: aspas simples são um caractere, não uma string
ok = true                  # Bool: true e false, em minúsculas
nada = nothing             # o None do Python

typeof(x)                  # Float64
x isa Float64              # true, como isinstance(x, float)
```

Os nomes podem ter Unicode: no REPL, `\alpha` seguido de Tab vira `α`. O código do mandyocjll usa nomes em ASCII, mas fórmulas como `Δt` e `ρ` são comuns em pacotes científicos.

## Números

| **Python** | **Julia** | **Observação** |
|---|---|---|
| `2 ** 3` | `2 ^ 3` | `**` não existe |
| `7 // 2` | `7 ÷ 2` ou `div(7, 2)` | divisão inteira |
| `7 / 2` | `7 / 2` | sempre `Float64`: 3.5 |
| `7 % 2` | `7 % 2` ou `mod(7, 2)` | `%` é o resto; `mod` difere com negativos |
| `1e-5` | `1e-5` |  |
| `float("inf")` | `Inf` | também `NaN`, `pi` (ou `π`) |
| `int(x)` | `round(Int, x)` | `Int(2.5)` dá erro: não é inteiro |
| `float(n)` | `float(n)` ou `Float64(n)` |  |
| `abs, min, max` | `abs, min, max` | `min` de um vetor é `minimum` |

Os inteiros têm 64 bits e **transbordam** em silêncio: `2^64` dá 0. Para números grandes use `big(2)^64` ou um `Float64`. Um número pode ser multiplicado por uma variável sem o asterisco: `2x` é `2 * x`.

## Strings e impressão

```julia
nome = "Mandyoc"
passo = 42
println("rodada $nome, passo $passo")          # interpolação, como f"{nome}"
println("tempo = $(passo * 0.5) Myr")           # expressão dentro de $( )
s = "a" * "b"                                   # concatenação com *, não com +
length("abc")                                   # 3
uppercase("abc"), split("a,b,c", ","), strip("  x  ")
occursin("and", nome)                           # true, como "and" in nome
startswith("temperature_3.txt", "temp")         # true

using Printf
@printf("%.3e  %5d\n", 1.234e-5, 7)            # formatação no estilo C
s = @sprintf("%06.2f", pi)                      # "003.14"
```

`print` não pula linha e `println` pula. Strings de várias linhas usam três aspas, como no Python. O `$` dentro de uma string é sempre interpolação: para um cifrão literal, escreva `$`.

# Condicionais e laços

## Condicionais

```julia
T = 1400.0
if T > 1350
    println("acima da LAB")
elseif T > 550
    println("litosfera quente")
else
    println("litosfera fria")
end

fase = T > 1350 ? "astenosfera" : "litosfera"   # operador ternário
```

A condição precisa ser um `Bool`: `if 1` ou `if []` dão erro, ao contrário do Python. Os operadores lógicos são `&&`, `||` e `!` (e não `and`, `or`, `not`). Como eles param no primeiro resultado que decide, são usados como um `if` curto:

```julia
x = -1.0
x < 0 && println("negativo")            # imprime só se x < 0
x >= 0 || println("ainda negativo")     # imprime só se x >= 0 for falso
```

Comparações podem ser encadeadas, como no Python: `0 < x < 1`. A igualdade é `==`; `===` verifica se dois objetos são o mesmo (o `is` do Python). Para números de ponto flutuante, use `isapprox(a, b)` ou `a ≈ b`.

## Laços

```julia
for i in 1:5                 # 1, 2, 3, 4, 5: o fim está incluído!
    println(i)
end

for i in 0:2:10              # início:passo:fim -> 0, 2, 4, 6, 8, 10
    print(i, " ")
end
println()

for i in 10:-1:1             # contagem regressiva
end

function conta_ate(n)
    k = 0
    while k < n
        k += 1
    end
    return k
end
conta_ate(3)                 # 3
```

**Atenção**: `1:5` inclui o 5, enquanto `range(1, 5)` do Python para no 4. O equivalente de `range(n)` é `0:n-1`, mas como os índices começam em 1, o laço sobre um vetor é `for i in 1:n`, ou melhor, `for i in eachindex(v)`.

```julia
v = [10, 20, 30]
for x in v                          # sobre os elementos
    println(x)
end
for (i, x) in enumerate(v)          # i começa em 1
    println(i, " => ", x)
end
for (a, b) in zip(v, ["a", "b", "c"])
    println(a, b)
end
for i in 1:3, j in 1:2              # dois laços aninhados numa linha
    println((i, j))
end
```

`break` e `continue` funcionam como no Python. Não há `for ... else`.

**Escopo**: num script (escopo global), um laço que muda uma variável criada fora dele, como o `k` acima, dá o erro `UndefVarError: k not defined in local scope`. No REPL e dentro de funções isso não acontece. É mais um motivo para pôr o código em funções (capítulo 9); num script, a alternativa é escrever `global k += 1` dentro do laço.

## Compreensões e geradores

```julia
quadrados = [i^2 for i in 1:5]                  # [1, 4, 9, 16, 25]
pares = [i for i in 1:10 if iseven(i)]          # [2, 4, 6, 8, 10]
tabela = [i * j for i in 1:3, j in 1:4]         # matriz 3x4!
total = sum(i^2 for i in 1:5)                   # gerador, sem criar o vetor
```

Uma compreensão com dois `for` separados por vírgula cria uma **matriz**, não uma lista achatada.

# Funções

## Definição

```julia
function area_retangulo(largura, altura)
    return largura * altura
end

area_circulo(r) = pi * r^2          # forma curta, numa linha

function divide(a, b)
    q = a ÷ b
    r = a % b
    q, r                            # sem return: devolve a última expressão
end
q, r = divide(17, 5)                # devolve uma tupla, como no Python
```

## Argumentos

Os argumentos com nome (*keyword*) vêm depois de um ponto e vírgula, na definição:

```julia
function perfil(z; T_topo=0.0, T_base=1350.0, espessura=120e3)
    return T_topo + (T_base - T_topo) * z / espessura
end

perfil(60e3)                         # 675.0
perfil(60e3; T_base=1300.0)          # na chamada, o ; é opcional
perfil(60e3, T_base=1300.0)

media(xs...) = sum(xs) / length(xs)  # número variável de argumentos (*args)
media(1, 2, 3)
v = [1, 2, 3]
media(v...)                          # "desempacota" o vetor, como *v
```

## Funções anônimas e blocos do

```julia
dobro = x -> 2x                      # lambda x: 2*x
map(x -> x^2, [1, 2, 3])             # [1, 4, 9]
filter(iseven, 1:10)                 # [2, 4, 6, 8, 10]
```

Quando o primeiro argumento de uma função é outra função, ela pode ser escrita como um bloco `do` depois da chamada. É muito usado para arquivos, como o `with` do Python:

```julia
open("saida.txt", "w") do io         # fecha o arquivo no fim, como "with open(...)"
    println(io, "linha 1")
end

map([1, 2, 3]) do x                  # o mesmo que map(x -> x + 1, [1, 2, 3])
    x + 1
end
```

O mandyocjll usa esse padrão para os vetores do PETSc: `PETSc.with_local_array!(vec) do a ... end`.

## Funções que modificam os argumentos

Por convenção, uma função cujo nome termina em `!` modifica um dos argumentos (em geral, o primeiro):

```julia
v = [3, 1, 2]
sort(v)                  # devolve um vetor novo; v não muda
sort!(v)                 # ordena o próprio v
push!(v, 4)              # acrescenta (o append do Python)

function zera_negativos!(a)
    for i in eachindex(a)
        a[i] < 0 && (a[i] = 0)
    end
    return a
end
```

Os arrays são passados por referência, como no Python: uma função pode mudar o conteúdo deles. O `!` só avisa quem lê o código. No mandyocjll, `uzawa!`, `assemble_lhs!` e afins escrevem nos vetores e matrizes que recebem.

## Tipos nos argumentos e multiple dispatch

Os tipos nos argumentos são opcionais. Quando aparecem, servem para escolher qual **método** da função será chamado:

```julia
descreve(x::Integer) = "inteiro $x"
descreve(x::AbstractFloat) = "real $x"
descreve(x::AbstractString) = "texto \"$x\""
descreve(x) = "outra coisa"                  # vale para qualquer tipo

descreve(3), descreve(3.0), descreve("3"), descreve([3])
methods(descreve)                            # lista os 4 métodos
```

Isso é o *multiple dispatch*: Julia escolhe o método pelo tipo de **todos** os argumentos, não só do primeiro (como `self` no Python). É o que substitui os métodos das classes (capítulo 5). Colocar tipos nos argumentos **não** deixa o código mais rápido: Julia compila uma versão para cada combinação de tipos de qualquer forma.

# Structs no lugar de classes

## Structs

Julia não tem classes. Os dados ficam em `struct`s, e o comportamento, em funções que recebem a struct:

```julia
struct Camada                   # imutável: os campos não mudam depois de criada
    nome::String
    densidade::Float64          # kg/m3
    espessura::Float64          # m
end

crosta = Camada("crosta superior", 2700.0, 20e3)
crosta.densidade                # 2700.0
# crosta.densidade = 2800.0     # erro: a struct é imutável

pressao_base(c::Camada; g=10.0) = c.densidade * g * c.espessura
pressao_base(crosta)            # 5.4e8
```

O equivalente em Python seria uma classe com `__init__` e um método `pressao_base(self)`. Em Julia, `crosta.pressao_base()` vira `pressao_base(crosta)`.

Uma struct imutável pode conter um array, e o **conteúdo** do array pode mudar; só não se pode trocar o array por outro. Para mudar os campos, use `mutable struct`:

```julia
mutable struct Relogio
    tempo::Float64
    passo::Int
end

function avanca!(r::Relogio, dt)
    r.tempo += dt
    r.passo += 1
    return r
end

r = Relogio(0.0, 0)
avanca!(r, 0.5)
r.tempo, r.passo                # (0.5, 1)
```

No mandyocjll, `ModelParameters` é imutável (as opções não mudam durante a rodada) e o `Model`, que guarda o tempo e o passo, é mutável.

## Construtores e valores padrão

O construtor padrão recebe os campos na ordem. Outros construtores são só funções com o nome do tipo. A macro `Base.@kwdef` cria um construtor com argumentos por nome e valores padrão, o que lembra um `dataclass`:

```julia
Base.@kwdef struct Opcoes
    dt_max::Float64 = 1e5
    passos::Int = 1000
    solver::String = "direct"
end

Opcoes()                         # todos os padrões
o = Opcoes(passos=50)            # muda só um campo

Camada(nome::String) = Camada(nome, 3300.0, 0.0)    # outro construtor
Camada("manto")
```

## Tipos abstratos e herança

Não há herança de campos. Um tipo abstrato só agrupa tipos concretos, para que funções possam valer para todos eles:

```julia
abstract type Reologia end

struct Linear <: Reologia
    viscosidade::Float64
end

struct LeiDePotencia <: Reologia
    A::Float64
    n::Float64
end

viscosidade(r::Linear, taxa) = r.viscosidade
viscosidade(r::LeiDePotencia, taxa) = r.A^(-1 / r.n) * taxa^((1 - r.n) / r.n) / 2

reologias = [Linear(1e21), LeiDePotencia(2.4e-16, 3.5)]
[viscosidade(r, 1e-15) for r in reologias]
```

`<:` quer dizer "é subtipo de". A função `viscosidade` tem um método para cada reologia, e o laço chama o certo para cada elemento: é o polimorfismo das classes, feito com *dispatch*.

## Como uma struct aparece

Para mudar o que o REPL mostra (o `__repr__` do Python), defina um método de `Base.show`:

```julia
Base.show(io::IO, c::Camada) = print(io, "Camada($(c.nome), $(c.espessura / 1e3) km)")
crosta                           # Camada(crosta superior, 20.0 km)
```

# Arrays

## Criação

Os arrays de Julia fazem parte da linguagem: não é preciso um pacote como o NumPy.

```julia
v = [1.0, 2.0, 3.0]              # Vector{Float64}: um vetor (coluna)
M = [1 2 3; 4 5 6]               # Matrix{Int64} 2x3: espaços separam colunas, ; linhas
linha = [1 2 3]                  # matriz 1x3, diferente do vetor [1, 2, 3]

zeros(3)                         # np.zeros(3)
zeros(2, 3)                      # np.zeros((2, 3))
ones(Int, 4)                     # np.ones(4, dtype=int)
fill(1350.0, 5)                  # np.full(5, 1350.0)
rand(3, 3)                       # np.random.rand(3, 3)
x = range(0, 100e3, length=11)   # np.linspace(0, 100e3, 11)
collect(0:0.5:2)                 # np.arange(0, 2.5, 0.5), com o fim incluído
similar(M)                       # np.empty_like(M)
Float64[]                        # vetor vazio de Float64
```

`range` não cria o vetor: guarda só o início, o passo e o fim. Use `collect` quando precisar do vetor de fato.

## Tamanho e indexação

```julia
A = reshape(1:12, 3, 4)          # matriz 3x4
size(A)                          # (3, 4), como A.shape
size(A, 1)                       # 3 linhas
length(A)                        # 12, como A.size
ndims(A)                         # 2

A[1, 1]                          # primeiro elemento: os índices começam em 1
A[end, end]                      # último: end no lugar de -1
A[end-1, 1]                      # penúltima linha
A[2, :]                          # segunda linha (um vetor)
A[:, 2]                          # segunda coluna
A[1:2, 2:3]                      # submatriz: o fim está incluído
A[A .> 6]                        # máscara booleana
findall(>(6), A[:, 3])           # índices dos elementos > 6, como np.where
```

## Ordem na memória

Julia guarda as matrizes por **colunas** (como o Fortran), enquanto o NumPy usa linhas (como o C). Dois efeitos práticos:

- `reshape` preenche coluna por coluna: `reshape(1:6, 2, 3)` é `[1 3 5; 2 4 6]`;
- nos laços aninhados, o índice mais rápido deve ser o **primeiro**: `for j in 1:ny, i in 1:nx` percorre `A[i, j]` na ordem da memória (o `for` de dentro é o último da lista).

É por isso que um arquivo do Mandyoc, com x variando mais rápido, cabe direto numa matriz `(nx, nz)` em Julia, e precisa de `.T` ou `order="F"` no NumPy.

## Cópias e views

Ao contrário do NumPy, uma fatia `A[1:2, :]` **copia** os dados. Para ter uma view, que compartilha a memória, use `view` ou a macro `@views`:

```julia
A = zeros(3, 3)
b = A[1, :]                      # cópia
b[1] = 99                        # não muda A
c = view(A, 1, :)                # view
c[1] = 99                        # muda A[1, 1]
@views s = sum(A[:, 1])          # as fatias da linha viram views

B = A                            # mesmo objeto, como no Python
C = copy(A)                      # cópia rasa; deepcopy para estruturas aninhadas
```

## Operações elemento a elemento (broadcasting)

No NumPy, `a * b` já é elemento a elemento. Em Julia, `*` entre matrizes é o produto matricial, e as operações elemento a elemento levam um ponto:

```julia
a = [1.0, 2.0, 3.0]
b = [4.0, 5.0, 6.0]
a .* b                           # [4, 10, 18]
a .^ 2                           # [1, 4, 9]
a .+ 1                           # soma um escalar a todos
sin.(a)                          # qualquer função com um ponto: np.sin(a)
max.(a, 2.0)                     # np.maximum(a, 2.0)
@. a * b + sin(a)                # @. põe o ponto em tudo da expressão
a .= 0                           # escreve dentro de a, sem criar outro vetor

M = [1 2; 3 4]
M * M                            # produto matricial (o @ do NumPy)
M .* M                           # elemento a elemento
M'                               # transposta (conjugada), como M.T
M \ [1, 2]                       # resolve o sistema M x = [1, 2]
```

O ponto também funciona entre um vetor coluna e uma linha, como o broadcasting do NumPy: `[1, 2, 3] .+ [10 20]` é uma matriz 3x2.

**Desempenho**: os laços em Julia são rápidos, então não é preciso vetorizar tudo. Use a forma mais clara: um laço, ou uma expressão com pontos.

## Funções úteis

| **NumPy** | **Julia** |
|---|---|
| `a.sum(axis=0)` | `sum(a, dims=1)` (mantém a dimensão: use `vec` para tirá-la) |
| `a.mean(), a.std()` | `mean(a), std(a)` (`using Statistics`) |
| `a.min(), a.max()` | `minimum(a), maximum(a)`; `extrema(a)` dá os dois |
| `a.argmax()` | `argmax(a)`, ou `findmax(a)` para valor e índice |
| `np.concatenate([a, b])` | `vcat(a, b)` ou `[a; b]` |
| `np.hstack, np.vstack` | `hcat(a, b)`, `vcat(a, b)` |
| `a.ravel(order="F")` | `vec(a)` |
| `a.T` | `permutedims(a)` (ou `a'` para números reais) |
| `np.sort, np.argsort` | `sort`, `sortperm` |
| `np.unique` | `unique` |
| `np.isnan(a).any()` | `any(isnan, a)` |
| `np.interp(x, xp, fp)` | não há na base: pacote `Interpolations` ou um laço |
| `a.append(x)` (lista) | `push!(a, x)`; `append!(a, b)` para vários |
| `len(a)` | `length(a)` |

## Tipos dos arrays

O tipo de um array diz o tipo dos elementos e o número de dimensões: `Vector{Float64}` é `Array{Float64, 1}`, e `Matrix{Int}` é `Array{Int, 2}`. Um vetor de inteiros não aceita um real que não seja inteiro:

```julia
v = [1, 2, 3]
# v[1] = 1.5                     # erro: InexactError, v é Vector{Int64}
v = Float64[1, 2, 3]             # ou [1.0, 2, 3]: o tipo é promovido
w = Any[1, "a", 2.0]             # aceita tudo, como uma lista do Python (é lento)
```

## Arrays com outros índices

O pacote `OffsetArrays` cria arrays cujos índices não começam em 1. O mandyocjll o usa para indexar os vetores locais do PETSc pelos índices globais da malha, começando em 0 como no C:

```julia
using OffsetArrays
T = OffsetArray(zeros(4, 3), 0:3, 0:2)    # índices de 0 a 3 e de 0 a 2
T[0, 0] = 1350.0
axes(T)                                   # os intervalos de índices
for i in axes(T, 1)                       # use axes ou eachindex, nunca 1:size(T, 1)
end
```

# Outras estruturas

## Tuplas, NamedTuples e símbolos

```julia
t = (1, "a", 2.0)                 # tupla: imutável
t[1]                              # 1
nt = (nx=101, nz=51, Lx=1e6)      # NamedTuple: tupla com nomes
nt.nx                             # 101
(; nx, nz) = nt                   # desempacota pelos nomes

s = :temperature                  # Symbol: um nome, usado como chave ou opção
String(s), Symbol("density")
```

## Dicionários e conjuntos

```julia
d = Dict("nx" => 101, "nz" => 51)
d["Lx"] = 1_000_000               # _ separa os dígitos
haskey(d, "nx")                   # "nx" in d
get(d, "dt", 0)                   # d.get("dt", 0)
for (k, v) in d
    println(k, " = ", v)
end
keys(d), values(d)
delete!(d, "Lx")

S = Set([1, 2, 2, 3])             # Set([1, 2, 3])
2 in S                            # true; também 2 ∈ S
```

`param.txt` é lido pelo mandyocjll num `Dict{String, String}` e depois convertido em `ModelParameters`.

## Valores ausentes

`nothing` é o `None` do Python: "não há valor". `missing` é um dado faltante, que se propaga nas contas (`missing + 1` é `missing`), como o `NaN` dos dados ou o `NA` do pandas. Teste com `isnothing(x)` e `ismissing(x)`. Funções como `findfirst` devolvem `nothing` quando não acham nada.

# Arquivos e dados

## Arquivos de texto

```julia
write("teste.txt", "1.0\n2.0\n3.0\n")
linhas = readlines("teste.txt")            # vetor de strings, sem o \n
valores = parse.(Float64, linhas)          # converte cada linha
for linha in eachline("teste.txt")         # lê aos poucos, para arquivos grandes
end

using DelimitedFiles                       # np.loadtxt / np.savetxt
writedlm("tabela.txt", [1 2; 3 4])
readdlm("tabela.txt")

isfile("teste.txt"), isdir("."), readdir(".")
joinpath("saida", "temperature_0.txt")     # os.path.join
basename("a/b/c.txt"), splitext("c.txt")
rm("teste.txt"); rm("tabela.txt")
```

## Tabelas: DataFrames e CSV

O `DataFrames` faz o papel do pandas, e o `CSV`, o do `pd.read_csv`:

```julia
using DataFrames, CSV
df = DataFrame(camada=["crosta", "manto"], rho=[2700.0, 3300.0], h=[35e3, 85e3])
df.rho                                     # uma coluna (um vetor)
df[df.rho .> 3000, :]                      # filtra linhas
df.massa = df.rho .* df.h                  # nova coluna
CSV.write("camadas.csv", df)
df2 = CSV.read("camadas.csv", DataFrame)
combine(groupby(df, :camada), :rho => sum) # df.groupby("camada").rho.sum()
rm("camadas.csv")
```

## NetCDF: NCDatasets

O `NCDatasets` lê e escreve NetCDF, como o `netCDF4` do Python. É o pacote usado pelo `meshes2netcdf.jl` do tapIOca.

```julia
using NCDatasets

x = range(0, 1000e3, length=101)
z = range(-300e3, 0, length=31)
T = [1350 * clamp(-zj / 120e3, 0, 1) for xi in x, zj in z]    # matriz (x, z)

NCDataset("exemplo.nc", "c") do ds                  # "c": cria; "r": lê; "a": acrescenta
    defVar(ds, "x", collect(x), ("x",), attrib=Dict("units" => "m"))
    defVar(ds, "z", collect(z), ("z",), attrib=Dict("units" => "m"))
    defVar(ds, "temperature", T, ("x", "z"), attrib=Dict("units" => "°C"))
end

ds = NCDataset("exemplo.nc")
ds                                     # mostra dimensões, variáveis e atributos
keys(ds)                               # nomes das variáveis
ds["temperature"].attrib["units"]
Tfundo = ds["temperature"][:, 1]       # lê só uma fatia do disco
Tall = Array(ds["temperature"])        # lê tudo num Array
close(ds)
rm("exemplo.nc")
```

Atenção à ordem das dimensões: o NetCDF e o xarray listam as dimensões na ordem do C, e Julia, na do Fortran. Uma variável que o xarray mostra como `(z, x)` aparece em Julia como uma matriz `(x, z)`. Os dados são os mesmos; só a ordem dos índices se inverte.

## Arrays com dimensões nomeadas: DimensionalData

O `NCDatasets` devolve arrays comuns, sem as coordenadas. O equivalente mais próximo do `xarray.DataArray` é o pacote `DimensionalData`, em que cada dimensão tem nome e coordenadas:

```julia
using DimensionalData

x = 0:100e3:1000e3
z = -300e3:50e3:0
T = DimArray([1350 * clamp(-zj / 120e3, 0, 1) for xi in x, zj in z], (X(x), Z(z)))

T[X=1]                               # pela posição, como .isel(x=0)
T[X=At(500e3)]                       # pelo valor, como .sel(x=500e3)
T[Z=Near(-110e3)]                    # valor mais próximo, como method="nearest"
T[X=200e3 .. 600e3]                  # intervalo de valores, como slice(200e3, 600e3)
dims(T, Z)                           # as coordenadas de z
mean_x = sum(T, dims=X) ./ size(T, X)  # reduz ao longo de x, como .mean("x")
```

`X`, `Y`, `Z` e `Ti` (tempo) já existem; outras dimensões são criadas com `@dim`. Para vários campos na mesma malha, como um `xarray.Dataset`, existe o `DimStack`. O pacote `Rasters`, construído sobre o `DimensionalData`, lê um NetCDF direto num `DimArray`, com as coordenadas.

Na prática, para analisar as saídas do Mandyoc e do mandyocjll, o caminho do grupo é o Python: os scripts em Julia convertem as saídas em NetCDF, e o tapIOca as abre no xarray (`MandyocScen`).

## Gráficos

Os pacotes de gráficos mais usados são o `Makie` (`CairoMakie` para figuras em arquivo) e o `Plots`. O primeiro gráfico demora, porque o pacote é compilado; depois, é rápido.

```julia
using CairoMakie
x = range(0, 2pi, length=100)
fig = Figure()
ax = Axis(fig[1, 1], xlabel="x", ylabel="sen(x)")
lines!(ax, x, sin.(x))
heatmap(rand(10, 10))                # mapa de cores de uma matriz
save("figura.png", fig)
```

# Desempenho

## Compilação

A primeira chamada de uma função com uma combinação de tipos compila a função: pode levar segundos. As chamadas seguintes são rápidas. Por isso:

- meça o tempo a partir da segunda chamada (`@time f(x)` duas vezes, ou `@btime` do pacote `BenchmarkTools`);
- prefira deixar um REPL aberto (com `Revise`) a rodar `julia script.jl` muitas vezes;
- programas usados com frequência podem ter uma imagem compilada (`PackageCompiler`), como o `bin/mandyocjll`.

## Regras para código rápido

1. **Ponha o código em funções**. Código no escopo global é lento, porque o tipo das variáveis globais pode mudar a qualquer momento. Se precisar de uma constante global, use `const g = 9.81`.
1. **Mantenha o tipo das variáveis**. Uma variável que começa `Int` e vira `Float64` no meio do laço deixa a função lenta. Comece com `s = 0.0`, e não `s = 0`, para somar reais. `@code_warntype f(x)` mostra, em vermelho, os tipos que Julia não conseguiu deduzir.
1. **Evite alocar dentro dos laços**. Fatias criam cópias: use `@views`. Reaproveite os vetores com operações que escrevem dentro (`.=`, funções com `!`). `@time` mostra quanta memória foi alocada.
1. **Evite contêineres de tipo abstrato** nos campos das structs e nos arrays (`Vector{Any}`, `Vector{Real}`, um campo `x::AbstractArray`); use tipos concretos ou parâmetros de tipo.

```julia
function soma_quadrados(v)
    s = zero(eltype(v))           # zero do mesmo tipo dos elementos
    for x in v
        s += x^2
    end
    return s
end

v = rand(10^6)
soma_quadrados(v)                 # 1a chamada: compila
@time soma_quadrados(v)           # 2a chamada: o tempo de verdade, ~1 ms e 1 alocação
```

## Paralelismo

Há duas formas de paralelismo comuns no grupo:

- **Threads**: `julia -t 8` abre 8 threads, e `Threads.@threads for i in 1:n` divide o laço entre elas. É o que o `meshes2netcdf.jl` usa para converter várias saídas ao mesmo tempo.
- **MPI**: o mandyocjll roda com `mpiexec -n 4`, como o Mandyoc em C++, com o pacote `MPI.jl`. Cada processo tem a sua parte da malha.

# Erros comuns de quem vem do Python

| **Erro ou sintoma** | **Causa e solução** |
|---|---|
| `BoundsError` ao acessar `v[0]` | os índices começam em 1; o último é `v[end]` |
| `MethodError: no method matching *(::Vector, ::Vector)` | falta o ponto: `a .* b` |
| `MethodError` ao somar string com número | use interpolação, `"passo $i"`, ou `string("passo", i)` |
| `InexactError: Int64(2.5)` | o array é de inteiros; crie com `zeros(n)` ou `Float64[...]` |
| `UndefVarError` dentro de um laço num script | escopo global: ponha o código numa função, ou use `global x` |
| `TypeError: non-boolean used in boolean context` | `if x` com `x` não booleano; escreva `if !isempty(v)`, `if x != 0` |
| o laço `for i in 1:n` roda uma vez a mais | `1:n` inclui o `n`; o `range(n)` do Python é `0:n-1` |
| uma mudança numa fatia não aparece no array | `A[1, :]` é cópia; use `view` ou `@views` |
| `2^64 == 0` | transbordamento de inteiro; use `2.0^64` ou `big(2)^64` |
| a primeira chamada demora segundos | é a compilação; as seguintes são rápidas |
| `cannot document the following expression` | duas docstrings seguidas antes de uma definição |
| `invalid redefinition of constant` ao mudar uma struct | uma struct não pode ser redefinida no mesmo REPL: reinicie o Julia |

# Referência rápida

| **Python** | **Julia** |
|---|---|
| `import numpy as np` | nada: arrays são da base; `using LinearAlgebra, Statistics` |
| `def f(x, y=1, *, z=2):` | `function f(x, y=1; z=2) ... end` |
| `lambda x: x + 1` | `x -> x + 1` |
| `for i in range(n):` | `for i in 1:n` |
| `for i, x in enumerate(v):` | `for (i, x) in enumerate(v)` |
| `if a and not b:` | `if a && !b` |
| `x if c else y` | `c ? x : y` |
| `None` | `nothing` |
| `True, False` | `true, false` |
| `f"{x:.2f}"` | `@sprintf("%.2f", x)` ou `"$(round(x, digits=2))"` |
| `[x**2 for x in v]` | `[x^2 for x in v]` ou `v .^ 2` |
| `v[-1], v[1:]` | `v[end], v[2:end]` |
| `a @ b` | `a * b` |
| `a * b` (NumPy) | `a .* b` |
| `a.copy()` | `copy(a)` |
| `class C:` | `struct C ... end` + funções |
| `obj.metodo(x)` | `metodo(obj, x)` |
| `isinstance(x, float)` | `x isa Float64` |
| `try: ... except E as e:` | `try ... catch e ... end` |
| `raise ValueError("...")` | `error("...")` ou `throw(ArgumentError("..."))` |
| `assert x > 0` | `@assert x > 0` |
| `with open(f) as io:` | `open(f) do io ... end` |
| `print(x, end="")` | `print(x)` |
| `if __name__ == "__main__":` | `if abspath(PROGRAM_FILE) == @__FILE__` |
| `help(f)` | `?f` no REPL |
| `pip install x` | `] add X` |
