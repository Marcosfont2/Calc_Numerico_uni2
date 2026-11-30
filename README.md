# Cálculo Numérico — Unidade 2 (`calc_numerico_uni2`)

Projeto em **C++** com gerenciamento de compilação via **CMake**, desenvolvido para aplicar métodos numéricos na resolução de sistemas lineares, interpolação e operações matriciais, incluindo instâncias em formato `.rsa` e casos de teste.

## O que foi feito

* **Sistemas lineares:** implementação de métodos diretos (eliminação gaussiana em `src/gauss.cpp` e decomposição LU em `src/lu.cpp`) e método iterativo (Jacobi em `src/jacobi.cpp`), com cabeçalhos em `include/sistemas_lineares.hpp`.
* **Interpolação e operações matriciais:** módulos de interpolação (`include/interpolacao.hpp`), operações numéricas/matriciais (`src/operations.cpp`) e leitura/manipulação de matrizes e entrada/saída (`include/matriz_market.hpp`, `src/io.cpp`).
* **Dados e testes:** conjuntos de entrada em `data/` (`bcsstk22.rsa`, `bcsstk23.rsa`, `bcsstk24.rsa` e `vetor_b_exemplo.txt`), executáveis de teste/problemas em `tests/` (`problemas`, `teste_interpolacao` e `teste_sistemas`) e programa principal em `src/main.cpp` (`trabalho`).
* **Documentação e build:** configuração de compilação em `CMakeLists.txt` e registros do grupo em `docs/integrantes.md` e `docs/relatorio.md`.

## Como Compilar

A partir da raiz do repositório, configure e compile os alvos (`trabalho`, `problemas` e `teste_interpolacao`) com o CMake[cite: 1, 2]:

### Linux / macOS / WSL

```bash
rm -rf build
cmake -S . -B build
cmake --build build
```
Após compilar, execute os binários a partir da raiz do projeto:

```
 ./build/trabalho
 ./build/problemas

```

# Integrantes

Marcos Fontes
Maria Eduarda
Matheus Guedes