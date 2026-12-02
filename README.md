# Cálculo Numérico — Unidade 2 (`calc_numerico_uni2`)

Projeto em **C++** com gerenciamento de compilação via **CMake**, desenvolvido para aplicar métodos numéricos na resolução de sistemas lineares, interpolação e operações matriciais, incluindo instâncias em formato `.rsa` e casos de teste.

## O que foi feito

* **Sistemas lineares:** implementação de métodos diretos (eliminação gaussiana em `src/gauss.cpp` e decomposição LU em `src/lu.cpp`) e métodos iterativos (Jacobi em `src/jacobi.cpp` e Gauss-Seidel em `src/seidel.cpp`), com cabeçalhos em `include/sistemas_lineares.hpp`.
* **Interpolação e operações matriciais:** módulos de interpolação (`include/interpolacao.hpp`), operações numéricas/matriciais (`src/operations.cpp`) e leitura/manipulação de matrizes e entrada/saída (`include/matriz_market.hpp`, `src/io.cpp`).
* **Dados e testes:** conjuntos de entrada em `data/` (`bcsstk22.rsa`, `bcsstk23.rsa`, `bcsstk24.rsa` e `vetor_b_exemplo.txt`), executáveis de teste/problemas em `tests/` (`problemas`, `teste_interpolacao` e `teste_sistemas`) e programa principal em `src/main.cpp` (`trabalho`).
* **Documentação e build:** configuração de compilação em `CMakeLists.txt` e relatório e participação do grupo em `relatorio/main_projeto_2.tex` e no PDF da mesma pasta.

## Como Compilar

A partir da raiz do repositório, configure e compile os alvos (`trabalho`, `problemas`, `teste_interpolacao` e `teste_sistemas`) com o CMake:

### Linux / macOS / WSL

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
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
Matheus Raphael Trindade Guedes

Execute `ctest --test-dir build --output-on-failure` para verificar os testes.
O programa principal aceita `--tolerance 1e-6` e `--max-iterations 10000`.
Os quatro métodos gravam seus resultados em `results/<matriz>/<metodo>/`.
Para repetir as cinco medições do relatório, execute `python3 scripts/medir.py build/trabalho` na raiz; os tempos individuais ficam em `results/medicoes.csv`.

Para gerar o PDF, use `pdflatex -jobname=relatorio_calc_proj2_ main_projeto_2.tex` duas vezes dentro de `relatorio/`, com os pacotes `algorithm`, `algpseudocode` e `pgfplots` instalados. O PDF de entrega é `relatorio_calc_proj2_.pdf`.
