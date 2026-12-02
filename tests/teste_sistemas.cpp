#include "sistemas_lineares.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace linear_systems;
void verificar(bool condicao) {
    if (!condicao) throw std::runtime_error("Teste de sistemas falhou.");
}
template<class F> void rejeitar(F executar) {
    bool rejeitou = false;
    try { executar(); } catch (const std::exception&) { rejeitou = true; }
    verificar(rejeitou);
}
int main() {
    const Matrix a{{4,1},{2,3}};
    const Vector b{1,2};
    auto passo = gaussSeidel(a,b,1e-12,1,{0,0});
    verificar(passo.x == Vector({0.25,0.5}));
    verificar(passo.status == SeidelStatus::IterationLimit && passo.history.size()==1);
    auto r = gaussSeidel(a,b);
    verificar(r.status == SeidelStatus::Converged);
    verificar(std::abs(r.x[0]-0.1)<1e-6 && std::abs(r.x[1]-0.6)<1e-6);
    verificar(infinityNorm(calculateResidual(a,b,r.x))<1e-6);
    verificar(a == Matrix({{4,1},{2,3}}) && b == Vector({1,2}));
    verificar(gaussSeidel(a,{0,0}).status == SeidelStatus::Converged);
    verificar(gaussSeidel(a,b,1e-6,10,{0.1,0.6}).iterations==1);
    // Uma distância pequena isoladamente não deve encerrar o método.
    auto pequena = gaussSeidel({{1,0},{0,1}},{1e-9,1e-9},1e-6,1,{0,0});
    verificar(pequena.absoluteDistance<1e-6 && pequena.status==SeidelStatus::IterationLimit);
    auto grande = gaussSeidel({{1,0},{0,1}},{1e9,1e9},1e-6,1,{1e9-1,1e9-1});
    verificar(grande.relativeDistance<1e-6 && grande.status==SeidelStatus::IterationLimit);
    auto falha = gaussSeidel({{1,1e308},{1e308,1}},{1,1},1e-6,10,{1,1});
    verificar(falha.status==SeidelStatus::NumericalFailure && falha.x==Vector({1,1}));
    verificar(falha.history.empty() && falha.iterations==1);
    rejeitar([&]{gaussSeidel(a,{1});});
    rejeitar([&]{gaussSeidel({{0,1},{1,1}},b);});
    rejeitar([&]{gaussSeidel(a,b,0);});
    rejeitar([&]{gaussSeidel(a,b,1e-6,0);});
    rejeitar([&]{gaussSeidel(a,b,1e-6,10,{1});});
    rejeitar([&]{gaussSeidel(a,{1,std::numeric_limits<double>::infinity()});});
    rejeitar([&]{gaussSeidel(a,b,std::numeric_limits<double>::quiet_NaN());});
    rejeitar([&]{gaussSeidel({{1},{1}},b);});
    rejeitar([&]{gaussSeidel(a,b,1e-6,10,{0,std::numeric_limits<double>::infinity()});});
    for (const auto& x : {gaussianElimination(a,b).x, solveLU(factorLU(a),b), gaussJacobi(a,b).x})
        verificar(infinityNorm(calculateResidual(a,b,x))<1e-5);
    std::cout << "Testes de sistemas lineares passaram.\n";
}
