// one powBicl call (A^2), for measuring a single product
#include "biclique_boolean.hpp"
#include "matrix_boolean.hpp"
#include "multiplicator_boolean.hpp"
#include <iostream>
int main(int argc, char const* argv[])
{
  Matrix* m = new Matrix(argv[1]);
  Biclique* b = new Biclique(argv[2]);
  Matrix* C = nullptr;
  Biclique* B = nullptr;
  powBicl(m, b, C, B);
  delete C;
  delete B;
  return 0;
}
