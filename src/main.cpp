#include "cardiac.hpp"

#include <iostream>

using namespace dealii;

constexpr int r = 2;
constexpr int Nh = 100;

// mesh file path
const std::string mesh_file_name = "../mesh/lv-h07.msh";

int main(){

    constexpr int dim = CardiacMechanics::dim;

    const auto h = [](const Point<dim> &p){return 0.0;};

    CardiacMechanics problem(mesh_file_name, Nh, r, h);

    problem.setup();
    problem.assemble();

}
