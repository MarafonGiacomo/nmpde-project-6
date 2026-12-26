#include <deal.II/grid/tria.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/grid_out.h>

#include "cardiac.hpp"

#include <fstream>
#include <iostream>

using namespace dealii;

constexpr int r = 2;
constexpr int Nh = 100;

// mesh file path
const std::string mesh_file_name = "../mesh/lv-h07.msh";

int main(int argc, char *argv[]){

    constexpr int dim = CardiacMechanics::dim;

    const std::string mesh_type = (argc > 1) ? argv[1] : "box";
    if (mesh_type != "box" && mesh_type != "lv"){
        std::cerr << "Unknown mesh " << mesh_type << ": use box or lv" << std::endl;
        return 1;
    }

    const auto h = [](const Point<dim> &p){return 0.0;};

    CardiacMechanics problem(mesh_type, mesh_file_name, Nh, r, h);

    problem.setup();

}
