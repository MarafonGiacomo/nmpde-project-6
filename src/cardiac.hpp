#ifndef POISSON_1D_HPP
#define POISSON_1D_HPP

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/types.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_values.h>

#include <deal.II/grid/grid_out.h>
#include <deal.II/grid/tria.h>

#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_gmres.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/trilinos_precondition.h>
#include <deal.II/lac/vector.h>

#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/matrix_tools.h>
#include <deal.II/numerics/vector_tools.h>

#include <deal.II/numerics/vector_tools_common.h>
#include <fstream>
#include <iostream>

using namespace dealii;

/**
 * Class managing the differential problem.
 */
class CardiacMechanics
{
public:

  static constexpr unsigned int dim = 3;
  static constexpr types::boundary_id endocardium_boundary_id = 1;
  static constexpr types::boundary_id epicardium_boundary_id  = 2;
  static constexpr types::boundary_id dirichlet_boundary_id   = 3; // base

  static constexpr double pressure = 5.0;

  // Constructor.
  CardiacMechanics(const std::string &mesh_file_name_,const unsigned int &N_el_, const unsigned int &r_, const std::function<double(const Point<dim> &)> &h_)
  :
  mesh_file_name(mesh_file_name_), N_el(N_el_), r(r_), h(h_){}

  // Initialization.
  void
  setup();

  // System assembly.
  void
  assemble();

  // System solution.
  void
  solve();

  // Output.
  void
  output() const;



protected:
  // Solve the tangent problem.
  void
  solve_system();

  // gmsh mesh file for the left ventricle.
  const std::string mesh_file_name;
  // Number of elements.
  const unsigned int N_el;

  // Polynomial degree.
  const unsigned int r;

  const std::function<double(const Point<dim>)> h;

  // Triangulation (mesh definition).
  Triangulation<dim> mesh;

  // FEM space
  std::unique_ptr<FiniteElement<dim>> fe;

  // Quadrature formula
  std::unique_ptr<Quadrature<dim>> quadrature;

  // Face quadrature for Neumann integrals.
  std::unique_ptr<Quadrature<dim - 1>> quadrature_face;

  // DoF handler
  DoFHandler<dim> dof_handler;

  // Sparsity pattern;
  SparsityPattern sparsity_pattern;

  //System matrix
  SparseMatrix<double> jacobian;

  //System rhs
  Vector<double> system_rhs;

  //System solution
  Vector<double> solution;

  //Delta D (solution of the Jacobian system)
  Vector<double> displacement_correction;

  Tensor<2, dim> P(const Tensor<2, dim> &F);
  Tensor<4, dim> A(const Tensor<2, dim> &F);
  Tensor<4, dim> H(const Tensor<2, dim> &F);
};

#endif
