#include "cardiac.hpp"
#include <deal.II/base/types.h>
#include <deal.II/fe/fe.h>
#include <deal.II/fe/fe_update_flags.h>
#include <deal.II/fe/fe_values_extractors.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/numerics/vector_tools_common.h>
#include <deal.II/fe/fe.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>

#include <memory>
#include <memory>

void CardiacMechanics::setup(){
    
    std::cout << "Mesh initialization" << std::endl;
    {
        const std::vector<unsigned int> subdivision = {10 , 4, 2};
        
        const Point<dim> bottom_left(0.0, 0.0, 0.0);
        const Point<dim> top_right(10.0, 4.0, 2.0);

        GridGenerator::subdivided_hyper_rectangle(
            mesh,
            subdivision,
            bottom_left,
            top_right,
            true
        );

        GridOut grid_out;

        std::ofstream output ("cardiac_mesh.vtk");
        grid_out.write_vtk(mesh, output);


        /*
            OR:

                GridIn<dim> grid_in;
                grid_in.attach_triangulation(mesh);

                std::ifstream mesh_file(mesh_file_name);
                grid_in.read_msh(mesh_file);
        
        */

        std::cout << "Number of cells: " << mesh.n_active_cells() << std::endl;
    }
    
    std::cout << std::endl;
    std::cout << "Initializing FEM" << std::endl;

    {
        /*
            This creates 3 identical FE spaces for the dimentions of our solution
            FE_Q is referring to the type of subdivision done (hexaedral)
            if we want tetrahedra then we should use Simplex method (like in lab). It just depends on the mesh. 
        
            since we are workinig in R3, we need a fe for x,y,z. They are exactly identical.
        */
        fe = std::make_unique<FESystem<dim>>(FE_Q<dim>(r), dim);
        std::cout << "Degree: " << fe->degree << std::endl;
        std::cout << "DdFs per cell: " << fe->dofs_per_cell << std::endl;
    
        /*
            The quadrature is referring to the domain, it's the same exact thing as the lab one. 
            we don't use the simplex just because we have a hexaedral composed domain. 
        */
        quadrature = std::make_unique<QGauss<dim>>(r+1);
        std::cout << "Quadrature points per cell: " << quadrature->size() << std::endl;
    }

    std::cout << std::endl;
    std::cout << "Initializing the dofs_handler" << std::endl;

    /*
        dofs_handler is used to create a mapping and understand wich cells share wich dofs
    */
    {
        dof_handler.reinit(mesh);

        /*
            Analyzing the mesh, understand with global indeces how to distribute dofs.
        */
        dof_handler.distribute_dofs(*fe);
        std::cout << "Number DoFs = " << dof_handler.n_dofs() << std::endl;
    }

    std::cout << std::endl;
    std::cout << "Initializing the system" << std::endl;

    /*
        sparsity pattern is used to initialize the sparsity pattern of the Jacobian.
        since we are using Lagrangian basises, basis that are not close, don't interact.
        Giving the sparsity_patter.svg patter. 
    */
    {
        
        DynamicSparsityPattern dsp(dof_handler.n_dofs());
        DoFTools::make_sparsity_pattern(dof_handler,dsp);
        sparsity_pattern.copy_from(dsp);


        jacobian.reinit(sparsity_pattern);
        system_rhs.reinit(dof_handler.n_dofs());
        solution.reinit(dof_handler.n_dofs());
        displacement_correction.reinit(dof_handler.n_dofs());


        /*
            Saving sparsity pattern for visualization
        */
        std::ofstream output("sparsity_pattern.svg");
        sparsity_pattern.print_svg(output);
    }

    
}

void CardiacMechanics::assemble(){

  std::cout << "===============================================" << std::endl;

  std::cout << "  Assembling the linear system" << std::endl;

  // Number of local DoFs for each element.
  const unsigned int dofs_per_cell = fe->dofs_per_cell;

  // Number of quadrature points for each element.
  const unsigned int n_q = quadrature->size();

  FEValues<dim> fe_values(*fe,
                          *quadrature,
                          update_values | update_gradients |
                            update_quadrature_points | update_JxW_values);

  /*
    We need an extractor because we have three components on the displacement. 
    This simply allows for fe_values to consider each component of our displacemnte, starting from the first, 0 -> x.
  */
  const FEValuesExtractors::Vector displacement(0);

  /*
    Needed since F = I + nabla(d)
    and d = sum( Dj * basis j). Taking the gradient produces a 3x3 matrix (second rank tensor). 
  
  */
  std::vector<Tensor<2,dim>> displacement_gradients(n_q);

  // Local matrix and vector.
  FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
  Vector<double> cell_rhs(dofs_per_cell);

  std::vector<types::global_dof_index> dof_indices(dofs_per_cell);

  // Reset the global matrix and vector, just in case.
  jacobian = 0.0;
  system_rhs = 0.0;

  for (const auto &cell : dof_handler.active_cell_iterators()){
      fe_values.reinit(cell);

      /*
        simply taking the gradients of u. 
      */
      fe_values[displacement].get_function_gradients(
        solution,
        displacement_gradients
      );

      cell_matrix = 0.0;
      cell_rhs = 0.0;

      for (unsigned int q = 0; q < n_q; ++q){
        
            // F = I + nabla(d)
            Tensor<2, dim> F;
            for(int i = 0; i<dim; i++){
                F[i][i] = 1.0;
            }
            F += displacement_gradients[q];

            // ????
            // aren't those reinitializing A and P at 0 instead of using the actual functions?
            Tensor<4, dim> A;
            Tensor<2, dim> P;

    
          /*
            Epic Tensor operations here. 
            fe_values[displacement].value/gradient just tells to not return scalar/vector but vector/Tensor. 
          */
          for (unsigned int i = 0; i < dofs_per_cell; ++i){

            const Tensor<2,dim> gradient_phi_i = fe_values[displacement].gradient(i,q);

            //building system_rhs = -residual
            cell_rhs(i) -= scalar_product(gradient_phi_i, P) * fe_values.JxW(q);

            for (unsigned int j = 0; j < dofs_per_cell; ++j){
                const Tensor<2,dim> gradient_phi_j = fe_values[displacement].gradient(j,q);
                cell_matrix(i,j) += contract3(gradient_phi_i, A, gradient_phi_j) * fe_values.JxW(q);
            }
          }
        }

      cell->get_dof_indices(dof_indices);

      jacobian.add(dof_indices, cell_matrix);
      
      //building system_rhs = -residual
      system_rhs.add(dof_indices, cell_rhs);
    }



}

void CardiacMechanics::solve(){

  // Newton method copied from solve_newton() in lab 5
  // TO ADAPT TO THE PROJECT
  //
  // pcout << "===============================================" << std::endl;
  //
  // const unsigned int n_max_iters = 1000;
  // const double residual_tolerance = 1e-6;
  //
  // unsigned int n_iter = 0;
  // double residual_norm = residual_tolerance + 1;
  //
  // while (n_iter < n_max_iters && residual_norm > residual_tolerance)
  //   {
  //     assemble_system();
  //     residual_norm = residual_vector.l2_norm();
  //
  //     pcout << "Newton iteration " << n_iter << "/" << n_max_iters
  //           << " - ||r|| = " << std::scientific << std::setprecision(6)
  //           << residual_norm << std::flush;
  //
  //     // We actually solve the system only if the residual is larger than the tolerance.
  //     if (residual_norm > residual_tolerance)
  //       {
  //         solve_system(); // CALLS MY FUNCTION
  //
  //         solution_owned += delta_owned;
  //         solution = solution_owned;
  //       }
  //     else
  //       {
  //         pcout << " < tolerance" << std::endl;
  //       }
  //
  //     ++n_iter;
  //   }
  //
  // pcout << "===============================================" << std::endl;
}

void
CardiacMechanics::solve_system()
{
  // The solver stops when the residual is 10^6 times smaller than the right-hand side (same choice as in lab 5).
  SolverControl solver_control(1000, 1e-6 * system_rhs.l2_norm());

  // GMRES instead of CG: the jacobian is symmetric, but with large deformations it can stop being positive definite.
  // to test how bad it would be (maybe keeping CG is fine idk)
  SolverGMRES<Vector<double>> solver(solver_control);

  // Simple preconditioner already in deal.II, left here cuz im lazy
  // PreconditionSSOR<SparseMatrix<double>> preconditioner;
  // preconditioner.initialize(jacobian, PreconditionSSOR<SparseMatrix<double>>::AdditionalData(1.0));

  // Bro said
  // "We need to use other libraries with dealii wrappers for advanced preconditioning" 
  // (TA, lab 3, 50:58): algebraic multigrid comes from Trilinos, used through deal.II.
  TrilinosWrappers::PreconditionAMG preconditioner;
  // get options for AMG
  TrilinosWrappers::PreconditionAMG::AdditionalData amg_data;

  // Tells AMG that the problem behaves like elasticity (supposedly)
  amg_data.elliptic = true;

  // "Algebraic multigrid not good when increasing r"
  // with r > 1 this setting made for higher degree elements should be turned on.
  amg_data.higher_order_elements = (r > 1);

  // Tells AMG stuff it needs to be faster
  // DoFTools::extract_rigid_body_modes
  // tbf I'm not too sure abt this one but uhm apparently it is needed / to test
  DoFTools::extract_constant_modes(dof_handler, ComponentMask(), amg_data.constant_modes);

  //(re)initialize precond
  preconditioner.initialize(jacobian, amg_data);

  // Finds the Newton step: displacement_correction such that jacobian * displacement_correction = -residual.
  // system_rhs = -residual
  solver.solve(jacobian, displacement_correction, system_rhs, preconditioner);
  std::cout << "   " << solver_control.last_step() << " GMRES iterations" << std::endl;
}

void CardiacMechanics::output() const{

    
}

Tensor<2, CardiacMechanics::dim> CardiacMechanics::P(const Tensor<2, dim> &F) {
  // move it constants
  double mu = 3000.0;
  double k  = 30000.0;
  double J = determinant(F); // tensor rank 2
  Tensor<2, dim> FinvT = transpose(invert(F));
  Tensor<2, dim> C = transpose(F) * F;
  double I1 = trace(C);
  double I1_bar =  std::pow(J, -2.0 / 3) * I1;

  Tensor<2, dim> P = mu * std::pow(J, -2.0 / 3) * F - (mu / 3) * I1_bar * FinvT
    + (k / 2) * (std::pow(J, 2) - 1) * FinvT;
  return P;
}


Tensor<4, CardiacMechanics::dim> CardiacMechanics::A(const Tensor<2, dim> &F) {
  const double mu    = 3000.0;
  const double kappa = 30000.0;

  const double J             = determinant(F);
  const double Jm23          = std::pow(J, -2.0 / 3.0);
  const Tensor<2, dim> FinvT = transpose(invert(F));
  const double I1            = scalar_product(F, F);
  const double I1_bar        = Jm23 * I1;

  Tensor<4, dim> A;

  for (unsigned int i = 0; i < dim; ++i)
    for (unsigned int J_ = 0; J_ < dim; ++J_)
      A[i][J_][i][J_] += mu * Jm23;

  A += -(2.0 * mu / 3.0) * Jm23 * outer_product(F, FinvT);
  A += -(2.0 * mu / 3.0) * Jm23 * outer_product(FinvT, F);
  A += (2.0 * mu / 9.0) * I1_bar * outer_product(FinvT, FinvT);
  A += kappa * J * J * outer_product(FinvT, FinvT);

  const double d_coeff = (mu / 3.0) * I1_bar - 0.5 * kappa * (J * J - 1.0);
  for (unsigned int i = 0; i < dim; ++i)
    for (unsigned int J_ = 0; J_ < dim; ++J_)
      for (unsigned int k = 0; k < dim; ++k)
        for (unsigned int L = 0; L < dim; ++L)
          A[i][J_][k][L] += d_coeff * FinvT[i][L] * FinvT[k][J_];

  return A;
}
