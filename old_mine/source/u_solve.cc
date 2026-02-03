

#include "Elasticity.h"


void Elasticity::u_solve()
{
    std::cout << "Solving for u is started" << std::endl;

  /* commetnting

   SolverControl            solver_control(100000, 1e-6 * u_system_rhs.l2_norm());
   SolverCG<Vector<double>> solver(solver_control);
    solver.solve(u_system_matrix, u_solution, u_system_rhs, PreconditionIdentity());
    std::cout << solver_control.last_step()
            << " CG iterations needed to obtain convergence." << std::endl;

   ens here */
  // If it doesn't work out try below solver
    
   SparseDirectUMFPACK A_direct;
    A_direct.initialize(u_system_matrix);
    A_direct.vmult(u_solution, u_system_rhs);

    std::cout << "Solving for u is finished" << std::endl;
    
}

