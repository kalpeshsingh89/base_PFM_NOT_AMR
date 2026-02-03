

#include "Elasticity.h"


void Elasticity::phi_solve()
{
    std::cout << "Solving for phi is started" << std::endl;
    SolverControl            solver_control(100000, 1e-6 * phi_system_rhs.l2_norm());
  SolverCG<Vector<double>> solver(solver_control);
  solver.solve(phi_system_matrix, phi_solution, phi_system_rhs, PreconditionIdentity());

    std::cout << solver_control.last_step()
           << " CG iterations needed to obtain convergence." << std::endl;
  // If it doesn't work out try below solver
    
  /*  SparseDirectUMFPACK A_direct;
    A_direct.initialize(system_matrix);
    A_direct.vmult(solution, system_rhs); */
    std::cout << "Solving for phi is finished" << std::endl;
    
}

