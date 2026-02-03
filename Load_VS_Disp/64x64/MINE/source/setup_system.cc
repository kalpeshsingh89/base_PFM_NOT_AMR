

#include "Elasticity.h"


void Elasticity::setup_system()
{

    dof_handler.distribute_dofs(fe);
    phi_dof_handler.distribute_dofs(phi_fe);
    std::cout << "Number of degrees of freedom: " << dof_handler.n_dofs()
              << std::endl;

    DynamicSparsityPattern dsp(dof_handler.n_dofs());
    DynamicSparsityPattern phi_dsp(phi_dof_handler.n_dofs());

    DoFTools::make_sparsity_pattern(dof_handler, dsp);
    DoFTools::make_sparsity_pattern(phi_dof_handler, phi_dsp);
    sparsity_pattern.copy_from(dsp);
    phi_sparsity_pattern.copy_from(phi_dsp);

// Reinitialization of variables of solving u

    u_system_matrix.reinit(sparsity_pattern);
    u_solution.reinit(dof_handler.n_dofs());
    u_new_solution.reinit(dof_handler.n_dofs());
    u_old_solution.reinit(dof_handler.n_dofs());
    u_system_rhs.reinit(dof_handler.n_dofs());

// Reinitialization of variables of solving phi

    phi_system_matrix.reinit(phi_sparsity_pattern);
    phi_solution.reinit(phi_dof_handler.n_dofs());
    phi_new_solution.reinit(phi_dof_handler.n_dofs());
    phi_old_solution.reinit(phi_dof_handler.n_dofs());
    projected_phi.reinit(phi_dof_handler.n_dofs());
    phi_system_rhs.reinit(phi_dof_handler.n_dofs());


    ux_disp.reinit(dof_handler.n_dofs());
    uy_disp.reinit(dof_handler.n_dofs());

}

